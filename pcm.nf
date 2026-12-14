#!/usr/bin/env nextflow
/*
 * PCM: Pairwise Comparative Modelling
 * https://github.com/aghozlane/pcm
 *
 * Ruppé E., Ghozlane A., Tap J. et al. (2019) Prediction of the intestinal
 * resistome by a three-dimensional structure-based method.
 * Nature Microbiology 4, 112-123. doi:10.1038/s41564-018-0292-6
 */

def usage() {
    log.info """
    Usage:
      nextflow run pcm.nf --in <proteins.faa> --out <output_dir> -profile <docker|singularity|apptainer>[,slurm]

    Input / output
      --in                    Multifasta of protein sequences, plain or gzipped (default ${params.in})
      --out                   Output directory (default ${params.out})
      --candidates            Optional TSV (family<TAB>sequence_name) of sequences to model directly,
                              skipping the candidate search. Sequence names are the first word of
                              the FASTA headers of --in.

    Families
      --family                Comma-separated families to investigate (default: the 22 ARD families)
                              Available: ${availableFamilies()}
      --hfinder_evalue        E-value threshold of the candidate search, hmmsearch with the family
                              HMM + MMseqs2 with the reference sequences (default ${params.hfinder_evalue})

    Modelling
      --modelling_quality     fast, normal or high (default ${params.modelling_quality});
                              Modeller quality level
      --model                 Number of models computed (default ${params.model})
      --template              Number of templates for modelling (default ${params.template})
      --cpu                   CPUs per modelling task (default ${params.cpu})
      --cpu_candidates        CPUs per candidate-search task (default ${params.cpu_candidates})
      --ignore_failed_models  Drop a candidate whose modelling fails instead of stopping
                              the run (default ${params.ignore_failed_models})

    Data
      --database              PCM database directory (default ${params.database}); downloaded
                              from Zenodo (doi:10.5281/zenodo.25191834, 243 MB) at the first run
                              when it holds no families.tsv
      --model_rds             Trained SVM (default ${params.model_rds})
    """.stripIndent()
}

// The PCM database (Zenodo, doi:10.5281/zenodo.25191834) is downloaded into
// --database at the first run, when that directory has no families.tsv.
def ensureDatabase(dir) {
    def db = file(dir)
    if (!file("${db}/families.tsv").exists()) {
        log.info "PCM database not found in ${db}: downloading it from Zenodo (243 MB)"
        def proc = ['bash', "${projectDir}/scripts/download_database.sh".toString(), db.toString()].execute()
        proc.waitForProcessOutput(System.out, System.err)
        if (proc.exitValue() != 0) {
            error "PCM database download failed: run scripts/download_database.sh <dir> and pass --database <dir>"
        }
    }
    return db
}

def availableFamilies() {
    def table = file("${params.database}/families.tsv")
    return table.exists() ? familyTable(table).keySet().join(',') : 'see families.tsv in the database'
}

// families.tsv: family, lmin, lmax, description
def familyTable(path) {
    def table = [:]
    file(path).readLines().drop(1).findAll { line -> line.trim() }.each { line ->
        def f = line.split('\t')
        table[f[0]] = [lmin: f[1], lmax: f[2]]
    }
    return table
}

/*
 * Rename sequences to protein<N> (safe names for every tool) and keep the
 * mapping (association.tsv, the only file published). Plain or gzipped fasta.
 */
process CONVERT_NAMES {
    tag "${fasta.name}"
    publishDir "${params.out}", mode: 'copy', pattern: 'association.tsv'

    input:
    path fasta

    output:
    path 'conv_name.fasta', emit: fasta
    path 'association.tsv', emit: association

    script:
    """
    convert_names.py -i ${fasta} -o conv_name.fasta -a association.tsv
    """
}

/*
 * --candidates mode: fetch the listed sequences. The user gives original
 * names, mapped to the converted ones through association.tsv.
 */
process EXTRACT_CANDIDATES {
    input:
    tuple val(fam), path(names), path(fasta), path(association)

    output:
    tuple val(fam), path('splitted/*.fasta'), optional: true

    script:
    """
    # association.tsv: "Code"<TAB>"Name" (Name = full FASTA header)
    awk -F'\\t' 'NR==FNR { want[\$1]=1; next }
                 FNR>1  { code=\$1; name=\$2; gsub(/"/, "", code); gsub(/"/, "", name);
                          split(name, w, /[ \\t]/); if ((w[1] in want) || (name in want)) print code }' \\
        ${names} ${association} > ${fam}_ids.txt
    if [ ! -s ${fam}_ids.txt ]; then
        echo "WARNING: none of the --candidates sequences of ${fam} were found in ${params.in}" >&2
        exit 0
    fi
    grab_catalogue_sequence.py -i ${fam}_ids.txt -d ${fasta} -o ${fam}.fasta
    extract_sequence.py ${fam}.fasta splitted/
    """

    stub:
    """
    mkdir -p splitted
    head -2 ${fasta} > splitted/protein1.fasta
    """
}

/*
 * MMseqs2 part of the candidate search: one sensitive search of the
 * reference sequences of all the requested families against the proteins
 * (one pass over the proteins, no index on disk), hits split per family.
 */
process SEARCH_REFERENCES {
    tag "${refs.size()} families"
    cpus params.cpu_candidates

    input:
    path fasta
    path refs, arity: '1..*'

    output:
    path 'hits/*_mmseqs.tsv'

    script:
    """
    search_references.py -d ${fasta} -r ${refs} -e ${params.hfinder_evalue} \\
        -o hits -t ${task.cpus} -tmp tmp
    rm -rf tmp
    """

    stub:
    """
    mkdir hits
    for f in ${refs}; do touch hits/\$(basename \$f _ref.faa)_mmseqs.tsv; done
    """
}

/*
 * Candidate search of one family: union of hmmsearch with the family HMM and
 * of the MMseqs2 hits of its reference sequences (SEARCH_REFERENCES),
 * filtered on length; identity / similarity / coverage of each candidate
 * with its closest reference.
 */
process SEARCH_CANDIDATES {
    tag "${fam}"
    publishDir "${params.out}/candidates", mode: 'copy'
    cpus params.cpu_candidates

    input:
    tuple path(fasta), val(fam), val(lmin), val(lmax), path(ref_faa), path(hmm), path(hits)

    output:
    tuple val(fam), path("${fam}_candidates/${fam}_candidates.fasta"), optional: true, emit: candidates
    path "${fam}_candidates/*_hit_*.tsv", optional: true, emit: summary

    script:
    """
    mkdir -p ${fam}_candidates tmp
    hfinder.py -q ${ref_faa} -m ${hmm} -d ${fasta} -hits ${hits} -tmp tmp -e ${params.hfinder_evalue} \\
        -lmin ${lmin} -lmax ${lmax} -o ${fam}_candidates/${fam}_candidates -t ${task.cpus}
    """

    stub:
    """
    mkdir -p ${fam}_candidates
    head -2 ${fasta} > ${fam}_candidates/${fam}_candidates.fasta
    """
}

process SPLIT_FASTA {
    input:
    tuple val(fam), path(fasta)

    output:
    tuple val(fam), path('splitted/*.fasta')

    script:
    """
    extract_sequence.py ${fasta} splitted/
    """
}

/*
 * Homology modelling of one candidate with the reference (ref) and the
 * negative (tneg) template sets. Keeps the best model of each side and its
 * Modeller scores (molpdf, DOPE, normalized DOPE, GA341).
 */
process HOMOLOGY_MODELLING {
    tag "${fasta.baseName}:${fam}"
    label 'modelling'
    publishDir "${params.out}/modelling", mode: 'copy'
    cpus params.cpu
    errorStrategy { task.exitStatus in [137, 140, 143] && task.attempt <= 2 ? 'retry' : (params.ignore_failed_models ? 'ignore' : 'terminate') }

    input:
    tuple val(fam), path(fasta)
    path db

    output:
    tuple val(fam), path(fasta), path("*_ref_best.pdb"), path("*_ref_summary.csv"),
          path("*_tneg_best.pdb"), path("*_tneg_summary.csv"), optional: true, emit: models
    path "*_ref_quality.tsv", optional: true, emit: quality_ref
    path "*_tneg_quality.tsv", optional: true, emit: quality_tneg

    script:
    def qname = fam + '_' + fasta.baseName
    def common = "-f ${fasta} -pr ${db}/cleaned_pdb/ " +
                 "-q ${params.modelling_quality} -n ${params.model} -nb ${params.template} -t ${task.cpus}"
    """
    mkdir -p ref/${qname} tneg/${qname}
    modeller_script.py ${common} -psi -r ref/${qname}/ -pd ${db}/${fam}/${fam}_ref_pdb.faa
    # same PSIPRED restraints for the tneg side: computed once
    horiz=\$(ls ref/${qname}/*_psipred.horiz 2>/dev/null | head -1)
    modeller_script.py ${common} \${horiz:+-d \$horiz} -r tneg/${qname}/ -pd ${db}/${fam}/${fam}_tneg_pdb.faa

    collect_side() {
        # side is the first argument, dir the second
        local side=\$1 dir=\$2
        local summary model
        summary=\$dir/modeller_summary.csv
        model=""
        [ -f "\$summary" ] && model=\$(sed -n 2p "\$summary" | cut -f1 | tr -d '\\r')
        if [ -n "\$model" ] && [ -f \$dir/\$model ]; then
            cp \$dir/\$model ${qname}_\${side}_best.pdb
            cp \$summary ${qname}_\${side}_summary.csv
            # model id without .pdb, family, molpdf, DOPE, normalized DOPE, GA341
            sed -n 2p \$summary | tr -d '\\r' | awk -F'\\t' -v OFS='\\t' -v fam=${fam} \\
                '{ sub(/[.]pdb\$/, "", \$1); print \$1, fam, \$2, \$3, \$4, \$5 }' > ${qname}_\${side}_quality.tsv
        else
            echo "No model obtained with the \$side templates for ${fasta.baseName}" >&2
            if [ \$side = ref ]; then
                echo "candidate ${qname} is dropped" >&2
                exit 1
            fi
            # no model on the negative templates: the prediction will be 'Unknown'
            : > ${qname}_\${side}_best.pdb
            : > ${qname}_\${side}_quality.tsv
            printf 'model\\tmolpdf\\tdope\\tndope\\tga341\\n' > ${qname}_\${side}_summary.csv
        fi
    }
    collect_side ref ref/${qname}
    collect_side tneg tneg/${qname}
    """

    stub:
    def qname = fam + '_' + fasta.baseName
    """
    for side in ref tneg; do
        touch ${qname}_\${side}_best.pdb
        printf 'model\\tmolpdf\\tdope\\tndope\\tga341\\n${fasta.baseName}.B99990001.pdb\\t1000\\t-20000\\t-0.5\\t1\\n' > ${qname}_\${side}_summary.csv
        printf '${fasta.baseName}.B99990001\\t${fam}\\t1000\\t-20000\\t-0.5\\t1\\n' > ${qname}_\${side}_quality.tsv
    done
    """
}

/*
 * TM-align of the best models against the templates of their side.
 */
process STRUCTURAL_ALIGNMENT {
    tag "${fasta.baseName}:${fam}"
    publishDir "${params.out}/modelling", mode: 'copy', pattern: '*/struct_matrix_*.tsv'
    cpus params.cpu
    errorStrategy { task.exitStatus in [137, 140, 143] && task.attempt <= 2 ? 'retry' : 'terminate' }

    input:
    tuple val(fam), path(fasta), path(best_pdb_ref), path(summary_ref),
          path(best_pdb_tneg), path(summary_tneg)
    path db

    output:
    path "${fam}_candidates_ref_vs_ref/struct_matrix_TMalign.tsv", emit: ref_tmalign
    path "${fam}_candidates_tneg_vs_tneg/struct_matrix_TMalign.tsv", emit: tneg_tmalign

    script:
    """
    struct_side() {
        # best pdb, summary, out dir, template dir
        local best=\$1 summary=\$2 dir=\$3 tdir=\$4
        local model=\$(tail -n +2 \$summary | head -1 | cut -f1 | tr -d '\\r')
        mkdir -p \$dir
        if [ -z "\$model" ] || [ ! -s \$best ]; then
            : > \$dir/struct_matrix_TMalign.tsv
            return
        fi
        cp \$best \$dir/\$model
        PDBRMSD.py -l ${fam} -q \$dir/\$model -t \$tdir -o \$dir/struct_matrix_TMalign.tsv -n ${task.cpus}
    }
    struct_side ${best_pdb_ref} ${summary_ref} ${fam}_candidates_ref_vs_ref ${db}/${fam}/ref_pdb/
    struct_side ${best_pdb_tneg} ${summary_tneg} ${fam}_candidates_tneg_vs_tneg ${db}/${fam}/tneg_pdb/
    """

    stub:
    """
    name=\$(basename ${fasta} .fasta)
    mkdir -p ${fam}_candidates_ref_vs_ref ${fam}_candidates_tneg_vs_tneg
    printf '%s.B99990001\\t${fam}\\ttemplate\\t1.5\\t0.85\\n' "\$name" > ${fam}_candidates_ref_vs_ref/struct_matrix_TMalign.tsv
    printf '%s.B99990001\\t${fam}\\ttemplate\\t2.6\\t0.55\\n' "\$name" > ${fam}_candidates_tneg_vs_tneg/struct_matrix_TMalign.tsv
    """
}

process BUILD_MATRIX {
    publishDir "${params.out}", mode: 'copy'

    input:
    path tmref
    path tmtneg
    path modref
    path modtneg
    path association

    output:
    path 'pcm_result.tsv'

    script:
    """
    compute_matrix.py -sr ${modref} -sn ${modtneg} -ar ${tmref} -an ${tmtneg} \\
        -n ${association} -o pcm_result.tsv
    """
}

/*
 * SVM classification of the candidates with the pre-trained model.
 */
process PREDICT {
    publishDir "${params.out}", mode: 'copy'

    input:
    path matrix
    path report
    path model

    output:
    path 'result.html'
    path 'prediction_output.tsv'

    script:
    """
    cp -L ${report} report.Rmd
    Rscript -e 'rmarkdown::render("report.Rmd", output_file = "result.html", output_dir = getwd(),
                                  params = list(model = "${model}", pcm = "${matrix}",
                                                predout = "prediction_output.tsv"))'
    """

    stub:
    """
    touch result.html
    printf 'Sequence\\tName\\tType\\tPrediction\\n' > prediction_output.tsv
    """
}

workflow {
    if (params.help) {
        usage()
        exit(0)
    }

    def db = ensureDatabase(params.database)
    def table = familyTable("${db}/families.tsv")
    def wanted = params.family.toString().tokenize(',')*.trim()
    def unknown = wanted.findAll { f -> !table.containsKey(f) }
    if (unknown) {
        error "Unknown family: ${unknown.join(', ')}. Available: ${table.keySet().join(', ')}"
    }
    def model_rds = file(params.model_rds, checkIfExists: true)
    def report = file(params.report_rmd, checkIfExists: true)

    CONVERT_NAMES(channel.fromPath(params.in, checkIfExists: true))

    if (params.candidates) {
        names_ch = channel.fromPath(params.candidates, checkIfExists: true)
            .splitCsv(sep: '\t')
            .filter { row -> row.size() >= 2 && row[0].trim() in wanted }
            .collectFile { row -> ["${row[0].trim()}.txt", "${row[1].trim()}\n"] }
            .map { f -> [f.baseName, f] }
        to_model = EXTRACT_CANDIDATES(
            names_ch.combine(CONVERT_NAMES.out.fasta).combine(CONVERT_NAMES.out.association))
    }
    else {
        families_ch = channel.fromList(wanted).map { f ->
            [f, table[f].lmin, table[f].lmax,
             file("${db}/${f}/${f}_ref.faa", checkIfExists: true),
             file("${db}/${f}/${f}.hmm", checkIfExists: true)]
        }
        SEARCH_REFERENCES(CONVERT_NAMES.out.fasta, families_ch.map { f -> f[3] }.collect())
        def hits_ch = SEARCH_REFERENCES.out.flatten().map { h -> [h.name - '_mmseqs.tsv', h] }
        SEARCH_CANDIDATES(
            CONVERT_NAMES.out.fasta.combine(families_ch.join(hits_ch, failOnMismatch: true)))
        to_model = SPLIT_FASTA(SEARCH_CANDIDATES.out.candidates)
    }

    HOMOLOGY_MODELLING(to_model.transpose(), db)
    STRUCTURAL_ALIGNMENT(HOMOLOGY_MODELLING.out.models, db)

    def moddir = "${params.out}/modelling"
    BUILD_MATRIX(
        STRUCTURAL_ALIGNMENT.out.ref_tmalign.collectFile(name: 'TMalign_by_ref.tsv', storeDir: moddir),
        STRUCTURAL_ALIGNMENT.out.tneg_tmalign.collectFile(name: 'TMalign_by_tneg.tsv', storeDir: moddir),
        HOMOLOGY_MODELLING.out.quality_ref.collectFile(name: 'candidates_by_ref.tsv', storeDir: moddir),
        HOMOLOGY_MODELLING.out.quality_tneg.collectFile(name: 'candidates_by_tneg.tsv', storeDir: moddir),
        CONVERT_NAMES.out.association
    )
    PREDICT(BUILD_MATRIX.out, report, model_rds)
}
