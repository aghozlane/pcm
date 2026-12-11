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
      --in                    Multifasta of protein sequences (default ${params.in})
      --out                   Output directory (default ${params.out})
      --candidates            Optional TSV (family<TAB>sequence_name) of sequences to model directly,
                              skipping the candidate search. Sequence names are the first word of
                              the FASTA headers of --in.

    Families
      --family                Comma-separated families to investigate (default: the 22 ARD families)
                              Available: ${familyTable(params.families_table).keySet().join(',')}
      --hfinder_evalue        E-value threshold of the candidate search (default ${params.hfinder_evalue})

    Modelling
      --modelling_quality     fast, normal or max (default ${params.modelling_quality});
                              'fast' also selects MMseqs2 for the candidate search
      --model                 Number of models computed (default ${params.model})
      --template              Number of templates for modelling (default ${params.template})
      --cpu                   CPUs per modelling task (default ${params.cpu})
      --cpu_candidates        CPUs per candidate-search task (default ${params.cpu_candidates})
      --ignore_failed_models  Drop a candidate whose modelling fails instead of stopping
                              the run (default ${params.ignore_failed_models})

    Data
      --database              PCM database directory (default ${params.database})
      --model_rds             Trained SVM (default ${params.model_rds})
    """.stripIndent()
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

def renameCandidates(fam) {
    return """
    if [ -f "${fam}_candidates/all_protein_homology.fasta" ]; then
        mv ${fam}_candidates/all_protein_homology.fasta ${fam}_candidates/${fam}_candidates.fasta
        mv ${fam}_candidates/all_hit_length.tsv ${fam}_candidates/${fam}_candidates_hit_length.tsv
        mv ${fam}_candidates/all_hit_properties.tsv ${fam}_candidates/${fam}_candidates_hit_properties.tsv
    fi
    """
}

/*
 * Rename sequences to protein<N> (safe names for every tool) and keep the mapping.
 */
process CONVERT_NAMES {
    publishDir "${params.out}", mode: 'copy'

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
    awk -F'\t' 'NR==FNR { want[\$1]=1; next }
                 FNR>1  { code=\$1; name=\$2; gsub(/"/, "", code); gsub(/"/, "", name);
                          split(name, w, /[ \t]/); if ((w[1] in want) || (name in want)) print code }' \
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

process INDEX_QUERY {
    tag "${fasta.baseName}"
    cpus params.cpu_candidates

    input:
    path fasta

    output:
    tuple path(fasta), path('index/*')

    script:
    if (params.modelling_quality == 'fast')
        """
        mkdir index
        mmseqs createdb ${fasta} index/targetDB
        mmseqs createindex index/targetDB tmp --threads ${task.cpus}
        rm -rf tmp
        """
    else
        """
        mkdir index
        makeblastdb -in ${fasta} -dbtype prot -out index/${fasta}
        """

    stub:
    """
    mkdir index && touch index/targetDB
    """
}

process SEARCH_CANDIDATES {
    tag "${fam}"
    publishDir "${params.out}/candidates", mode: 'copy'
    cpus params.cpu_candidates

    input:
    tuple path(fasta), path(index), val(fam), val(lmin), val(lmax), path(ref_faa), path(hmm)

    output:
    tuple val(fam), path("${fam}_candidates/${fam}_candidates.fasta"), optional: true, emit: candidates
    path "${fam}_candidates/*.tsv", optional: true, emit: summary

    script:
    if (params.modelling_quality == 'fast')
        """
        mkdir -p ${fam}_candidates tmp
        hfinder.py -q ${ref_faa} -d ${fasta} -db targetDB -tmp tmp -s mmseqs -e ${params.hfinder_evalue} \
            -lmin ${lmin} -lmax ${lmax} -b extract fastcheck -r ${fam}_candidates/ -n 1 -t ${task.cpus}
        ${renameCandidates(fam)}
        """
    else
        """
        mkdir -p ${fam}_candidates
        hfinder.py -q ${ref_faa} -qm ${hmm} -d ${fasta} -s blastp hmmsearch ssearch -e ${params.hfinder_evalue} \
            -lmin ${lmin} -lmax ${lmax} -b extract cumulative check -r ${fam}_candidates/ -n 1 -t ${task.cpus}
        ${renameCandidates(fam)}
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
 * negative (tneg) template sets, plus ProQ and MyPMFs model quality.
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
    path trained

    output:
    tuple val(fam), path(fasta),
          path("*_ref.horiz"), path("*_ref_best.pdb"), path("*_ref_proq.txt"),
          path("*_ref_mypmfs.txt"), path("*_ref_summary.csv"),
          path("*_tneg.horiz"), path("*_tneg_best.pdb"), path("*_tneg_proq.txt"),
          path("*_tneg_mypmfs.txt"), path("*_tneg_summary.csv"), optional: true, emit: models
    path "*_ref.svg", optional: true, emit: images

    script:
    def qname = fam + '_' + fasta.baseName
    def common = "-l model check -s proq_standalone mypmfs -f ${fasta} -pr ${db}/cleaned_pdb/ " +
                 "-k ${params.tools_dir} ${params.tools_dir} -j ${params.tools_dir} " +
                 "-q ${params.modelling_quality} -n ${params.model} -nb ${params.template} -t ${task.cpus} " +
                 "-pi blastp -smypmfs ${trained}"
    """
    mkdir -p ref/${qname} best_model_ref tneg/${qname} best_model_tneg
    modeller_script.py ${common} -r ref/${qname}/ -pd ${db}/${fam}/${fam}_ref_pdb.faa
    modeller_script.py ${common} -r tneg/${qname}/ -pd ${db}/${fam}/${fam}_tneg_pdb.faa

    collect_side() {
        # side is the first argument, dir the second
        local side=\$1 dir=\$2
        local summary horiz proq mypmfs model
        summary=\$(ls -1 \$dir/modeller_summary_*.csv 2>/dev/null | head -1)
        horiz=\$(ls -1 \$dir/*.horiz 2>/dev/null | head -1)
        proq=\$(ls -1 \$dir/result_proq_*.txt 2>/dev/null | head -1)
        mypmfs=\$(ls -1 \$dir/result_mypmfs_*.txt 2>/dev/null | head -1)
        model=""
        [ -n "\$summary" ] && model=\$(sed -n 2p "\$summary" | cut -f1)
        if [ -n "\$model" ] && [ -f \$dir/\$model ]; then
            cp \$dir/\$model ${qname}_\${side}_best.pdb
            cp \$dir/\$(basename \$model | sed 's/pdb/svg/') ${qname}_\$side.svg 2>/dev/null || true
        else
            echo "No model obtained with the \$side templates for ${fasta.baseName}" >&2
            if [ \$side = ref ]; then
                echo "candidate ${qname} is dropped" >&2
                exit 1
            fi
            : > ${qname}_\${side}_best.pdb
        fi
        [ -n "\$horiz" ] && cp \$horiz ${qname}_\$side.horiz || touch ${qname}_\$side.horiz
        [ -n "\$proq" ] && cp \$proq ${qname}_\${side}_proq.txt || touch ${qname}_\${side}_proq.txt
        [ -n "\$mypmfs" ] && cp \$mypmfs ${qname}_\${side}_mypmfs.txt || touch ${qname}_\${side}_mypmfs.txt
        [ -n "\$summary" ] && cp \$summary ${qname}_\${side}_summary.csv || printf 'model\tmolpdf\tdope\tndope\tga341\n' > ${qname}_\${side}_summary.csv
    }
    collect_side ref ref/${qname}
    collect_side tneg tneg/${qname}
    """

    stub:
    def qname = fam + '_' + fasta.baseName
    """
    for side in ref tneg; do
        touch ${qname}_\$side.horiz ${qname}_\$side.svg ${qname}_\${side}_best.pdb
        printf 'PDB\tmaxsub\tlgscore\nmodel\t0.3\t2.5\n' > ${qname}_\${side}_proq.txt
        printf 'PDB\tpseudo-energy\nmodel\t100.0\n' > ${qname}_\${side}_mypmfs.txt
        printf 'model\tmolpdf\tdope\tndope\tga341\n${fasta.baseName}.B99990001.pdb\t1000\t-20000\t-0.5\t1\n' > ${qname}_\${side}_summary.csv
    done
    """
}

process PROSA_CHECK {
    tag "${fasta.baseName}:${fam}"
    label 'modelling'
    publishDir "${params.out}/modelling", mode: 'copy', pattern: '*_prosa_*.txt'
    errorStrategy { task.attempt <= 3 ? 'retry' : 'terminate' }
    maxRetries 3

    input:
    tuple val(fam), path(fasta),
          path(horiz_ref), path(best_pdb_ref), path(proq_ref), path(mypmfs_ref), path(summary_ref),
          path(horiz_tneg), path(best_pdb_tneg), path(proq_tneg), path(mypmfs_tneg), path(summary_tneg)

    output:
    tuple val(fam), path(fasta),
          path(best_pdb_ref), path(summary_ref), path(best_pdb_tneg), path(summary_tneg),
          path(proq_ref), path(mypmfs_ref), path(proq_tneg), path(mypmfs_tneg),
          path("${fam}_prosa_ref.txt"), path("${fam}_prosa_tneg.txt"), emit: scores

    script:
    def qname = fam + '_' + fasta.baseName
    """
    prosa_side() {
        # best pdb, summary, horiz, side
        local best=\$1 summary=\$2 horiz=\$3 side=\$4
        local model=\$(tail -n +2 \$summary | head -1 | cut -f1 | tr -d '\r')
        if [ -z "\$model" ] || [ ! -s \$horiz ]; then
            printf 'PDB\tzscore\n' > ${fam}_prosa_\$side.txt
            return
        fi
        mkdir -p \${side}_prosa
        cp \$best \${side}_prosa/\$model
        ( cd \${side}_prosa && modeller_script.py -s prosa -l check -sm ../\$summary -d ../\$horiz ) || true
        if ls result_prosa_*.txt >/dev/null 2>&1; then
            cat result_prosa_*.txt > ../${fam}_prosa_\$side.txt
        else
            printf 'PDB\tzscore\n' > ../${fam}_prosa_\$side.txt
        fi
    }
    prosa_side ${best_pdb_ref} ${summary_ref} ${horiz_ref} ref
    if [ ! -s ${best_pdb_tneg} ]; then
        printf 'PDB\tzscore\n' > ${fam}_prosa_tneg.txt
    else
        prosa_side ${best_pdb_tneg} ${summary_tneg} ${horiz_tneg} tneg
    fi
    """

    stub:
    """
    printf 'PDB\tzscore\nmodel\t-5.0\n' > ${fam}_prosa_ref.txt
    printf 'PDB\tzscore\nmodel\t-4.0\n' > ${fam}_prosa_tneg.txt
    """
}

process EXTRACT_RESULT {
    input:
    tuple val(fam), path(fasta), path(best_pdb_ref), path(summary_ref),
          path(best_pdb_tneg), path(summary_tneg),
          path(proq_ref), path(mypmfs_ref), path(proq_tneg), path(mypmfs_tneg),
          path(prosa_ref), path(prosa_tneg)

    output:
    path "${fam}_res_ref.tsv", emit: ref
    path "${fam}_res_tneg.tsv", emit: tneg

    script:
    def qname = fam + '_' + fasta.baseName
    """
    summarise() {
        # summary, prosa, proq, mypmfs
        local summary=\$1 prosa=\$2 proq=\$3 mypmfs=\$4
        local s=\$(tail -n +2 "\$summary" | head -1 | tr -d '\r')
        local model=\$(echo "\$s" | cut -s -f1 | sed 's/pdb\$//')
        local molpdf=\$(echo "\$s" | cut -s -f2)
        local dope=\$(echo "\$s" | cut -s -f3)
        local ndope=\$(echo "\$s" | cut -s -f4)
        local ga341=\$(echo "\$s" | cut -s -f5)
        local zscore=\$(tail -n +2 "\$prosa" | head -1 | awk '{print \$2}' | tr -d '\r')
        local maxsub=\$(tail -n +2 "\$proq" | head -1 | awk '{print \$2}' | tr -d '\r')
        local lgscore=\$(tail -n +2 "\$proq" | head -1 | awk '{print \$3}' | tr -d '\r')
        local energy=\$(tail -n +2 "\$mypmfs" | head -1 | awk '{print \$2}' | tr -d '\r')
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "\$model" "${fam}" "\$molpdf" "\$dope" "\$ndope" "\$ga341" "\$zscore" "\$maxsub" "\$lgscore" "\$energy"
    }
    summarise ${summary_ref} ${prosa_ref} ${proq_ref} ${mypmfs_ref} > ${fam}_res_ref.tsv
    if [ ! -s ${best_pdb_tneg} ]; then
        # no model on the negative templates: the prediction will be 'Unknown'
        : > ${fam}_res_tneg.tsv
    else
        summarise ${summary_tneg} ${prosa_tneg} ${proq_tneg} ${mypmfs_tneg} > ${fam}_res_tneg.tsv
    fi
    """
}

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
    path "${fam}_candidates_ref_vs_ref/struct_matrix_mammoth.tsv", emit: ref_mammoth
    path "${fam}_candidates_ref_vs_ref/struct_matrix_TMalign.tsv", emit: ref_tmalign
    path "${fam}_candidates_tneg_vs_tneg/struct_matrix_mammoth.tsv", emit: tneg_mammoth
    path "${fam}_candidates_tneg_vs_tneg/struct_matrix_TMalign.tsv", emit: tneg_tmalign

    script:
    def qname = fam + '_' + fasta.baseName
    """
    struct_side() {
        # best pdb, summary, out dir, template dir
        local best=\$1 summary=\$2 dir=\$3 tdir=\$4
        local model=\$(tail -n +2 \$summary | head -1 | cut -f1 | tr -d '\r')
        mkdir -p \$dir
        if [ -z "\$model" ]; then
            : > \$dir/struct_matrix_mammoth.tsv
            : > \$dir/struct_matrix_TMalign.tsv
            return
        fi
        cp \$best \$dir/\$model
        PDBRMSD.py -l ${fam} -q \$dir/\$model -t \$tdir -s TMalign mammoth \
            -p ${params.tools_dir} ${params.tools_dir} -r \$dir/ -b 1 -n ${task.cpus}
    }
    struct_side ${best_pdb_ref} ${summary_ref} ${fam}_candidates_ref_vs_ref ${db}/${fam}/ref_pdb/
    if [ ! -s ${best_pdb_tneg} ]; then
        mkdir -p ${fam}_candidates_tneg_vs_tneg
        : > ${fam}_candidates_tneg_vs_tneg/struct_matrix_mammoth.tsv
        : > ${fam}_candidates_tneg_vs_tneg/struct_matrix_TMalign.tsv
    else
        struct_side ${best_pdb_tneg} ${summary_tneg} ${fam}_candidates_tneg_vs_tneg ${db}/${fam}/tneg_pdb/
    fi
    """

    stub:
    """
    name=\$(basename ${fasta} .fasta)
    mkdir -p ${fam}_candidates_ref_vs_ref ${fam}_candidates_tneg_vs_tneg
    printf '%s.B99990001\t${fam}\ttemplate\t8.5\t0.8\n' "\$name" > ${fam}_candidates_ref_vs_ref/struct_matrix_mammoth.tsv
    printf '%s.B99990001\t${fam}\ttemplate\t1.5\t0.85\n' "\$name" > ${fam}_candidates_ref_vs_ref/struct_matrix_TMalign.tsv
    printf '%s.B99990001\t${fam}\ttemplate\t7.5\t0.7\n' "\$name" > ${fam}_candidates_tneg_vs_tneg/struct_matrix_mammoth.tsv
    printf '%s.B99990001\t${fam}\ttemplate\t2.6\t0.55\n' "\$name" > ${fam}_candidates_tneg_vs_tneg/struct_matrix_TMalign.tsv
    """
}

process BUILD_MATRIX {
    publishDir "${params.out}", mode: 'copy'

    input:
    path mamref
    path mamtneg
    path tmref
    path tmtneg
    path modref
    path modtneg
    path association

    output:
    path 'pcm_result.tsv'

    script:
    """
    compute_matrix.py -sr ${modref} -sn ${modtneg} -ar ${mamref} ${tmref} -an ${mamtneg} ${tmtneg} \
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
    printf 'Sequence\tName\tType\tPrediction\n' > prediction_output.tsv
    """
}

workflow {
    if (params.help) {
        usage()
        exit()
    }

    def table = familyTable(params.families_table)
    def wanted = params.family.toString().tokenize(',')*.trim()
    def unknown = wanted.findAll { f -> !table.containsKey(f) }
    if (unknown) {
        error "Unknown family: ${unknown.join(', ')}. Available: ${table.keySet().join(', ')}"
    }
    def db = file(params.database, checkIfExists: true)
    def trained = file(params.trained_data, checkIfExists: true)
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
             file("${params.database}/${f}/${f}_ref.faa", checkIfExists: true),
             file("${params.database}/${f}/${f}.hmm", checkIfExists: true)]
        }
        INDEX_QUERY(CONVERT_NAMES.out.fasta)
        SEARCH_CANDIDATES(INDEX_QUERY.out.combine(families_ch))
        to_model = SPLIT_FASTA(SEARCH_CANDIDATES.out.candidates)
    }

    HOMOLOGY_MODELLING(to_model.transpose(), db, trained)
    PROSA_CHECK(HOMOLOGY_MODELLING.out.models)
    EXTRACT_RESULT(PROSA_CHECK.out.scores.map { l -> [l[0], l[1], l[2], l[3], l[4], l[5], l[6], l[7], l[8], l[9], l[10], l[11]] })
    STRUCTURAL_ALIGNMENT(PROSA_CHECK.out.scores.map { l -> [l[0], l[1], l[2], l[3], l[4], l[5]] }, db)

    def moddir = "${params.out}/modelling"
    BUILD_MATRIX(
        STRUCTURAL_ALIGNMENT.out.ref_mammoth.collectFile(name: 'mammoth_by_ref.tsv', storeDir: moddir),
        STRUCTURAL_ALIGNMENT.out.tneg_mammoth.collectFile(name: 'mammoth_by_tneg.tsv', storeDir: moddir),
        STRUCTURAL_ALIGNMENT.out.ref_tmalign.collectFile(name: 'TMalign_by_ref.tsv', storeDir: moddir),
        STRUCTURAL_ALIGNMENT.out.tneg_tmalign.collectFile(name: 'TMalign_by_tneg.tsv', storeDir: moddir),
        EXTRACT_RESULT.out.ref.collectFile(name: 'candidates_by_ref.tsv', storeDir: moddir),
        EXTRACT_RESULT.out.tneg.collectFile(name: 'candidates_by_tneg.tsv', storeDir: moddir),
        CONVERT_NAMES.out.association
    )
    PREDICT(BUILD_MATRIX.out, report, model_rds)
}
