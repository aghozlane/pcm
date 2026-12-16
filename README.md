# PCM : Pairwise Comparative Modelling

PCM is a generic method using homology modelling to increase the specificity of
functional prediction of proteins, especially when they are distantly related
from proteins for which a function is known. The principle is to build
structural models of a candidate against (i) the reference templates of a
given family and (ii) a set of negative templates, and to assess which set
fits the candidate better using a series of model-quality and structural
alignment scores.

The method applied to a real prediction: `MH0161_GL0093190`, a class A
β-lactamase candidate of *Faecalibacterium prausnitzii* from the human gut
catalogue hs_10_4 — a species for which no antibiotic resistance
determinant had been annotated before. The three structures are shown in
the same orientation (each model is aligned to the reference template):
the candidate is predicted `Very_likely_ref` (probability 0.976), the
model built on the reference templates adopts the class A fold (same
topology as the experimental structure), and its DOPE score (−29 998.8,
lower is better) is better than the one of the model built on the negative
templates (−27 862.5):

<table>
<tr>
<td align="center" width="34%"><b>reference template</b><br>(4EWF)<br>
<img src="figures/bla_fp_template.png" width="330"><br>
<i>experimental structure</i></td>
<td align="center" width="33%"><b>reference modelling</b><br>
<img src="figures/bla_fp_ref.png" width="330"><br>
DOPE <b>−29 998.8</b> (lower is better)<br>identity with 4EWF: 28.9 % · TM-score 0.93</td>
<td align="center" width="33%"><b>negative modelling</b><br>
<img src="figures/bla_fp_tneg.png" width="330"><br>
DOPE <b>−27 862.5</b> (lower is better)<br>identity with 4EWF: 28.9 % · TM-score 0.91</td>
</tr>
</table>

```mermaid
flowchart TD
    IN["proteins (FASTA, plain or gzipped)"] --> CN["CONVERT_NAMES<br/>renamed protein1..N, association.tsv"]
    CN --> SR["SEARCH_REFERENCES<br/>one MMseqs2 search with the reference sequences of all families"]
    CN --> SC
    SR --> SC["SEARCH_CANDIDATES, per family<br/>hmmsearch with the family HMM + MMseqs2 hits, length window"]
    SC --> SF["SPLIT_FASTA<br/>one task per candidate"]
    LIST["--candidates list"] -.-> EC["EXTRACT_CANDIDATES"]
    EC -.-> HM
    SF --> HM["HOMOLOGY_MODELLING<br/>templates (BLAST), PSIPRED restraints, Clustal Omega, Modeller<br/>on the reference and on the negative templates"]
    HM --> SA["STRUCTURAL_ALIGNMENT<br/>TM-align of the models with the templates"]
    HM --> BM["BUILD_MATRIX<br/>pcm_result.tsv"]
    SA --> BM
    BM --> PR["PREDICT<br/>SVM: prediction_output.tsv, result.html"]
```

## Contents

- [Usage](#usage)
- [Installation](#installation)
- [Running PCM](#running-pcm)
- [Results](#results)
- [Dependencies](#dependencies)
- [Testing](#testing)
- [Citation](#citation)

## Usage

PCM version 1 is also available on [Galaxy](https://galaxy.pasteur.fr/) in
the `Microbiome_analysis/PCM` section. A tutorial is available in
`example/PCM_in_galaxy.pdf`; the Galaxy flavour is restricted to a catalogue
of 100,000 proteins.

## Installation

PCM is a [Nextflow](https://www.nextflow.io/) pipeline (DSL2, Nextflow >= 24)
whose tools come either from a container (Docker, Singularity, Apptainer) or
from conda.

```bash
curl -s https://get.nextflow.io | bash
```

### Container (`-profile docker`, `singularity` or `apptainer`)

The image `ghcr.io/aghozlane/pcm:<version>` is pulled automatically. It
contains Python 3.12, R 4.4, Modeller 10, PSIPRED, TM-align, HMMER, MMseqs2,
BLAST and Clustal Omega, all from conda (`container/environment.yml`). To
build it yourself you need a Modeller licence key (free for academic use,
<https://salilab.org/modeller/registration.html>):

```bash
docker build --platform linux/amd64 --build-arg KEY_MODELLER=XXXX -t pcm container/
```

A `KEY_MODELLER` variable set at run time overrides the key of the image.

### Conda (`-profile conda`, no container)

Nextflow creates the environment of `container/environment.yml` at the first
run; Modeller asks for its licence key at that point:

```bash
export KEY_MODELLER=XXXX
nextflow run pcm.nf -profile conda,test
```

The bioconda builds of PSIPRED and TM-align give outputs identical to the
binaries of the PCM v1 image used for the learning set. Linux x86-64 is the
reference platform. Modeller on Apple Silicon (osx-arm64) runs about twice
as fast as the emulated amd64 container but does not reproduce the x86-64
models bit for bit; nor do AMD and Intel x86-64 processors reproduce each
other's models (see Testing).

### Bioconda (`pcm` command)

The bioconda package installs the pipeline and its tools, except Modeller,
which bioconda cannot distribute: it comes from the salilab channel with
your licence key.

```bash
KEY_MODELLER=XXXX conda create -n pcm -c conda-forge -c bioconda -c salilab pcm modeller
conda activate pcm
pcm -profile test                      # check the installation
pcm --in proteome.faa --out results    # = nextflow run <env>/share/pcm/pcm.nf
```

The database is downloaded at the first run into `<env>/share/pcm/database`;
`pcm-download-db <dir>` downloads it elsewhere (then `--database <dir>`).

## Running PCM

For this example we search resistance genes in the proteome of a species
(see `example/phylogeny.png`); the sequence set was obtained from NCBI.

```bash
git clone https://github.com/aghozlane/pcm.git
cd pcm
nextflow run pcm.nf --help

# candidate search over two families on the example proteome
nextflow run pcm.nf -profile docker \
  --in example/example_proteome.faa \
  --out results \
  --family fos,qnr
```

On Singularity/Apptainer clusters use the matching profile, e.g.
`-profile apptainer,slurm`; the Slurm queue and cluster options are set in
your local config (`-c my.config`).

### Main options

| Option | Default | Description |
|---|---|---|
| `--in` | example proteome | multifasta of protein sequences, plain or gzipped |
| `--out` | `results` | output directory |
| `--candidates` | – | TSV `family<TAB>sequence_name` to model directly (skips the search) |
| `--family` | the 22 ARD families | comma-separated families (see `database/families.tsv`) |
| `--hfinder_evalue` | `1e-3` | e-value threshold of the candidate search |
| `--modelling_quality` | `fast` | Modeller quality level, `fast`/`normal`/`high` |
| `--model` | `6` | number of models per template set |
| `--template` | `3` | number of templates used for modelling |
| `--cpu` / `--cpu_candidates` | `2` / `4` | CPUs per modelling / search task |
| `--ignore_failed_models` | `true` | drop a failed candidate instead of stopping the run |
| `--database` | `<pipeline dir>/database` | PCM database directory, downloaded from Zenodo at the first run |
| `--model_rds` | `./model/pcm_svm.rds` | pre-trained SVM |

`serpin` is a non-ARD family available in the database; request it
explicitly with `--family` if you need it.

### The candidate search

For each family, the candidates are the union of two searches against the
input proteins: `hmmsearch` with the family HMM, and a sensitive MMseqs2
search (`-s 7.5 --max-seqs 10000`) with the family reference sequences, both
at `--hfinder_evalue`. The MMseqs2 search is run once with the reference
sequences of all the requested families (`bin/search_references.py`), which
gives the same hits as one search per family (the E-value of a hit depends
on the input proteins only) with one pass over the proteins and no index on
disk: with 4 threads, on the example proteome replicated 10 times (483,710
proteins, 22 families), 163 s instead of 173 s and no 2.1 GB index. The
hits whose length is outside the family window
(`database/families.tsv`) are dropped. Each candidate is then aligned with
every reference sequence (MMseqs2, prefilter off) to report its identity,
similarity and coverage with its closest reference
(`<fam>_candidates_hit_properties.tsv`).

On the example proteome (48,371 proteins, 22 families, E <= 1e-5) the HMM
search finds 482 candidates and MMseqs2 alone 317: MMseqs2 misses 214 of
the HMM candidates, remote homologues (median E-value 1e-8) that are the
target of PCM, while it finds 49 that the HMMs miss. The union gives 531
candidates, and 673 at the default E <= 1e-3 (the classifier sorts out the
extra false positives, at the cost of more candidates to model). The HMM
search itself is the fastest step (2 s for the 22
families); BLAST and SSEARCH searches and the per-pair clustalo check of
the original pipeline were the slow ones and are not used any more.

### The database

The family databases (HMMs, reference / negative template sequences and
structures) and the classifier learning set are archived on Zenodo
([doi:10.5281/zenodo.25191834](https://doi.org/10.5281/zenodo.25191834),
243 MB). The pipeline downloads and checks (md5) the archive into `--database`
at the first run when that directory has no `families.tsv`. To fetch it
beforehand (e.g. on a cluster whose compute nodes have no internet access, or
for a shared read-only installation):

```bash
./scripts/download_database.sh /path/to/pcm_database
nextflow run pcm.nf --database /path/to/pcm_database ...
```

### The classifier

The classifier is a support vector machine (radial kernel) trained **once**
on the PCM learning set and shipped as `model/pcm_svm.rds`; the pipeline
only loads it at prediction time (fast and reproducible). To retrain it
(after `scripts/download_database.sh` and updating `database/universal_model2.tsv`):

```bash
Rscript bin/train_pcm_model.R database/universal_model2.tsv model/pcm_svm.rds
```

It uses five features: the reference minus negative differences of the
Modeller scores (molpdf, DOPE, GA341) and of the TM-align alignment to the
templates (RMSD, TM-score). The original PCM also used ProSA, ProQ, MyPMFs
and MAMMOTH scores. A tool-by-tool ablation on the learning set
(`bin/feature_ablation.R`: every subset of tools, 10 x 5-fold cross-validation
with the SVM cost tuned inside each fold) showed that they do not improve the
classification: AUC 0.961 with Modeller + TM-align only, 0.963 for the best
subset and 0.958 with all the tools, differences not significant
(`model/ablation_summary.tsv`). They were also the slowest and most fragile
steps (the ProSA web service, 32-bit legacy binaries), so the pipeline no
longer runs them. On the held-out validation half of the learning set the
shipped model has an AUC of 0.959 [95% CI 0.936-0.982].

## Results

### PCM result

`pcm_result.tsv` contains the scores collected on the modelled structures
and their differences (columns prefixed `d_`). Two kinds of score are used:

- statistical potentials that describe the quality of a model,
- scores of the structural alignment between the model and the reference /
  negative templates.

#### Model quality

Score | Software | Description
---|---|---
molpdf | Modeller | Objective function optimized by Modeller
dope_score | Modeller | DOPE score of the model
normalized_dope | Modeller | Normalized DOPE score (reported, not used by the classifier)
GA341_score | Modeller | GA341 all-atom knowledge-based score (Melo et al., 2002; John & Šali, 2003)

#### Quality of the structural alignment

Structural alignment tools find the maximum subset of similar local
structures whose corresponding C-alpha atoms are close in cartesian space.
We align the model with the templates of its side (reference or negative).

Score | Software | Description
---|---|---
RMSD_TMalign | TM-align | Root mean square distance between corresponding residues
TM-score_TMalign | TM-align | Template Modeling score (Zhang & Skolnick, 2004)

### Prediction output

The classification of each candidate is based on the score differences
above and on the TM-scores, which provide a clear estimate of the similarity
of the model with a reference (Zhang, 2010). The SVM predicts the probability
that the candidate belongs to the reference class, and `prediction_output.tsv`
reports for each candidate: the probabilities, the predicted class and an
estimated quality of the prediction (`Very_likely_ref`, `Likely_ref`,
`Fair_ref`, `Not_a_ref`, or `Unknown` when no negative model could be built).

### All outputs

| File | Directory | Description |
|---|---|---|
| **pcm_result.tsv** | main | All scores obtained during modelling against reference and negative references, fed to the classifier |
| **prediction_output.tsv** | main | Classification result per candidate: probabilities, class, predicted quality |
| **result.html** | main | Self-contained report: model performance (ROC, variable importance) and the prediction table |
| **association.tsv** | main | Names given to the input proteins (`protein1`, `protein2`, ...) and their FASTA headers: the files of `candidates/` and `modelling/` use these names; `pcm_result.tsv` and `prediction_output.tsv` give both (`Sequence`, `Name`) |
| **\<fam\>_candidates.fasta** | candidates/ | Hits selected for one family (sequence + length criteria) |
| **\<fam\>_candidates_hit_length.tsv** | candidates/ | Hits that meet the length criteria |
| **\<fam\>_candidates_hit_properties.tsv** | candidates/ | Identity, similarity, coverage of each hit |
| **candidates_by_ref.tsv** | modelling/ | Modeller scores of the best model of each candidate on the reference templates |
| **candidates_by_tneg.tsv** | modelling/ | Modeller scores of the best model of each candidate on the negative templates |
| **TMalign_by_ref.tsv** / **TMalign_by_tneg.tsv** | modelling/ | Structural alignment against the templates with TM-align |
| **\<fam\>_\<protein\>_ref_best.pdb** / **\<fam\>_\<protein\>_tneg_best.pdb** | modelling/ | Best model per candidate, built on reference / negative templates |

The other files are intermediate results.

## Dependencies

* **HMMER** — candidate search with the family HMMs (`hmmsearch`).
  Eddy (2011) *PLoS Comput. Biol.* 7:e1002195.
* **MMseqs2** — candidate search with the reference sequences, and identity /
  coverage of the candidates with the references.
  Steinegger & Söding (2017) *Nat. Biotechnol.* 35:1026-1028.
* **BLAST** — used internally by the modelling step for template selection.
  Altschul et al. (1990) *J. Mol. Biol.* 215:403-410.
* **Clustal Omega** — multiple sequence alignment.
  Sievers & Higgins (2014).
* **Modeller** — homology modelling. Fiser & Do (2000) *Protein Sci* 9:1753-1773.
* **PSIPRED** — secondary structure used as topology constraint. Jones (1999) *J. Mol. Biol.* 292:195-202.
* **TM-align** — structural alignment. Zhang & Skolnick (2005) *Nucleic Acids Res.* 33:2302-2309.
* **R packages** — e1071 (SVM), pROC, ggplot2, DT, knitr, rmarkdown.

## Testing

A small end-to-end run with stubbed commands (workflow logic only):

```bash
nextflow run pcm.nf -profile test -stub-run
```

Python unit tests (run inside the container, or with a local Python 3):

```bash
python -m pytest tests/python
```

Real runs (`.github/workflows/real-run.yml`, in the container): the test
proteome, then proteins of the hs_10_4 gut catalogue whose PCM 1
predictions are known (`tests/validation/hs_10_4`), 41 on pull requests and
the whole sample of 119 on tags and on demand; the predictions are compared
with those of PCM 1:

```bash
nextflow run pcm.nf -profile docker --in tests/validation/hs_10_4/proteins.faa --out val
python tests/validation/compare_v1.py val/prediction_output.tsv tests/validation/hs_10_4/pcm_v1.tsv
```

Results of version 2.0.0 on the 119 proteins (Linux container, AMD EPYC):
116 are predicted again in the same family, with the PCM 1 class for 99 of
them (85 %) and for 71 of the 73 confident PCM 1 calls; the TM-scores
reproduce those of PCM 1 (Pearson r 0.99). The disagreements are mostly
borderline PCM 1 calls (details in `tests/validation/hs_10_4/README.md`).

Runs are reproducible on the same CPU family only: an AMD and an Intel run
of the same image differ slightly on every candidate (TM-scores within
0.012 in median, up to 0.12) and give a different class for 3 of the 41
proteins of the pull-request subset (34 and 37 agree with PCM 1).

## Citation

Please cite the following publication if you use PCM:

Ruppé E., Ghozlane A., Tap J. et al. (2019) Prediction of the intestinal
resistome by a three-dimensional structure-based method.
_Nature Microbiology_ 4, 112-123.
Article available [here](https://www.nature.com/articles/s41564-018-0292-6).

The repository citation (and the "Cite this repository" button of GitHub,
served by `CITATION.cff`) points to this article.

Licensed under the [GPL v3](LICENSE).
