# PCM : Pairwise Comparative Modelling

[Amine Ghozlane](https://research.pasteur.fr/fr/member/amine-ghozlane/) (amine.ghozlane@pasteur.fr)

PCM is a generic method using homology modelling to increase the specificity of
functional prediction of proteins, especially when they are distantly related
from proteins for which a function is known. The principle is to build
structural models of a candidate against (i) the reference templates of a
given family and (ii) a set of negative templates, and to assess which set
fits the candidate better using a series of model-quality and structural
alignment scores.

<img src="flowchart.png" align="center" />

## Contents

- [Introduction](#introduction)
- [Usage](#usage)
- [Installation](#installation)
- [Running PCM](#running-pcm)
- [Results](#results)
- [Dependencies](#dependencies)
- [Testing](#testing)
- [Citation](#citation)
- [Contact](#contact)

## Usage

PCM is also available on [Galaxy](https://galaxy.pasteur.fr/) in the
`Microbiome_analysis/PCM` section. A tutorial is available in
`example/PCM_in_galaxy.pdf`; the Galaxy flavour is restricted to a catalogue
of 100,000 proteins.

## Installation

PCM is deployed as a container (Docker, Singularity or Apptainer) driven by
[Nextflow](https://www.nextflow.io/) (DSL2, Nextflow >= 24).

### Container

A pre-built image is published at `ghcr.io/aghozlane/pcm`. To build it
yourself you need a Modeller licence key (free for academic use,
<https://salilab.org/modeller/registration.html>):

```bash
docker build --platform linux/amd64 --build-arg KEY_MODELLER=XXXX -t pcm container/
```

The image contains Python 3.12, R 4.4 and Modeller 10, HMMER, MMseqs2, BLAST
and Clustal Omega, plus TM-align and PSIPRED single-sequence taken unchanged from
the published PCM image, so that the TM-align scores and the PSIPRED
restraints used for modelling stay comparable with the learning set.

### Nextflow

```bash
curl -s https://get.nextflow.io | bash
```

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
`-profile apptainer,slurm`; the SLurm queue and cluster options are set in
your local config (`-c my.config`).

### Main options

| Option | Default | Description |
|---|---|---|
| `--in` | example proteome | multifasta of protein sequences |
| `--out` | `results` | output directory |
| `--candidates` | – | TSV `family<TAB>sequence_name` to model directly (skips the search) |
| `--family` | the 22 ARD families | comma-separated families (see `database/families.tsv`) |
| `--hfinder_evalue` | `1e-3` | e-value threshold of the candidate search |
| `--modelling_quality` | `fast` | Modeller quality level, `fast`/`normal`/`high` |
| `--model` | `6` | number of models per template set |
| `--template` | `3` | number of templates used for modelling |
| `--cpu` / `--cpu_candidates` | `2` / `4` | CPUs per modelling / search task |
| `--ignore_failed_models` | `true` | drop a failed candidate instead of stopping the run |
| `--database` | `./database` | PCM database directory |
| `--model_rds` | `./model/pcm_svm.rds` | pre-trained SVM |

`serpin` is a non-ARD family available in the database; request it
explicitly with `--family` if you need it.

### The candidate search

For each family, the candidates are the union of two searches against the
input proteins: `hmmsearch` with the family HMM, and a sensitive MMseqs2
search (`-s 7.5 --max-seqs 10000`) with the family reference sequences, both
at `--hfinder_evalue`. The hits whose length is outside the family window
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
structures) and the classifier learning set live in `database/`. They are
distributed with the repository for now.

### The classifier

The classifier is a support vector machine (radial kernel) trained **once**
on the PCM learning set and shipped as `model/pcm_svm.rds`; the pipeline
only loads it at prediction time (fast and reproducible). To retrain it
(after updating `database/universal_model2.tsv`):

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

A small end-to-end run with stubbed (no container) commands:

```bash
nextflow run pcm.nf -profile test -stub-run
```

Python unit tests (run inside the container, or with a local Python 3):

```bash
python -m pytest tests/python
```

## Citation

Please cite the following publication if you use PCM:

Ruppé E., Ghozlane A., Tap J. et al. (2019) Prediction of the intestinal
resistome by a three-dimensional structure-based method.
_Nature Microbiology_ 4, 112-123.
Article available [here](https://www.nature.com/articles/s41564-018-0292-6).

## Contact

Amine Ghozlane — amine.ghozlane@pasteur.fr

Licensed under the [GPL v3](LICENSE).
