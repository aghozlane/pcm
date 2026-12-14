# Validation sample: hs_10_4 gut catalogue vs PCM 1

PCM 1 was run on the proteins of the human gut gene catalogue hs_10.4
(Ruppé et al., Nature Microbiology 2019; its positive predictions form the
MUSTARD database). These files hold a stratified sample of those
predictions, used to check that this version predicts the same classes on
real proteins (`.github/workflows/real-run.yml`).

| file | content |
|---|---|
| `pcm_v1.tsv` | 119 PCM 1 candidates: gene, family, rank in its stratum, PCM 1 TM-scores (ref / tneg), probability of the Ref class, class (`Ref` / `tneg`) and prediction |
| `proteins.faa` | their sequences, from the protein catalogue `hs_10_4_gut.faa` (stop `*` removed) |
| `sample.py` | the sampling script |

Sampling: of the 30,156 PCM 1 candidates (`hs_10.4_blast_prediction_output.tsv`),
21,792 are genes of the current catalogue (hs_10_4_gut, 10,397,384 genes);
among those predicted in a single family, at most 3 per family and per
PCM 1 class (seed 2018). Rank 1 gives one candidate per family and class
(41 candidates), the subset run on pull requests.

```
python sample.py hs_10.4_blast_prediction_output.tsv 3 hs_10_4_gut_gene_names.txt > pcm_v1.tsv
```

Comparison of a run with PCM 1:

```
python ../compare_v1.py results/prediction_output.tsv pcm_v1.tsv [--max-rank 1]
```

PCM 1 differs from this version (BLAST candidate search, Modeller 9, more
scores in the classifier), so the agreement is not expected to be total:
the check fails below the agreement measured at the release, minus a
margin.
