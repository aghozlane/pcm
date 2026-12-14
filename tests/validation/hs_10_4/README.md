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

## Results (2.0.0)

| run | predicted again | Ref/tneg agreement | on confident PCM 1 calls | TM-score r (ref, tneg) |
|---|---|---|---|---|
| rank 1, Linux container (CI) | 41/41 | 34/41 (83 %) | 23/23 | 1.00, 0.96 |
| whole sample, conda osx-arm64 | 116/119 | 101/116 (87 %) | 72/73 | 0.99, 0.99 |

Confident PCM 1 calls: `Very_likely_ref`, `Likely_ref`, and `Not_a_ref`
with a probability of the Ref class below 0.25. The TM-scores reproduce
those of PCM 1 (median absolute difference 0.008 on the reference side);
the differences of class come from the classifier, retrained on the
Modeller and TM-align scores only, and fall on the borderline PCM 1 calls
(`Fair_ref` 20/25 agree, `Not_a_ref` with p >= 0.25 9/18), where this
version follows the comparison of the two TM-scores more often. The 3
candidates not predicted again are PCM 1 `tneg` candidates that the
hmmsearch + MMseqs2 search does not retain.

The CI fails below 90 % predicted, 80 % agreement, or 95 % agreement on the
confident calls.
