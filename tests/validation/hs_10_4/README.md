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
| whole sample, Linux container, AMD EPYC (CI) | 116/119 | 99/116 (85 %) | 71/73 | 0.99, 0.98 |
| rank 1, Linux container, AMD EPYC (CI) | 41/41 | 34/41 (83 %) | 23/23 | 1.00, 0.96 |
| rank 1, Linux container, Intel Xeon (CI) | 41/41 | 37/41 (90 %) | 23/23 | 0.99, 0.98 |
| whole sample, conda osx-arm64 | 116/119 | 101/116 (87 %) | 72/73 | 0.99, 0.99 |
| whole sample, full-catalogue run, conda, AMD EPYC (maestro) | 118/119 | 102/118 (86 %) | 73/74 | 0.99, 0.98 |
| rank 1, full-catalogue run, conda, AMD EPYC (maestro) | 41/41 | 37/41 (90 %) | 23/23 | 0.99, 0.96 |

Confident PCM 1 calls: `Very_likely_ref`, `Likely_ref`, and `Not_a_ref`
with a probability of the Ref class below 0.25. The TM-scores reproduce
those of PCM 1 (median absolute difference 0.009 on the reference side).
The differences of class come from the classifier, retrained on the
Modeller and TM-align scores only: on the Linux run, 15 of the 17
disagreements are on borderline PCM 1 calls (`Fair_ref` 18/25 agree,
`Not_a_ref` with p >= 0.25 10/18). The 3 candidates not predicted again are
PCM 1 `tneg` candidates that the hmmsearch + MMseqs2 search does not retain
in any family.

Reproducibility: the results are identical between runs on the same CPU
family (two runs on different AMD EPYC models: 50 of 50 rows identical),
not across CPU families. GitHub runners are AMD EPYC or Intel Xeon: on the
41 proteins, the AMD and Intel runs differ on every row (TM-score median
absolute difference 0.004 on the reference side, 0.012 on the negative
side, up to 0.12) and give a different class for 3 candidates; the
osx-arm64 and Linux (AMD) runs of the whole sample give the same class for
127 of 139 candidates. The CPU model of a run is in
`pipeline_info/report.html` (`cpu_model`).

## The full catalogue run

The pipeline was run on the whole `hs_10_4_gut` catalogue (10,397,384
proteins, 2.8 GB) on a 96-core AMD EPYC (Turin) Slurm cluster, with the
conda environment, 2026-12-15: 9 h 43 min for the 22 families. It found
40,032 candidates (aac6 12,519; tetM 7,644; van 3,057; blab3 2,473; erm
2,163; blab1 2,085; dfra 1,576; aph 1,259; fos 962; blac 944; blaa 935;
sul 833; qnr 811; ldt 683; mcr 665; aac3_1 447; tetX 251; ant 235; blad
228; aac3_2 195; arnm 57; aac2 10) and predicted 39,975 of them (57
modelling failures, ignored; 199 `Unknown`, no negative model): 18,505
`Not_a_ref`, 10,937 `Fair_ref`, 5,275 `Very_likely_ref`, 5,059
`Likely_ref`. The single MMseqs2 search of the 22 families' references
against the whole catalogue took 1 min 48 s (16 CPUs, 21.8 GB peak);
renaming the 10.4 M proteins 15 min (18.8 GB peak); the per-family
hmmsearch + MMseqs2 candidate search, 27 to 40 s per family. The 119
proteins of this validation sample were predicted again in the full
catalogue run: 118 of the 119 (the one not found by the search,
MH0426_GL0020514, is a PCM 1 `tneg` ant candidate, 197 aa, inside the
family window; its similarity to ant is below the 1e-3 E-value).

The CI fails below 90 % predicted, 80 % agreement, or 95 % agreement on the
confident calls.
