"""Stratified sample of the PCM 1 predictions on the hs_10.4 catalogue
(MUSTARD, Ruppe et al. 2019): k candidates per family and per PCM 1 class
(Ref / tneg), among the genes predicted in a single family and present in
the current catalogue (file of gene names, optional).

usage: sample.py hs_10.4_blast_prediction_output.tsv 3 [gene_names.txt]
"""
import collections
import csv
import random
import sys

src, k = sys.argv[1], int(sys.argv[2])
with open(src) as handle:
    rows = [[c.strip('"') for c in r]
            for r in list(csv.reader(handle, delimiter="\t"))[1:]]
if len(sys.argv) > 3:
    with open(sys.argv[3]) as handle:
        names = {line.strip() for line in handle}
    rows = [r for r in rows if r[1] in names]
count = collections.Counter(r[1] for r in rows)
strata = collections.defaultdict(list)
for r in rows:
    if count[r[1]] == 1:
        strata[(r[2].replace("Candidate_", ""), r[7])].append(r)
rng = random.Random(2018)
out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
out.writerow(["gene", "family", "rank", "tm_ref_v1", "tm_tneg_v1",
              "prob_ref_v1", "class_v1", "prediction_v1"])
for key in sorted(strata):
    cands = sorted(strata[key], key=lambda r: r[1])
    rng.shuffle(cands)
    for i, r in enumerate(cands[:k], 1):
        out.writerow([r[1], key[0], i, r[3], r[4], r[5], r[7], r[8]])
