#!/usr/bin/env python3
"""Compare the predictions of a PCM run with the PCM 1 predictions of the
same proteins (hs_10_4 validation sample, see README.md).

Prints a Markdown summary (agreement on the Ref / tneg class, overall and
on the confident PCM 1 calls, TM-scores, per family) and exits 1 when the
share of PCM 1 candidates predicted again, or an agreement, is below the
given minimum. Confident PCM 1 calls: Very_likely_ref, Likely_ref, and
Not_a_ref with a probability of the Ref class below 0.25."""

import argparse
import csv
import math
import statistics
import sys


def read_v1(path, max_rank):
    """(gene, family) -> PCM 1 row, for the sampled candidates of rank <=
    max_rank."""
    with open(path) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {(r["gene"], r["family"]): r for r in rows
            if int(r["rank"]) <= max_rank}


def read_v2(path):
    """(name, family) -> PCM row of prediction_output.tsv (R write.table:
    the header has no column for the row names)."""
    with open(path) as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        out = {}
        for row in reader:
            rec = dict(zip(header, row[len(row) - len(header):]))
            family = rec["Type"].replace("Candidate_", "")
            out[(rec["Name"], family)] = rec
    return out


def pearson(x, y):
    """Pearson correlation, nan with fewer than 3 points."""
    if len(x) < 3:
        return float("nan")
    mx, my = statistics.fmean(x), statistics.fmean(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy) if sxx and syy else float("nan")


def confident(row):
    """Confident PCM 1 call (see the module docstring)."""
    if row["prediction_v1"] in ("Very_likely_ref", "Likely_ref"):
        return True
    return (row["prediction_v1"] == "Not_a_ref"
            and float(row["prob_ref_v1"]) < 0.25)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prediction", help="prediction_output.tsv of the run")
    parser.add_argument("v1", help="pcm_v1.tsv of the validation sample")
    parser.add_argument("--max-rank", type=int, default=3,
                        help="use the sampled candidates of rank <= N")
    parser.add_argument("--min-predicted", type=float, default=0.0,
                        help="minimum share of PCM 1 candidates predicted")
    parser.add_argument("--min-agreement", type=float, default=0.0,
                        help="minimum Ref/tneg agreement with PCM 1")
    parser.add_argument("--min-confident-agreement", type=float, default=0.0,
                        help="minimum agreement on the confident PCM 1 calls")
    args = parser.parse_args()

    v1 = read_v1(args.v1, args.max_rank)
    v2 = read_v2(args.prediction)
    common = sorted(k for k in v1 if k in v2)
    missing = sorted(k for k in v1 if k not in v2)
    genes = {g for g, _ in v1}
    other = sorted(k for k in v2 if k not in v1 and k[0] in genes)

    confusion = {(a, b): 0 for a in ("Ref", "tneg") for b in ("Ref", "tneg")}
    families = {}
    for key in common:
        c1, c2 = v1[key]["class_v1"], v2[key]["response"]
        confusion[(c1, c2)] += 1
        fam = families.setdefault(key[1], [0, 0, 0])
        fam[0] += 1
        fam[1] += c1 == c2
    for key in missing:
        families.setdefault(key[1], [0, 0, 0])[2] += 1
    agree = confusion[("Ref", "Ref")] + confusion[("tneg", "tneg")]
    n = len(common)
    agreement = agree / n if n else 0.0
    predicted = n / len(v1) if v1 else 0.0
    sure = [k for k in common if confident(v1[k])]
    sure_agree = sum(v1[k]["class_v1"] == v2[k]["response"] for k in sure)
    sure_agreement = sure_agree / len(sure) if sure else 1.0

    print("## PCM vs PCM 1 on the hs_10_4 validation sample\n")
    print("| | |\n|---|---|")
    print("| PCM 1 candidates | {0} |".format(len(v1)))
    print("| predicted again (same family) | {0} ({1:.0%}) |".format(
        n, predicted))
    print("| Ref/tneg agreement | {0}/{1} ({2:.1%}) |".format(
        agree, n, agreement))
    print("| agreement on the confident PCM 1 calls | {0}/{1} ({2:.1%}) |"
          .format(sure_agree, len(sure), sure_agreement))
    print("| agreement on the other PCM 1 calls | {0}/{1} |".format(
        agree - sure_agree, n - len(sure)))
    for side in ("ref", "tneg"):
        x = [float(v1[k]["tm_{0}_v1".format(side)]) for k in common]
        y = [float(v2[k]["TM.score_TMalign_{0}".format(side)]) for k in common]
        diff = [abs(a - b) for a, b in zip(x, y)]
        print("| TM-score {0}: Pearson r, median abs. diff. | {1:.2f}, "
              "{2:.3f} |".format(side, pearson(x, y),
                                 statistics.median(diff) if diff else
                                 float("nan")))
    print("| other families predicted for these proteins | {0} |".format(
        len(other)))
    print("\nPCM 1 (rows) vs this run (columns):\n")
    print("| | Ref | tneg |\n|---|---|---|")
    for c1 in ("Ref", "tneg"):
        print("| {0} | {1} | {2} |".format(c1, confusion[(c1, "Ref")],
                                           confusion[(c1, "tneg")]))
    print("\n| family | predicted | agree | not predicted |\n|---|---|---|---|")
    for fam in sorted(families):
        print("| {0} | {1} | {2} | {3} |".format(fam, *families[fam]))
    if missing:
        print("\nNot predicted again: " + ", ".join(
            "{0} ({1})".format(*k) for k in missing))

    failed = []
    if predicted < args.min_predicted:
        failed.append("predicted {0:.1%} < {1:.1%}".format(
            predicted, args.min_predicted))
    if agreement < args.min_agreement:
        failed.append("agreement {0:.1%} < {1:.1%}".format(
            agreement, args.min_agreement))
    if sure_agreement < args.min_confident_agreement:
        failed.append("agreement on the confident calls {0:.1%} < {1:.1%}"
                      .format(sure_agreement, args.min_confident_agreement))
    if failed:
        print("\nFAILED: " + "; ".join(failed))
        sys.exit(1)


if __name__ == "__main__":
    main()
