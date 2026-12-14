#!/usr/bin/env python3
# -*- coding: utf-8 -*-

#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#    This program is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#    A copy of the GNU General Public License is available at
#    http://www.gnu.org/licenses/gpl-3.0.html

"""Candidate search of one PCM family in a protein set.

Candidates = union of the hits of hmmsearch (family HMM) and of a sensitive
MMseqs2 search (family reference sequences), whose length is inside the
family window. Each candidate is then aligned with every reference sequence
(MMseqs2, prefilter off, so the hmmsearch-only hits are aligned too) to
report its identity, similarity and coverage with its closest reference.

Outputs (PREFIX = -o):
  PREFIX.fasta                candidate sequences, in the order of -d
  PREFIX_hit_length.tsv       every hit, its length, selected or not
  PREFIX_hit_properties.tsv   closest reference of each candidate
Intermediate tool outputs (PREFIX_hmmsearch.tbl, PREFIX_mmseqs.tsv,
PREFIX_check.tsv) are reused when present. The pipeline runs the MMseqs2
search of all the families at once (search_references.py) and gives each
family its hits with -hits.
"""

import argparse
import csv
import os
import subprocess
import sys
from decimal import Decimal, ROUND_HALF_UP

__author__ = "Amine Ghozlane"
__copyright__ = "Copyright 2020, Institut Pasteur"
__license__ = "GPL"
__version__ = "2.0.0"
__maintainer__ = "Amine Ghozlane"
__email__ = "amine.ghozlane@pasteur.fr"

SIMILAR_AA = {'AG', 'AP', 'AS', 'AT', 'DE', 'DN', 'DQ', 'ED', 'EN', 'EQ',
              'FW', 'FY', 'GA', 'GP', 'GS', 'GT', 'HK', 'HR', 'IL', 'IM',
              'IV', 'KH', 'KR', 'LI', 'LM', 'LV', 'MI', 'ML', 'MV', 'ND',
              'NE', 'NQ', 'PA', 'PG', 'PS', 'PT', 'QD', 'QE', 'QN', 'RH',
              'RK', 'SA', 'SG', 'SP', 'ST', 'TA', 'TG', 'TP', 'TS', 'VI',
              'VL', 'VM', 'WF', 'WY', 'YF', 'YW'}


def get_arguments():
    """Command line arguments."""
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-q', dest='query', required=True,
                        help='Reference sequences of the family (fasta).')
    parser.add_argument('-m', dest='hmm', required=True,
                        help='HMM of the family (HMMER3).')
    parser.add_argument('-d', dest='database', required=True,
                        help='Proteins to search (fasta).')
    parser.add_argument('-hits', dest='mmseqs_hits', default=None,
                        help='MMseqs2 result of -q against -d computed '
                             'beforehand (search_references.py): no search.')
    parser.add_argument('-e', dest='e_value', type=float, default=1e-3,
                        help='E-value threshold of both searches.')
    parser.add_argument('-lmin', dest='length_min', type=int, default=None,
                        help='Minimum candidate length.')
    parser.add_argument('-lmax', dest='length_max', type=int, default=None,
                        help='Maximum candidate length.')
    parser.add_argument('-o', dest='prefix', required=True,
                        help='Output prefix.')
    parser.add_argument('-t', dest='thread', type=int, default=1,
                        help='Number of threads.')
    parser.add_argument('-tmp', dest='tmp', default='tmp',
                        help='Temporary directory of MMseqs2.')
    return parser.parse_args()


def run(cmd, output):
    """Run cmd (a list) unless output already exists; stop on failure."""
    if os.path.isfile(output):
        return
    print(" ".join(cmd), file=sys.stderr)
    if subprocess.call(cmd) != 0 or not os.path.isfile(output):
        sys.exit("Error: {0} failed".format(cmd[0]))


def hmmsearch(hmm, database, e_value, thread, output):
    run(["hmmsearch", "--noali", "--tblout", output, "--cpu", str(thread),
         "-E", str(e_value), "-o", os.devnull, hmm, database], output)


def mmseqs_search(query, database, e_value, thread, tmp, output):
    run(["mmseqs", "easy-search", query, database, output, tmp,
         "--threads", str(thread), "--search-type", "1", "-s", "7.5",
         "--max-seqs", "10000", "-e", str(e_value),
         "--format-output", "query,target,taln,qaln", "-v", "1"], output)


def mmseqs_check(query, candidates, thread, tmp, output):
    """Align every reference with every candidate: prefilter off
    (--exhaustive-search does not align all the pairs)."""
    run(["mmseqs", "easy-search", query, candidates, output, tmp,
         "--threads", str(thread), "--search-type", "1",
         "--prefilter-mode", "2", "-e", "1e10", "--max-seqs", "100000",
         "--format-output", "query,target,taln,qaln,qlen,tlen", "-v", "1"],
        output)


def hmmsearch_hits(tblout):
    """Target names of an hmmsearch --tblout file."""
    with open(tblout, "rt") as tbl:
        return [line.split()[0] for line in tbl
                if line.strip() and not line.startswith("#")]


def mmseqs_hits(result):
    """Target names (2nd column) of an MMseqs2 tabular result."""
    with open(result, "rt") as res:
        return [line[1] for line in csv.reader(res, delimiter="\t")
                if len(line) > 1]


def fasta_name(header_line):
    """First word of a fasta header line."""
    return header_line[1:].rstrip("\r\n").split(" ")[0]


def sequence_lengths(fasta_file, names):
    """Length of the sequences of fasta_file listed in names."""
    names = set(names)
    lengths = {}
    name = None
    with open(fasta_file, "rt") as fasta:
        for line in fasta:
            if line.startswith(">"):
                name = fasta_name(line)
                if name in names:
                    lengths[name] = 0
            elif name in lengths:
                lengths[name] += len(line.rstrip("\r\n"))
    missing = names - set(lengths)
    if missing:
        sys.exit("Hits not found in {0}: {1}".format(fasta_file,
                                                     sorted(missing)))
    return lengths


def filter_length(hits, lengths, length_min, length_max):
    """Hits (in order) whose length is inside [length_min, length_max]."""
    return [h for h in hits
            if (length_min is None or lengths[h] >= length_min)
            and (length_max is None or lengths[h] <= length_max)]


def write_hit_length(selected, hits, lengths, output):
    """Hit, length, selected (1) or not (0)."""
    not_selected = sorted(set(hits) - set(selected))
    with open(output, "wt", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["Hit", "Length", "Selected"])
        writer.writerows([h, lengths[h], 1] for h in selected)
        writer.writerows([h, lengths[h], 0] for h in not_selected)


def write_fasta(fasta_file, names, output):
    """Records of fasta_file listed in names, in the order of fasta_file."""
    names = set(names)
    keep = False
    with open(fasta_file, "rt") as fasta, open(output, "wt") as out:
        for line in fasta:
            if line.startswith(">"):
                keep = fasta_name(line) in names
            if keep:
                out.write(line)


def round_half_up(value, ndigits=2):
    """Round like Python 2 round() (ties away from zero, on the exact binary
    value of the float); Python 3 round() uses banker's rounding."""
    return float(Decimal(value).quantize(Decimal(1).scaleb(-ndigits),
                                         rounding=ROUND_HALF_UP))


def estimate_parameters(query, database, seq_template, seq_aln,
                        len_template=None, len_aln=None):
    """Identity, similarity and coverage of two aligned sequences (with
    gaps). By default the lengths are those of the aligned sequences without
    gaps (the full sequences for a global alignment); for a local alignment
    give the full sequence lengths: identity and similarity are relative to
    the shorter sequence, coverage to the longer one.
    Returns [query, database, len1, len2, identity, similarity, coverage]."""
    aligned = id_aa = similar = 0
    for a, b in zip(seq_template, seq_aln):
        if a == "-" or b == "-":
            continue
        if a == b and a != "X":
            id_aa += 1
            similar += 1
            aligned += 1
        elif a + b in SIMILAR_AA:
            similar += 1
            aligned += 1
        elif a != "X" and b != "X":
            aligned += 1
    len1 = (len(seq_template.replace("-", "")) if len_template is None
            else len_template)
    len2 = len(seq_aln.replace("-", "")) if len_aln is None else len_aln
    shorter, longer = float(min(len1, len2)), float(max(len1, len2))
    return [query, database, len1, len2,
            round_half_up(100.0 * id_aa / shorter, 2),
            round_half_up(100.0 * similar / shorter, 2),
            round_half_up(100.0 * aligned / longer, 2)]


def check_properties(check_result):
    """Properties of every (reference, candidate) pair of the MMseqs2 check
    alignment (reference, candidate, taln, qaln, qlen, tlen), on the full
    sequence lengths."""
    with open(check_result, "rt") as check:
        return [estimate_parameters(line[0], line[1], line[2], line[3],
                                    int(line[5]), int(line[4]))
                for line in csv.reader(check, delimiter="\t")
                if len(line) >= 6]


def write_properties(properties, candidates, output):
    """Closest reference of each candidate (highest identity + coverage,
    ties broken by reference name), candidates in the given order."""
    by_candidate = {}
    for ref, cand, len1, len2, ident, simil, cover in properties:
        by_candidate.setdefault(cand, []).append(
            [cand, ref, len1, len2, ident, simil, cover])
    with open(output, "wt", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["Reference", "Query", "Query_length",
                         "Reference_length", "Identity", "Similarity",
                         "Coverage"])
        for cand in candidates:
            if cand in by_candidate:
                writer.writerow(min(by_candidate[cand],
                                    key=lambda r: (-(r[4] + r[6]), r[1])))


def main():
    """Main program."""
    args = get_arguments()
    prefix = args.prefix
    hmm_out = prefix + "_hmmsearch.tbl"
    hmmsearch(args.hmm, args.database, args.e_value, args.thread, hmm_out)
    if args.mmseqs_hits:
        mmseqs_out = args.mmseqs_hits
    else:
        mmseqs_out = prefix + "_mmseqs.tsv"
        mmseqs_search(args.query, args.database, args.e_value, args.thread,
                      args.tmp, mmseqs_out)
    hits = sorted(set(hmmsearch_hits(hmm_out)) | set(mmseqs_hits(mmseqs_out)))
    if not hits:
        print("No hit", file=sys.stderr)
        return
    lengths = sequence_lengths(args.database, hits)
    selected = filter_length(hits, lengths, args.length_min, args.length_max)
    write_hit_length(selected, hits, lengths, prefix + "_hit_length.tsv")
    if not selected:
        print("No hit inside the length window", file=sys.stderr)
        return
    write_fasta(args.database, selected, prefix + ".fasta")
    mmseqs_check(args.query, prefix + ".fasta", args.thread, args.tmp,
                 prefix + "_check.tsv")
    write_properties(check_properties(prefix + "_check.tsv"), selected,
                     prefix + "_hit_properties.tsv")


if __name__ == '__main__':
    main()
