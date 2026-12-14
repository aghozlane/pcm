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

"""Build the PCM matrix: per candidate, the Modeller scores and the TM-align
alignment of its best model on the reference (ref) and negative (tneg)
templates, and their differences (ref - tneg), which the classifier uses."""

import sys
import os
import argparse
import csv
from math import isnan

__author__ = "Amine Ghozlane"
__copyright__ = "Copyright 2020, Institut Pasteur"
__license__ = "GPL"
__version__ = "2.0.0"
__maintainer__ = "Amine Ghozlane"
__email__ = "amine.ghozlane@pasteur.fr"
__status__ = "Developpement"

# quality file: model, family, then these Modeller scores
QUALITY = ["molpdf", "dope_score", "normalized_dope", "GA341_score"]
# TM-align struct_matrix: model, family, template, then these scores
ALIGNMENT = ["RMSD_TMalign", "TM-score_TMalign"]


def isfile(path):
    """Check if path is an existing file.
      :Parameters:
          path: Path to the file
    """
    if not os.path.isfile(path):
        if os.path.isdir(path):
            msg = "{0} is a directory".format(path)
        else:
            msg = "{0} does not exist.".format(path)
        raise argparse.ArgumentTypeError(msg)
    return path


def get_arguments():
    """Retrieves the arguments of the program.
      Returns: An object that contains the arguments
    """
    parser = argparse.ArgumentParser(description=__doc__, usage=
                                     "{0} -h".format(sys.argv[0]))
    parser.add_argument('-sr', dest='structure_quality_ref_file', type=isfile,
                        required=True, help="Modeller scores of the best "
                        "model on the ref templates.")
    parser.add_argument('-sn', dest='structure_quality_neg_file', type=isfile,
                        required=True, help="Modeller scores of the best "
                        "model on the tneg templates.")
    parser.add_argument('-ar', dest='alignment_ref_file', type=isfile,
                        required=True, help="TM-align of the ref models "
                        "against the ref templates.")
    parser.add_argument('-an', dest='alignment_neg_file', type=isfile,
                        required=True, help="TM-align of the tneg models "
                        "against the tneg templates.")
    parser.add_argument('-n', dest="name_file", type=isfile, required=True,
                        help="Association code -> name (association.tsv).")
    parser.add_argument('-o', dest='output_file', type=str,
                        default="pcm_result.tsv", help="Output file.")
    return parser.parse_args()


def load_data(gene_res, data_file, tag, first, ncol):
    """Load ncol values starting at column first, keyed by (gene, family).
    The model name is <gene>.<pdb_id>[.pdb]."""
    try:
        with open(data_file, "rt") as data:
            for line in csv.reader(data, delimiter="\t"):
                if not line:
                    continue
                gene, pdb_id = line[0].split(".")[:2]
                entry = gene_res.setdefault((gene, line[1]), {})
                entry[tag] = line[first:first + ncol]
                entry["pdb_id_" + tag] = pdb_id
    except IOError:
        sys.exit("Error cannot open {0}".format(data_file))
    return gene_res


def differential(ref, neg):
    """ref - neg, value by value. An empty value counts as 0; a NaN on one
    side gives the other side's value, NaN on both sides gives 0."""
    assert len(ref) == len(neg)
    res = []
    for refval, negval in zip(ref, neg):
        refval = float(refval) if refval != "" else 0.0
        negval = float(negval) if negval != "" else 0.0
        if isnan(negval) and isnan(refval):
            res += [0]
        elif isnan(negval):
            res += [refval]
        elif isnan(refval):
            res += [negval]
        else:
            res += [refval - negval]
    return res


def load_assocation(name_file):
    """Code -> name of association.tsv."""
    association_dict = {}
    try:
        with open(name_file, "rt") as name:
            name_reader = csv.reader(name, delimiter="\t")
            next(name_reader)
            for line in name_reader:
                association_dict[line[0]] = line[1]
    except IOError:
        sys.exit("Error cannot open {}".format(name_file))
    return association_dict


def pdb_id(entry, side):
    """Model id of one side: from the Modeller scores, else from the
    alignment, else nan (no model on that side)."""
    for tag in ("quality_" + side, "alignment_" + side):
        if "pdb_id_" + tag in entry:
            return entry["pdb_id_" + tag]
    return "nan"


def write_result(gene_res, association_dict, output_file):
    """Write the matrix."""
    header = (["Sequence", "Name", "Type", "pdb_id_ref", "pdb_id_tneg"]
              + ["d_" + c for c in QUALITY + ALIGNMENT]
              + [c + "_ref" for c in QUALITY + ALIGNMENT]
              + [c + "_tneg" for c in QUALITY + ALIGNMENT])
    try:
        with open(output_file, "wt", newline="") as output:
            output_writer = csv.writer(output, delimiter="\t")
            output_writer.writerow(header)
            for (gene, family), entry in gene_res.items():
                # missing side or empty value -> 0
                qref, qneg, aref, aneg = (
                    [v if v != "" else 0 for v in entry.get(tag, [0] * n)]
                    for tag, n in (("quality_ref", len(QUALITY)),
                                   ("quality_neg", len(QUALITY)),
                                   ("alignment_ref", len(ALIGNMENT)),
                                   ("alignment_neg", len(ALIGNMENT))))
                output_writer.writerow(
                    [gene, association_dict[gene], "Candidate_" + family,
                     pdb_id(entry, "ref"), pdb_id(entry, "neg")]
                    + differential(qref, qneg) + differential(aref, aneg)
                    + qref + aref + qneg + aneg)
    except IOError:
        sys.exit("Error cannot open {0}".format(output_file))


def main():
    """Main program."""
    args = get_arguments()
    gene_res = {}
    load_data(gene_res, args.structure_quality_ref_file, "quality_ref",
              2, len(QUALITY))
    load_data(gene_res, args.structure_quality_neg_file, "quality_neg",
              2, len(QUALITY))
    # struct_matrix: model, family, template, scores
    load_data(gene_res, args.alignment_ref_file, "alignment_ref",
              3, len(ALIGNMENT))
    load_data(gene_res, args.alignment_neg_file, "alignment_neg",
              3, len(ALIGNMENT))
    write_result(gene_res, load_assocation(args.name_file), args.output_file)


if __name__ == '__main__':
    main()
