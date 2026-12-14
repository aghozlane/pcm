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

"""One MMseqs2 search of the reference sequences of several PCM families
against a protein set, hits split per family.

Same settings as the search of hfinder.py. The reference files are named
<family>_ref.faa; OUTDIR/<family>_mmseqs.tsv is written for every family
(empty when it has no hit) and is what hfinder.py would have written for
that family alone: the E-value of a hit depends on the protein set, not on
the other queries. One pass over the proteins replaces one search per
family against a precomputed index."""

import argparse
import os
import sys

from hfinder import mmseqs_search

SEP = "__"
SUFFIX = "_ref.faa"


def get_arguments():
    """Command line arguments."""
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-d', dest='database', required=True,
                        help='Proteins to search (fasta).')
    parser.add_argument('-r', dest='references', required=True, nargs='+',
                        help='Reference sequences, one <family>_ref.faa per family.')
    parser.add_argument('-e', dest='e_value', type=float, default=1e-3,
                        help='E-value threshold.')
    parser.add_argument('-o', dest='outdir', required=True,
                        help='Output directory.')
    parser.add_argument('-t', dest='thread', type=int, default=1,
                        help='Number of threads.')
    parser.add_argument('-tmp', dest='tmp', default='tmp',
                        help='Temporary directory of MMseqs2.')
    return parser.parse_args()


def family_of(path):
    """Family of a <family>_ref.faa file."""
    name = os.path.basename(path)
    if not name.endswith(SUFFIX) or name == SUFFIX:
        sys.exit("Reference file not named <family>{0}: {1}".format(SUFFIX, path))
    family = name[:-len(SUFFIX)]
    if SEP in family:
        sys.exit("Family name containing '{0}': {1}".format(SEP, family))
    return family


def write_queries(references, output):
    """Concatenate the reference files, each sequence name prefixed with
    <family>__; returns the families in the given order."""
    families = []
    with open(output, "wt") as out:
        for path in references:
            family = family_of(path)
            if family in families:
                sys.exit("Family given twice: " + family)
            families.append(family)
            with open(path, "rt") as ref:
                for line in ref:
                    # some database files lack the final newline
                    line = line.rstrip("\r\n") + "\n"
                    out.write(">" + family + SEP + line[1:]
                              if line.startswith(">") else line)
    return families


def split_hits(result, families, outdir):
    """Write the hits of each family, query names without the prefix."""
    os.makedirs(outdir, exist_ok=True)
    outputs = {family: open(os.path.join(outdir, family + "_mmseqs.tsv"), "wt")
               for family in families}
    try:
        with open(result, "rt") as res:
            for line in res:
                family, hit = line.split(SEP, 1)
                outputs[family].write(hit)
    finally:
        for out in outputs.values():
            out.close()


def main():
    """Main program."""
    args = get_arguments()
    os.makedirs(args.outdir, exist_ok=True)
    queries = os.path.join(args.outdir, "all_references.faa")
    result = os.path.join(args.outdir, "all_references_mmseqs.tsv")
    families = write_queries(args.references, queries)
    mmseqs_search(queries, args.database, args.e_value, args.thread,
                  args.tmp, result)
    split_hits(result, families, args.outdir)
    os.remove(queries)
    os.remove(result)


if __name__ == '__main__':
    main()
