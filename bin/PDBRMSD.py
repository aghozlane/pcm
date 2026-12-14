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

"""Structural comparison of a model with every template of a directory
(TM-align, from the PATH). Writes the best template, i.e. the highest
TM-score, as one tab-separated line:
model, family, template, RMSD, TM-score (normalized by the template).
Ties are broken by template name; when no comparison succeeds, the scores
are empty."""

import argparse
import glob
import multiprocessing as mp
import os
import re
import subprocess
import sys

__author__ = "Amine Ghozlane"
__copyright__ = "Copyright 2014, INRA"
__license__ = "GPL"
__version__ = "2.0.0"

# TM-align < 2020 says "Chain_N" / "(if normalized by length of Chain_N)",
# later versions "Structure_N" / "(normalized by length of Structure_N: ...";
# the scores are the same
RMSD = re.compile(r"^Aligned\s+length=.+RMSD=\s+(\S+),", re.M)
TM_TEMPLATE = re.compile(r"^TM-score=\s+(\S+)\s+\((?:if )?normalized by "
                         r"length of (?:Chain|Structure)_2[):]", re.M)


def get_arguments(argv=None):
    """Command line arguments."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('-q', dest='query', required=True,
                        help='Model (PDB file).')
    parser.add_argument('-t', dest='templates', required=True,
                        help='Directory of the template structures (*.pdb).')
    parser.add_argument('-l', dest='family', default="PDB",
                        help='Family label (default PDB).')
    parser.add_argument('-o', dest='output', required=True,
                        help='Output TSV file.')
    parser.add_argument('-n', dest='thread', type=int, default=1,
                        help='Number of TM-align processes (default 1).')
    return parser.parse_args(argv)


def name(pdb_file):
    """File name without its extension."""
    return os.path.splitext(os.path.basename(pdb_file))[0]


def parse_tmalign(text):
    """(RMSD, TM-score normalized by the second structure) of a TM-align
    output, or None."""
    rmsd = RMSD.search(text)
    tm_score = TM_TEMPLATE.search(text)
    if not rmsd or not tm_score:
        return None
    return float(rmsd.group(1)), float(tm_score.group(1))


def tmalign(pair):
    """Scores of TM-align query (structure 1) vs template (structure 2)."""
    query, template = pair
    try:
        out = subprocess.run(["TMalign", query, template],
                             capture_output=True, text=True)
    except OSError as err:
        sys.exit("TMalign failed: {0}".format(err))
    scores = parse_tmalign(out.stdout)
    if scores is None:
        print("No TM-align result for {0} vs {1}".format(query, template),
              file=sys.stderr)
    return scores


def best_template(templates, scores):
    """(template, scores) with the highest TM-score, ties broken by name;
    the first template with no scores when every comparison failed."""
    scored = [(tpl, sc) for tpl, sc in zip(templates, scores) if sc]
    if not scored:
        return templates[0], None
    return min(scored, key=lambda x: (-x[1][1], name(x[0])))


def main():
    """Main program function"""
    args = get_arguments()
    templates = sorted(glob.glob(os.path.join(args.templates, "*.pdb")),
                       key=name)
    if not templates:
        sys.exit("No template structure (*.pdb) in {0}".format(args.templates))
    with mp.Pool(processes=args.thread) as pool:
        scores = pool.map(tmalign, [(args.query, tpl) for tpl in templates])
    template, best = best_template(templates, scores)
    values = [repr(v) for v in best] if best else ["", ""]
    with open(args.output, "wt") as out:
        out.write("\t".join([name(args.query), args.family, name(template)]
                            + values) + "\n")


if __name__ == '__main__':
    main()
