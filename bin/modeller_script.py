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

"""Homology modelling of one candidate protein with Modeller (PCM).

1. templates: the -nb best distinct blastp hits of the candidate in -pd
   (BLAST protein database whose identifiers are PDB codes), read from the
   cleaned PDB files of -pr;
2. alignment of the candidate with the template sequences (Clustal Omega);
3. optional secondary structure restraints: PSIPRED single sequence (-psi)
   or a PSIPRED .horiz file (-d);
4. -n models; modeller_summary.csv lists the converged ones by DOPE score.

Everything is written in the result directory (-r).
"""

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import textwrap

try:
    from modeller import environ, log
    from modeller.automodel import automodel, assess, autosched, refine
    from modeller.parallel import job, local_slave
    # the restraint model must live in its own module for the parallel workers
    from MyModel import RestraintModel
    MODELLER = True
except ImportError:
    # the sequence and alignment functions are usable (and tested) without it
    MODELLER = False

__author__ = "Amine Ghozlane"
__copyright__ = "Copyright 2020, Institut Pasteur"
__license__ = "GPL"
__version__ = "2.0.0"

# three-letter to one-letter codes of the standard amino acids
SEQDICT = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
           "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I",
           "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
           "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
# templates are chosen among the first blastp hits (sorted by E-value)
BLAST_HITS = 11
# output files, in the result directory
BLAST_OUT = "templates_blastp.tsv"
ALN_INPUT = "alignment_input.fasta"
ALN_FASTA = "alignment.fasta"
ALN_PIR = "alignment.pir"
SUMMARY = "modeller_summary.csv"
# template structures named after their code, for Modeller
TEMPLATE_DIR = "templates"


def get_arguments(argv=None):
    """Command line arguments (input paths are made absolute: the work
    happens in the result directory)."""
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.
                                     RawDescriptionHelpFormatter)
    parser.add_argument('-f', dest='fasta', required=True,
                        help='FASTA file of the candidate (one sequence).')
    parser.add_argument('-pd', dest='template_db', required=True,
                        help='Template sequences: BLAST protein database '
                        '(makeblastdb) whose identifiers are PDB codes.')
    parser.add_argument('-pr', dest='pdb_dir', required=True,
                        help='Directory of the cleaned template structures '
                        '(<PDB code>.pdb).')
    parser.add_argument('-nb', dest='number_templates', type=int, default=1,
                        help='Number of templates (default 1).')
    parser.add_argument('-n', dest='number_model', type=int, default=8,
                        help='Number of models (default 8).')
    parser.add_argument('-q', dest='quality', default="fast",
                        choices=["very_fast", "fast", "normal", "high",
                                 "max"],
                        help='Modelling quality (default fast; max is an '
                        'alias of high).')
    parser.add_argument('-psi', dest='run_psipred', action="store_true",
                        help='Secondary structure restraints from PSIPRED '
                        '(single sequence; seq2mtx, psipred and psipass2 '
                        'from the PATH).')
    parser.add_argument('-d', dest='psipred',
                        help='PSIPRED .horiz file to use for the restraints.')
    parser.add_argument('-b', dest='limit_confidence', type=int, default=7,
                        choices=range(10), metavar="0-9",
                        help='Minimum PSIPRED confidence of a restrained '
                        'residue (default 7).')
    parser.add_argument('-t', dest='thread', type=int, default=1,
                        help='Number of Modeller workers (default 1).')
    parser.add_argument('-r', dest='results', default=os.curdir,
                        help='Result directory (default: current).')
    args = parser.parse_args(argv)
    if args.number_templates < 1 or args.number_model < 1 or args.thread < 1:
        parser.error("-nb, -n and -t must be >= 1")
    for attr in ("fasta", "template_db", "pdb_dir", "psipred"):
        if getattr(args, attr):
            setattr(args, attr, os.path.abspath(getattr(args, attr)))
    return args


def run(cmd, stdout=None):
    """Run a tool: a failure is fatal."""
    try:
        subprocess.run(cmd, check=True, stdout=stdout)
    except (OSError, subprocess.CalledProcessError) as err:
        sys.exit("{0} failed: {1}".format(cmd[0], err))


def get_multifasta_data(multifasta_file):
    """{name: sequence} of a FASTA file (name = first word of the header,
    sequence lines read up to their first non-letter character)."""
    regex_head = re.compile(r"^>([\w-]+)")
    regex_protein = re.compile(r"^([A-Za-z]+)")
    data = {}
    head = None
    with open(multifasta_file, "rt") as multifasta:
        for line in multifasta:
            match_head = regex_head.match(line)
            match_protein = regex_protein.match(line)
            if match_head:
                head = match_head.group(1)
                data[head] = ""
            elif match_protein and head is not None:
                data[head] += match_protein.group(1)
    for name, sequence in data.items():
        if not sequence:
            sys.exit("No sequence found for \"{0}\".".format(name))
    return data


def wrap(sequence):
    """Sequence on 80-character lines (no final newline)."""
    return "\n".join(textwrap.wrap(sequence, 80))


def best_templates(blast_tsv, number):
    """The `number` first distinct subjects among the BLAST_HITS first hits
    of a blastp tabular output (PCM 1 rule)."""
    with open(blast_tsv, "rt") as tsv:
        subjects = [line.split("\t")[1]
                    for _, line in zip(range(BLAST_HITS), tsv)]
    return list(dict.fromkeys(subjects))[:number]


def find_cleaned_pdb(pdb_dir, code):
    """Path of the structure of a PDB code in the cleaned PDB directory
    (exact, upper-case then lower-case name), or None."""
    for name in dict.fromkeys([code, code.upper(), code.lower()]):
        path = os.path.join(pdb_dir, name + ".pdb")
        if os.path.isfile(path):
            return path
    return None


def get_templates(fasta, template_db, pdb_dir, number, thread):
    """Template PDB codes and structure files of the candidate (exits with 0
    when blastp finds no template: no model for this candidate)."""
    run(["blastp", "-query", fasta, "-db", template_db, "-out", BLAST_OUT,
         "-outfmt", "6", "-num_threads", str(thread)])
    codes = best_templates(BLAST_OUT, number)
    if not codes:
        print("No template have been identified in {0}".format(BLAST_OUT),
              file=sys.stderr)
        sys.exit(0)
    files = []
    for code in codes:
        path = find_cleaned_pdb(pdb_dir, code)
        if not path:
            sys.exit("No structure for the template {0} in {1}"
                     .format(code, pdb_dir))
        files.append(path)
    return codes, files


def stage_templates(codes, files, directory=TEMPLATE_DIR):
    """Copy of each template structure named <code>.pdb: Modeller looks
    the structures up by code, case-sensitively, while the cleaned PDB
    directory may hold them under another case (1bo4 -> 1BO4.pdb)."""
    os.makedirs(directory, exist_ok=True)
    staged = []
    for code, path in zip(codes, files):
        target = os.path.join(directory, code + ".pdb")
        shutil.copyfile(path, target)
        staged.append(target)
    return staged


def get_pdb_sequence(pdb_file):
    """Sequence of the first chain of a PDB file (ATOM records)."""
    pdb_seq = ""
    res = 0
    aa_prev = ""
    chain = None
    with open(pdb_file, "rt") as pdb:
        for line in pdb:
            aa = line[17:20]
            newres = line[22:26]
            field = line[0:4]
            # same residue number: check the amino acid is the same
            if newres == res and field == "ATOM":
                if aa != aa_prev and aa_prev != "":
                    print("Warning: the residue {0} has two different "
                          "amino-acid association : {1} - {2}"
                          .format(newres, aa, aa_prev), file=sys.stderr)
                else:
                    aa_prev = aa
            if newres != res and field == "ATOM":
                res = newres
                aa_prev = aa
                if not chain:
                    chain = line[21:22]
                if line[21:22] != chain:
                    break
                if aa in SEQDICT:
                    pdb_seq += SEQDICT[aa]
    if not pdb_seq:
        sys.exit("Bad extraction of {0}: the first chain must be the chain A"
                 .format(pdb_file))
    return pdb_seq


def write_alignment_input(query, sequence, codes, files, output):
    """FASTA of the candidate followed by the template sequences."""
    with open(output, "wt") as out:
        out.write(">{0}\n{1}\n".format(query, wrap(sequence)))
        for code, pdb in zip(codes, files):
            out.write(">{0}\n{1}\n".format(code, wrap(get_pdb_sequence(pdb))))


def get_fasta_data(aln_fasta_file):
    """{name: aligned sequence lines, newlines included} of an aligned FASTA
    file."""
    head = None
    data = {}
    regex_head = re.compile(r"^>([\w-]+)")
    regex_sequence = re.compile(r"([\w*-]+\n)")
    with open(aln_fasta_file, "rt") as aln_fasta:
        for line in aln_fasta:
            match_head = regex_head.match(line)
            match_sequence = regex_sequence.match(line)
            if match_head:
                head = match_head.group(1)
                data[head] = ""
            elif match_sequence and head is not None:
                data[head] += match_sequence.group(1)
    return data


def write_pir_file(aln_pir_file, data, codes):
    """Modeller PIR alignment: the templates are structureX entries (whole
    chain A), the candidate a sequence entry."""
    with open(aln_pir_file, "wt") as aln_pir:
        for name, aligned in data.items():
            kind = "structureX" if name in codes else "sequence"
            aln_pir.write(">P1;{0}\n{1}:{0}: :A: :A{2}\n{3}*\n"
                          .format(name, kind, ": " * 4, aligned))


def align(input_fasta, codes):
    """Clustal Omega alignment of the candidate and the templates, as PIR."""
    # no --threads: a few sequences only, and the bioconda clustalo for
    # macOS is built without OpenMP (any --threads is fatal)
    run(["clustalo", "-i", input_fasta, "-o", ALN_FASTA, "--auto",
         "-t", "Protein", "--outfmt=fa"])
    write_pir_file(ALN_PIR, get_fasta_data(ALN_FASTA), codes)
    return ALN_PIR


def write_psipred_fasta(model, sequence):
    """FASTA input of PSIPRED (<model>_psipred.fasta)."""
    out_file = model + "_psipred.fasta"
    with open(out_file, "wt") as out:
        out.write(">{0}\n{1}".format(model, wrap(sequence)))
    return out_file


def psipred_data_dir():
    """Directory of the PSIPRED weights: $PSIPRED_DATA, else the conda layout
    (<prefix>/share/psipred/data), else the legacy one (<bindir>/data)."""
    psipred = shutil.which("psipred")
    if not psipred:
        sys.exit("psipred is not in the PATH")
    bindir = os.path.dirname(os.path.realpath(psipred))
    for data in (os.environ.get("PSIPRED_DATA"),
                 os.path.join(os.path.dirname(bindir), "share", "psipred",
                              "data"),
                 os.path.join(bindir, "data")):
        if data and os.path.isfile(os.path.join(data, "weights.dat")):
            return data
    sys.exit("PSIPRED weights not found, set PSIPRED_DATA")


def run_secondary_structure_pred(model, sequence):
    """Single-sequence PSIPRED: the commands of runpsipred_single, run
    directly (that csh script finds its binaries through $CONDA_PREFIX).
    Returns the .horiz file (in the working directory)."""
    fasta_file = write_psipred_fasta(model, sequence)
    root = os.path.splitext(fasta_file)[0]
    data = psipred_data_dir()
    weights = [os.path.join(data, w) for w in
               ("weights.dat", "weights.dat2", "weights.dat3")]
    with open(root + ".mtx", "wt") as mtx:
        run(["seq2mtx", fasta_file], stdout=mtx)
    with open(root + ".ss", "wt") as ss:
        run(["psipred", root + ".mtx"] + weights, stdout=ss)
    with open(root + ".horiz", "wt") as horiz:
        run(["psipass2", os.path.join(data, "weights_p2.dat"), "1", "1.0",
             "1.0", root + ".ss2", root + ".ss"], stdout=horiz)
    os.remove(root + ".mtx")
    return root + ".horiz"


def load_psipred(psipred_file):
    """Confidence values and predictions (C, H, E) of a PSIPRED HFORMAT
    file."""
    conf = []
    pred = []
    regex_conf = re.compile(r"^Conf:\s+([0-9]+)")
    regex_pred = re.compile(r"^Pred:\s+([ECH]+)")
    with open(psipred_file, "rt") as psipred:
        for line in psipred:
            match_conf = regex_conf.match(line)
            match_pred = regex_pred.match(line)
            if match_conf:
                conf += [int(val) for val in match_conf.group(1)]
            elif match_pred:
                pred += list(match_pred.group(1))
    return conf, pred


def cluster_psipred(conf, pred, limit_confidence):
    """Helices and strands predicted with a confidence >= limit:
    [[H|E, first residue, last residue], ...] (1-based)."""
    psipred_clusters = []
    struct = None
    for i in range(len(pred)):
        if conf[i] >= limit_confidence and pred[i] in "HE" and not struct:
            struct = [pred[i], i + 1, 0]
        if struct and (struct[0] != pred[i] or conf[i] < limit_confidence):
            struct[2] = i
            psipred_clusters += [struct]
            struct = None
    return psipred_clusters


def compute_models(model, codes, files, alignment_file, number_model,
                   quality, thread, restraints):
    """Build the models; returns the converged ones."""
    log.level(output=1, notes=1, warnings=1, errors=1, memory=0)
    log.verbose()
    env = environ(restyp_lib_file="${LIB}/restyp.lib")
    env.io.atom_files_directory = [os.path.dirname(pdb) for pdb in files]
    # read in HETATM records from the templates
    env.io.hetatm = True
    env.libs.topology.read(file="$(LIB)/top_heav.lib")
    env.libs.parameters.read(file="$(LIB)/par.lib")
    # local workers listen on localhost (the address of the host name
    # cannot be bound on some machines, e.g. macOS)
    workers = job(host="localhost")
    for _ in range(thread):
        workers.append(local_slave())
    model_class = RestraintModel if restraints else automodel
    atm = model_class(env, alnfile=alignment_file, knowns=codes,
                      sequence=model,
                      assess_methods=[assess.GA341, assess.DOPE,
                                      assess.normalized_dope])
    if restraints:
        atm.psipred_result = restraints
    atm.starting_model = 1
    atm.ending_model = number_model
    atm.use_parallel_job(workers)
    if quality == "very_fast":
        atm.very_fast()
    elif quality == "normal":
        atm.md_level = refine.slow
    elif quality in ("high", "max"):
        # thorough MD and VTFM optimization
        atm.md_level = refine.very_slow
        atm.repeat_optimization = 2
        atm.max_molpdf = 1e6
        atm.library_schedule = autosched.slow
        atm.max_var_iterations = 300
    atm.make()
    return [x for x in atm.outputs if x['failure'] is None]


def write_summary(models, summary_file):
    """Converged models ranked by DOPE score."""
    with open(summary_file, "wt", newline="") as out:
        writer = csv.writer(out, delimiter='\t')
        writer.writerow(["Model", "molpdf", "DOPE score",
                         "Normalized DOPE score", "GA341 score"])
        for mod in sorted(models, key=lambda x: x["DOPE score"]):
            writer.writerow([mod["name"], mod["molpdf"], mod["DOPE score"],
                             mod["Normalized DOPE score"],
                             mod["GA341 score"][0]])


def main():
    """Main program function"""
    args = get_arguments()
    if not MODELLER:
        sys.exit("Modeller is required (with MyModel.py next to this "
                 "script)")
    candidate = get_multifasta_data(args.fasta)
    if len(candidate) != 1:
        sys.exit("{0} must hold one sequence".format(args.fasta))
    model, sequence = next(iter(candidate.items()))
    os.makedirs(args.results, exist_ok=True)
    os.chdir(args.results)
    codes, files = get_templates(args.fasta, args.template_db, args.pdb_dir,
                                 args.number_templates, args.thread)
    files = stage_templates(codes, files)
    write_alignment_input(model, sequence, codes, files, ALN_INPUT)
    alignment_file = align(ALN_INPUT, codes)
    if args.run_psipred:
        args.psipred = run_secondary_structure_pred(model, sequence)
    restraints = None
    if args.psipred:
        restraints = cluster_psipred(*load_psipred(args.psipred),
                                     args.limit_confidence)
    models = compute_models(model, codes, files, alignment_file,
                            args.number_model, args.quality, args.thread,
                            restraints)
    write_summary(models, SUMMARY)


if __name__ == '__main__':
    main()
