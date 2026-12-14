# -*- coding: utf-8 -*-
"""Generate the reference outputs of the ORIGINAL Python 2 scripts.

Not a test: run once inside the legacy image (Python 2.7, Modeller 9.23)
with the original scripts extracted from git (master branch):

  mkdir -p orig && for f in MyModel PDBRMSD compute_matrix convert_names \\
      extract_sequence grab_catalogue_sequence hfinder; do
      git show master:bin/$f.py > orig/$f.py; done
  git show master:bin/modeller_script_singularity.py > orig/modeller_script.py
  docker run --rm --platform linux/amd64 -v $PWD:/pcm -v $PWD/orig:/orig \\
      -w /pcm pcm-legacy:202010 python tests/python/gen_expected_py2.py /orig

The results are written in tests/python/data/expected/ and compared by the
Python 3 unit tests.
"""
from __future__ import print_function
import imp
import json
import os
import shutil
import subprocess
import sys
import tempfile

ORIG = os.path.abspath(sys.argv[1])
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
EXP = os.path.join(DATA, "expected")


def load(name):
    """Import an original script as a module"""
    sys.path.insert(0, ORIG)
    return imp.load_source(name + "_py2", os.path.join(ORIG, name + ".py"))


def run(args, cwd):
    """Run an original script"""
    cmd = [sys.executable, os.path.join(ORIG, args[0])] + args[1:]
    with open(os.devnull, "w") as devnull:
        subprocess.check_call(cmd, cwd=cwd, stdout=devnull, stderr=devnull)


def scripts():
    """Expected outputs of the command line scripts"""
    out = os.path.join(EXP, "scripts")
    if os.path.isdir(out):
        shutil.rmtree(out)
    os.makedirs(out)
    run(["convert_names.py", "-i", os.path.join(DATA, "proteome_small.faa"),
         "-o", "conv_name.fasta", "-a", "association.tsv"], out)
    run(["grab_catalogue_sequence.py", "-l",
         "[protein3, protein1, protein9, protein3]",
         "-d", "conv_name.fasta", "-o", "fam.fasta"], out)
    run(["grab_catalogue_sequence.py", "-l", "[protein3, protein1]", "-n",
         "-d", "conv_name.fasta", "-o", "not_fam.fasta"], out)
    run(["extract_sequence.py", "fam.fasta", "splitted"], out)
    cm_dir = os.path.join(DATA, "compute_matrix")
    run(["compute_matrix.py",
         "-sr", os.path.join(cm_dir, "candidates_by_ref.tsv"),
         "-sn", os.path.join(cm_dir, "candidates_by_tneg.tsv"),
         "-ar", os.path.join(cm_dir, "mammoth_by_ref.tsv"),
         os.path.join(cm_dir, "TMalign_by_ref.tsv"),
         "-an", os.path.join(cm_dir, "mammoth_by_tneg.tsv"),
         os.path.join(cm_dir, "TMalign_by_tneg.tsv"),
         "-n", os.path.join(cm_dir, "association.tsv"),
         "-o", "pcm_result.tsv"], out)


def hfinder_results():
    """Expected results of hfinder parsing functions"""
    hfinder = load("hfinder")
    res = {}
    for soft, name in (("mmseqs", "mmseqs_fos.m8"),
                       ("blastp", "blastp_fos.m8"),
                       ("hmmsearch", "hmmsearch_fos.tblout")):
        res["extract_homology_" + soft] = hfinder.extract_homology(
            os.path.join(DATA, name), soft)
    res["extract_sequence_properties"] = hfinder.extract_sequence_properties(
        os.path.join(DATA, "mmseqs_fos.m8"))
    hits = sorted(set(res["extract_homology_mmseqs"]))
    res["get_sequence_length"] = hfinder.get_sequence_length(
        os.path.join(DATA, "conv_name_subset.fasta"), hits)
    tmp = tempfile.mkdtemp()
    res["filter_sequence_length"] = hfinder.filter_sequence_length(
        tmp, os.path.join(DATA, "conv_name_subset.fasta"), hits, 105, 175,
        "mmseqs")
    with open(os.path.join(tmp, "mmseqs_hit_length.tsv")) as hit_length:
        res["hit_length_tsv"] = hit_length.read()
    result_dict = hfinder.order_dict(res["extract_sequence_properties"])
    hfinder.write_check_data(tmp, result_dict, "mmseqs", 1)
    with open(os.path.join(tmp, "mmseqs_hit_properties.tsv")) as prop:
        res["hit_properties_tsv"] = prop.read()
    shutil.rmtree(tmp)
    return res


def pdbrmsd_results():
    """Expected results of PDBRMSD parsing functions"""
    pdbrmsd = load("PDBRMSD")
    res = {}
    tmp = tempfile.mkdtemp()
    cwd = os.getcwd()
    os.chdir(tmp)
    for soft, name in (("TMalign", "tmalign_1LQK_1NPB.txt"),
                       ("mammoth", "mammoth_1LQK_1NPB.txt")):
        _, cmd = pdbrmsd.map_run(soft, "/bin", [], ["/x/1LQK.pdb"],
                                 ["/x/1NPB.pdb"], "cmd")
        res["extract_info_" + soft] = pdbrmsd.extract_info(
            os.path.join(DATA, name), cmd[0][2])
    os.chdir(cwd)
    shutil.rmtree(tmp)
    return res


def modeller_results():
    """Expected results of modeller_script parsing functions"""
    modeller_script = load("modeller_script")
    mdir = os.path.join(DATA, "modeller")
    res = {}
    res["parse_proq"] = modeller_script.parse_proq(
        os.path.join(mdir, "proq_protein198.B99990001.txt"))
    res["parse_mypfms"] = modeller_script.parse_mypfms(
        os.path.join(mdir, "mypfms_protein198.B99990001.txt"))
    res["load_summary"] = modeller_script.load_summary(
        os.path.join(mdir, "modeller_summary_42.csv"))
    conf, pred = modeller_script.load_psipred(
        os.path.join(mdir, "protein198_psipred.horiz"))
    res["load_psipred"] = [conf, pred]
    res["cluster_psipred"] = modeller_script.cluster_psipred(conf, pred, 7)
    res["get_multifasta_data"] = modeller_script.get_multifasta_data(
        os.path.join(mdir, "protein198.fasta"))
    seqdict = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
               "CYS": "C", "GLU": "E", "GLN": "Q", "GLY": "G",
               "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
               "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
               "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
    res["get_pdb_sequence"] = modeller_script.get_pdb_sequence(
        os.path.join(mdir, "protein198.B99990001.pdb"), seqdict)
    res["get_session_id"] = [
        modeller_script.get_session_id("/a/clustalo_123_aln.pir"),
        modeller_script.get_session_id("/a/modeller_summary_456.csv")]
    return res


def main():
    """Main"""
    if not os.path.isdir(EXP):
        os.makedirs(EXP)
    scripts()
    results = {"hfinder": hfinder_results(), "PDBRMSD": pdbrmsd_results()}
    if os.path.isdir(os.path.join(DATA, "modeller")):
        results["modeller_script"] = modeller_results()
    with open(os.path.join(EXP, "py2_results.json"), "w") as out:
        json.dump(results, out, indent=1, sort_keys=True)
    print("done")


if __name__ == "__main__":
    main()
