"""Unit tests of the PDBRMSD structural alignment parsing on captured
TM-align / MAMMOTH outputs (1LQK vs 1NPB, from the legacy run)."""
import os

import numpy as np
import re

import pytest

from conftest import DATA, tsv_lines


def test_get_regex_compiles(pdbrmsd):
    for soft in ("iPBA", "TMalign", "maxcluster", "mammoth"):
        regex = pdbrmsd.get_regex(soft)
        assert regex[0] == soft
        regex[1].pattern  # compiled, usable
        if soft in ("TMalign", "mammoth"):
            regex[3].pattern


def test_map_run_tmalign(pdbrmsd, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    folders, cmd = pdbrmsd.map_run("TMalign", "/bin", [],
                                   ["/x/1LQK.pdb"], ["/x/1NPB.pdb"],
                                   "TMalign %path_pdb1/%pdb1_name "
                                   "%path_pdb2/%pdb2_name > %output"
                                   "/output_alignment")
    assert folders == ["temp_soft_1LQK_1NPB"]
    assert (tmp_path / "temp_soft_1LQK_1NPB").is_dir()
    assert cmd[0][0] == ("TMalign /x/1LQK.pdb /x/1NPB.pdb "
                         "> temp_soft_1LQK_1NPB/output_alignment")
    assert cmd[0][1] == "temp_soft_1LQK_1NPB"
    assert cmd[0][3] == 0


def test_map_run_mammoth_pair_of_files(pdbrmsd, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "1LQK.pdb").write_text("ATOM      1  N   MET     1\n")
    (tmp_path / "1NPB.pdb").write_text("ATOM      1  N   MET     1\n")
    folders, cmd = pdbrmsd.map_run("mammoth", "/bin",
                                   [str(tmp_path / "1LQK.pdb"),
                                    str(tmp_path / "1NPB.pdb")],
                                   [], [],
                                   "mammoth -p %path_pdb1/%pdb1_name "
                                   "-e %path_pdb2/%pdb2_name > %output"
                                   "/output_alignment")
    assert len(cmd) == 1
    assert cmd[0][0] == ("mammoth -p {0}/1LQK.pdb -e {0}/1NPB.pdb "
                         "> temp_soft_1LQK_1NPB/output_alignment"
                         .format(str(tmp_path)))


def test_extract_info_tmalign(pdbrmsd):
    regex = pdbrmsd.get_regex("TMalign")
    res = pdbrmsd.extract_info(str(DATA / "tmalign_1LQK_1NPB.txt"), regex)
    # RMSD and the TM-score normalized by the LONGER chain (Chain_2)
    assert res[0] == 1.08
    assert res[1] == 0.91735
    # independent extraction of the two alignment lines of the fixture
    aln_lines = [l.rstrip("\n") for l in
                 open(str(DATA / "tmalign_1LQK_1NPB.txt"))
                 if re.match(r"^[A-Z-]{100,}$", l.rstrip("\n"))]
    assert res[2] == aln_lines[0]
    assert res[3] == aln_lines[1]
    assert len(res[2]) == len(res[3]) == 140


def test_extract_info_tmalign_2024_layout(pdbrmsd):
    # bioconda TM-align 20240303 ("Structure_N", "(normalized by ... L=")
    # on the same pair: same scores and alignment as the PCM v1 binary
    regex = pdbrmsd.get_regex("TMalign")
    old = pdbrmsd.extract_info(str(DATA / "tmalign_1LQK_1NPB.txt"), regex)
    new = pdbrmsd.extract_info(str(DATA / "tmalign2024_1LQK_1NPB.txt"),
                               regex)
    assert new == old


def test_extract_info_mammoth(pdbrmsd):
    regex = pdbrmsd.get_regex("mammoth")
    res = pdbrmsd.extract_info(str(DATA / "mammoth_1LQK_1NPB.txt"), regex)
    assert res[0] == 8.9584
    assert res[1] == 0.9532
    # independent parse of the fixture: in every 4-line block the first
    # Prediction line and the second Experiment line carry the sequence
    lines = [l.rstrip("\n") for l in
             open(str(DATA / "mammoth_1LQK_1NPB.txt"))]
    p = [l.split(None, 1)[1] for l in lines if l.startswith("Prediction ")]
    e = [l.split(None, 1)[1] for l in lines if l.startswith("Experiment ")]
    assert res[2] == p[0] + p[2] + p[4]
    assert res[3] == e[1] + e[3] + e[5]
    assert len(res[2]) == len(res[3]) == 140


def test_adjust_composition(pdbrmsd):
    cmd = ("python /bin/MainParserPDB_align.py --p1 a.pdb --p2 b.pdb "
           "-r . --type global -o x")
    out = pdbrmsd.adjust_composition(cmd)
    assert "--p2 a.pdb" in out and "--p1 b.pdb" in out
    assert "--px" not in out


def test_run_command(pdbrmsd, capsys):
    assert pdbrmsd.runCommand("echo ok") == 0
    assert pdbrmsd.runCommand("false") == 1
    assert "returned 1" in capsys.readouterr().err


def test_read_position(pdbrmsd, tmp_path):
    f = tmp_path / "pos.tsv"
    f.write_text("Model\tpos1\tpos2\n1LQK\t5\t10\n1NPB\tNA\t3\n")
    header, data = pdbrmsd.read_position(str(f))
    assert header == ["pos1", "pos2"]
    assert data == {"1LQK": [5, 10], "1NPB": [3]}


def test_get_residues(pdbrmsd):
    assert pdbrmsd.get_residues(("MKAE", "MKAE"), [2], 0, 0) == ["K-2"]
    # gap in the query at the reference position of interest
    assert pdbrmsd.get_residues(("M-AE", "MKAE"), [2], 0, 0) == ["NA"]
    # starting offsets shift the reported query position
    assert pdbrmsd.get_residues(("MKAE", "MKAE"), [3], 10, 0) == ["A-13"]


def test_extract_position_pdb(pdbrmsd):
    pdb = DATA / "modeller_check" / "protein198.B99990001.pdb"
    assert pdbrmsd.extract_position_pdb(str(pdb)) == 1


def test_structureconfig(pdbrmsd, tmp_path):
    conf = pdbrmsd.Structureconfig(None, str(tmp_path) + os.sep)
    assert (tmp_path / "structconfig.cfg").is_file()
    assert conf.hdict["TMalign"].startswith("%path_soft")
    assert conf.hdict["mammoth"].startswith("%path_soft")
    # reading back the file that was just written
    conf2 = pdbrmsd.Structureconfig(str(tmp_path / "structconfig.cfg"),
                                    None)
    assert conf2.hdict == conf.hdict


def test_report_query_mode(pdbrmsd, tmp_path):
    out = tmp_path / "struct_matrix_TMalign.tsv"
    pdb_set = {"1LQK": [["1NPB", 1.08, 0.91735], ["1CRN", 0.5, 0.3]]}
    pdbrmsd.report(str(out), [], pdb_set,
                  [[1.08, 0.91735], [0.5, 0.3]],
                  ["RMSD_TMalign", "TM-score_TMalign"], 1, None, "fos")
    rows = tsv_lines(out)
    assert rows == [("1LQK", "fos", "1NPB", "1.08", "0.91735")]


def test_report_pdbfiles_mode(pdbrmsd, tmp_path):
    out = tmp_path / "m.tsv"
    pdbrmsd.report(str(out), ["a/1LQK.pdb", "a/1NPB.pdb"], {},
                  [[1.08, 0.91735]],
                  ["RMSD_TMalign", "TM-score_TMalign"], 0, None, "fos")
    rows = tsv_lines(out)
    assert rows == [("1LQK", "1NPB", "fos", "1.08", "0.91735")]


def test_mean_table_ignores_nans(pdbrmsd):
    assert pdbrmsd.mean_table(np.array([1.0, np.nan, 3.0])) == 2.0


def test_get_starting_position(pdbrmsd):
    pdb = str(DATA / "modeller_check" / "protein198.B99990001.pdb")
    assert pdbrmsd.get_starting_position([pdb]) == \
        {"protein198.B99990001": 1}
