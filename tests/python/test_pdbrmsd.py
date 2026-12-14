"""Tests of PDBRMSD.py: parsing of real TM-align outputs (1LQK vs 1NPB, the
binary of PCM 1 and bioconda TM-align 20240303) and the choice of the best
template with a TM-align stand-in."""
import os
import sys

import pytest

from conftest import DATA, run_cli

# the TM-score normalized by the second structure (the template), as PCM 1
# (300 random template pairs gave the same values with the PCM 1 parser)
EXPECTED = (1.08, 0.91735)


@pytest.mark.parametrize("fixture", ["tmalign_1LQK_1NPB.txt",
                                     "tmalign2024_1LQK_1NPB.txt"])
def test_parse_tmalign(pdbrmsd, fixture):
    assert pdbrmsd.parse_tmalign((DATA / fixture).read_text()) == EXPECTED


def test_parse_tmalign_failure(pdbrmsd):
    assert pdbrmsd.parse_tmalign("") is None
    assert pdbrmsd.parse_tmalign("Aligned length=  10, RMSD=   1.00, x\n") \
        is None


def test_best_template(pdbrmsd):
    tpls = ["d/A.pdb", "d/B.pdb", "d/C.pdb"]
    assert pdbrmsd.best_template(tpls, [(1.0, 0.5), (2.0, 0.9), None]) == \
        ("d/B.pdb", (2.0, 0.9))
    # tie on the TM-score: the first name
    assert pdbrmsd.best_template(tpls, [None, (2.0, 0.9), (1.0, 0.9)]) == \
        ("d/B.pdb", (2.0, 0.9))
    assert pdbrmsd.best_template(tpls, [None, None, None]) == \
        ("d/A.pdb", None)


def _fake_tmalign(tmp_path, scores):
    """TMalign stand-in printing the 2024 fixture with the TM-score of the
    template (structure 2) set from `scores` (template name -> TM-score)."""
    text = (DATA / "tmalign2024_1LQK_1NPB.txt").read_text()
    bindir = tmp_path / "bin"
    bindir.mkdir()
    cases = "".join(
        '  *{0}.pdb) tm={1} ;;\n'.format(name, tm) for name, tm in
        scores.items())
    exe = bindir / "TMalign"
    exe.write_text(
        "#!/bin/sh\ncase \"$2\" in\n{0}  *) exit 1 ;;\nesac\n"
        "sed \"s/0.91735/$tm/\" {1}\n".format(
            cases, DATA / "tmalign2024_1LQK_1NPB.txt"))
    exe.chmod(0o755)
    assert "0.91735" in text
    return bindir


def test_cli_writes_the_best_template(tmp_path, monkeypatch):
    tdir = tmp_path / "templates"
    tdir.mkdir()
    for name in ("1AAA", "1BBB", "1CCC", "1DDD"):
        (tdir / (name + ".pdb")).write_text("")
    bindir = _fake_tmalign(tmp_path, {"1AAA": "0.5", "1BBB": "0.8",
                                      "1CCC": "0.8"})
    env = dict(os.environ, PATH="{0}:{1}".format(bindir, os.environ["PATH"]))
    out = tmp_path / "struct_matrix_TMalign.tsv"
    import subprocess
    res = subprocess.run(
        [sys.executable, str(DATA.parents[2] / "bin" / "PDBRMSD.py"),
         "-q", "m/protein1.B99990001.pdb", "-t", str(tdir), "-l", "fos",
         "-o", str(out), "-n", "2"], capture_output=True, text=True, env=env)
    assert res.returncode == 0, res.stderr
    # 1DDD failed (no scores), 1BBB and 1CCC tie: 1BBB
    assert out.read_text() == "protein1.B99990001\tfos\t1BBB\t1.08\t0.8\n"
    assert "No TM-align result" in res.stderr


def test_cli_no_template(tmp_path):
    (tmp_path / "empty").mkdir()
    res = run_cli("PDBRMSD", ["-q", "m.pdb", "-t", tmp_path / "empty",
                              "-o", tmp_path / "o.tsv"], tmp_path)
    assert res.returncode != 0
    assert "No template structure" in res.stderr
