"""In-process CLI tests of modeller_script.py "check" operations.

The structure checking CLIs of pcm.nf (PROSA_CHECK / MODEL) are executed
here with the external tools replaced by the files they produced in the
legacy Python 2 run:

* PROSA web service  -> run_prosa is stubbed with the z-score of the
  legacy run (-4.57);
* ProQ standalone    -> the fake -k path makes the binary missing; the
  shell redirection of the template creates an empty ProQ output, exactly
  like in the legacy run (whose ProQ output was also empty);
* mypmfs (scoring)   -> the fake -k path makes the binary missing; the
  pre-staged mypmfs output file is parsed.

The result files are compared byte for byte with the Python 2 outputs.
"""
import shutil

import pytest

from conftest import DATA

MC = DATA / "modeller_check"
MODEL = "protein198.B99990001.pdb"


def _stage(tmp_path, names):
    work = tmp_path / "work"
    work.mkdir()
    for name in names:
        shutil.copy(str(MC / name), str(work / name))
    return work


def test_prosa_check_cli_reproduces_python2_output(tmp_path, monkeypatch,
                                                   modeller_script):
    work = _stage(tmp_path, ["modeller_summary_12.csv",
                             "protein198_psipred.horiz", MODEL,
                             "modelingconfig.cfg"])
    monkeypatch.setattr(modeller_script, "run_prosa",
                        lambda website, pdb, results: [pdb, -4.57])
    monkeypatch.chdir(work)
    monkeypatch.setattr("sys.argv",
                        ["modeller_script.py", "-s", "prosa", "-l", "check",
                         "-sm", "modeller_summary_12.csv",
                         "-d", "protein198_psipred.horiz"])
    modeller_script.main()
    got = (work / "result_prosa_12.txt").read_bytes()
    assert got == (MC / "expected" / "result_prosa_12.txt").read_bytes()
    assert got == (b"PDB\tzscore\r\n"
                   b"protein198.B99990001.pdb\t-4.57\r\n")


def test_prosa_check_cli_relative_summary_warns(tmp_path, monkeypatch,
                                                modeller_script, capsys):
    # the pipeline layout: summary referenced through ../ from a sub
    # directory. The -sm FullPaths action turns it into an absolute path
    # at parse time, so the script warns (results dir != summary dir),
    # moves next to the summary and writes the result there, exactly like
    # the Python 2 original.
    work = _stage(tmp_path, ["modeller_summary_12.csv",
                             "protein198_psipred.horiz", MODEL])
    sub = work / "ref_prosa"
    sub.mkdir()
    monkeypatch.setattr(modeller_script, "run_prosa",
                        lambda website, pdb, results: [pdb, -4.57])
    monkeypatch.chdir(sub)
    monkeypatch.setattr("sys.argv",
                        ["modeller_script.py", "-s", "prosa", "-l", "check",
                         "-sm", "../modeller_summary_12.csv",
                         "-d", "../protein198_psipred.horiz"])
    modeller_script.main()
    err = capsys.readouterr().err
    assert "modeller summary path should be the same" in err
    got = (work / "result_prosa_12.txt").read_bytes()
    assert got == (MC / "expected" / "result_prosa_12.txt").read_bytes()


def test_proq_mypmfs_check_cli_reproduces_python2_outputs(tmp_path,
                                                          monkeypatch,
                                                          modeller_script):
    work = _stage(tmp_path, ["modeller_summary_12.csv",
                             "protein198_psipred.horiz", MODEL,
                             "mypfms_protein198.B99990001.txt"])
    tools = tmp_path / "faketools"
    tools.mkdir()
    trained = tmp_path / "trained"
    trained.mkdir()
    monkeypatch.chdir(work)
    monkeypatch.setattr("sys.argv",
                        ["modeller_script.py", "-l", "check",
                         "-s", "proq_standalone", "mypmfs",
                         "-sm", "modeller_summary_12.csv",
                         "-d", "protein198_psipred.horiz",
                         "-k", str(tools) + "/", str(tools) + "/",
                         "-smypmfs", str(trained) + "/",
                         "-r", "./"])
    modeller_script.main()
    # the ProQ output is empty here (missing binary + shell redirection),
    # as in the legacy run: parse_proq returns [None, None] and the csv
    # writer emits empty fields
    assert (work / "result_proq_12.txt").read_bytes() == \
        (MC / "expected" / "result_proq_12.txt").read_bytes()
    assert (work / "result_proq_12.txt").read_bytes() == \
        (b"PDB\tmaxsub\tlgscore\r\n"
         b"protein198.B99990001.pdb\t\t\r\n")
    # the pre-staged mypmfs output is parsed (the binary itself is missing)
    assert (work / "result_mypmfs_12.txt").read_bytes() == \
        (MC / "expected" / "result_mypmfs_12.txt").read_bytes()
    assert (work / "result_mypmfs_12.txt").read_bytes() == \
        (b"PDB\tpseudo-energy\r\n"
         b"protein198.B99990001.pdb\t21.5734\r\n")


def test_check_without_summary_exits(tmp_path, monkeypatch,
                                     modeller_script):
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    monkeypatch.setattr("sys.argv",
                        ["modeller_script.py", "-s", "prosa", "-l", "check",
                         "-sm", "modeller_summary_12.csv"])
    with pytest.raises(SystemExit):
        modeller_script.main()


def test_prosa_retry_then_success(tmp_path, monkeypatch,
                                  modeller_script):
    # the ported run_prosa retries with an exponential wait when the web
    # service answers without a z-score
    calls = {"n": 0}
    import time

    def fake_query(website, pdb):
        calls["n"] += 1
        if calls["n"] < 3:
            return 200, "<html>queued</html>"
        return 200, ("<html><span class='zscore'>-4.57</span>"
                     "<a href='upload/x.png' alt='p'>p</a></html>")

    def fake_save(url, out):
        open(out, "wb").close()

    monkeypatch.setattr(modeller_script, "query_prosa", fake_query)
    monkeypatch.setattr(modeller_script, "save_picture", fake_save)
    monkeypatch.setattr(time, "sleep", lambda s: None)
    pdb = tmp_path / MODEL
    pdb.write_text("")
    monkeypatch.chdir(tmp_path)
    res = modeller_script.run_prosa("http://prosa/", MODEL, str(tmp_path) + "/")
    assert res == [MODEL, -4.57]
    assert calls["n"] == 3


def test_prosa_retries_are_bounded(tmp_path, monkeypatch,
                                   modeller_script):
    import time
    monkeypatch.setattr(
        modeller_script, "query_prosa",
        lambda website, pdb: (200, "<html>queued</html>"))
    monkeypatch.setattr(time, "sleep", lambda s: None)
    pdb = tmp_path / MODEL
    pdb.write_text("")
    with pytest.raises(SystemExit):
        modeller_script.run_prosa("http://prosa/", MODEL, str(tmp_path) + "/",
                                  attempts=2, first_wait=0)
