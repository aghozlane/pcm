"""Unit tests of the modeller_script.py parsing functions on the files
produced by the legacy Python 2 run (candidate protein198, fos family:
Modeller summary, PSIPRED horiz, model PDB, ProQ / mypmfs / PROSA
results)."""
import os

import pytest

from conftest import DATA

MC = DATA / "modeller_check"

# the 139-residue PSIPRED confidence values and prediction of the fixture
# horiz file (three HFORMAT blocks concatenated, as load_psipred does)
PSIPRED_CONF = [9, 8, 6, 3, 1, 3, 6, 9, 9, 9, 9, 9, 8, 7, 6, 5, 8, 9, 9, 9,
                9, 9, 9, 9, 9, 4, 7, 9, 3, 1, 0, 3, 2, 1, 6, 8, 7, 6, 3, 6,
                6, 1, 5, 4, 8, 9, 9, 7, 4, 3, 4, 9, 5, 5, 4, 8, 9, 9, 9, 8,
                3, 1, 2, 6, 7, 5, 0, 5, 5, 6, 6, 0, 3, 8, 8, 7, 9, 9, 9, 9,
                9, 9, 9, 9, 9, 8, 4, 4, 5, 8, 9, 9, 9, 5, 2, 6, 6, 7, 9, 7,
                4, 1, 7, 8, 7, 9, 9, 9, 8, 8, 4, 8, 9, 8, 3, 5, 6, 6, 9, 9,
                9, 9, 9, 9, 9, 8, 6, 3, 9, 9, 6, 7, 0, 2, 3, 5, 3, 0, 9]
PSIPRED_PRED = (    "CCCCHHHHHHHHHHHHHHHHHHHHHHCCCEEEECCCCCEEECCCEEEEEECCCCCCCCCC"
    "CCCCCCEEEEECCHHHHHHHHHHHHHHCEEEEEECCCCCCCEEEECCCCCEEEEEHHHHH"
    "HHHHHHHCCCCCCEEEECC")

MODEL_SEQ = ("MLSGLNHLTLAVSQLAPSVAFYQQLLGMTLHARWDSGAYLSCGDLWLCLSLDPQRRVTPP"
             "EESDYTHYAFSISEADFASFAARLEAAGVAIWKLNRSEGASHYFLDPDGHKLELHVGSLAQR"
             "LAACREQPYKGMVFFEQ")


def test_load_summary(modeller_script):
    data = modeller_script.load_summary(str(MC / "modeller_summary_12.csv"))
    assert data == {
        "protein198.B99990001.pdb":
            [3822.09912109375, -13096.8623046875, 0.18068996571134804, 1.0],
        "protein198.B99990002.pdb":
            [3809.287353515625, -12919.51953125, 0.2710474225751771, 1.0]}


def test_get_session_id(modeller_script):
    assert modeller_script.get_session_id(
        "/a/modeller_summary_12.csv") == "12"
    assert modeller_script.get_session_id(
        "/a/clustalo_123_aln.pir") == "123"
    # no matching basename -> falls back to the process id
    assert isinstance(modeller_script.get_session_id("/a/other.txt"), int)


def test_load_psipred(modeller_script, capsys):
    conf, pred = modeller_script.load_psipred(str(MC / "protein198_psipred.horiz"))
    assert conf == PSIPRED_CONF
    assert pred == list(PSIPRED_PRED)
    assert len(conf) == len(pred) == 139


def test_cluster_psipred(modeller_script):
    conf, pred = PSIPRED_CONF, list(PSIPRED_PRED)
    clusters = modeller_script.cluster_psipred(conf, pred, 7)
    assert clusters == [["H", 8, 14], ["H", 17, 25], ["E", 45, 48],
                        ["H", 74, 86], ["E", 90, 93], ["E", 103, 105],
                        ["E", 112, 114], ["H", 119, 126]]
    # every cluster starts and ends on residues with conf >= limit
    for ctype, start, end in clusters:
        assert pred[start - 1] == ctype
        assert conf[start - 1] >= 7


def test_get_multifasta_data(modeller_script):
    data = modeller_script.get_multifasta_data(str(MC / "protein198.fasta"))
    assert data == {"protein198": MODEL_SEQ}


def test_write_extract_fasta_bytes(modeller_script, tmp_path, monkeypatch,
                                   capsys):
    monkeypatch.chdir(tmp_path)
    out = modeller_script.write_extract_fasta({"protein198": MODEL_SEQ},
                                              "protein198")
    expected = MC / "protein198_psipred.fasta"
    assert out == "protein198_psipred.fasta"
    assert (tmp_path / out).read_bytes() == expected.read_bytes()


def test_write_extract_fasta_requires_model_name(modeller_script, tmp_path,
                                                 monkeypatch):
    monkeypatch.chdir(tmp_path)
    data = {"m1": MODEL_SEQ, "m2": MODEL_SEQ}
    with pytest.raises(SystemExit):
        modeller_script.write_extract_fasta(data, None)


def _fake_psipred(tmp_path):
    """seq2mtx/psipred/psipass2 stand-ins logging their arguments, in a
    conda-like prefix (<prefix>/bin, <prefix>/share/psipred/data)."""
    prefix = tmp_path / "prefix"
    (prefix / "bin").mkdir(parents=True)
    data = prefix / "share" / "psipred" / "data"
    data.mkdir(parents=True)
    for w in ("weights.dat", "weights.dat2", "weights.dat3",
              "weights_p2.dat"):
        (data / w).write_text("w")
    log = tmp_path / "calls.log"
    for tool in ("seq2mtx", "psipred", "psipass2"):
        exe = prefix / "bin" / tool
        exe.write_text("#!/bin/sh\necho %s \"$@\" >> %s\necho out-%s\n"
                       % (tool, log, tool))
        exe.chmod(0o755)
    return prefix, data, log


def test_run_psipred_single_sequence_commands(modeller_script, tmp_path,
                                              monkeypatch):
    # same three commands as runpsipred_single, without $CONDA_PREFIX
    prefix, data, log = _fake_psipred(tmp_path)
    monkeypatch.setenv("PATH", "{0}:{1}".format(prefix / "bin",
                                                os.environ["PATH"]))
    monkeypatch.delenv("PSIPRED_DATA", raising=False)
    monkeypatch.delenv("CONDA_PREFIX", raising=False)
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    horiz = modeller_script.run_secondary_structure_pred(
        str(MC / "protein198.fasta"), "protein198")
    assert horiz == "protein198_psipred.horiz"
    assert (work / horiz).read_text() == "out-psipass2\n"
    assert (work / "protein198_psipred.ss").read_text() == "out-psipred\n"
    assert not (work / "protein198_psipred.mtx").exists()
    d = str(data)
    assert log.read_text().splitlines() == [
        "seq2mtx protein198_psipred.fasta",
        "psipred protein198_psipred.mtx {0}/weights.dat {0}/weights.dat2 "
        "{0}/weights.dat3".format(d),
        "psipass2 {0}/weights_p2.dat 1 1.0 1.0 protein198_psipred.ss2 "
        "protein198_psipred.ss".format(d)]


def test_psipred_data_dir(modeller_script, tmp_path, monkeypatch):
    prefix, data, _ = _fake_psipred(tmp_path)
    monkeypatch.setenv("PATH", str(prefix / "bin"))
    monkeypatch.delenv("PSIPRED_DATA", raising=False)
    assert modeller_script.psipred_data_dir() == str(data)
    other = tmp_path / "other"
    other.mkdir()
    (other / "weights.dat").write_text("w")
    monkeypatch.setenv("PSIPRED_DATA", str(other))
    assert modeller_script.psipred_data_dir() == str(other)
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    with pytest.raises(SystemExit):
        modeller_script.psipred_data_dir()


def test_get_pdb_sequence(modeller_script):
    seqdict = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
               "GLU": "E", "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I",
               "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
               "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
    got = modeller_script.get_pdb_sequence(
        str(MC / "protein198.B99990001.pdb"), seqdict)
    # the model sequence equals the one kept by the Python 2 run in the
    # corrected multifasta
    assert got == MODEL_SEQ


def test_get_sequence(modeller_script):
    seq = modeller_script.get_sequence(str(MC / "protein198.B99990001.pdb"))
    assert seq[0] == "MET_1"
    assert len(seq) == 139
    assert len(set(seq)) == len(seq)


def test_parse_proq_empty_like_legacy_run(modeller_script, capsys):
    # in the legacy run ProQ standalone wrote an empty file; the result row
    # therefore carries empty fields (parse_proq returns [None, None])
    res = modeller_script.parse_proq(str(MC / "proq_protein198.B99990001.txt"))
    assert res == [None, None]
    assert "failed to parse proq result" in capsys.readouterr().err


def test_parse_proq_values(modeller_script, tmp_path):
    f = tmp_path / "proq.txt"
    f.write_text("ProQ 1.0\nMaxSub: 0.35\nLGscore: 2.15\n")
    assert modeller_script.parse_proq(str(f)) == [0.35, 2.15]


def test_parse_mypfms(modeller_script):
    assert modeller_script.parse_mypfms(
        str(MC / "mypfms_protein198.B99990001.txt")) == [21.5734]


def test_parse_mypfms_no_value_exits(modeller_script, tmp_path):
    f = tmp_path / "bad.txt"
    f.write_text("nothing here\n")
    with pytest.raises(SystemExit):
        modeller_script.parse_mypfms(str(f))


def test_parse_prosa(modeller_script):
    html = ("<html>...<span class='zscore'>-2.34</span>..."
            "<a href='upload/prosa_1.png' alt='plot'>plot</a>...</html>")
    assert modeller_script.parse_prosa(html) == (-2.34, "prosa_1.png")


def test_write_checking_bytes(modeller_script, tmp_path):
    out = tmp_path / "result_prosa_12.txt"
    modeller_script.write_checking([["protein198.B99990001.pdb", -4.57]],
                                   ["PDB", "zscore"], str(out))
    assert out.read_bytes() == \
        (MC / "expected" / "result_prosa_12.txt").read_bytes()
    assert out.read_bytes() == (b"PDB\tzscore\r\n"
                                b"protein198.B99990001.pdb\t-4.57\r\n")


def test_modelingconfig_reads_python2_file(modeller_script, tmp_path):
    import shutil
    shutil.copy(str(MC / "modelingconfig.cfg"),
                str(tmp_path / "modelingconfig.cfg"))
    conf = modeller_script.ModelingConfig(None, str(tmp_path) + os.sep)
    # the dead legacy PDB download URL is upgraded on read
    assert conf.hdict["download_url"] == \
        modeller_script.PDB_DOWNLOAD_URL
    assert conf.hdict["download_url"] == \
        "https://files.rcsb.org/download/"
    assert conf.hdict["prosa"] == "https://prosa.services.came.sbg.ac.at/"
    assert conf.hdict["mypmfs"] == \
        "%path_softscoring -i %pdb -d %database -e %output"


def test_modelingconfig_write_matches_python2_except_url(modeller_script,
                                                         tmp_path):
    # two intended differences: the live PDB URL, and no clustalo --threads
    # (bioconda clustalo for macOS has no OpenMP)
    conf = modeller_script.ModelingConfig(None, str(tmp_path) + os.sep)
    got = (tmp_path / "modelingconfig.cfg").read_text().splitlines()
    exp = (MC / "modelingconfig.cfg").read_text().splitlines()
    assert len(got) == len(exp)
    diffs = [i for i, (a, b) in enumerate(zip(got, exp)) if a != b]
    assert sorted(got[i] for i in diffs) == [
        "clustalo = %path_softclustalo -i %multifasta -o %output --auto "
        "-t Protein --outfmt=fa",
        "download_url = https://files.rcsb.org/download/"]
    assert [exp[i] for i in diffs if exp[i].startswith("clustalo")] == [
        "clustalo = %path_softclustalo -i %multifasta -o %output "
        "--threads=%proc --auto -t Protein --outfmt=fa"]
    assert conf.hdict["clustalo"].startswith("%path_softclustalo")


def test_find_cleaned_pdb(modeller_script, tmp_path):
    repo = str(tmp_path) + os.sep
    (tmp_path / "1NPB.pdb").write_text("")
    assert modeller_script.find_cleaned_pdb(repo, "1NPB") == \
        repo + "1NPB.pdb"
    # (case variants are tried as well; they are indistinguishable on the
    # case-insensitive host file system, so only exact/missing lookups are
    # asserted)
    assert modeller_script.find_cleaned_pdb(repo, "1LQK") is None
    assert modeller_script.find_cleaned_pdb("", "1NPB") is None


def test_extract_elements(modeller_script, tmp_path):
    f = tmp_path / "hits.txt"
    f.write_text("1NPB  2.0\n1LQK  3.5\n1CRN  4.0\n")
    got = modeller_script.extract_elements(
        str(f), r"(\w+)\s+([0-9.]+)", [1, 2])
    assert got == [["1NPB", 2.0], ["1LQK", 3.5], ["1CRN", 4.0]]


def test_extract_elements_caps_the_number_of_templates(modeller_script,
                                                        tmp_path):
    f = tmp_path / "hits12.txt"
    f.write_text("".join("%s 1.0\n" % ("P%04d" % i) for i in range(12)))
    # the loop breaks as soon as more than 10 templates were found
    got = modeller_script.extract_elements(
        str(f), r"(\w+)\s+([0-9.]+)", [1, 2])
    assert len(got) == 11
    assert got[0] == ["P0000", 1.0]


def test_extract_elements_no_match_exits(modeller_script, tmp_path):
    f = tmp_path / "empty.txt"
    f.write_text("no matches here\n")
    with pytest.raises(SystemExit):
        modeller_script.extract_elements(str(f), r"(\w+)\s+([0-9.]+)", [1, 2])


def test_get_unique_preserves_order(modeller_script):
    assert modeller_script.get_unique(["b", "a", "b", "c"]) == ["b", "a", "c"]


def test_download_pdb_uses_uppercase_id(modeller_script, tmp_path,
                                        monkeypatch):
    import io
    import urllib.request
    conf = modeller_script.ModelingConfig(None, str(tmp_path) + os.sep)
    asked = {}

    class FakeResp(io.BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

    def fake_urlopen(url, timeout=None):
        asked["url"] = url
        return FakeResp(b"MODEL\nEND\n")

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    out = modeller_script.download_pdb(conf, "1nqb", str(tmp_path) + os.sep)
    assert asked["url"] == "https://files.rcsb.org/download/1NQB.pdb"
    assert out == str(tmp_path) + os.sep + "1nqb.pdb"
    assert (tmp_path / "1nqb.pdb").read_bytes() == b"MODEL\nEND\n"
