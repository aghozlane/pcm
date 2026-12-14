"""Unit tests of modeller_script.py on files of real runs: the Python 2 run
of PCM 1 (candidate protein198 of the fos family) and the run of the
previous Python 3 version on qnr_protein303 (3 templates), whose
intermediate files the reduced script must reproduce byte for byte.
Modeller itself is not needed."""
import os

import pytest

from conftest import DATA

MC = DATA / "modelling"
QNR = MC / "qnr_protein303"
TEMPLATES = MC / "templates"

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

QNR_TEMPLATES = ["2J8K", "3DU1", "3PSZ"]


def test_get_multifasta_data(modeller_script):
    data = modeller_script.get_multifasta_data(str(MC / "protein198.fasta"))
    assert data == {"protein198": MODEL_SEQ}


def test_get_multifasta_data_empty_sequence_exits(modeller_script, tmp_path):
    f = tmp_path / "x.fasta"
    f.write_text(">a\nMKV\n>b\n")
    with pytest.raises(SystemExit):
        modeller_script.get_multifasta_data(str(f))


def test_best_templates_from_real_blastp_output(modeller_script):
    # 87 hits; the three first distinct subjects among the 11 first lines
    blast = str(QNR / "templates_blastp.tsv")
    assert modeller_script.best_templates(blast, 3) == QNR_TEMPLATES
    assert modeller_script.best_templates(blast, 1) == ["2J8K"]


def test_best_templates_reads_the_first_11_hits_only(modeller_script,
                                                     tmp_path):
    f = tmp_path / "hits.tsv"
    rows = ["q\tP{0:04d}\t50\t100\n".format(i) for i in range(12)]
    f.write_text("q\tP0000\t60\t100\n" + "".join(rows))
    # P0000 twice, then P0001..P0009: 10 distinct subjects in 11 lines
    got = modeller_script.best_templates(str(f), 20)
    assert got == ["P{0:04d}".format(i) for i in range(10)]
    empty = tmp_path / "empty.tsv"
    empty.write_text("")
    assert modeller_script.best_templates(str(empty), 3) == []


def test_find_cleaned_pdb(modeller_script, tmp_path):
    (tmp_path / "1NPB.pdb").write_text("")
    assert modeller_script.find_cleaned_pdb(str(tmp_path), "1NPB") == \
        str(tmp_path / "1NPB.pdb")
    # (case variants are tried as well; they are indistinguishable on a
    # case-insensitive file system, so only exact/missing lookups are
    # asserted)
    assert modeller_script.find_cleaned_pdb(str(tmp_path), "1LQK") is None


def test_stage_templates_names_files_after_the_codes(modeller_script,
                                                     tmp_path, monkeypatch):
    # aac3_1 lists 1bo4 while the cleaned PDB directory holds 1BO4.pdb:
    # Modeller looks the structure up by code, case-sensitively on Linux
    pdb_dir = tmp_path / "cleaned_pdb"
    pdb_dir.mkdir()
    (pdb_dir / "1BO4.pdb").write_text("ATOM 1BO4\n")
    (pdb_dir / "4w83.pdb").write_text("ATOM 4w83\n")
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    files = [modeller_script.find_cleaned_pdb(str(pdb_dir), c)
             for c in ("1bo4", "4w83")]
    staged = modeller_script.stage_templates(["1bo4", "4w83"], files)
    assert staged == ["templates/1bo4.pdb", "templates/4w83.pdb"]
    assert sorted(os.listdir(work / "templates")) == ["1bo4.pdb", "4w83.pdb"]
    assert (work / "templates" / "1bo4.pdb").read_text() == "ATOM 1BO4\n"


def test_get_pdb_sequence(modeller_script):
    got = modeller_script.get_pdb_sequence(
        str(MC / "protein198.B99990001.pdb"))
    # the model sequence equals the one kept by the Python 2 run in the
    # corrected multifasta
    assert got == MODEL_SEQ


def test_get_pdb_sequence_first_chain_only(modeller_script):
    # the template fixtures are the CA atoms of the first chain plus the
    # first CA of the next chain, where the reading must stop
    lines = (TEMPLATES / "1NPB.pdb").read_text().splitlines()
    assert lines[0][21] != lines[-1][21]
    seq = modeller_script.get_pdb_sequence(str(TEMPLATES / "1NPB.pdb"))
    assert len(seq) == len(lines) - 1


@pytest.mark.parametrize("query,sequence_file,codes,expected", [
    # Python 2 run of PCM 1
    ("protein198", MC / "protein198.fasta", ["1NPB"],
     MC / "protein198_corrected.fasta"),
    # previous Python 3 version, three templates
    ("protein303", QNR / "candidate.fasta", QNR_TEMPLATES,
     QNR / "alignment_input.fasta")])
def test_write_alignment_input_bytes(modeller_script, tmp_path, query,
                                     sequence_file, codes, expected):
    sequence = modeller_script.get_multifasta_data(str(sequence_file))[query]
    out = tmp_path / "alignment_input.fasta"
    modeller_script.write_alignment_input(
        query, sequence, codes,
        [str(TEMPLATES / (c + ".pdb")) for c in codes], str(out))
    assert out.read_bytes() == expected.read_bytes()


def test_write_pir_file_bytes(modeller_script, tmp_path):
    data = modeller_script.get_fasta_data(str(QNR / "alignment.fasta"))
    assert list(data) == ["protein303"] + QNR_TEMPLATES
    out = tmp_path / "alignment.pir"
    modeller_script.write_pir_file(str(out), data, QNR_TEMPLATES)
    assert out.read_bytes() == (QNR / "alignment.pir").read_bytes()
    lines = out.read_text().splitlines()
    assert lines[1] == "sequence:protein303: :A: :A: : : : "
    assert lines.count("structureX:2J8K: :A: :A: : : : ") == 1


def test_write_summary_bytes(modeller_script, tmp_path):
    # converged models of the Python 2 run, given in the reverse DOPE order
    models = [{"name": "protein198.B99990002.pdb",
               "molpdf": 3809.287353515625, "DOPE score": -12919.51953125,
               "Normalized DOPE score": 0.2710474225751771,
               "GA341 score": [1.0, 0.5]},
              {"name": "protein198.B99990001.pdb",
               "molpdf": 3822.09912109375, "DOPE score": -13096.8623046875,
               "Normalized DOPE score": 0.18068996571134804,
               "GA341 score": [1.0, 0.5]}]
    out = tmp_path / "modeller_summary.csv"
    modeller_script.write_summary(models, str(out))
    assert out.read_bytes() == (MC / "modeller_summary.csv").read_bytes()


def test_load_psipred(modeller_script):
    conf, pred = modeller_script.load_psipred(
        str(MC / "protein198_psipred.horiz"))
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


def test_write_psipred_fasta_bytes(modeller_script, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    out = modeller_script.write_psipred_fasta("protein198", MODEL_SEQ)
    assert out == "protein198_psipred.fasta"
    assert (tmp_path / out).read_bytes() == \
        (MC / "protein198_psipred.fasta").read_bytes()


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
    horiz = modeller_script.run_secondary_structure_pred("protein198",
                                                         MODEL_SEQ)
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


def test_psipred_failure_is_fatal(modeller_script, tmp_path, monkeypatch):
    prefix, _, _ = _fake_psipred(tmp_path)
    (prefix / "bin" / "psipred").write_text("#!/bin/sh\nexit 3\n")
    monkeypatch.setenv("PATH", "{0}:{1}".format(prefix / "bin",
                                                os.environ["PATH"]))
    monkeypatch.delenv("PSIPRED_DATA", raising=False)
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match="psipred failed"):
        modeller_script.run_secondary_structure_pred("protein198", MODEL_SEQ)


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


def test_arguments(modeller_script, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    args = modeller_script.get_arguments(
        ["-f", "c.fasta", "-pd", "t.faa", "-pr", "pdb", "-q", "high",
         "-nb", "3", "-d", "x.horiz"])
    assert args.fasta == str(tmp_path / "c.fasta")
    assert args.pdb_dir == str(tmp_path / "pdb")
    assert args.psipred == str(tmp_path / "x.horiz")
    assert (args.quality, args.number_templates) == ("high", 3)
    for bad in (["-nb", "0"], ["-b", "10"], ["-q", "slow"]):
        with pytest.raises(SystemExit):
            modeller_script.get_arguments(
                ["-f", "c", "-pd", "t", "-pr", "p"] + bad)
