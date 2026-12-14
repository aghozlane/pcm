"""Unit tests of the hfinder parsing and filtering functions on captured
fixtures (MMseqs2/BLASTP/HMMER outputs of the legacy Python 2 run)."""
import os

import pytest

from conftest import DATA, FOS_HITS, hit_length_rows, tsv_lines

HIT_LENGTHS = {"protein192": 129, "protein196": 123, "protein198": 139,
               "protein199": 139, "protein200": 135, "protein201": 141,
               "protein202": 126, "protein191": 177, "protein195": 80,
               "protein102": 182}
SELECTED_FOS = ["protein%d" % i for i in (192, 196, 198, 199, 200, 201, 202)]
NOT_SELECTED_FOS = ["protein102", "protein191", "protein195"]


def test_extract_homology_mmseqs(hfinder):
    got = hfinder.extract_homology(str(DATA / "mmseqs_fos.m8"), "mmseqs")
    assert len(got) == 264
    assert got[0] == "protein199"
    assert sorted(set(got)) == FOS_HITS


def test_extract_homology_blastp(hfinder):
    got = hfinder.extract_homology(str(DATA / "blastp_fos.m8"), "blastp")
    assert len(got) == 243
    assert got[0] == "protein199"
    assert sorted(set(got)) == FOS_HITS


def test_extract_homology_hmmsearch(hfinder):
    got = hfinder.extract_homology(str(DATA / "hmmsearch_fos.tblout"),
                                   "hmmsearch")
    assert len(got) == 10
    assert got[0] == "protein191"
    assert sorted(set(got)) == FOS_HITS


def test_extract_unique(hfinder):
    assert hfinder.get_unique(["b", "a", "b", "c", "a"]) == ["b", "a", "c"]


def test_get_element(hfinder):
    data = ["a", "b", "c"]
    assert hfinder.get_element(data, "b") is True
    assert hfinder.get_element(data, "z") is False


def test_extract_sequence_properties(hfinder):
    res = hfinder.extract_sequence_properties(
        str(DATA / "mmseqs_fos.m8"))
    assert len(res) == 264
    # the best (FosA_KLEPNE_ABY74375_1, protein199) pair must carry the
    # values of the Python 2 hit_properties ground truth
    pair = [r for r in res if r[0] == "FosA_KLEPNE_ABY74375_1"
            and r[1] == "protein199"]
    best = max(pair, key=lambda x: x[4] + x[6])
    assert best == ["FosA_KLEPNE_ABY74375_1", "protein199",
                    139, 139, 97.84, 98.56, 100.0]


def test_order_dict(hfinder):
    stat = [["q1", "d1", 1, 1, 90.0, 90.0, 90.0],
            ["q2", "d1", 1, 1, 50.0, 50.0, 50.0],
            ["q1", "d2", 1, 1, 10.0, 10.0, 10.0]]
    assert hfinder.order_dict(stat) == {
        "d1": [["q1", 1, 1, 90.0, 90.0, 90.0],
               ["q2", 1, 1, 50.0, 50.0, 50.0]],
        "d2": [["q1", 1, 1, 10.0, 10.0, 10.0]]}


def test_get_sequence_length(hfinder):
    lengths = hfinder.get_sequence_length(
        str(DATA / "hfinder" / "database.fasta"), FOS_HITS)
    assert lengths == HIT_LENGTHS


def test_filter_sequence_length(hfinder, tmp_path):
    res = str(tmp_path) + "/"
    selected = hfinder.filter_sequence_length(res,
                                              str(DATA / "hfinder"
                                                  / "database.fasta"),
                                              FOS_HITS, 105, 175, "mmseqs")
    assert selected == SELECTED_FOS
    got = tsv_lines(tmp_path / "mmseqs_hit_length.tsv")
    assert got[0] == ("Hit", "Length", "Selected")
    sel, nos = hit_length_rows(tmp_path / "mmseqs_hit_length.tsv")
    assert [r[0] for r in sel] == SELECTED_FOS
    assert [r[0] for r in nos] == NOT_SELECTED_FOS
    assert dict((r[0], r[1]) for r in got[1:]) == \
        {k: str(v) for k, v in HIT_LENGTHS.items()}


def test_register_fasta(hfinder, tmp_path):
    out = tmp_path / "hits.fasta"
    hfinder.register_fasta(str(tmp_path) + "/",
                           str(DATA / "hfinder" / "database.fasta"),
                           SELECTED_FOS, str(out))
    expected = (DATA / "hfinder_fast_fos" / "expected"
                / "mmseqs_protein_homology.fasta")
    assert out.read_bytes() == expected.read_bytes()


def test_estimate_parameters(hfinder):
    assert hfinder.estimate_parameters("q", "d", "ACDE", "ACDE") == \
        ["q", "d", 4, 4, 100.0, 100.0, 100.0]
    # I/M is a similar pair, A/A identical
    assert hfinder.estimate_parameters("q", "d", "MA", "IA") == \
        ["q", "d", 2, 2, 50.0, 100.0, 100.0]
    # gap in the template: C/E is dissimilar -> 1 identical, 2 aligned
    assert hfinder.estimate_parameters("q", "d", "A--C", "ACCE") == \
        ["q", "d", 2, 4, 50.0, 50.0, 50.0]
    # S/A is a similar pair, coverage over the longest sequence
    assert hfinder.estimate_parameters("q", "d", "A-S", "ASA") == \
        ["q", "d", 2, 3, 50.0, 100.0, 66.67]


def test_round_half_up_matches_python2(hfinder):
    # Python 2 round() uses round-half-away-from-zero on the exact binary
    # value; Python 3 round() is banker's rounding.
    assert hfinder.round_half_up(0.125, 2) == 0.13     # py3 round: 0.12
    assert hfinder.round_half_up(-0.125, 2) == -0.13
    assert hfinder.round_half_up(2.5, 0) == 3.0        # py3 round: 2.0
    assert hfinder.round_half_up(0.375, 2) == 0.38
    # 1.005 is 1.00499999... in binary: both py2 and the port give 1.0
    assert hfinder.round_half_up(1.005, 2) == 1.0


def test_inconfig_fresh_write_matches_python2_bytes(hfinder, tmp_path):
    # Python 2 hconfig.cfg, except two intentional changes of the port: the
    # mmseqs search is run in sensitive mode with the requested e-value
    # (-s 7.5 --max-seqs 10000 -e %e_value, the py2 template ignored -e), and
    # the mmseqs_check template (identity/coverage with the references).
    res = tmp_path / "res"
    res.mkdir()
    conf = hfinder.Inconfig(None, str(res) + os.sep)
    assert (res / "hconfig.cfg").read_bytes() == \
        (DATA / "hfinder_fast_fos" / "expected" / "hconfig.cfg").read_bytes()
    assert conf.hdict["mmseqs"].startswith("%path_softmmseqs easy-search")
    assert conf.hdict["clustalo"].startswith("%path_softclustalo")


def test_inconfig_reads_python2_file(hfinder, tmp_path):
    import shutil as _sh
    _sh.copy(str(DATA / "hfinder_fast_fos" / "expected" / "hconfig.cfg"),
             str(tmp_path / "hconfig.cfg"))
    conf = hfinder.Inconfig(str(tmp_path / "hconfig.cfg"), None)
    assert conf.hdict["blastp"].startswith("%path_softblastp")


def test_replace_motif(hfinder, capsys):
    cmd = ("%path_softmmseqs easy-search %query %database %output %temporary "
           "--threads %proc --search-type 1 "
           "--format-output query,target,taln,qaln -s 7")
    out = hfinder.replace_motif(cmd, "/opt/", "q.faa", "d.faa", None,
                                "out.txt", 4, 1e-05, "tmp/")
    assert out == ("/opt/mmseqs easy-search q.faa d.faa out.txt tmp/ "
                   "--threads 4 --search-type 1 "
                   "--format-output query,target,taln,qaln -s 7")


def test_extract_path_and_empty(hfinder, capsys):
    assert hfinder.extract_path("mmseqs", ["/a/", "/b/"], 1) == "/b/"
    assert hfinder.extract_path("mmseqs", [], 0) == ""
    assert hfinder.path_empty("mmseqs", None, 0) == ""


def test_check_parameters(hfinder):
    d = {"p1": [["r", 100, 100, 60.0, 70.0, 90.0]]}
    assert hfinder.check_parameters(d, "p1", None, None, None, None,
                                    None, None) is True
    assert hfinder.check_parameters(d, "missing", 0.0, 100.0, 0.0, 100.0,
                                    0.0, 100.0) is False
    assert hfinder.check_parameters(d, "p1", 55, None, None, None, None,
                                    None) is True
    assert hfinder.check_parameters(d, "p1", 65, None, None, None, None,
                                    None) is False
    # identity maximum: the hit has identity 60
    assert hfinder.check_parameters(d, "p1", None, 55, None, None, None,
                                    None) is False
    assert hfinder.check_parameters(d, "p1", None, 65, None, None, None,
                                    None) is True
    assert hfinder.check_parameters(d, "p1", None, None, 65, None, None,
                                    None) is True
    assert hfinder.check_parameters(d, "p1", None, None, None, 65, None,
                                    None) is False
    # the coverage filter is applied independently of the identity filter
    # (in Python 2 covmin/covmax were only applied when idmin/idmax were set)
    assert hfinder.check_parameters(d, "p1", None, None, None, None, 95,
                                    None) is False
    assert hfinder.check_parameters(d, "p1", None, None, None, None, 50,
                                    None) is True


def test_write_check_data(hfinder, tmp_path):
    result_dict = {
        "d1": [["q1", 100, 100, 90.0, 90.0, 90.0],
               ["q2", 100, 100, 50.0, 50.0, 50.0]],
        "d2": [["q3", 100, 100, 10.0, 10.0, 10.0]],
    }
    hfinder.write_check_data(str(tmp_path) + "/", result_dict, "all", 1)
    rows = tsv_lines(tmp_path / "all_hit_properties.tsv")
    assert rows[0] == ("Reference", "Query", "Query_length",
                       "Reference_length", "Identity", "Similarity",
                       "Coverage")
    # the csv writer emits strings
    assert rows[1] == ("d1", "q1", "100", "100", "90.0", "90.0", "90.0")
    assert rows[2] == ("d2", "q3", "100", "100", "10.0", "10.0", "10.0")
    # without nbest truncation all rows are written
    hfinder.write_check_data(str(tmp_path) + "/", result_dict,
                             "all_no_nbest", 0)
    rows = tsv_lines(tmp_path / "all_no_nbest_hit_properties.tsv")
    assert len(rows) == 4
    # with a selection flag, unselected references get a 0 column
    hfinder.write_check_data(str(tmp_path) + "/", result_dict,
                             "all_sel", 0, ["d1"])
    rows = tsv_lines(tmp_path / "all_sel_hit_properties.tsv")
    assert rows[0][-1] == "Selected"
    assert all(r[-1] == "1" for r in rows[1:3])
    assert rows[3][-1] == "0"


def test_create_fasta_and_extract_data(hfinder, tmp_path):
    pair = ["A", "seqA", "B", "seqB", "cmd",
            str(tmp_path / "pair.fasta"), str(tmp_path / "aln.fasta")]
    hfinder.create_fasta(pair)
    assert (tmp_path / "pair.fasta").read_text() == ">A\nseqA\n>B\nseqB\n"
    (tmp_path / "aln.fasta").write_text(">A\nACDE\n>B\nACDE\n")
    assert hfinder.extract_data(str(tmp_path / "aln.fasta")) == \
        {"A": "ACDE", "B": "ACDE"}
    (tmp_path / "bad.fasta").write_text(">A\nACDE\n>B\nAC\n")
    with pytest.raises(SystemExit):
        hfinder.extract_data(str(tmp_path / "bad.fasta"))


def test_run_command_nonzero_not_fatal(hfinder, capsys):
    assert hfinder.run_command("echo ok") == 0
    assert hfinder.run_command("false") == 1
    assert "returned 1" in capsys.readouterr().err
