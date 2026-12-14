"""hfinder.py: candidate search of one family (hmmsearch + MMseqs2 union,
length filter, identity/coverage with the closest reference).

test_rerun_matches_real_run re-runs the script on the tool outputs of a real
container run (fos, example proteome) pre-staged in data/hfinder_fos, so no
tool is called, and compares with the outputs of that run (written by the
former hfinder implementation; the properties rows are sorted by candidate,
ties between references broken by name, to be deterministic). The unit tests
use the outputs captured in the legacy container (Python 2 ground truth)."""
import shutil

import pytest

from conftest import DATA, FOS_HITS, hit_length_rows, run_cli, tsv_lines

SRC = DATA / "hfinder_fos"
HIT_LENGTHS = {"protein192": 129, "protein196": 123, "protein198": 139,
               "protein199": 139, "protein200": 135, "protein201": 141,
               "protein202": 126, "protein191": 177, "protein195": 80,
               "protein102": 182}
SELECTED_FOS = ["protein%d" % i for i in (192, 196, 198, 199, 200, 201, 202)]
NOT_SELECTED_FOS = ["protein102", "protein191", "protein195"]


def _rerun(tmp_path, hits_option=False):
    out = tmp_path / "fos_candidates"
    out.mkdir()
    names = ["fos_candidates_hmmsearch.tbl", "fos_candidates_check.tsv"]
    extra = []
    if hits_option:
        # MMseqs2 hits given by the pipeline (search_references.py)
        shutil.copy(SRC / "fos_candidates_mmseqs.tsv", tmp_path / "fos_mmseqs.tsv")
        extra = ["-hits", "fos_mmseqs.tsv"]
    else:
        names.append("fos_candidates_mmseqs.tsv")
    for name in names:
        shutil.copy(SRC / name, out / name)
    r = run_cli("hfinder.py",
                ["-q", SRC / "ref.faa", "-m", SRC / "fos.hmm",
                 "-d", SRC / "database.fasta",
                 "-e", "1E-5", "-lmin", "105", "-lmax", "175",
                 "-o", "fos_candidates/fos_candidates", "-t", "1"] + extra,
                tmp_path)
    assert r.returncode == 0, r.stderr
    return out


def test_rerun_matches_real_run(tmp_path):
    out = _rerun(tmp_path)
    for name in ("fos_candidates.fasta", "fos_candidates_hit_length.tsv",
                 "fos_candidates_hit_properties.tsv"):
        assert (out / name).read_bytes() == \
            (SRC / "expected" / name).read_bytes(), name


def test_hits_option_gives_the_same_candidates(tmp_path):
    out = _rerun(tmp_path, hits_option=True)
    assert not (out / "fos_candidates_mmseqs.tsv").exists()
    for name in ("fos_candidates.fasta", "fos_candidates_hit_length.tsv",
                 "fos_candidates_hit_properties.tsv"):
        assert (out / name).read_bytes() == \
            (SRC / "expected" / name).read_bytes(), name


def test_every_candidate_has_properties(tmp_path):
    # hits found by hmmsearch only must get an identity/coverage too
    out = _rerun(tmp_path)
    cands = {l[1:].split()[0] for l in
             (out / "fos_candidates.fasta").read_text().splitlines()
             if l.startswith(">")}
    props = {l.split("\t")[0] for l in
             (out / "fos_candidates_hit_properties.tsv").read_text()
             .splitlines()[1:]}
    mmseqs = {l.split("\t")[1] for l in
              (SRC / "fos_candidates_mmseqs.tsv").read_text().splitlines()}
    assert cands == props
    assert cands - mmseqs, "the fixture should hold hmmsearch-only hits"


def test_hits_parsers(hfinder):
    assert sorted(set(hfinder.mmseqs_hits(str(DATA / "mmseqs_fos.m8")))) \
        == FOS_HITS
    hmm = hfinder.hmmsearch_hits(str(DATA / "hmmsearch_fos.tblout"))
    assert len(hmm) == 10 and hmm[0] == "protein191"
    assert sorted(set(hmm)) == FOS_HITS


def test_sequence_lengths_and_filter(hfinder, tmp_path):
    db = str(DATA / "hfinder" / "database.fasta")
    lengths = hfinder.sequence_lengths(db, FOS_HITS)
    assert lengths == HIT_LENGTHS
    selected = hfinder.filter_length(FOS_HITS, lengths, 105, 175)
    assert selected == SELECTED_FOS
    out = tmp_path / "hit_length.tsv"
    hfinder.write_hit_length(selected, FOS_HITS, lengths, str(out))
    assert tsv_lines(out)[0] == ("Hit", "Length", "Selected")
    sel, nos = hit_length_rows(out)
    assert [r[0] for r in sel] == SELECTED_FOS
    assert [r[0] for r in nos] == NOT_SELECTED_FOS
    with pytest.raises(SystemExit):
        hfinder.sequence_lengths(db, ["absent"])


def test_write_fasta(hfinder, tmp_path):
    # same records, in database order, as the Python 2 extraction
    out = tmp_path / "hits.fasta"
    hfinder.write_fasta(str(DATA / "hfinder" / "database.fasta"),
                        SELECTED_FOS, str(out))
    assert out.read_bytes() == \
        (DATA / "hfinder" / "expected_fos_hits.fasta").read_bytes()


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
    # local alignment with full lengths: identity over the shorter sequence,
    # coverage over the longer one
    assert hfinder.estimate_parameters("q", "d", "ACDE", "ACDE", 8, 10) == \
        ["q", "d", 8, 10, 50.0, 50.0, 40.0]


def test_py2_properties_of_the_best_pair(hfinder):
    # the (FosA_KLEPNE_ABY74375_1, protein199) MMseqs2 alignment gives the
    # values of the Python 2 hit_properties ground truth
    rows = [l.split("\t") for l in
            (DATA / "mmseqs_fos.m8").read_text().splitlines()]
    pair = [hfinder.estimate_parameters(*r[:4]) for r in rows
            if r[0] == "FosA_KLEPNE_ABY74375_1" and r[1] == "protein199"]
    assert max(pair, key=lambda x: x[4] + x[6]) == \
        ["FosA_KLEPNE_ABY74375_1", "protein199", 139, 139, 97.84, 98.56, 100.0]


def test_check_properties_and_closest_reference(hfinder, tmp_path):
    check = tmp_path / "check.tsv"
    check.write_text("ref1\tcand\tACDE\tACDE\t10\t8\n"
                     "refB\tcand\tACDEFG\tACDEFG\t6\t8\n"
                     "refA\tcand\tACDEFG\tACDEFG\t6\t8\n"
                     "ref1\tother\tACDE\tACDE\t4\t4\n")
    props = hfinder.check_properties(str(check))
    assert props[0] == ["ref1", "cand", 8, 10, 50.0, 50.0, 40.0]
    out = tmp_path / "props.tsv"
    hfinder.write_properties(props, ["cand", "missing", "other"], str(out))
    rows = tsv_lines(out)
    assert rows[0] == ("Reference", "Query", "Query_length",
                       "Reference_length", "Identity", "Similarity",
                       "Coverage")
    # best identity + coverage, tie broken by reference name
    assert rows[1] == ("cand", "refA", "8", "6", "100.0", "100.0", "75.0")
    assert rows[2][:2] == ("other", "ref1")
    assert len(rows) == 3


def test_round_half_up_matches_python2(hfinder):
    assert hfinder.round_half_up(0.125, 2) == 0.13     # py3 round: 0.12
    assert hfinder.round_half_up(-0.125, 2) == -0.13
    assert hfinder.round_half_up(2.5, 0) == 3.0        # py3 round: 2.0
    assert hfinder.round_half_up(1.005, 2) == 1.0


def test_tool_failure_is_fatal(hfinder, tmp_path):
    with pytest.raises(SystemExit):
        hfinder.run(["false"], str(tmp_path / "never_written"))
