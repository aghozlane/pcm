"""Re-run of the pipeline candidate search (SEARCH_CANDIDATES): hmmsearch with
the family HMM + sensitive MMseqs2 with the reference sequences, union,
length filter, identity/similarity/coverage of each candidate with its
closest reference from the MMseqs2 check alignment (prefilter off).

The hmmsearch, MMseqs2 search and MMseqs2 check outputs of a real run (fos,
example proteome, pcm container) are pre-staged, so no tool is called; the
database is reduced to the hit sequences, in the order of the full proteome.
The expected files are the outputs of that real run."""
import shutil

from conftest import DATA, run_cli

SRC = DATA / "hfinder_cumulative_fos"


def _rerun(tmp_path):
    out = tmp_path / "fos_candidates"
    out.mkdir()
    (tmp_path / "tmp").mkdir()
    for name in ("hmmsearch_protein_homology.txt",
                 "mmseqs_protein_homology.txt", "mmseqs_check.tsv"):
        shutil.copy(SRC / name, out / name)
    r = run_cli("hfinder.py",
                ["-q", SRC / "ref.faa", "-qm", SRC / "fos.hmm",
                 "-d", SRC / "database.fasta", "-db", "targetDB",
                 "-tmp", "tmp", "-s", "hmmsearch", "mmseqs", "-e", "1E-5",
                 "-lmin", "105", "-lmax", "175",
                 "-b", "extract", "cumulative", "fastcheck",
                 "-r", "fos_candidates/", "-n", "1", "-t", "1"],
                tmp_path)
    assert r.returncode == 0, r.stderr
    return out


def test_cumulative_fastcheck_rerun(tmp_path):
    out = _rerun(tmp_path)
    for name in ("all_hit_length.tsv", "all_hit_properties.tsv",
                 "all_protein_homology.fasta"):
        assert (out / name).read_bytes() == \
            (SRC / "expected" / name).read_bytes(), name


def test_every_candidate_has_properties(tmp_path):
    # hits found by hmmsearch only (not by the MMseqs2 search) must get an
    # identity/coverage too: that is what the check alignment is for
    out = _rerun(tmp_path)
    cands = {l[1:].split()[0] for l in
             (out / "all_protein_homology.fasta").read_text().splitlines()
             if l.startswith(">")}
    props = {l.split("\t")[0] for l in
             (out / "all_hit_properties.tsv").read_text().splitlines()[1:]}
    mmseqs_hits = {l.split("\t")[1] for l in
                   (SRC / "mmseqs_protein_homology.txt").read_text().splitlines()}
    assert cands == props
    assert cands - mmseqs_hits, "the fixture should hold hmmsearch-only hits"


def test_check_properties_use_full_lengths(hfinder, tmp_path):
    # local alignment of 4 identical residues between a 10-aa reference and
    # a 8-aa candidate: identity over the shorter sequence, coverage over
    # the longer one
    check = tmp_path / "check.tsv"
    check.write_text("ref\tcand\tACDE\tACDE\t10\t8\n")
    assert hfinder.extract_check_properties(str(check)) == \
        [["ref", "cand", 8, 10, 50.0, 50.0, 40.0]]
