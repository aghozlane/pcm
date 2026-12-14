"""search_references.py: one MMseqs2 search for several families, hits
split per family. The integration test (skipped without mmseqs) checks
that the split hits are those of one search per family."""
import shutil

import pytest

from conftest import DATA, run_cli

SRC = DATA / "hfinder_fos"


def _records(path):
    recs, cur = [], None
    for line in path.read_text().splitlines(keepends=True):
        if line.startswith(">"):
            cur = [line]
            recs.append(cur)
        else:
            cur.append(line)
    return ["".join(r) for r in recs]


def _two_families(tmp_path):
    # the fos references split in two "families"
    recs = _records(SRC / "ref.faa")
    half = len(recs) // 2
    (tmp_path / "fosa_ref.faa").write_text("".join(recs[:half]))
    (tmp_path / "fos_b_ref.faa").write_text("".join(recs[half:]))
    return [tmp_path / "fosa_ref.faa", tmp_path / "fos_b_ref.faa"]


def test_family_of(search_references):
    assert search_references.family_of("db/aac3_1/aac3_1_ref.faa") == "aac3_1"
    for bad in ("fos.faa", "_ref.faa", "a__b_ref.faa"):
        with pytest.raises(SystemExit):
            search_references.family_of(bad)


def test_write_queries_prefixes_the_names(search_references, tmp_path):
    refs = _two_families(tmp_path)
    out = tmp_path / "queries.faa"
    assert search_references.write_queries([str(r) for r in refs], str(out)) \
        == ["fosa", "fos_b"]
    names = [l[1:].split()[0] for l in out.read_text().splitlines()
             if l.startswith(">")]
    assert len(names) == len(_records(SRC / "ref.faa"))
    assert all(n.startswith(("fosa__", "fos_b__")) for n in names)
    with pytest.raises(SystemExit):
        search_references.write_queries([str(refs[0]), str(refs[0])], str(out))


def test_write_queries_file_without_final_newline(search_references,
                                                 tmp_path):
    # blab3, dfra and fos _ref.faa of the database end without a newline:
    # the next family's first header must not be glued to the last sequence
    (tmp_path / "a_ref.faa").write_text(">r1\nACDE\n>r2\nFGHI")
    (tmp_path / "b_ref.faa").write_text(">r3\r\nKLMN\r\n")
    out = tmp_path / "queries.faa"
    search_references.write_queries([str(tmp_path / "a_ref.faa"),
                                     str(tmp_path / "b_ref.faa")], str(out))
    assert out.read_text() == \
        ">a__r1\nACDE\n>a__r2\nFGHI\n>b__r3\nKLMN\n"


def test_split_hits(search_references, tmp_path):
    result = tmp_path / "all.tsv"
    result.write_text("fosa__r1\tprotein1\tAC\tAC\n"
                      "fos_b__r2\tprotein2\tAD\tAD\n"
                      "fosa__r3\tprotein3\tAE\tAE\n")
    search_references.split_hits(str(result), ["fosa", "fos_b", "qnr"],
                                 str(tmp_path / "hits"))
    hits = tmp_path / "hits"
    assert (hits / "fosa_mmseqs.tsv").read_text() == \
        "r1\tprotein1\tAC\tAC\nr3\tprotein3\tAE\tAE\n"
    assert (hits / "fos_b_mmseqs.tsv").read_text() == "r2\tprotein2\tAD\tAD\n"
    assert (hits / "qnr_mmseqs.tsv").read_text() == ""


@pytest.mark.skipif(shutil.which("mmseqs") is None, reason="mmseqs not found")
def test_same_hits_as_one_search_per_family(search_references, hfinder,
                                            tmp_path):
    refs = _two_families(tmp_path)
    db = str(SRC / "database.fasta")
    r = run_cli("search_references.py",
                ["-d", db, "-r"] + refs + ["-e", "1e-3", "-o", "hits", "-t", "1"],
                tmp_path)
    assert r.returncode == 0, r.stderr
    assert sorted(p.name for p in (tmp_path / "hits").iterdir()) == \
        ["fos_b_mmseqs.tsv", "fosa_mmseqs.tsv"]
    for ref in refs:
        family = ref.name[:-len("_ref.faa")]
        alone = tmp_path / (family + "_alone.tsv")
        hfinder.mmseqs_search(str(ref), db, 1e-3, 1, str(tmp_path / "tmp"),
                              str(alone))
        split = (tmp_path / "hits" / (family + "_mmseqs.tsv")).read_text()
        # same hits and alignments; the line order follows MMseqs2's query
        # order, which differs (hfinder only keeps the set of targets)
        assert sorted(split.splitlines()) == \
            sorted(alone.read_text().splitlines()), family
        assert split, "each half of the fos references should hit"
