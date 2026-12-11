"""End-to-end re-runs of the hfinder fast path (mmseqs + fastcheck), exactly
as pcm.nf SEARCH_CANDIDATES invokes it. The Python 2 MMseqs2 output is
pre-staged so the tool itself is not needed; every parsing, filtering and
writing step of hfinder.py runs and is compared against the byte-level
outputs of the original Python 2 run.

Ordering note: Python 2 iterated dicts/sets in hash order, so the row order
of the *unselected* hits in *_hit_length.tsv and of the blocks in
*_hit_properties.tsv was non-deterministic in the original. The Python 3
port is deterministic (insertion order, sorted unselected rows). Those
outputs are therefore compared row-set-wise, while the selected rows
(which follow the sorted hit list) and the FASTA/hconfig outputs are
compared byte-wise.
"""
import shutil

from conftest import (DATA, FOS_HITS, hit_length_rows, run_cli, tsv_lines)


def _rerun(tmp_path, fam, lmin, lmax):
    src = DATA / f"hfinder_fast_{fam}"
    out = tmp_path / f"{fam}_out"
    tmpdir = tmp_path / "tmp"
    out.mkdir()
    tmpdir.mkdir()
    shutil.copy(DATA / "hfinder" / "database.fasta", tmp_path / "database.fasta")
    shutil.copy(src / "ref.faa", tmp_path / "ref.faa")
    # pre-staged MMseqs2 output of the Python 2 run
    shutil.copy(src / "mmseqs_protein_homology.txt",
                out / "mmseqs_protein_homology.txt")
    r = run_cli("hfinder.py",
                ["-q", "ref.faa", "-d", "database.fasta", "-db", "targetDB",
                 "-tmp", "tmp", "-s", "mmseqs", "-e", "1E-5",
                 "-lmin", lmin, "-lmax", lmax,
                 "-b", "extract", "fastcheck",
                 "-r", out.name + "/", "-n", "1", "-t", "4"],
                tmp_path)
    assert r.returncode == 0, r.stderr
    return src, out


def _first_appearance(src):
    seen = []
    for line in (src / "mmseqs_protein_homology.txt").read_text().splitlines():
        if line.strip():
            target = line.split("\t")[1]
            if target not in seen:
                seen.append(target)
    return seen


def test_fos_fast_rerun(tmp_path):
    src, out = _rerun(tmp_path, "fos", 105, 175)
    # deterministic outputs, byte-identical to the Python 2 run
    assert (out / "mmseqs_protein_homology.fasta").read_bytes() == \
        (src / "expected" / "mmseqs_protein_homology.fasta").read_bytes()
    assert (out / "hconfig.cfg").read_bytes() == \
        (src / "expected" / "hconfig.cfg").read_bytes()
    # hit length: header and selected rows identical (same order),
    # unselected rows identical as a set
    got, exp = tsv_lines(out / "mmseqs_hit_length.tsv"), \
        tsv_lines(src / "expected" / "mmseqs_hit_length.tsv")
    assert got[0] == exp[0] == ("Hit", "Length", "Selected")
    gsel, gnos = hit_length_rows(out / "mmseqs_hit_length.tsv")
    esel, enos = hit_length_rows(src / "expected" / "mmseqs_hit_length.tsv")
    assert gsel == esel
    assert [r[0] for r in gsel] == ["protein%d" % i for i in
                                    (192, 196, 198, 199, 200, 201, 202)]
    assert sorted(gnos) == sorted(enos)
    # Python 3 sorts the unselected rows (Python 2 emitted them in
    # non-deterministic set order)
    assert [r[0] for r in gnos] == sorted(r[0] for r in gnos)
    # hit properties: same rows; Python 3 blocks follow the insertion
    # order of the MMseqs2 output (first appearance of each target)
    gotp, expp = tsv_lines(out / "mmseqs_hit_properties.tsv"), \
        tsv_lines(src / "expected" / "mmseqs_hit_properties.tsv")
    assert gotp[0] == expp[0]
    assert sorted(gotp[1:]) == sorted(expp[1:])
    assert len(gotp[1:]) == len(FOS_HITS)
    assert [r[0] for r in gotp[1:]] == _first_appearance(src)


def test_qnr_fast_rerun(tmp_path):
    src, out = _rerun(tmp_path, "qnr", 164, 274)
    assert (out / "mmseqs_protein_homology.fasta").read_bytes() == \
        (src / "expected" / "mmseqs_protein_homology.fasta").read_bytes()
    assert (out / "hconfig.cfg").read_bytes() == \
        (src / "expected" / "hconfig.cfg").read_bytes()
    # all three hits are selected, so the whole file is deterministic
    assert (out / "mmseqs_hit_length.tsv").read_bytes() == \
        (src / "expected" / "mmseqs_hit_length.tsv").read_bytes()
    gotp, expp = tsv_lines(out / "mmseqs_hit_properties.tsv"), \
        tsv_lines(src / "expected" / "mmseqs_hit_properties.tsv")
    assert gotp[0] == expp[0]
    assert sorted(gotp[1:]) == sorted(expp[1:])
    assert [r[0] for r in gotp[1:]] == _first_appearance(src)
