"""Re-run of the cumulative hfinder path (blastp + hmmsearch + ssearch)
with the Python 2 tool outputs pre-staged, plus a byte-level round-trip of
the Python 2 *_hit_properties.tsv format through write_check_data.

The final "check" step of the full pipeline invocation (blastp/hmmsearch/
ssearch + cumulative + check) aligns every candidate with clustalo and
computes identity/similarity/coverage with the real binaries; that part is
deferred to the container (see test_hfinder_units for the pure parsing
functions it relies on).
"""
import shutil

from conftest import DATA, hit_length_rows, run_cli, tsv_lines


def test_cumulative_rerun_without_check(tmp_path):
    src = DATA / "hfinder_slow_fos"
    out = tmp_path / "slow_out"
    tmpdir = tmp_path / "tmp"
    out.mkdir()
    tmpdir.mkdir()
    shutil.copy(DATA / "hfinder" / "database.fasta", tmp_path / "database.fasta")
    (tmp_path / "ref.faa").write_text(">FosA_ref\nAAAAAAAAAA\n")
    for soft in ("blastp", "hmmsearch", "ssearch"):
        shutil.copy(src / f"{soft}_protein_homology.txt",
                    out / f"{soft}_protein_homology.txt")
    r = run_cli("hfinder.py",
                ["-q", "ref.faa", "-d", "database.fasta",
                 "-s", "blastp", "hmmsearch", "ssearch", "-e", "1E-5",
                 "-lmin", "105", "-lmax", "175",
                 "-b", "extract", "cumulative",
                 "-r", out.name + "/", "-n", "1", "-t", "4"],
                tmp_path)
    assert r.returncode == 0, r.stderr
    # union of the three tools, length-filtered, byte-identical extraction
    assert (out / "all_protein_homology.fasta").read_bytes() == \
        (src / "expected" / "all_protein_homology.fasta").read_bytes()
    assert (out / "hconfig.cfg").read_bytes() == \
        (src / "expected" / "hconfig.cfg").read_bytes()
    gsel, gnos = hit_length_rows(out / "all_hit_length.tsv")
    esel, enos = hit_length_rows(src / "expected" / "all_hit_length.tsv")
    assert gsel == esel
    assert sorted(gnos) == sorted(enos)


def test_write_check_data_roundtrip(tmp_path, hfinder):
    """write_check_data must reproduce the Python 2 byte format of
    *_hit_properties.tsv (CRLF rows, header, nbest truncation, per-reference
    identity+coverage ordering). The rows come from the Python 2 run; they
    are fed back in as floats the same way estimate_parameters produces
    them, keeping the original row order."""
    src = DATA / "hfinder_slow_fos"
    exp = src / "expected" / "all_hit_properties.tsv"
    rows = tsv_lines(exp)[1:]
    result_dict = {}
    for row in rows:
        # [Reference, Query, Query_length, Reference_length, Id, Sim, Cov]
        result_dict.setdefault(row[0], []).append(
            [row[1], int(row[2]), int(row[3]),
             float(row[4]), float(row[5]), float(row[6])])
    hfinder.write_check_data(str(tmp_path) + "/", result_dict, "all", 1)
    assert (tmp_path / "all_hit_properties.tsv").read_bytes() == \
        exp.read_bytes()
