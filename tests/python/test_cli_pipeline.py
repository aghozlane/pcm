"""CLI regression tests of the four catalogue/matrix scripts against the
Python 2 reference outputs in data/expected/scripts/."""
from conftest import DATA, EXPECTED, run_cli


def _cmp(path, expected):
    assert path.read_bytes() == expected.read_bytes(), path


def _fasta_records(path):
    """Ordered (header -> sequence) records of a fasta file."""
    recs, order, cur = {}, [], None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            cur = line[1:]
            order.append(cur)
            recs[cur] = ""
        elif cur is not None and line.strip():
            recs[cur] += line
    return order, recs


def _cmp_fasta_bag(path, expected):
    # the Python 2 original wrote sequences in dict hash order; the port
    # writes them in catalogue order. The records must be identical, and
    # the ported order must follow the catalogue.
    got_order, got = _fasta_records(path)
    _, exp = _fasta_records(expected)
    assert got == exp, path
    cat_order, _ = _fasta_records(EXPECTED / "conv_name.fasta")
    assert got_order == [h for h in cat_order if h in got]


def test_convert_names(tmp_path):
    r = run_cli("convert_names.py",
                ["-i", DATA / "proteome_small.faa",
                 "-o", "conv_name.fasta",
                 "-a", "association.tsv"],
                tmp_path)
    assert r.returncode == 0, r.stderr
    _cmp(tmp_path / "conv_name.fasta", EXPECTED / "conv_name.fasta")
    _cmp(tmp_path / "association.tsv", EXPECTED / "association.tsv")


def test_grab_catalogue_sequence_list(tmp_path):
    r = run_cli("grab_catalogue_sequence.py",
                ["-l", "[protein3, protein1, protein9, protein3]",
                 "-d", EXPECTED / "conv_name.fasta",
                 "-o", "fam.fasta"],
                tmp_path)
    assert r.returncode == 0, r.stderr
    _cmp_fasta_bag(tmp_path / "fam.fasta", EXPECTED / "fam.fasta")


def test_grab_catalogue_sequence_not_in_database(tmp_path):
    r = run_cli("grab_catalogue_sequence.py",
                ["-l", "[protein3, protein1]",
                 "-n",
                 "-d", EXPECTED / "conv_name.fasta",
                 "-o", "not_fam.fasta"],
                tmp_path)
    assert r.returncode == 0, r.stderr
    _cmp_fasta_bag(tmp_path / "not_fam.fasta", EXPECTED / "not_fam.fasta")


def test_grab_catalogue_sequence_ids_file(tmp_path):
    # the mode used by pcm.nf EXTRACT_CANDIDATES (-i ids.txt)
    ids = tmp_path / "ids.txt"
    ids.write_text("protein3\nprotein1\nprotein9\n")
    r = run_cli("grab_catalogue_sequence.py",
                ["-i", ids, "-d", EXPECTED / "conv_name.fasta",
                 "-o", "fam.fasta"],
                tmp_path)
    assert r.returncode == 0, r.stderr
    _cmp_fasta_bag(tmp_path / "fam.fasta", EXPECTED / "fam.fasta")


def test_extract_sequence(tmp_path):
    fam = tmp_path / "fam.fasta"
    fam.write_bytes((EXPECTED / "fam.fasta").read_bytes())
    (tmp_path / "splitted").mkdir()
    r = run_cli("extract_sequence.py", ["fam.fasta", "splitted/"], tmp_path)
    assert r.returncode == 0, r.stderr
    for i in (1, 3, 9):
        _cmp(tmp_path / "splitted" / ("protein%d.fasta" % i),
             EXPECTED / "splitted" / ("protein%d.fasta" % i))


def test_compute_matrix(tmp_path):
    cm = DATA / "compute_matrix"
    r = run_cli("compute_matrix.py",
                ["-sr", cm / "candidates_by_ref.tsv",
                 "-sn", cm / "candidates_by_tneg.tsv",
                 "-ar", cm / "mammoth_by_ref.tsv", cm / "TMalign_by_ref.tsv",
                 "-an", cm / "mammoth_by_tneg.tsv", cm / "TMalign_by_tneg.tsv",
                 "-n", cm / "association.tsv",
                 "-o", "pcm_result.tsv"],
                tmp_path)
    assert r.returncode == 0, r.stderr
    _cmp(tmp_path / "pcm_result.tsv", EXPECTED / "pcm_result.tsv")
