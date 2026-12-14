# PCM Python 3 — test suite

The scripts in `bin/` were ported from Python 2 to Python 3, then reduced to
what the pipeline runs. These tests compare them with **genuine reference
outputs**: files of the Python 2 run captured in the legacy container
(Modeller 9.23, MMseqs2, BLAST, HMMER, TM-align) and intermediate files of
real runs of the previous Python 3 version, so they run on a plain developer
host without any of the external bioinformatics tools.

## Running

```
python -m pytest tests/python -v
```

The interpreter needs `pytest` only (Python >= 3.8): the pipeline scripts use
the standard library (and Modeller, which the tests do not need). The tests
never call the external binaries (tool outputs are pre-staged fixtures, or
small stand-in scripts).

## What is covered on the host

| file | covers |
|---|---|
| `test_cli_pipeline.py` | `convert_names` (plain and gzipped input; last association row unquoted like the others, unlike py2), `grab_catalogue_sequence` (`-l`, `-i`, `-n`), `extract_sequence` CLIs vs the py2 byte-level outputs; `compute_matrix` (Modeller + TM-align columns only since the pipeline was slimmed) vs the py2 matrix restricted to these columns |
| `test_hfinder.py` | `hfinder.py` (rewritten: hmmsearch + MMseqs2 union only): re-run on the tool outputs of a real container run (fos, example proteome) vs that run's outputs; every candidate, including the hmmsearch-only ones, gets its identity/coverage; MMseqs2 hits given with `-hits` give the same outputs; hit parsers, length filter, FASTA extraction and identity/similarity/coverage on the py2 ground truth |
| `test_search_references.py` | `search_references.py` (one MMseqs2 search for all the families): family names, prefixed queries (reference files without a final newline), split of the hits; with `mmseqs` on the PATH, the split hits equal those of one search per family |
| `test_modeller.py` | `modeller_script.py` (reduced to the pipeline path): template choice on a real blastp output, alignment input (candidate + template sequences from the PDB files) byte-identical to the py2 run and to the previous version (3 templates), PIR alignment, Modeller summary, PSIPRED input/commands/parsing/restraint clusters, arguments |
| `test_pdbrmsd.py` | `PDBRMSD.py` (reduced to TM-align): parsing of real TM-align outputs (PCM 1 binary and bioconda 20240303 layouts), best template choice and ties, CLI with a TM-align stand-in |

`data/modelling/templates/` holds the CA atoms of the first chain of the
template structures (plus the first atom of the next chain), which give the
same sequences as the full files.

## Known intentional differences vs the Python 2 original

1. **Row order of non-deterministic py2 structures**: py2 iterated
   dicts/sets in hash order, so row orders were not stable. The port is
   deterministic (sorted rows; ties between equally close references, or
   between templates with the same TM-score, broken by name).
2. **Intermediate file names** of `modeller_script.py` no longer carry the
   process id (`alignment.pir`, `modeller_summary.csv`, ...).

## Validated on real runs (tools not available on the host)

The reduced `modeller_script.py` / `PDBRMSD.py` were compared with the
previous version on a real run (`-profile conda`, test proteome, the 22
families, 6 models, 3 templates: 7 candidates of 7 families): identical
blastp outputs, alignments, PSIPRED files, 84 models (except the date line),
Modeller summaries, TM-align matrices and predictions. The TM-align parser
gave the same values as the PCM 1 one on 300 random template pairs.

`gen_expected_py2.py` regenerates the `data/expected/scripts/` reference
outputs inside the legacy image if the fixtures ever change.
