# PCM Python 3 port — test suite

The scripts in `bin/` were ported from Python 2 to Python 3. These tests
verify the port against **genuine Python 2 reference outputs** captured in
the legacy container (Modeller 9.23, MMseqs2, BLAST, HMMER, TM-align,
MAMMOTH, ProQ, mypmfs, PROSA), so they run on a plain developer host
without any of the external bioinformatics tools.

## Running

```
python -m pytest tests/python -v
```

The interpreter needs: `pytest`, `numpy`, `pandas`, `matplotlib`,
`requests` (Python >= 3.8). No other dependency is required; the tests
never call the external binaries (tool outputs are pre-staged fixtures,
and the few code paths that POST to web services are stubbed).

## What is covered on the host

| file | covers |
|---|---|
| `test_cli_pipeline.py` | `convert_names`, `grab_catalogue_sequence` (`-l`, `-i`, `-n`), `extract_sequence` CLIs vs the py2 byte-level outputs; `compute_matrix` (Modeller + TM-align columns only since the pipeline was slimmed) vs the py2 matrix restricted to these columns |
| `test_hfinder.py` | `hfinder.py` (rewritten: hmmsearch + MMseqs2 union only): re-run on the tool outputs of a real container run (fos, example proteome) vs that run's outputs; every candidate, including the hmmsearch-only ones, gets its identity/coverage; hit parsers, length filter, FASTA extraction and identity/similarity/coverage on the py2 ground truth |
| `test_pdbrmsd_units.py` | TM-align / MAMMOTH output parsing on real 1LQK-1NPB files, command building, PDB position extraction, report writer, config |
| `test_modeller_units.py` | modeller_script parsing: summary, psipred horiz + clustering, PDB sequence extraction, ProQ / mypmfs / PROSA result parsing, config read (py2 file) and write, PDB download URL, template identification parsing |
| `test_modeller_cli.py` | the modeller_script check CLIs (ProSA / ProQ / MyPMFs; kept in the script for standalone use, no longer called by pcm.nf) end-to-end (in-process) reproducing the py2 `result_prosa_*.txt` / `result_proq_*.txt` / `result_mypmfs_*.txt` byte for byte; PROSA retry logic |

## Known intentional differences vs the Python 2 original

1. **Row order of non-deterministic py2 structures**: py2 iterated
   dicts/sets in hash order, so row orders were not stable. The port is
   deterministic (sorted rows; ties between equally close references
   broken by reference name).
2. **PDB download URL**: the dead `http://www.rcsb.org/pdb/files/` is
   upgraded to `https://files.rcsb.org/download/` on config read.
3. **PROSA web service**: the unbounded py2 recursion was replaced by a
   bounded retry (6 attempts, exponential wait) — see
   `test_prosa_retries_are_bounded`.

## Deferred to the container (tools not available on the host)

* hfinder: the hmmsearch / MMseqs2 invocations themselves (validated by
  the real runs: 531 candidates on the example proteome, identical to an
  independent computation).
* modeller_script: `-l model` (Modeller 9.23: `compute_models`,
  `save_general_data`, DOPE profiling/plots), ProQ standalone and mypmfs
  binaries actually producing their outputs, PSIPRED, the live PROSA /
  ProQ web services, verify3D.
* PDBRMSD: real TM-align / MAMMOTH runs (the parsers are tested on their
  genuine captured outputs).
* `MyModel.py` / `train_pcm_model.R` (Modeller-only training helper).

`gen_expected_py2.py` regenerates the `data/expected/scripts/` reference
outputs inside the legacy image if the fixtures ever change.
