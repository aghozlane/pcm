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
| `test_hfinder_fast.py` | full re-run of the pcm.nf `SEARCH_CANDIDATES` invocation (mmseqs + fastcheck) for the `fos` and `qnr` families with the py2 MMseqs2 output pre-staged: hit length, hit properties, extracted FASTA, hconfig |
| `test_hfinder_slow.py` | re-run of the cumulative (blastp+hmmsearch+ssearch) path up to the length filter / extraction, and a byte-level round-trip of the py2 `all_hit_properties.tsv` format |
| `test_hfinder_cumulative.py` | re-run of the pipeline search (hmmsearch + MMseqs2 union, length filter, identity/coverage with the references from the MMseqs2 check alignment) against the outputs of a real container run on the example proteome (fos); every candidate, including the hmmsearch-only ones, gets its properties |
| `test_hfinder_units.py` | every parsing/filtering function of hfinder (extract_homology for the 3 formats, mmseqs property extraction, length filter, register_fasta, estimate_parameters incl. the py2 round-half-up semantics, Inconfig, check_parameters, write_check_data, ...) |
| `test_pdbrmsd_units.py` | TM-align / MAMMOTH output parsing on real 1LQK-1NPB files, command building, PDB position extraction, report writer, config |
| `test_modeller_units.py` | modeller_script parsing: summary, psipred horiz + clustering, PDB sequence extraction, ProQ / mypmfs / PROSA result parsing, config read (py2 file) and write, PDB download URL, template identification parsing |
| `test_modeller_cli.py` | the modeller_script check CLIs (ProSA / ProQ / MyPMFs; kept in the script for standalone use, no longer called by pcm.nf) end-to-end (in-process) reproducing the py2 `result_prosa_*.txt` / `result_proq_*.txt` / `result_mypmfs_*.txt` byte for byte; PROSA retry logic |

## Known intentional differences vs the Python 2 original

1. **Row order of non-deterministic py2 structures**: py2 iterated
   dicts/sets in hash order, so the unselected rows of `*_hit_length.tsv`
   and the block order of `*_hit_properties.tsv` were not stable. The port
   is deterministic (insertion order; sorted unselected rows). The tests
   compare these files row-set-wise and pin the py3 order explicitly.
2. **`hfinder.check_parameters`**: in py2 the similarity thresholds were
   dead code and the coverage thresholds were only applied when an
   identity threshold was set. The port applies all six independently.
   (The pipeline passes none of these filters, so behaviour on the
   current CLIs is unchanged.)
3. **`hfinder.write_check_data`**: py2 wrote each `nbest` row
   `len(nbest)` times; the port writes it once. Identical output for the
   pipeline's `-n 1`.
4. **PDB download URL**: the dead `http://www.rcsb.org/pdb/files/` is
   upgraded to `https://files.rcsb.org/download/` on config read.
5. **PROSA web service**: the unbounded py2 recursion was replaced by a
   bounded retry (6 attempts, exponential wait) — see
   `test_prosa_retries_are_bounded`.

## Deferred to the container (tools not available on the host)

* hfinder: real MMseqs2 / BLASTP / HMMSEARCH / SSEARCH / clustalo runs
  (the py3 port parses their outputs — exercised here with captured
  outputs — but the subprocess invocations of the tools themselves, the
  slow `cumulative + check` clustalo identity computation, and the
  `force_computation` path are only verifiable with the binaries).
* modeller_script: `-l model` (Modeller 9.23: `compute_models`,
  `save_general_data`, DOPE profiling/plots), ProQ standalone and mypmfs
  binaries actually producing their outputs, PSIPRED, the live PROSA /
  ProQ web services, verify3D.
* PDBRMSD: real TM-align / MAMMOTH runs (the parsers are tested on their
  genuine captured outputs).
* `MyModel.py` / `train_pcm_model.R` (Modeller-only training helper).

`gen_expected_py2.py` regenerates the `data/expected/scripts/` reference
outputs inside the legacy image if the fixtures ever change.
