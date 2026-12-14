"""Shared fixtures for the PCM Python 3 port tests.

Run with a Python 3 interpreter that has pytest installed, e.g.::

    python -m pytest tests/python -v

The expected files under ``data/`` are byte-level outputs of the ORIGINAL
Python 2 scripts (captured in the legacy container) and of the original
tools (MMseqs2, BLAST, HMMER, TM-align, MAMMOTH, Modeller, ProQ, mypmfs,
PROSA), so the tests compare the Python 3 port against genuine Python 2
behaviour without needing the external binaries.
"""
import csv
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
BIN = REPO / "bin"
DATA = HERE / "data"
EXPECTED = DATA / "expected" / "scripts"

FOS_HITS = ["protein102", "protein191", "protein192", "protein195",
            "protein196", "protein198", "protein199", "protein200",
            "protein201", "protein202"]


def _load(name):
    """Import a pipeline script from bin/ as a module."""
    path = BIN / (name + ".py")
    spec = importlib.util.spec_from_file_location("pcm_" + name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="session")
def hfinder():
    return _load("hfinder")


@pytest.fixture(scope="session")
def search_references():
    # imports hfinder, as when run from bin/
    sys.path.insert(0, str(BIN))
    return _load("search_references")


@pytest.fixture(scope="session")
def pdbrmsd():
    return _load("PDBRMSD")


@pytest.fixture(scope="session")
def modeller_script():
    return _load("modeller_script")


def run_cli(script, args, cwd):
    """Run one of the pipeline scripts as a subprocess."""
    path = BIN / script
    if not path.suffix:
        path = path.with_suffix(".py")
    return subprocess.run(
        [sys.executable, str(path)] + [str(a) for a in args],
        cwd=str(cwd), capture_output=True, text=True)


def tsv_lines(path):
    """Rows of a TSV/CSV file as a list of tuples (first row = header)."""
    with open(path, newline="") as f:
        return [tuple(row) for row in csv.reader(f, delimiter="\t")]


def hit_length_rows(path):
    """Split a *_hit_length.tsv into (selected, not_selected) row lists."""
    rows = tsv_lines(path)[1:]
    selected = [r for r in rows if r[2] == "1"]
    not_selected = [r for r in rows if r[2] == "0"]
    return selected, not_selected
