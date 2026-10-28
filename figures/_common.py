"""Shared helpers for the figure scripts in this directory.

Every figure script follows the same contract:
- inputs are the *processed* results of the long upstream runs (downloaded from Caltech Box, read from
  figures/source_data/, or produced by the upstream commands listed in that script's docstring);
- long runs (read simulation, alignment, the variant callers, time/memory benchmarking) are never re-run;
- panels are written to figures/output/<Figure>/<Figure><panel>_<description>.pdf.
"""
import os
import shutil
import subprocess
import sys

import nbformat
from nbclient import NotebookClient

FIGURES_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(FIGURES_DIR)
NOTEBOOKS_DIR = os.path.join(REPO_DIR, "notebooks")
DATA_DIR = os.path.join(REPO_DIR, "data")  # gitignored; downloads and large intermediates live here
SOURCE_DATA_DIR = os.path.join(FIGURES_DIR, "source_data")  # small processed tables tracked in git
OUTPUT_DIR = os.path.join(FIGURES_DIR, "output")


def out_dir_for(figure):
    path = os.path.join(OUTPUT_DIR, figure)
    os.makedirs(path, exist_ok=True)
    return path


def download(url, path):
    """Download url to path unless path already exists (and is non-empty)."""
    if os.path.isfile(path) and os.path.getsize(path) > 0:
        return path
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".part"
    subprocess.run(["wget", "-q", "--tries=10", "-O", tmp, url], check=True)
    os.replace(tmp, path)
    return path


def run_notebook(notebook, executed_out, overrides=None, skip_cells_containing=(), cwd=NOTEBOOKS_DIR, timeout=None):
    """Execute a notebook headlessly without modifying the original.

    overrides: dict of variable -> value; a code cell assigning them is inserted right after the first code cell
        that assigns any of these names (so it takes effect before they are used).
    skip_cells_containing: code cells whose source contains any of these substrings are dropped (e.g. exploratory
        cells that point at files on the original analysis server).
    """
    nb = nbformat.read(notebook, as_version=4)
    if skip_cells_containing:
        nb.cells = [c for c in nb.cells if not (c.cell_type == "code" and any(s in c.source for s in skip_cells_containing))]
    if overrides:
        override_src = "# injected by figures/_common.py\n" + "\n".join(f"{k} = {v!r}" for k, v in overrides.items())
        idx = next((i for i, c in enumerate(nb.cells) if c.cell_type == "code" and any(
            line.split("=")[0].strip() == k for line in c.source.splitlines() for k in overrides)), None)
        if idx is None:
            raise ValueError(f"none of {list(overrides)} is assigned in {notebook}")
        nb.cells.insert(idx + 1, nbformat.v4.new_code_cell(override_src))
    os.makedirs(os.path.dirname(executed_out) or ".", exist_ok=True)
    # make the RLSRP_2025 package importable in the kernel even when it is not pip-installed
    os.environ["PYTHONPATH"] = os.pathsep.join(p for p in (REPO_DIR, os.environ.get("PYTHONPATH")) if p)
    client =NotebookClient(nb, timeout=timeout, kernel_name="python3", resources={"metadata": {"path": cwd}})
    try:
        client.execute()
    finally:
        nbformat.write(nb, executed_out)  # keep the partially executed notebook for debugging on failure
    return executed_out


def collect(mapping, figure):
    """Copy {source_path: panel_file_name} into figures/output/<figure>/, failing loudly on a missing panel."""
    dest_dir = out_dir_for(figure)
    missing = [src for src in mapping if not os.path.isfile(src)]
    if missing:
        sys.exit("missing panel outputs:\n  " + "\n  ".join(missing))
    for src, name in mapping.items():
        shutil.copy2(src, os.path.join(dest_dir, name))
        print(f"wrote {os.path.join(dest_dir, name)}")
