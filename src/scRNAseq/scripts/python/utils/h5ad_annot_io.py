#!/usr/bin/env python3
"""Shared readers and identity scorers for annotated scRNA-seq h5ad files.

Handles the h5ad string-column layout zoo (plain dataset, categorical
``{categories, codes}``, nullable ``{values, mask}``, ``{values, codes}``)
and per-gene value extraction from either ``raw/X`` (log-normalized, full
gene space, names in ``raw/var``) or ``layers/counts`` (raw counts, HVG gene
space, names in ``var``). Pairing the wrong layer with the wrong var
silently scrambles gene lookups — access layers only through
:class:`GeneSpace`.

Scoring modes (per-gene across cells, averaged over a gene set):

``mean_log``
    Mean of log values. Valid for WITHIN-set comparisons across cell groups
    (block vs core vs foreign). Cross-set argmax is invalid: baseline
    abundance dominates (Ttn beats any rare-type marker in every cell).
``clipped_z``
    Mean of max(z, 0) per gene: an undetected or below-average cell
    contributes 0 instead of a large negative z. Least-bad single-cell
    scorer, but expect a ~0.8 accuracy ceiling on snRNA data — dropout
    erases set members while shared genes score inside foreign types — so
    adjudicate at coherent-block level, not per cell.
``p95``
    value / per-gene p95 of positive values, clipped. Dropout-neutral but
    rewards ambient RNA (ubiquitous muscle transcripts score in every
    barcode) — use only for block-level contrasts.

Usage (library):
    from h5ad_annot_io import GeneSpace, read_obs, read_umap
    gs = GeneSpace("annot.h5ad", layer="raw")
    score = gs.set_score(["Plin1", "Cidec", "Pck1"], mode="clipped_z")
    det = gs.detect_frac(["Plin1", "Cidec"])
"""
import sys
from pathlib import Path

import numpy as np

_PROJECT_ROOT = Path(__file__).resolve().parents[5]
assert (_PROJECT_ROOT / "src" / "common" / "util").is_dir(), \
    f"Wrong project root: {_PROJECT_ROOT}"
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from src.common.util.LogUtil import setup_logger

logger = setup_logger("H5adAnnotIO", stream=sys.stdout)

VALID_LAYERS = ("raw", "counts")
VALID_MODES = ("mean_log", "clipped_z", "p95")


def read_str(node):
    """Read an h5ad string column regardless of its storage layout.

    Parameters
    ----------
    node : h5py.Dataset or h5py.Group
        ``obs``/``var`` column node.

    Returns
    -------
    list of str
        One value per row; missing values become ``""``.
    """
    import h5py
    if isinstance(node, h5py.Dataset):
        arr = node[:]
        return [x.decode() if isinstance(x, bytes) else str(x) for x in arr]
    vals_node = node["values"] if "values" in node else node["categories"]
    vals = [v.decode() if isinstance(v, bytes) else str(v) for v in vals_node[:]]
    if "codes" in node:
        codes = node["codes"][:]
        return [vals[c] if c >= 0 else "" for c in codes]
    if "mask" in node:
        mask = node["mask"][:]
        return ["" if m else v for v, m in zip(vals, mask)]
    return vals


def read_obs(path, columns=("leiden", "cell_type")):
    """Read ``obs`` label columns as numpy string arrays.

    Parameters
    ----------
    path : str
        h5ad path.
    columns : iterable of str
        Column names to read.

    Returns
    -------
    dict of str -> np.ndarray
    """
    import h5py
    with h5py.File(path, "r") as f:
        return {c: np.array(read_str(f["obs"][c])) for c in columns}


def read_umap(path, key="X_umap"):
    """Read an ``obsm`` matrix.

    Parameters
    ----------
    path : str
        h5ad path.
    key : str
        ``obsm`` key.

    Returns
    -------
    np.ndarray, shape (n_cells, n_dims)
    """
    import h5py
    with h5py.File(path, "r") as f:
        return f["obsm"][key][:]


class GeneSpace:
    """Per-gene cell values from one h5ad layer with the correct var pairing.

    Parameters
    ----------
    path : str
        h5ad path.
    layer : {"raw", "counts"}
        ``"raw"`` reads ``raw/X`` with ``raw/var`` names (log-normalized,
        full gene space); ``"counts"`` reads ``layers/counts`` with ``var``
        names (raw counts, usually the HVG subset).
    """

    def __init__(self, path, layer="raw"):
        if layer not in VALID_LAYERS:
            raise ValueError(f"layer must be one of {VALID_LAYERS}")
        import h5py
        self.path = path
        self.layer = layer
        with h5py.File(path, "r") as f:
            grp = f["raw/X"] if layer == "raw" else f["layers/counts"]
            self.indptr = grp["indptr"][:]
            self.indices = grp["indices"][:]
            self.data = grp["data"][:]
            vgrp = f["raw/var"] if layer == "raw" else f["var"]
            k = vgrp.attrs.get("_index")
            k = k.decode() if isinstance(k, bytes) else str(k)
            self.names = read_str(vgrp[k])
        if self.indptr[-1] != len(self.data):
            raise ValueError(f"{layer}: matrix is not CSR (indptr/data mismatch)")
        self.n_cells = len(self.indptr) - 1
        self.gi = {g: i for i, g in enumerate(self.names)}
        ngd = np.diff(self.indptr)
        self.rows = np.repeat(np.arange(self.n_cells), ngd)
        self._cache = {}

    def values(self, sym):
        """Per-cell values for one gene (zeros where undetected).

        Parameters
        ----------
        sym : str
            Gene symbol as spelled in this layer's var names.

        Returns
        -------
        np.ndarray, shape (n_cells,)
        """
        if sym in self._cache:
            return self._cache[sym]
        out = np.zeros(self.n_cells)
        j = self.gi.get(sym)
        if j is not None:
            mask = self.indices == j
            np.add.at(out, self.rows[mask], self.data[mask])
        self._cache[sym] = out
        return out

    def present(self, genes):
        """Filter a gene list to symbols existing in this layer.

        Parameters
        ----------
        genes : iterable of str

        Returns
        -------
        list of str
        """
        return [g for g in genes if g in self.gi]

    def set_score(self, genes, mode="clipped_z"):
        """Per-cell score of a gene set.

        Parameters
        ----------
        genes : iterable of str
            Missing symbols are dropped with a warning.
        mode : {"mean_log", "clipped_z", "p95"}
            See module docstring for semantics and limits.

        Returns
        -------
        np.ndarray, shape (n_cells,)
        """
        if mode not in VALID_MODES:
            raise ValueError(f"mode must be one of {VALID_MODES}")
        genes = self.present(genes)
        if not genes:
            logger.warning("No gene of the set exists in %s var", self.layer)
            return np.zeros(self.n_cells)
        acc = np.zeros(self.n_cells)
        for g in genes:
            v = self.values(g)
            if mode == "mean_log":
                acc += v
            elif mode == "clipped_z":
                sd = v.std()
                z = (v - v.mean()) / sd if sd > 0 else np.zeros_like(v)
                acc += np.maximum(z, 0.0)
            else:
                pos = v[v > 0]
                s = np.percentile(pos, 95) if len(pos) else 1.0
                acc += np.clip(v / s, 0, 1.5)
        return acc / len(genes)

    def detect_frac(self, genes):
        """Per-cell fraction of the gene set detected (>0 raw value).

        Parameters
        ----------
        genes : iterable of str

        Returns
        -------
        np.ndarray, shape (n_cells,)
        """
        genes = self.present(genes)
        if not genes:
            return np.zeros(self.n_cells)
        det = np.zeros(self.n_cells)
        for g in genes:
            det += (self.values(g) > 0).astype(float)
        return det / len(genes)
