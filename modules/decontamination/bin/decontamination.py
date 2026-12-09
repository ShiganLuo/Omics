#!/usr/bin/env python3
# Author: ShiganLuo
# Email: 25303020102@qq.com
# GitHub: https://github.com/ShiganLuo
"""Co-encapsulation / ambient RNA decontamination for scRNA-seq count data.

Estimates, for every droplet, how much of its transcriptome comes from source
populations other than its own cluster, then subtracts the expected
contaminating counts. The model is a multinomial mixture over per-source gene
profiles (a simplified DecontX-adjacent scheme; module README section
"算法原理" carries the derivations): source profiles are summed-count gene
proportions of each label class (optionally per sample), per-cell mixture
weights are fitted by EM in an estimation gene set with a leave-one-out own
profile, and profiles are iteratively refit on the corrected counts so a
contaminated source profile cannot push its contamination back onto other
cells.

Data contract
-------------
--counts-h5ad   h5ad with FULL-GENE INTEGER counts (e.g. scanpy merged h5ad;
                layers["counts"] is used when present, else X). Source labels
                are de-novo Leiden clusters of the counts; no annotation input.
The object is loaded fully into memory (budget: about 3 GB RAM for a
30k-cell x 80k-gene integer dataset).

Outputs (under --outdir)
------------------------
decontaminated.h5ad              corrected counts in the merged-h5ad contract:
                                 X = layers["counts"] = corrected integer
                                 counts, obs/var copied from the input, no
                                 obsm/uns
table/contamination_per_cell.tsv per-cell rho and dominant external source
table/contamination_per_cluster.tsv  per-label rho quartiles + dominant source
table/panel_stats.tsv            per label x panel x stage detection/UMI stats
table/umap_coords.tsv            before/after UMAP coordinates per cell
figure/fig1_contamination_rho         per-label rho/residual-rho violins before vs after
figure/fig2_umap_effect               input embedding: per-cell rho and removed UMI fraction
run_summary.json                 parameters, inputs, convergence, key numbers
.decontamination_stamp.json      cache stamp (skip when inputs+params match)

Usage:
    # reference command (Intestine scTE pilot; analysis values pinned here)
    python decontamination.py \
        -c /data/16T/luosg/output/luancao_mouse/scRNAseq/common/5_combine_h5ad/Intestine/Intestine_scTE_merged.h5ad \
        -o /data/16T/luosg/results/decontamination/Intestine_scTE \
        -g 500 -m 0.05 -r floor \
        -p /data/16T/luosg/results/decontamination/Intestine_scTE/scripts/validation_panels.json \
        --per-sample -b sample_id \
        -l /data/16T/luosg/results/decontamination/Intestine_scTE/decontamination.log

    # fast tables-only iteration (no embedding, no figures)
    python decontamination.py -c ... -o ... -g 500 -m 0.05 -r floor \
        -p panels.json --skip-embedding --skip-figures
"""
from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import sys
from typing import Any, Dict, List, Optional, TextIO, Tuple

import numpy as np
import pandas as pd
from scipy import sparse

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

PlotFormat = str

VALID_FORMATS: Tuple[str, ...] = ("png", "pdf", "svg", "ps", "eps", "tif",
                                  "tiff", "jpg", "jpeg", "pgf", "raw", "rgba")

EXPECTED_OUTPUTS: Tuple[str, ...] = (
    "decontaminated.h5ad",
    "table/contamination_per_cell.tsv",
    "table/contamination_per_cluster.tsv",
    "table/panel_stats.tsv",
    "table/umap_coords.tsv",
    "figure/fig1_contamination_rho.png",
    "figure/fig2_umap_effect.png",
    "run_summary.json",
)


# Copied verbatim from src/common/util/LogUtil.py (module bin scripts are
# self-contained — see modules.md 脚本自包含规范).
def setup_logger(
    logger_name: str,
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    stream: Optional[TextIO] = None,
) -> logging.Logger:
    """Create and configure a logger with stream/file handlers.

    Parameters
    ----------
    logger_name : str
        Logger name.
    level : int, default=logging.INFO
        Logging level.
    log_file : Optional[str], default=None
        Optional log file path. If provided, file logging is enabled.
    stream : Optional[TextIO], default=None
        Console output stream for the stream handler. None keeps the
        logging default (sys.stderr); pass sys.stdout to log to stdout.

    Returns
    -------
    logging.Logger
        Configured logger instance.
    """
    logger = logging.getLogger(logger_name)
    logger.propagate = True
    logger.setLevel(level)
    logger.handlers.clear()

    fmt = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(name)s | %(message)s", datefmt="%Y-%m-%d %H:%M:%S"
    )
    if log_file:
        file_handler = logging.FileHandler(log_file, encoding="utf-8")
        file_handler.setLevel(level)
        file_handler.setFormatter(fmt)
        logger.addHandler(file_handler)

    stream_handler = logging.StreamHandler(stream)
    stream_handler.setLevel(level)
    stream_handler.setFormatter(fmt)
    logger.addHandler(stream_handler)

    return logger


logger = setup_logger("decontamination", stream=sys.stdout)


# ---------------------------------------------------------------------------
# loading and input contract
# ---------------------------------------------------------------------------

def load_counts_h5ad(path: str) -> Tuple[sparse.csr_matrix, pd.DataFrame, pd.DataFrame]:
    """Load full-gene integer counts plus the obs/var template, in file order.

    The corrected output mirrors this file's structure (merged count
    contract), so rows and columns stay in file order; ``layers["counts"]``
    wins over X.

    Parameters
    ----------
    path : str
        Counts h5ad (e.g. scanpy merged h5ad).

    Returns
    -------
    (sparse.csr_matrix, pd.DataFrame, pd.DataFrame)
        Integer counts (cells x genes) plus the obs and var frames to copy
        into the output h5ad.
    """
    import anndata as ad

    adata = ad.read_h5ad(path)
    matrix = adata.layers["counts"] if "counts" in adata.layers else adata.X
    if sparse.issparse(matrix):
        matrix = matrix.tocsr().astype(np.int64)
    else:
        matrix = sparse.csr_matrix(np.asarray(matrix).astype(np.int64))
    probe = np.asarray(matrix[: min(50, matrix.shape[0])].todense())
    if not np.allclose(probe, np.rint(probe)):
        raise ValueError(
            f"counts in {path} are not integers; this tool requires raw "
            "integer counts (contract: scanpy merged h5ad)"
        )
    obs = adata.obs.copy()
    var = adata.var.copy()
    del adata
    logger.info("counts: %d cells x %d genes from %s", matrix.shape[0], matrix.shape[1], path)
    return matrix, obs, var


def derive_cluster_labels(counts: sparse.csr_matrix, obs: pd.DataFrame,
                          args: argparse.Namespace) -> np.ndarray:
    """De-novo source labels by Leiden clustering.

    Source classes are derived from the count matrix itself (normalize ->
    log1p -> HVG -> scale -> PCA -> optional Harmony -> kNN -> Leiden),
    mirroring how DecontX falls back to clustering when no cell labels exist.

    Returns
    -------
    np.ndarray
        Cluster label strings per cell (counts row order).
    """
    import anndata as ad
    import scanpy as sc

    adata = ad.AnnData(X=counts.astype(np.float32).copy(), obs=obs.copy())
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=args.n_top_genes)
    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=args.n_pcs)
    rep = "X_pca"
    if args.batch_key and args.batch_key in adata.obs.columns:
        import harmonypy as hm

        ho = hm.run_harmony(adata.obsm["X_pca"], adata.obs, args.batch_key)
        z = np.asarray(ho.Z_corr)
        if z.ndim == 1:
            raise ValueError(f"harmonypy Z_corr is 1D shape={z.shape}, expected 2D")
        if z.shape[0] != adata.n_obs:
            z = z.T
        adata.obsm["X_pca_harmony"] = z
        rep = "X_pca_harmony"
    sc.pp.neighbors(adata, n_neighbors=args.n_neighbors, use_rep=rep)
    sc.tl.leiden(adata, resolution=args.cluster_resolution)
    labels = adata.obs["leiden"].astype(str).to_numpy()
    logger.info("%d Leiden clusters (resolution %.2f) as source labels",
                len(np.unique(labels)), args.cluster_resolution)
    return labels


def resolve_labels(args: argparse.Namespace, counts: sparse.csr_matrix,
                   template_obs: pd.DataFrame,
                   barcodes: pd.Index) -> pd.DataFrame:
    """Build the per-cell label/sample obs frame for the mixture model.

    Labels are de-novo Leiden clusters of the counts (column 'cluster'); the
    sample column is taken from the counts template when present.

    Returns
    -------
    pd.DataFrame
        obs with the cluster label column (plus sample column when available).
    """
    sample_col = pd.Series("", index=barcodes, dtype=str)
    if args.sample_key and args.sample_key in template_obs.columns:
        sample_col = template_obs[args.sample_key].astype(str)
    obs = pd.DataFrame(index=barcodes)
    obs["cluster"] = derive_cluster_labels(counts, template_obs, args)
    if args.sample_key:
        obs[args.sample_key] = sample_col.to_numpy()
    return obs


# ---------------------------------------------------------------------------
# source profiles and mixture estimation
# ---------------------------------------------------------------------------

def build_source_ids(obs: pd.DataFrame, label_key: str, sample_key: str,
                     per_sample: bool) -> Tuple[np.ndarray, np.ndarray, np.ndarray,
                                                np.ndarray, np.ndarray]:
    """Map cells to source classes.

    Returns
    -------
    (np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray)
        source id strings per cell, unique source names, the integer source
        code per cell, the integer label code per source, and the integer label
        code per cell (contamination is defined across labels, so same-label
        sibling sources never count as contamination).
    """
    if per_sample:
        if not sample_key or sample_key not in obs.columns:
            raise ValueError(
                "--per-sample needs a sample column; pass --sample-key with a "
                "valid obs column of the counts h5ad"
            )
        source_ids = (obs[sample_key].astype(str) + "|" + obs[label_key].astype(str)).to_numpy()
    else:
        source_ids = obs[label_key].astype(str).to_numpy()
    source_names, codes = np.unique(source_ids, return_inverse=True)
    codes = codes.astype(np.int64)
    label_names, label_codes = np.unique(obs[label_key].astype(str).to_numpy(),
                                         return_inverse=True)
    label_codes = label_codes.astype(np.int64)
    first = pd.DataFrame({"src": codes, "lab": label_codes}).groupby("src")["lab"].first()
    source_label_codes = first.reindex(range(len(source_names))).to_numpy().astype(np.int64)
    return source_ids, source_names, codes, source_label_codes, label_codes


def compute_source_sums(counts: sparse.csr_matrix, codes: np.ndarray,
                        n_src: int) -> Tuple[np.ndarray, np.ndarray]:
    """Summed counts per source class.

    Returns
    -------
    (np.ndarray, np.ndarray)
        sums (K x genes) float64 and totals (K,) float64.
    """
    indicator = sparse.csr_matrix(
        (np.ones(len(codes)), (codes, np.arange(len(codes)))),
        shape=(n_src, len(codes)),
    )
    sums = indicator @ counts.astype(np.float64)
    if sparse.issparse(sums):
        sums = sums.toarray()
    sums = np.asarray(sums, dtype=np.float64)
    totals = sums.sum(axis=1)
    return sums, totals


def select_estimation_genes(counts: sparse.csr_matrix, min_umis: int) -> np.ndarray:
    """Return gene indices whose total UMIs reach min_umis (estimation set)."""
    totals = np.asarray(counts.sum(axis=0)).ravel()
    idx = np.where(totals >= min_umis)[0]
    if len(idx) < 2:
        raise ValueError(
            f"estimation gene set has {len(idx)} genes (--est-gene-min-umis "
            f"{min_umis}); lower the threshold"
        )
    logger.info("estimation gene set: %d genes (>= %d total UMIs)", len(idx), min_umis)
    return idx


def estimate_mixture(y_all: np.ndarray, codes: np.ndarray,
                     sums_est: np.ndarray, totals_est: np.ndarray,
                     batch_size: int, max_iter: int,
                     tol: float) -> Tuple[np.ndarray, Dict[str, Any]]:
    """EM mixture weights over source profiles in the estimation gene set.

    Model per cell i: proportions ~ sum_c beta_ic * p_c with beta on the
    simplex. The own-source profile is leave-one-out (the cell's own counts
    removed from its class profile) so self-contamination cannot shrink rho.

    Parameters
    ----------
    y_all : np.ndarray
        Dense estimation-space counts (cells x genes), materialized once per
        refit round by the caller.

    Returns
    -------
    (np.ndarray, Dict[str, Any])
        beta (cells x K) and convergence info.
    """
    n_cells, _ = y_all.shape
    n_src = sums_est.shape[0]
    sums32 = sums_est.astype(np.float32)
    totals32 = totals_est.astype(np.float32)
    profiles = sums32 / np.maximum(totals32[:, None], 1.0)
    beta = np.full((n_cells, n_src), 1.0 / n_src, dtype=np.float64)
    depth = y_all.sum(axis=1, dtype=np.float32)
    valid = depth > 0
    max_delta = np.inf
    iters = 0
    for iters in range(1, max_iter + 1):
        max_delta = 0.0
        for start in range(0, n_cells, batch_size):
            stop = min(start + batch_size, n_cells)
            y = y_all[start:stop]
            batch_depth = depth[start:stop]
            own_rows = codes[start:stop]
            own_beta = beta[start:stop][np.arange(stop - start), own_rows].astype(np.float32)
            p_loo = ((sums32[own_rows] - y)
                     / np.maximum(totals32[own_rows][:, None] - batch_depth[:, None], 1.0))
            np.clip(p_loo, 0.0, None, out=p_loo)
            denom = beta[start:stop].astype(np.float32) @ profiles
            denom += own_beta[:, None] * (p_loo - profiles[own_rows])
            np.maximum(denom, 1e-30, out=denom)
            weighted = y / denom
            t = weighted @ profiles.T
            t_own = np.einsum("ij,ij->i", weighted, p_loo)
            t[np.arange(stop - start), own_rows] = t_own
            updated = beta[start:stop] * t / np.maximum(batch_depth[:, None], 1.0)
            zero = ~valid[start:stop]
            if zero.any():
                updated[zero] = 0.0
                updated[zero, own_rows[zero]] = 1.0
            updated /= np.maximum(updated.sum(axis=1, keepdims=True), 1e-300)
            max_delta = max(max_delta, float(np.abs(updated - beta[start:stop]).max()))
            beta[start:stop] = updated
        if max_delta < tol:
            break
    info = {"iterations": iters, "max_delta": max_delta,
            "converged": bool(max_delta < tol),
            "n_cells_without_est_counts": int((~valid).sum())}
    logger.info("mixture EM: %d iterations, max|delta beta|=%.2e, converged=%s",
                iters, max_delta, info["converged"])
    return beta, info


def subtract_contamination(counts: sparse.csr_matrix, beta: np.ndarray,
                           profiles_full: np.ndarray,
                           source_label_codes: np.ndarray, label_codes: np.ndarray,
                           min_rho: float, rounding: str,
                           batch_size: int) -> Tuple[sparse.csr_matrix, np.ndarray]:
    """Subtract expected cross-label counts; return corrected matrix and rho.

    Contamination is the mixture weight on sources whose LABEL differs from the
    cell's own label (same-label sibling sources are not contamination):
    rho_i = 1 - sum_{c: label(c) == label(i)} beta_ic. Cells with rho < min_rho
    keep their input counts. corrected = clip(counts - n_i * sum_{c external}
    beta_ic * p_c, 0), finalized per rounding: floor | round | none (keep float).
    """
    n_cells = counts.shape[0]
    same_label = source_label_codes[None, :] == label_codes[:, None]
    rho = 1.0 - (beta * same_label).sum(axis=1)
    beta_ext = np.where(same_label, 0.0, beta).astype(np.float32)
    pf32 = profiles_full.astype(np.float32)
    depth = np.asarray(counts.sum(axis=1)).ravel().astype(np.float32)
    blocks: List[sparse.csr_matrix] = []
    for start in range(0, n_cells, batch_size):
        stop = min(start + batch_size, n_cells)
        y = np.asarray(counts[start:stop].todense(), dtype=np.float32)
        expected = (beta_ext[start:stop] @ pf32) * depth[start:stop][:, None]
        corrected = y - expected
        keep = rho[start:stop] < min_rho
        corrected[keep] = y[keep]
        np.clip(corrected, 0.0, None, out=corrected)
        if rounding == "floor":
            corrected = np.floor(corrected)
        elif rounding == "round":
            corrected = np.rint(corrected)
        blocks.append(sparse.csr_matrix(corrected))
    return sparse.vstack(blocks, format="csr").astype(np.float64), rho


def refine_contamination(counts: sparse.csr_matrix, est_idx: np.ndarray,
                         codes: np.ndarray, source_label_codes: np.ndarray,
                         label_codes: np.ndarray, n_src: int,
                         args: argparse.Namespace) -> Tuple[sparse.csr_matrix,
                                                           np.ndarray, np.ndarray,
                                                           np.ndarray, List[Dict[str, Any]]]:
    """Iterative residual refit: estimate -> subtract -> refit profiles.

    Round 1 rho estimates the contamination fraction of the input data and is
    the reported headline value; later rounds estimate residual contamination.
    Every round subtracts only what its own EM fit estimates, so rounds never
    over-subtract beyond the fitted model.

    Returns
    -------
    (corrected, beta_first, rho_first, rho_last, info_list)
    """
    current = counts
    beta_first = rho_first = rho_last = None
    info_list: List[Dict[str, Any]] = []
    for round_no in range(1, args.refit_rounds + 1):
        sums_full, totals_full = compute_source_sums(current, codes, n_src)
        sums_est = sums_full[:, est_idx]
        totals_est = sums_est.sum(axis=1)
        y_all = np.asarray(current[:, est_idx].todense(), dtype=np.float32)
        beta, info = estimate_mixture(y_all, codes, sums_est,
                                      totals_est, args.batch_size, args.max_iter,
                                      args.tol)
        profiles_full = sums_full / np.maximum(totals_full[:, None], 1.0)
        corrected, rho = subtract_contamination(current, beta, profiles_full,
                                                source_label_codes, label_codes,
                                                args.min_rho, args.rounding,
                                                args.batch_size)
        info["round"] = round_no
        info["rho_median"] = float(np.median(rho))
        info_list.append(info)
        logger.info("refit round %d: rho median %.3f", round_no, float(np.median(rho)))
        if beta_first is None:
            beta_first, rho_first = beta, rho
        rho_last = rho
        current = corrected
        del y_all
    assert beta_first is not None and rho_first is not None and rho_last is not None
    return current, beta_first, rho_first, rho_last, info_list


def assemble_corrected(counts: sparse.csr_matrix,
                       corrected_fit: sparse.csr_matrix,
                       cell_ok: np.ndarray) -> sparse.csr_matrix:
    """Scatter corrected rows back to full row order without sparse setitem.

    Boolean-row assignment on a matrix with more than 2**31 elements
    overflows scipy's int32 offsets (ValueError: could not convert integer
    scalar), so rows are assembled by segment-wise vstack instead. Row
    order preserved: corrected_fit holds the corrected rows of
    counts[cell_ok] in ascending original order.
    """
    if cell_ok.all():
        return corrected_fit
    blocks: List[sparse.csr_matrix] = []
    idx_guard = np.flatnonzero(~cell_ok)
    start = 0
    fit_pos = 0
    for g in idx_guard:
        n = g - start
        if n:
            blocks.append(corrected_fit[fit_pos:fit_pos + n])
            fit_pos += n
        blocks.append(counts[g])
        start = g + 1
    if fit_pos < corrected_fit.shape[0]:
        blocks.append(corrected_fit[fit_pos:])
    return sparse.vstack(blocks, format="csr")


def scatter_fit_results(beta_fit: np.ndarray, rho_first_fit: np.ndarray,
                        rho_last_fit: np.ndarray, cell_ok: np.ndarray,
                        n_src: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Scatter subset fit results back to full cell order.

    Cells excluded by the min-source-cells guard get zero rows (rho 0 keeps
    their counts unchanged downstream).
    """
    n = len(cell_ok)
    beta = np.zeros((n, n_src))
    rho_first = np.zeros(n)
    rho_last = np.zeros(n)
    beta[cell_ok] = beta_fit
    rho_first[cell_ok] = rho_first_fit
    rho_last[cell_ok] = rho_last_fit
    return beta, rho_first, rho_last


# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------

def build_per_cell_table(obs: pd.DataFrame, source_ids: np.ndarray,
                         beta: np.ndarray, source_names: np.ndarray,
                         source_label_codes: np.ndarray, label_codes: np.ndarray,
                         rho_first: np.ndarray,
                         rho_last: np.ndarray, depth_est: np.ndarray,
                         depth_full: np.ndarray) -> pd.DataFrame:
    """Assemble the per-cell contamination table (also the cluster-table input)."""
    same_label = source_label_codes[None, :] == label_codes[:, None]
    beta_ext = np.where(same_label, 0.0, beta)
    top = beta_ext.argmax(axis=1)
    out = pd.DataFrame({
        "barcode": obs.index.astype(str),
        "label": obs.iloc[:, 0].to_numpy(),
        "source_id": source_ids,
        "n_umis_total": depth_full.astype(np.int64),
        "n_umis_est": depth_est.astype(np.int64),
        "rho": rho_first,
        "rho_residual": rho_last,
        "beta_same_label": (beta * same_label).sum(axis=1),
        "top_external_source": source_names[top],
        "top_external_frac": beta_ext[np.arange(len(label_codes)), top],
    })
    if obs.shape[1] > 1:
        out.insert(1, "sample_id", obs.iloc[:, 1].to_numpy())
    return out


def write_cluster_table(per_cell: pd.DataFrame, path: str) -> None:
    """Aggregate the per-cell table to per-label rho quartiles and dominant source."""
    rows: List[Dict[str, Any]] = []
    for label, sub in per_cell.groupby("label", sort=False):
        top_counts = sub["top_external_source"].value_counts()
        dominant = top_counts.index[0] if len(top_counts) else "NA"
        sel = sub[sub["top_external_source"] == dominant]["top_external_frac"]
        rows.append({
            "label": label,
            "n_cells": len(sub),
            "rho_q1": sub["rho"].quantile(0.25),
            "rho_median": sub["rho"].median(),
            "rho_q3": sub["rho"].quantile(0.75),
            "median_n_umis": sub["n_umis_total"].median(),
            "dominant_external_source": dominant,
            "frac_dominant_median": sel.median() if len(sel) else np.nan,
        })
    pd.DataFrame(rows).sort_values("rho_median", ascending=False).to_csv(
        path, sep="\t", index=False)
    logger.info("wrote %s", path)


def compute_panel_stats(var_names: pd.Index, labels: np.ndarray,
                        panels: Dict[str, List[str]],
                        stages: Dict[str, sparse.csr_matrix]) -> pd.DataFrame:
    """Per label x panel x stage: detection pct, mean UMI, p50 panel UMI.

    p50 panel UMI is the median across cells of the per-cell summed UMI over
    the panel genes ("panel counts per droplet").
    """
    rows: List[Dict[str, Any]] = []
    gene_pos = {g: i for i, g in enumerate(var_names)}
    for panel, genes in panels.items():
        present = [g for g in genes if g in gene_pos]
        missing = [g for g in genes if g not in gene_pos]
        if missing:
            logger.warning("panel '%s': genes absent from counts dropped: %s",
                           panel, missing)
        if not present:
            raise ValueError(
                f"panel '{panel}' has no gene present in the counts matrix; "
                "check the --panels gene names"
            )
        cols = [gene_pos[g] for g in present]
        for stage, mat in stages.items():
            panel_counts = np.asarray(mat[:, cols].sum(axis=1)).ravel()
            for label in pd.unique(labels):
                sel = labels == label
                vals = panel_counts[sel]
                rows.append({
                    "panel": panel,
                    "genes": ",".join(present),
                    "label": label,
                    "stage": stage,
                    "n_cells": int(sel.sum()),
                    "pct_detected": float((vals > 0).mean() * 100.0),
                    "mean_umi_per_cell": float(vals.mean()),
                    "p50_panel_umi_per_cell": float(np.median(vals)),
                })
    return pd.DataFrame(rows)


def stage_tables(obs: pd.DataFrame, source_ids: np.ndarray, beta: np.ndarray,
                 source_names: np.ndarray, source_label_codes: np.ndarray,
                 label_codes: np.ndarray,
                 rho_first: np.ndarray, rho_last: np.ndarray,
                 est_idx: np.ndarray, counts: sparse.csr_matrix,
                 var_names: pd.Index, labels: np.ndarray,
                 panels: Dict[str, List[str]], corrected: sparse.csr_matrix,
                 outdir: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Write the three statistics tables; return per-cell and panel-stats frames."""
    table_dir = os.path.join(outdir, "table")
    os.makedirs(table_dir, exist_ok=True)
    per_cell = build_per_cell_table(
        obs, source_ids, beta, source_names, source_label_codes, label_codes,
        rho_first, rho_last,
        np.asarray(counts[:, est_idx].sum(axis=1)).ravel(),
        np.asarray(counts.sum(axis=1)).ravel())
    per_cell.to_csv(os.path.join(table_dir, "contamination_per_cell.tsv"),
                    sep="\t", index=False)
    logger.info("wrote %s", os.path.join(table_dir, "contamination_per_cell.tsv"))
    write_cluster_table(per_cell, os.path.join(table_dir, "contamination_per_cluster.tsv"))
    panel_stats = compute_panel_stats(var_names, labels, panels,
                                      {"before": counts, "after": corrected})
    panel_stats.to_csv(os.path.join(table_dir, "panel_stats.tsv"), sep="\t", index=False)
    logger.info("wrote %s", os.path.join(table_dir, "panel_stats.tsv"))
    return per_cell, panel_stats


# ---------------------------------------------------------------------------
# embedding
# ---------------------------------------------------------------------------

def compute_embedding(counts: sparse.csr_matrix, obs: pd.DataFrame, batch_key: str,
                      n_top_genes: int, n_pcs: int, n_neighbors: int,
                      min_dist: float, spread: float, seed: int) -> np.ndarray:
    """UMAP embedding of one count matrix with the standard scanpy recipe.

    normalize_total(1e4) -> log1p -> HVG -> scale(max_value=10) -> PCA ->
    optional Harmony integration -> kNN -> UMAP. Identical parameters and seed
    on the before/after pair keep the comparison controlled.
    """
    import scanpy as sc
    import anndata as ad

    adata = ad.AnnData(X=counts.astype(np.float32).copy(), obs=obs.copy())
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes)
    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=n_pcs)
    rep = "X_pca"
    if batch_key and batch_key in adata.obs.columns:
        import harmonypy as hm

        ho = hm.run_harmony(adata.obsm["X_pca"], adata.obs, batch_key)
        z = np.asarray(ho.Z_corr)
        if z.ndim == 1:
            raise ValueError(f"harmonypy Z_corr is 1D shape={z.shape}, expected 2D")
        if z.shape[0] != adata.n_obs:
            z = z.T
        adata.obsm["X_pca_harmony"] = z
        rep = "X_pca_harmony"
    sc.pp.neighbors(adata, n_neighbors=n_neighbors, use_rep=rep)
    sc.tl.umap(adata, min_dist=min_dist, spread=spread, random_state=seed)
    return np.asarray(adata.obsm["X_umap"])


def stage_embedding(counts: sparse.csr_matrix, corrected: sparse.csr_matrix,
                    obs: pd.DataFrame, labels: np.ndarray, args: argparse.Namespace,
                    outdir: str) -> Tuple[Optional[np.ndarray], Optional[np.ndarray]]:
    """Compute the before/after embedding pair and write the coordinate table."""
    if args.skip_embedding:
        return None, None
    common = dict(batch_key=args.batch_key, n_top_genes=args.n_top_genes,
                  n_pcs=args.n_pcs, n_neighbors=args.n_neighbors,
                  min_dist=args.min_dist, spread=args.spread, seed=args.seed)
    logger.info("embedding before (uncorrected counts)")
    umap_before = compute_embedding(counts, obs, **common)
    logger.info("embedding after (corrected counts)")
    umap_after = compute_embedding(corrected, obs, **common)
    os.makedirs(os.path.join(outdir, "table"), exist_ok=True)
    pd.DataFrame({
        "barcode": obs.index.astype(str),
        "label": labels,
        "umap1_before": umap_before[:, 0], "umap2_before": umap_before[:, 1],
        "umap1_after": umap_after[:, 0], "umap2_after": umap_after[:, 1],
    }).to_csv(os.path.join(outdir, "table/umap_coords.tsv"), sep="\t", index=False)
    logger.info("wrote %s", os.path.join(outdir, "table/umap_coords.tsv"))
    return umap_before, umap_after


# ---------------------------------------------------------------------------
# figures
# ---------------------------------------------------------------------------

def save_fig(fig: plt.Figure, out_prefix: str, formats: List[str], dpi: int) -> None:
    """Save a figure for every requested format at <out_prefix>.<fmt>."""
    for fmt in formats:
        if fmt not in VALID_FORMATS:
            raise ValueError(f"unsupported format '{fmt}'; valid: {VALID_FORMATS}")
        fig.savefig(f"{out_prefix}.{fmt}", dpi=dpi, bbox_inches="tight")
        logger.info("wrote %s.%s", out_prefix, fmt)
    plt.close(fig)


def draw_rho_violin(per_cell: pd.DataFrame, out_prefix: str,
                    formats: List[str], dpi: int) -> None:
    """Per-label rho violins before vs after decontamination (stacked panels)."""
    order = (per_cell.groupby("label")["rho"].median()
             .sort_values(ascending=False).index.tolist())
    fig, axes = plt.subplots(2, 1, figsize=(max(10, 0.6 * len(order) + 4), 9),
                             sharex=True, sharey=True)
    for ax, column, title in ((axes[0], "rho", "before decontamination (rho)"),
                              (axes[1], "rho_residual",
                               "after decontamination (rho_residual)")):
        data = [per_cell.loc[per_cell["label"] == lab, column].to_numpy()
                for lab in order]
        parts = ax.violinplot(data, showmedians=True, showextrema=False)
        for body in parts["bodies"]:
            body.set_facecolor("#4C72B0")
            body.set_alpha(0.6)
        ax.set_ylabel("contamination fraction")
        ax.set_title(title)
        ax.grid(False)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
    axes[0].tick_params(labelbottom=False)
    axes[1].set_xticks(np.arange(1, len(order) + 1))
    axes[1].set_xticklabels(order, rotation=45, ha="right")
    axes[1].set_ylim(0.0, 1.0)
    fig.tight_layout()
    save_fig(fig, out_prefix, formats, dpi)


def draw_effect_maps(coords: np.ndarray, rho: np.ndarray,
                     removed_frac: np.ndarray, out_prefix: str,
                     formats: List[str], dpi: int) -> None:
    """Input embedding colored by per-cell rho and removed UMI fraction."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2))
    for ax, values, title, cbar_label in (
            (axes[0], rho, "estimated contamination (rho)",
             "contamination fraction (rho)"),
            (axes[1], removed_frac, "removed UMI fraction",
             "removed UMI fraction (1 - after/before)")):
        order = np.argsort(values, kind="stable")
        sc = ax.scatter(coords[order, 0], coords[order, 1], c=values[order],
                        s=2, cmap="magma", vmin=0.0, vmax=1.0, rasterized=True)
        fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.02).set_label(cbar_label)
        ax.set_xlabel("UMAP1")
        ax.set_ylabel("UMAP2")
        ax.set_title(title)
        ax.grid(False)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
    fig.tight_layout()
    save_fig(fig, out_prefix, formats, dpi)


def stage_figures(per_cell: pd.DataFrame, coords: Optional[np.ndarray],
                  removed_frac: np.ndarray, args: argparse.Namespace,
                  outdir: str) -> None:
    """Render the two validation figures (multi-format)."""
    if args.skip_figures:
        return
    formats = args.formats or ["png"]
    fig_dir = os.path.join(outdir, "figure")
    os.makedirs(fig_dir, exist_ok=True)
    draw_rho_violin(per_cell, os.path.join(fig_dir, "fig1_contamination_rho"),
                    formats, args.dpi)
    if coords is not None:
        draw_effect_maps(coords, per_cell["rho"].to_numpy(), removed_frac,
                         os.path.join(fig_dir, "fig2_umap_effect"),
                         formats, args.dpi)


# ---------------------------------------------------------------------------
# corrected h5ad and run summary
# ---------------------------------------------------------------------------

def write_corrected_h5ad(template_obs: pd.DataFrame, template_var: pd.DataFrame,
                         corrected: sparse.csr_matrix,
                         params: Dict[str, Any], path: str) -> None:
    """Write the corrected h5ad in the input merged file's structural contract.

    X = layers['counts'] = corrected counts (float32), obs/var copied from
    the counts template; no extra obsm/uns/layers, so the file is a drop-in
    swap of the merged h5ad for downstream scanpy consumption.
    """
    import anndata as ad

    ad.settings.allow_write_nullable_strings = True

    counts = corrected.tocsr().astype(np.float32)
    adata = ad.AnnData(
        X=counts.copy(),
        obs=template_obs.copy(),
        var=template_var.copy(),
        layers={"counts": counts},
    )
    tmp = path + ".tmp"
    adata.write_h5ad(tmp)
    os.replace(tmp, path)
    logger.info("wrote %s (merged-contract corrected counts)", path)


def build_run_summary(args: argparse.Namespace, source_names: np.ndarray,
                      info_list: List[Dict[str, Any]], rho_first: np.ndarray,
                      panel_stats: pd.DataFrame) -> Dict[str, Any]:
    """Assemble the run summary (parameters, inputs, convergence, key numbers)."""
    inputs = {}
    st = os.stat(args.counts_h5ad)
    inputs["counts_h5ad"] = {"path": os.path.abspath(args.counts_h5ad),
                             "size": st.st_size, "mtime": st.st_mtime}
    return {
        "parameters": {k: v for k, v in vars(args).items()
                       if k not in ("force_rerun", "log")},
        "inputs": inputs,
        "sources": source_names.tolist(),
        "em": info_list,
        "rho_summary": {
            "q1": float(np.quantile(rho_first, 0.25)),
            "median": float(np.median(rho_first)),
            "q3": float(np.quantile(rho_first, 0.75)),
            "frac_cells_corrected": float((rho_first >= args.min_rho).mean()),
        },
        "panels": panel_stats["panel"].unique().tolist(),
    }


# ---------------------------------------------------------------------------
# caching and CLI
# ---------------------------------------------------------------------------

def run_fingerprint(args: argparse.Namespace) -> str:
    """Fingerprint of input files (path/size/mtime) plus every CLI parameter."""
    parts: List[str] = []
    st = os.stat(args.counts_h5ad)
    parts.append(f"{os.path.abspath(args.counts_h5ad)}|{st.st_size}|{st.st_mtime_ns}")
    for key, value in sorted(vars(args).items()):
        if key not in ("counts_h5ad", "force_rerun"):
            parts.append(f"{key}={value}")
    return hashlib.sha1("\n".join(parts).encode()).hexdigest()


def cache_hit(outdir: str, fingerprint: str) -> bool:
    """True when the stamp matches and every expected output exists."""
    stamp = os.path.join(outdir, ".decontamination_stamp.json")
    if not os.path.isfile(stamp):
        return False
    with open(stamp, encoding="utf-8") as fh:
        if json.load(fh).get("fingerprint") != fingerprint:
            return False
    return all(os.path.isfile(os.path.join(outdir, rel)) for rel in EXPECTED_OUTPUTS)


def write_stamp(outdir: str, fingerprint: str) -> None:
    """Write the cache stamp atomically."""
    stamp = os.path.join(outdir, ".decontamination_stamp.json")
    tmp = stamp + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump({"fingerprint": fingerprint}, fh)
    os.replace(tmp, stamp)


def parse_panels(value: str) -> Dict[str, List[str]]:
    """Parse --panels: inline JSON object or a path to one."""
    text = value if value.strip().startswith("{") else None
    if text is None:
        if not os.path.isfile(value):
            raise FileNotFoundError(f"--panels file not found: {value}")
        with open(value, encoding="utf-8") as fh:
            text = fh.read()
    panels = json.loads(text)
    if not isinstance(panels, dict) or not panels:
        raise ValueError("--panels must be a non-empty JSON object {panel_name: [genes]}")
    return {str(k): [str(g) for g in v] for k, v in panels.items()}


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description="Co-encapsulation / ambient RNA decontamination for scRNA-seq")
    parser.add_argument("-c", "--counts-h5ad", required=True,
                        help="h5ad with full-gene integer counts (scanpy merged h5ad)")
    parser.add_argument("-o", "--outdir", required=True, help="output directory")
    parser.add_argument("-l", "--log", default="", help="log file (also logs to stdout)")
    parser.add_argument("-s", "--sample-key", default="sample_id",
                        help="obs column holding sample ids (default: sample_id)")
    parser.add_argument("-g", "--est-gene-min-umis", type=int, required=True,
                        help="min total UMIs for a gene to enter the estimation set")
    parser.add_argument("-m", "--min-rho", type=float, required=True,
                        help="cells with rho below this keep their counts unchanged")
    parser.add_argument("-r", "--rounding", required=True,
                        choices=["floor", "round", "none"],
                        help="how corrected counts are finalized")
    parser.add_argument("-p", "--panels", required=True,
                        help="validation panels: inline JSON or JSON file "
                             "{panel_name: [genes]}")
    parser.add_argument("-b", "--batch-key", default="",
                        help="obs column for Harmony batch correction in the "
                             "embedding stage (empty = no integration)")
    parser.add_argument("-P", "--per-sample", action="store_true",
                        help="estimate source profiles within each sample")
    parser.add_argument("-M", "--min-source-cells", type=int, default=20,
                        help="sources with fewer cells are not modeled; their "
                             "cells stay uncorrected (default: 20)")
    parser.add_argument("-R", "--refit-rounds", type=int, default=2,
                        help="iterative profile refit rounds (default: 2)")
    parser.add_argument("-B", "--batch-size", type=int, default=1024,
                        help="EM/subtraction batch size in cells (default: 1024)")
    parser.add_argument("-i", "--max-iter", type=int, default=200,
                        help="EM iteration cap (default: 200)")
    parser.add_argument("-T", "--tol", type=float, default=1e-6,
                        help="EM convergence tolerance (default: 1e-6)")
    parser.add_argument("-n", "--n-top-genes", type=int, default=3000,
                        help="HVGs for the embedding stage (default: 3000)")
    parser.add_argument("-C", "--n-pcs", type=int, default=50,
                        help="PCs for the embedding stage (default: 50)")
    parser.add_argument("-N", "--n-neighbors", type=int, default=50,
                        help="kNN neighbours for the embedding stage (default: 50)")
    parser.add_argument("-d", "--min-dist", type=float, default=0.1,
                        help="UMAP min_dist (default: 0.1)")
    parser.add_argument("-S", "--spread", type=float, default=0.8,
                        help="UMAP spread (default: 0.8)")
    parser.add_argument("-q", "--cluster-resolution", type=float, default=1.0,
                        help="Leiden resolution for label-free mode (default: 1.0)")
    parser.add_argument("-e", "--seed", type=int, default=0,
                        help="random seed for the embedding pair (default: 0)")
    parser.add_argument("-f", "--format", action="append", dest="formats",
                        help="image format, repeatable (default: png)")
    parser.add_argument("-D", "--dpi", type=int, default=300,
                        help="raster dpi (default: 300)")
    parser.add_argument("-x", "--skip-embedding", action="store_true",
                        help="skip the UMAP stage (tables only)")
    parser.add_argument("-X", "--skip-figures", action="store_true",
                        help="skip figure rendering")
    parser.add_argument("-F", "--force-rerun", action="store_true",
                        help="ignore the cache stamp and recompute")
    return parser.parse_args()


def main() -> None:
    """Orchestrate: load -> estimate -> correct -> tables -> embedding -> figures."""
    args = parse_args()
    global logger
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
        logger = setup_logger("decontamination", log_file=args.log, stream=sys.stdout)
    os.makedirs(args.outdir, exist_ok=True)
    fingerprint = run_fingerprint(args)
    if not args.force_rerun and cache_hit(args.outdir, fingerprint):
        logger.info("cache hit (fingerprint %s); outputs in %s are up to date",
                    fingerprint, args.outdir)
        return
    panels = parse_panels(args.panels)
    counts, template_obs, template_var = load_counts_h5ad(args.counts_h5ad)
    obs = resolve_labels(args, counts, template_obs, template_obs.index)
    var_names = template_var.index
    labels = obs["cluster"].to_numpy()
    source_ids, source_names, codes, source_label_codes, label_codes = build_source_ids(
        obs, "cluster", args.sample_key, args.per_sample)
    source_sizes = np.bincount(codes, minlength=len(source_names))
    cell_ok = source_sizes[codes] >= args.min_source_cells
    if not cell_ok.any():
        raise ValueError(
            f"every source has < {args.min_source_cells} cells; lower "
            "--min-source-cells or drop --per-sample"
        )
    if not cell_ok.all():
        logger.warning("%d cells belong to sources with < %d cells; left uncorrected",
                       int((~cell_ok).sum()), args.min_source_cells)
    est_idx = select_estimation_genes(counts, args.est_gene_min_umis)
    corrected_fit, beta_fit, rho_first_fit, rho_last_fit, info_list = refine_contamination(
        counts[cell_ok], est_idx, codes[cell_ok], source_label_codes, label_codes[cell_ok],
        len(source_names), args)
    corrected = assemble_corrected(counts, corrected_fit, cell_ok)
    beta, rho_first, rho_last = scatter_fit_results(beta_fit, rho_first_fit,
                                                    rho_last_fit, cell_ok,
                                                    len(source_names))
    per_cell, panel_stats = stage_tables(obs, source_ids, beta, source_names,
                                         source_label_codes, label_codes,
                                         rho_first, rho_last, est_idx, counts,
                                         var_names, labels, panels, corrected, args.outdir)
    umap_before, umap_after = stage_embedding(counts, corrected, obs, labels,
                                              args, args.outdir)
    write_corrected_h5ad(template_obs, template_var, corrected,
                         vars(args), os.path.join(args.outdir, "decontaminated.h5ad"))
    before_totals = np.asarray(counts.sum(axis=1)).ravel()
    after_totals = np.asarray(corrected.sum(axis=1)).ravel()
    removed_frac = np.where(before_totals > 0,
                            1.0 - after_totals / np.maximum(before_totals, 1),
                            0.0)
    stage_figures(per_cell, umap_before, removed_frac, args, args.outdir)
    summary = build_run_summary(args, source_names, info_list, rho_first, panel_stats)
    with open(os.path.join(args.outdir, "run_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, ensure_ascii=False, default=str)
    write_stamp(args.outdir, fingerprint)
    logger.info("decontamination finished; outputs in %s", args.outdir)


if __name__ == "__main__":
    main()
