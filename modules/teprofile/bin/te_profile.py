#!/usr/bin/env python3
"""TE profile module engine: three-layer TE-expression characterization.

Layer 1 (baseline): per-CELL-TYPE intrinsic TE features — TE fraction
distribution, depth-normalized absolute TE output, TE family composition
(Alu/L1/L2/MIR/ERV...), gene-program health (detected genes). Answers
"what does each cell type's TE expression normally look like".

Layer 2 (outlier subpopulations): per-cluster deviation from the SAME
cell-type background — fold-enrichment of absolute TE output, TE fraction
shift, family-composition shift (Aitchison distance vs a bootstrap
null of same-size lineage subsets — adaptive, size-aware). Reports EVERY cluster's deviation profile (no winner
election; "no outlier" is a valid outcome). Collapsed clusters (low gene
output, normal TE output) are labelled as such rather than mislabelled
"TE-dominant".

Layer 3 (remodeling): per cell type, young-vs-aged shift of the layer-1
features (baseline up-shift) AND per-cluster size shift (subpopulation
expansion), computed from sample grouping (-g) or explicit contrasts (-c).
When configured, te_profile_remodeling.csv is always written (zero rows
when no comparison survives the per-side cell-count filter); when neither
is configured, layer 3 is skipped with a notice.

Outputs (outdir):
  te_profile_baseline.csv        per (tissue, cell_type): feature summaries
  te_profile_clusters.csv        per (tissue, cluster): deviation profile
  te_profile_remodeling.csv      per (tissue, cell_type): layer-3 shifts
                                 (only when layer 3 is configured)
  baseline_te_fraction_<t>.<fmt> two-panel violin: TE fraction and
                                 HK-normalized TE output by cell type
  baseline_family_comp_<t>.<fmt> stacked bars: family composition per type
  cluster_deviation_<t>.<fmt>    per-cluster deviation panel (3 metrics)
  remodeling_shift_<t>.<fmt>     layer-3 shift summary (per comparison)
  te_profile.stamp.json          cache fingerprint (see below)

Figures are written per requested format (default png); ``--formats`` with
no values turns figure output off entirely.

Caching (opt-in, default OFF): with -u/--use-cache (or
Params.teprofile.use_cache) the input h5ads (path+size+mtime), the script
itself and every output-affecting parameter are fingerprinted into
te_profile.stamp.json; on a rerun with unchanged inputs/parameters and
complete outputs the computation is skipped (cache hit). Without the flag
nothing is cached or skipped — every run recomputes and no stamp is
written.

Housekeeping normalization: absolute TE output is normalized per cell by a
housekeeping gene set (HK flag; default the intersection of a curated
human/macaque list with the data's gene symbols). te_norm = TE_counts /
max(sum(HK counts), eps). This kills sequencing-depth mixing WITHOUT the
denominator collapse of te_pct (HK genes are not the whole transcriptome,
so gene-program collapse does not deflate the normalizer as strongly).

Memory: each tissue's h5ad pair is loaded whole (anndata requirement) and
the merged count matrix is densified once — budget about 4x the merged
h5ad file size in RAM per tissue.

Usage:
    # what the te_profile rule executes (layers 1-2, all tissues)
    python te_profile.py -i <indir>/5_combine_h5ad -o <outdir>/diff/te_profile \
        -t ovaries,Uterus -f 1.5 -n 200 -d 300 --formats png --log <logdir>/te_profile.log

    # layer 3 via explicit contrasts (-c repeatable)
    python te_profile.py -i <indir> -o <outdir> -t Uterus \
        -c 'Uterus|sham->POI|zigong-21310|ZIGONG-21224'

    # layer 3 via sample grouping; PNG + PDF figures; opt into the cache
    python te_profile.py -i <indir> -o <outdir> -t ovaries,Uterus \
        -g 'young:luanchao-21310-10XSC3;aged:luanchao-11238-10XSC3' \
        --formats png pdf -u
"""
from __future__ import annotations

import argparse
import json
import logging
import os
import sys
import warnings
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, TextIO, Tuple

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

warnings.filterwarnings("ignore")

import scanpy as sc  # noqa: E402

CellMetrics = Dict[str, Any]
PlotFormat = str

VALID_FORMATS: Tuple[str, ...] = ("png", "pdf", "svg", "ps", "eps", "tif",
                                  "tiff", "jpg", "jpeg", "pgf", "raw", "rgba")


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


logger = setup_logger("te_profile", stream=sys.stdout)

HK_CANDIDATES: Tuple[str, ...] = (
    "ACTB", "GAPDH", "RPL13A", "RPLP0", "HPRT1", "TBP", "PPIA", "B2M",
    "SDHA", "YWHAZ", "UBC", "PGK1", "RPL4", "RPS18", "RPLP1", "FTL",
)

LAYER3_COLUMNS: Tuple[str, ...] = (
    "tissue", "comparison", "cell_type",
    "te_pct_median[ref]", "te_pct_median[exp]", "te_pct_shift",
    "te_norm_median[ref]", "te_norm_median[exp]", "te_norm_shift",
    "n_cells[ref]", "n_cells[exp]",
)


def resolve_formats(image_formats: Optional[Sequence[PlotFormat]]) -> List[PlotFormat]:
    """Validate figure formats; None defaults to ["png"], [] means no figures.

    Raises ValueError listing the valid formats when an entry is unknown.
    """
    if image_formats is None:
        return ["png"]
    bad = [f for f in image_formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(map(str, bad))}; "
            f"valid formats: {', '.join(VALID_FORMATS)}")
    return list(image_formats)


def load(root: str, tissue: str) -> Tuple[sc.AnnData, sc.AnnData]:
    """Read the merged/auto h5ad pair for one tissue and intersect cells.

    Both files are read whole into memory (anndata requirement). Returns
    (merged, auto) restricted to their shared obs_names.
    """
    merged = sc.read_h5ad(f"{root}/{tissue}/{tissue}_scTE_merged.h5ad")
    auto = sc.read_h5ad(f"{root}/{tissue}/{tissue}_scTE_auto.h5ad")
    common = merged.obs_names.intersection(auto.obs_names)
    merged, auto = merged[common].copy(), auto[common].copy()
    return merged, auto


def cell_metrics(merged: sc.AnnData) -> CellMetrics:
    """Per-cell TE/gene metrics from the merged count matrix.

    Densifies ``layers["counts"]`` (or ``X``) once. Returns a dict with
    ``te_abs``, ``te_pct``, ``te_norm``, ``gene_abs``, ``n_gene`` (per-cell
    float arrays), ``hk_mode`` ("housekeeping" when >= 5 HK genes matched,
    else "all_genes"), ``is_te`` (per-var bool array) and ``X`` (dense
    matrix).
    """
    X = merged.layers["counts"] if "counts" in merged.layers else merged.X
    X = np.asarray(X.todense() if hasattr(X, "todense") else X)
    is_te = merged.var["gene_type"].astype(str).values == "TE"
    var_names = merged.var_names.astype(str).values
    hk_idx = [i for i, g in enumerate(var_names) if (not is_te[i]) and
              any(g == h or g.startswith(h + ".") for h in HK_CANDIDATES)]
    if len(hk_idx) < 5:
        hk_idx = np.where(~is_te)[0]
        hk_mode = "all_genes"
    else:
        hk_mode = "housekeeping"
    te = X[:, is_te].sum(1).astype(float)
    tot = X.sum(1).astype(float)
    hk = X[:, hk_idx].sum(1).astype(float)
    eps = 1.0
    return {
        "te_abs": te,
        "te_pct": te / np.maximum(tot, 1.0) * 100.0,
        "te_norm": te / np.maximum(hk, eps) * 100.0,
        "gene_abs": tot - te,
        "n_gene": (X[:, ~is_te] > 0).sum(1).astype(float),
        "hk_mode": hk_mode,
        "is_te": is_te,
        "X": X,
    }


def family_share_matrix(cm: CellMetrics, merged: sc.AnnData) -> Tuple[List[str], np.ndarray]:
    """Per-cell TE family share matrix (cells x families).

    Families come from ``var["family_id"]`` (all "unknown" when the column
    is absent). Each cell's share vector is its family-wise TE counts over
    its total TE counts (all-zero row when the cell has no TE counts).
    Returns ``(families, shares)`` with ``families`` sorted.
    """
    fam = merged.var["family_id"].astype(str).values if "family_id" in merged.var \
        else np.array(["unknown"] * merged.n_vars)
    te_cols = np.where(cm["is_te"])[0]
    fams = sorted(set(fam[te_cols].tolist()))
    fam_idx = {f: i for i, f in enumerate(fams)}
    indicator = np.zeros((len(te_cols), len(fams)))
    indicator[np.arange(len(te_cols)), [fam_idx[f] for f in fam[te_cols]]] = 1.0
    agg = cm["X"][:, te_cols] @ indicator
    share = agg / np.maximum(agg.sum(1, keepdims=True), 1e-9)
    return fams, share


def clr(x: np.ndarray, eps: float = 1e-6) -> np.ndarray:
    """Centered log-ratio transform of a compositional vector."""
    x = np.asarray(x, dtype=float) + eps
    return np.log(x / np.exp(np.log(x).mean(axis=-1, keepdims=True)))


def aitchison(a: np.ndarray, b: np.ndarray) -> float:
    """Aitchison distance between two compositional vectors."""
    return float(np.linalg.norm(clr(a) - clr(b)))


def _share_mean(fam_share: np.ndarray, idx: np.ndarray) -> np.ndarray:
    """Mean family-share vector for cells at integer indices idx."""
    return fam_share[idx].mean(axis=0)


def layer1_baseline(auto: sc.AnnData, fams: List[str], fam_share: np.ndarray,
                    cm: CellMetrics, tissue: str) -> pd.DataFrame:
    """Layer 1: per-cell-type baseline TE features for one tissue.

    Returns one row per cell type with TE fraction/output quantiles, the
    median detected-gene count and the dominant TE family.
    """
    ct = auto.obs["cell_type"].astype(str).values
    rows = []
    for t in sorted(set(ct)):
        m = ct == t
        rows.append({
            "tissue": tissue, "cell_type": t, "n_cells": int(m.sum()),
            "te_pct_median": float(np.median(cm["te_pct"][m])),
            "te_pct_q25": float(np.percentile(cm["te_pct"][m], 25)),
            "te_pct_q75": float(np.percentile(cm["te_pct"][m], 75)),
            "te_norm_median": float(np.median(cm["te_norm"][m])),
            "te_norm_q25": float(np.percentile(cm["te_norm"][m], 25)),
            "te_norm_q75": float(np.percentile(cm["te_norm"][m], 75)),
            "n_gene_median": float(np.median(cm["n_gene"][m])),
            "top_family": fams[int(np.argmax(fam_share[m].mean(axis=0)))],
        })
    return pd.DataFrame(rows)


def layer2_clusters(auto: sc.AnnData, cm: CellMetrics, fam_share: np.ndarray,
                    tissue: str, fe_cut: float, n_boot: int,
                    rng_seed: int) -> pd.DataFrame:
    """Per-cluster deviation with ADAPTIVE composition threshold.

    The Aitchison distance has no universal absolute scale (it grows with
    family count, depth, and SHRINKS with cluster size via sampling noise),
    so a fixed cutoff is meaningless (real data: every cluster sits >2.0).
    Instead each cluster is compared against a BOOTSTRAP NULL of same-size
    random subsets drawn from its own lineage background: the observed
    distance must exceed the null's quantile (comp_q) to count as a
    composition shift. This auto-calibrates for cluster size — a small
    cluster needs a larger distance to stand out.

    fe display for collapsed clusters: when the gene program collapses the
    HK normalizer itself deflates (HK genes drop too), inflating te_norm;
    the honest display for collapsed rows is fe computed on RAW te counts
    ratio (te_abs_median ratio), labeled fe_raw. Non-collapsed rows keep
    the HK-normalized fe.

    Returns one row per Leiden cluster with the deviation metrics and a
    label ("typical" / "te_enriched" / "te_outlier" / "collapsed").
    """
    leiden = auto.obs["leiden"].astype(str).values
    ct = auto.obs["cell_type"].astype(str).values
    rng = np.random.default_rng(rng_seed)
    rows = []
    for c in sorted(set(leiden)):
        m = leiden == c
        ct_c = Counter(ct[m]).most_common(1)[0][0]
        bg = (ct == ct_c) & ~m
        if bg.sum() < 30:
            bg = ~m
        gene_ratio = float(np.median(cm["n_gene"][m]) / max(np.median(cm["n_gene"][bg]), 1e-9))
        collapsed = gene_ratio < 0.7
        fe_hk = float(np.median(cm["te_norm"][m]) / max(np.median(cm["te_norm"][bg]), 1e-9))
        fe_raw = float(np.median(cm["te_abs"][m]) / max(np.median(cm["te_abs"][bg]), 1e-9))
        fe = fe_raw if collapsed else fe_hk
        pct_shift = float(np.median(cm["te_pct"][m]) - np.median(cm["te_pct"][bg]))
        bg_idx = np.where(bg)[0]
        c_idx = np.where(m)[0]
        s_bg = _share_mean(fam_share, bg_idx)
        aD = aitchison(_share_mean(fam_share, c_idx), s_bg)
        n_c = len(c_idx)
        null = np.empty(n_boot)
        for b in range(n_boot):
            sub = rng.choice(bg_idx, size=min(n_c, len(bg_idx)), replace=False)
            null[b] = aitchison(_share_mean(fam_share, sub), s_bg)
        aD_null_q = float(np.quantile(null, 0.95))
        comp_outlier = bool(aD > aD_null_q)
        te_high = (fe >= fe_cut) and not collapsed
        label = ("collapsed" if collapsed else
                 ("te_outlier" if (te_high and comp_outlier) else
                  ("te_enriched" if te_high else "typical")))
        rows.append({
            "tissue": tissue, "cluster": c, "cell_type": ct_c,
            "n_cells": int(m.sum()),
            "te_norm_median": float(np.median(cm["te_norm"][m])),
            "fe_vs_lineage": fe, "fe_type": "raw" if collapsed else "hk_norm",
            "te_pct_shift": pct_shift,
            "n_gene_ratio": gene_ratio, "family_aitchison": aD,
            "aitchison_null_q95": aD_null_q, "comp_outlier": comp_outlier,
            "collapsed": collapsed, "label": label,
        })
    return pd.DataFrame(rows)


def layer3_remodeling(auto: sc.AnnData, cm: CellMetrics, tissue: str,
                      group_by: Dict[str, str],
                      contrasts: List[Dict[str, Any]]) -> Optional[pd.DataFrame]:
    """Per cell type: TE-feature shift between sample groups.

    Comparisons = explicit contrasts scoped to this tissue (each carries
    its own label and two sample sets; a surgical design contributes
    several) PLUS the legacy global two-group map when both of its groups
    have samples in this tissue. Returns a DataFrame with a `comparison`
    column (long format, one row per tissue x comparison x cell type) or
    None when no comparison is applicable.
    """
    sid = auto.obs["sample_id"].astype(str).values
    ct = auto.obs["cell_type"].astype(str).values
    comps = []
    for c in contrasts:
        if c["tissue"] == tissue:
            comps.append((c["label"], c["a"], c["b"]))
    if group_by:
        groups = list(dict.fromkeys(group_by.values()))
        if len(groups) >= 2:
            g0, g1 = groups[0], groups[1]
            s0 = [s for s, g in group_by.items() if g == g0]
            s1 = [s for s, g in group_by.items() if g == g1]
            if np.isin(sid, s0).any() and np.isin(sid, s1).any():
                comps.append((f"{g0}→{g1}", s0, s1))
    if not comps:
        return None
    rows = []
    for label, sa, sb in comps:
        for t in sorted(set(ct)):
            m_t = ct == t
            m0 = m_t & np.isin(sid, sa)
            m1 = m_t & np.isin(sid, sb)
            if m0.sum() < 20 or m1.sum() < 20:
                continue
            rows.append({
                "tissue": tissue, "comparison": label, "cell_type": t,
                "te_pct_median[ref]": float(np.median(cm["te_pct"][m0])),
                "te_pct_median[exp]": float(np.median(cm["te_pct"][m1])),
                "te_pct_shift": float(np.median(cm["te_pct"][m1]) - np.median(cm["te_pct"][m0])),
                "te_norm_median[ref]": float(np.median(cm["te_norm"][m0])),
                "te_norm_median[exp]": float(np.median(cm["te_norm"][m1])),
                "te_norm_shift": float(np.median(cm["te_norm"][m1]) - np.median(cm["te_norm"][m0])),
                "n_cells[ref]": int(m0.sum()), "n_cells[exp]": int(m1.sum()),
            })
    return pd.DataFrame(rows) if rows else None


def _violin_by_type(ax: Any, values: np.ndarray, ct: np.ndarray,
                    title: str, ylabel: str) -> None:
    """Draw one violin panel of per-cell values grouped by cell type."""
    order = sorted(set(ct), key=lambda t: -np.median(values[ct == t]))
    data = [values[ct == t] for t in order]
    vp = ax.violinplot(data, showmedians=True, widths=0.8)
    for b in vp["bodies"]:
        b.set_facecolor("#7fa8c9"); b.set_alpha(0.7)
    for key in ("cmedians", "cbars"):
        vp[key].set_color("#2c3e50")
    ax.set_xticks(range(1, len(order) + 1))
    ax.set_xticklabels([f"{t}\n(n={int((ct==t).sum())})" for t in order],
                       rotation=60, ha="right", fontsize=7)
    ax.set_title(title, fontsize=11)
    ax.set_ylabel(ylabel, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)


def fig_baseline(cm: CellMetrics, auto: sc.AnnData, tissue: str,
                 outdir: str, hk_mode: str,
                 image_formats: Optional[Sequence[PlotFormat]] = None) -> None:
    """Two-panel violin figure: TE fraction and HK-normalized TE output."""
    fmts = resolve_formats(image_formats)
    if not fmts:
        return
    ct = auto.obs["cell_type"].astype(str).values
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.2))
    _violin_by_type(axes[0], cm["te_pct"], ct,
                    f"{tissue} — TE fraction by cell type",
                    "TE fraction (%)")
    safe = np.maximum(cm["te_norm"], 1e-2)
    _violin_by_type(axes[1], safe, ct,
                    f"{tissue} — TE output per 100 {'HK' if hk_mode=='housekeeping' else 'gene'} counts (log)",
                    "TE counts per 100 housekeeping counts (log scale)")
    axes[1].set_yscale("log")
    fig.tight_layout()
    for fmt in fmts:
        fig.savefig(f"{outdir}/baseline_te_fraction_{tissue}.{fmt}", dpi=DPI,
                    facecolor="white")
    plt.close(fig)


def fig_family_comp(cm: CellMetrics, fams: List[str], fam_share: np.ndarray,
                    auto: sc.AnnData, tissue: str, outdir: str,
                    image_formats: Optional[Sequence[PlotFormat]] = None) -> None:
    """Stacked bars: mean TE family composition per cell type (top 8 + other)."""
    fmts = resolve_formats(image_formats)
    if not fmts:
        return
    ct = auto.obs["cell_type"].astype(str).values
    types = sorted(set(ct), key=lambda t: -np.median(cm["te_pct"][ct == t]))
    M = np.vstack([fam_share[ct == t].mean(axis=0) for t in types])
    top = np.argsort(-M.mean(0))[:8]
    keep = M[:, top]
    other = M.sum(1) - keep.sum(1)
    M2 = np.hstack([keep, other[:, None]])
    labels = [fams[i] for i in top] + ["other"]
    fig, ax = plt.subplots(figsize=(10, max(4, 0.5 * len(types))))
    left = np.zeros(len(types))
    cmap = plt.cm.tab20
    for j, lab in enumerate(labels):
        ax.barh(range(len(types)), M2[:, j], left=left, label=lab,
                color=cmap(j % 20))
        left += M2[:, j]
    ax.set_yticks(range(len(types)))
    ax.set_yticklabels([f"{t} (n={int((ct==t).sum())})" for t in types], fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("fraction of TE transcripts by family")
    ax.set_title(f"{tissue} — TE family composition by cell type")
    ax.legend(fontsize=7, ncol=1, loc="upper left",
              bbox_to_anchor=(1.02, 1.0), frameon=False,
              title="TE family", title_fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for fmt in fmts:
        fig.savefig(f"{outdir}/baseline_family_comp_{tissue}.{fmt}", dpi=DPI,
                    facecolor="white", bbox_inches="tight")
    plt.close(fig)


def fig_cluster_dev(tab: pd.DataFrame, tissue: str, outdir: str,
                    fe_cut: float,
                    image_formats: Optional[Sequence[PlotFormat]] = None) -> None:
    """Three-panel per-cluster deviation figure (fe, composition shift, genes)."""
    fmts = resolve_formats(image_formats)
    if not fmts:
        return
    order = tab.sort_values("fe_vs_lineage", ascending=False)
    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    y = np.arange(len(order))
    labels = [f"{r.cluster} ({r.cell_type[:16]}, n={r.n_cells}"
              f"{', fe:raw' if r.fe_type == 'raw' else ''})"
              for r in order.itertuples()]
    color_map = {"te_outlier": "#c0392b", "te_enriched": "#e67e22",
                 "collapsed": "#7f8c8d", "typical": "#bdc3c7"}
    colors = [color_map.get(r.label, "#bdc3c7") for r in order.itertuples()]
    axes[0].barh(y, order["fe_vs_lineage"], color=colors)
    axes[0].axvline(fe_cut, ls="--", lw=1, color="#333")
    axes[0].set_xlabel("TE output fold-change vs same-lineage background")
    axes[1].barh(y, order["family_aitchison"], color=colors)
    axes[1].scatter(order["aitchison_null_q95"], y, marker="|", s=200,
                    color="#333333", linewidths=1.2, zorder=5,
                    label="null q95 (adaptive)")
    axes[1].legend(fontsize=7, loc="lower right")
    axes[1].set_xlabel("TE family-composition shift\n(| = size-matched null 95th percentile)")
    axes[2].barh(y, order["n_gene_ratio"], color=colors)
    axes[2].axvline(0.7, ls="--", lw=1, color="#333")
    axes[2].set_xlabel("detected-gene ratio vs same-lineage background")
    for ax in axes:
        ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=6)
        ax.invert_yaxis()
        ax.spines[["top", "right"]].set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in color_map.values()]
    fig.legend(handles, color_map.keys(), fontsize=8, ncol=4,
               loc="lower center", bbox_to_anchor=(0.5, -0.02), frameon=False)
    fig.suptitle(f"{tissue} — cluster deviation from lineage background", y=1.02)
    fig.tight_layout()
    for fmt in fmts:
        fig.savefig(f"{outdir}/cluster_deviation_{tissue}.{fmt}", dpi=DPI,
                    facecolor="white", bbox_inches="tight")
    plt.close(fig)


def fig_remodeling(tab: Optional[pd.DataFrame], tissue: str, outdir: str,
                   groups: List[str],
                   image_formats: Optional[Sequence[PlotFormat]] = None) -> None:
    """Long-format remodeling table -> one sub-panel per comparison."""
    fmts = resolve_formats(image_formats)
    if not fmts:
        return
    if tab is None or not len(tab):
        fig, ax = plt.subplots(figsize=(6, 3))
        ax.text(0.5, 0.5, f"{tissue}: no applicable comparison\n"
                "(no contrast targets this tissue / <20 cells per side)",
                ha="center", va="center", fontsize=10)
        ax.axis("off")
        for fmt in fmts:
            fig.savefig(f"{outdir}/remodeling_shift_{tissue}.{fmt}", dpi=DPI,
                        facecolor="white")
        plt.close(fig)
        return
    comps = list(dict.fromkeys(tab["comparison"].tolist()))
    n = len(comps)
    per_comp = [len(tab[tab["comparison"] == c]) for c in comps]
    row_h = 0.34
    fig_h = sum(per_comp) * row_h + 2.2 * n + 0.8
    fig, axes_grid = plt.subplots(n, 2,
                                  figsize=(14.0, fig_h),
                                  squeeze=False,
                                  gridspec_kw={"width_ratios": [1, 1]})
    for k, comp in enumerate(comps):
        sub = tab[tab["comparison"] == comp]
        y = np.arange(len(sub))
        labels = [f"{ct} (n={a}\u2192{b})" for ct, a, b in
                  zip(sub["cell_type"].values,
                      sub["n_cells[ref]"].values, sub["n_cells[exp]"].values)]
        ax_pct, ax_norm = axes_grid[k]
        ax_pct.barh(y, sub["te_pct_shift"], height=0.62, color="#7fa8c9")
        ax_pct.axvline(0, color="#333", lw=0.8)
        ax_pct.set_yticks(y); ax_pct.set_yticklabels(labels, fontsize=8)
        ax_pct.invert_yaxis()
        ax_pct.set_xlabel("\u0394 TE fraction (pp)", fontsize=9)
        ax_pct.set_title(f"{comp}", fontsize=11, loc="left")
        ax_pct.spines[["top", "right"]].set_visible(False)
        ax_norm.barh(y, sub["te_norm_shift"], height=0.62, color="#c0392b")
        ax_norm.axvline(0, color="#333", lw=0.8)
        ax_norm.set_yticks(y); ax_norm.set_yticklabels([])
        ax_norm.invert_yaxis()
        ax_norm.set_xlabel("\u0394 TE counts per 100 HK counts", fontsize=9)
        ax_norm.spines[["top", "right"]].set_visible(False)
    fig.suptitle(f"{tissue} \u2014 TE-feature shift per cell type "
                 f"(left: fraction, right: output)", y=1.0)
    fig.tight_layout()
    for fmt in fmts:
        fig.savefig(f"{outdir}/remodeling_shift_{tissue}.{fmt}", dpi=DPI,
                    facecolor="white", bbox_inches="tight")
    plt.close(fig)


DPI = 300


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse CLI arguments (see the module docstring Usage block)."""
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--indir", required=True,
                    help="combine_h5ad root holding <tissue>/<tissue>_scTE_{merged,auto}.h5ad")
    ap.add_argument("-o", "--outdir", required=True, help="output directory")
    ap.add_argument("-t", "--tissues", default="ovaries,Uterus",
                    help="comma-separated tissue keys (default: %(default)s)")
    ap.add_argument("-d", "--dpi", type=int, default=300,
                    help="figure resolution (default: %(default)s)")
    ap.add_argument("-F", "--formats", nargs="*", default=None, metavar="FMT",
                    help="figure formats (default: png); bare --formats turns "
                         "figures off")
    ap.add_argument("-f", "--fe-cut", type=float, default=1.5,
                    help="layer-2 TE-enrichment cutoff (fold vs lineage; default: %(default)s)")
    ap.add_argument("-n", "--n-boot", type=int, default=200,
                    help="bootstrap resamples for the composition null (default: %(default)s)")
    ap.add_argument("-s", "--seed", type=int, default=0,
                    help="bootstrap RNG seed (default: %(default)s)")
    ap.add_argument("-g", "--groups", default="",
                    help="sample grouping for layer 3: 'young:s1,s2;aged:s3,s4'")
    ap.add_argument("-c", "--contrasts", action="append", default=[],
                    help="explicit comparison (repeatable): "
                         "'tissue|label|ref_samples|exp_samples' e.g. "
                         "'Uterus|sham\u2192POI|zigong-21310|ZIGONG-21224'")
    ap.add_argument("-u", "--use-cache", action="store_true",
                    help="enable the fingerprint cache: skip when inputs and "
                         "parameters are unchanged and outputs are complete")
    ap.add_argument("-l", "--log", type=Path, default=None,
                    help="log file path (default: log to stdout only)")
    return ap.parse_args(argv)


def parse_grouping(spec: str) -> Dict[str, str]:
    """Parse 'young:s1,s2;aged:s3,s4' into {sample_id: group}."""
    group_by: Dict[str, str] = {}
    for part in spec.split(";"):
        g, samples = part.split(":", 1)
        for s in samples.split(","):
            group_by[s.strip()] = g.strip()
    return group_by


def parse_contrasts(specs: Sequence[str]) -> List[Dict[str, Any]]:
    """Parse repeated 'tissue|label|ref,ref|exp,exp' into contrast dicts.

    Each dict carries ``tissue``, ``label``, ``a`` (reference samples) and
    ``b`` (experimental samples).
    """
    contrasts: List[Dict[str, Any]] = []
    for c in specs:
        tissue_c, label, sa, sb = c.split("|")
        contrasts.append({
            "tissue": tissue_c.strip(), "label": label.strip(),
            "a": [s.strip() for s in sa.split(",")],
            "b": [s.strip() for s in sb.split(",")],
        })
    return contrasts


def expected_outputs(outdir: str, tissues: Sequence[str],
                     fmts: Sequence[PlotFormat], layer3: bool) -> List[str]:
    """Every output file this run must produce (for cache validation)."""
    outs = [f"{outdir}/te_profile_baseline.csv",
            f"{outdir}/te_profile_clusters.csv"]
    if layer3:
        outs.append(f"{outdir}/te_profile_remodeling.csv")
    for t in tissues:
        for fmt in fmts:
            outs += [f"{outdir}/baseline_te_fraction_{t}.{fmt}",
                     f"{outdir}/baseline_family_comp_{t}.{fmt}",
                     f"{outdir}/cluster_deviation_{t}.{fmt}"]
            if layer3:
                outs.append(f"{outdir}/remodeling_shift_{t}.{fmt}")
    return outs


def cache_fingerprint(args: argparse.Namespace, tissues: Sequence[str],
                      fmts: Sequence[PlotFormat], layer3: bool) -> Dict[str, Any]:
    """Input fingerprint: h5ad path+size+mtime, the script itself, all params."""
    files: Dict[str, Any] = {}
    paths = [f"{args.indir}/{t}/{t}_scTE_{s}.h5ad"
             for t in tissues for s in ("merged", "auto")]
    paths.append(os.path.abspath(__file__))
    for p in paths:
        st = os.stat(p)
        files[p] = {"size": st.st_size, "mtime": st.st_mtime_ns}
    return {
        "files": files,
        "params": {
            "tissues": list(tissues), "fe_cut": args.fe_cut,
            "n_boot": args.n_boot, "seed": args.seed,
            "groups": args.groups, "contrasts": list(args.contrasts),
            "dpi": args.dpi, "formats": list(fmts), "layer3": layer3,
        },
    }


def cache_hit(stamp_path: str, fingerprint: Dict[str, Any],
              outputs: Sequence[str]) -> bool:
    """True when the stamp matches and every expected output exists."""
    try:
        with open(stamp_path) as fh:
            stamp = json.load(fh)
    except (OSError, ValueError):
        return False
    return stamp == fingerprint and all(os.path.exists(p) for p in outputs)


def run_tissue(indir: str, outdir: str, tissue: str, args: argparse.Namespace,
               fmts: Sequence[PlotFormat], group_by: Dict[str, str],
               contrasts: List[Dict[str, Any]],
               layer3: bool) -> Tuple[pd.DataFrame, pd.DataFrame, Optional[pd.DataFrame]]:
    """Compute the three layers for one tissue and write its figures.

    Returns (layer1 table, layer2 table, layer3 table or None).
    """
    merged, auto = load(indir, tissue)
    cm = cell_metrics(merged)
    logger.info(f"[{tissue}] HK normalizer mode: {cm['hk_mode']}")
    fams, fam_share = family_share_matrix(cm, merged)
    base = layer1_baseline(auto, fams, fam_share, cm, tissue)
    logger.info(f"[{tissue}] layer 1: {len(base)} cell types")
    clus = layer2_clusters(auto, cm, fam_share, tissue, args.fe_cut,
                           args.n_boot, args.seed)
    n_out = int((clus["label"] == "te_outlier").sum())
    n_col = int(clus["label"].str.startswith("collapsed").sum())
    logger.info(f"[{tissue}] layer 2: {len(clus)} clusters, "
                f"{n_out} te_outlier, {n_col} collapsed")
    remod = None
    if layer3:
        remod = layer3_remodeling(auto, cm, tissue, group_by, contrasts)
        if remod is not None:
            logger.info(f"[{tissue}] layer 3: {len(remod)} cell types compared")
        else:
            logger.info(f"[{tissue}] layer 3: no applicable comparison")
    fig_baseline(cm, auto, tissue, outdir, cm["hk_mode"], fmts)
    fig_family_comp(cm, fams, fam_share, auto, tissue, outdir, fmts)
    fig_cluster_dev(clus, tissue, outdir, args.fe_cut, fmts)
    if layer3:
        fig_remodeling(remod, tissue, outdir, sorted(set(group_by.values())), fmts)
    return base, clus, remod


def write_tables(outdir: str, baselines: List[pd.DataFrame],
                 clusters: List[pd.DataFrame],
                 remodels: List[pd.DataFrame], layer3: bool) -> None:
    """Write layer-1/2 CSV tables and, when layer 3 is configured, its table.

    The layer-3 CSV is always written when layer 3 is configured so the
    rule's declared outputs are deterministic (zero rows when no
    comparison survived the filters).
    """
    pd.concat(baselines).to_csv(f"{outdir}/te_profile_baseline.csv", index=False)
    pd.concat(clusters).to_csv(f"{outdir}/te_profile_clusters.csv", index=False)
    if layer3:
        tab = pd.concat(remodels) if remodels \
            else pd.DataFrame(columns=list(LAYER3_COLUMNS))
        tab.to_csv(f"{outdir}/te_profile_remodeling.csv", index=False)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the three-layer TE profile from the CLI."""
    global logger, DPI
    args = parse_args(argv)
    if args.log is not None:
        args.log.parent.mkdir(parents=True, exist_ok=True)
    logger = setup_logger("te_profile", log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    DPI = args.dpi
    os.makedirs(args.outdir, exist_ok=True)
    tissues = [t.strip() for t in args.tissues.split(",") if t.strip()]
    fmts = resolve_formats(args.formats)

    group_by = parse_grouping(args.groups) if args.groups else {}
    if args.groups:
        logger.info(f"layer-3 grouping: {group_by}")
    else:
        logger.info("layer-3 grouping: none")
    contrasts = parse_contrasts(args.contrasts)
    if contrasts:
        logger.info(f"layer-3 contrasts: {[(c['tissue'], c['label']) for c in contrasts]}")
    elif not group_by:
        logger.info("layer-3: no groups and no contrasts (remodeling skipped)")
    layer3 = bool(group_by or contrasts)

    stamp_path = f"{args.outdir}/te_profile.stamp.json"
    fingerprint = cache_fingerprint(args, tissues, fmts, layer3) \
        if args.use_cache else None
    if fingerprint is not None and cache_hit(
            stamp_path, fingerprint,
            expected_outputs(args.outdir, tissues, fmts, layer3)):
        logger.info("cache hit: inputs/parameters unchanged and outputs "
                    "complete — skipping")
        return 0

    baselines, clusters, remodels = [], [], []
    for tissue in tissues:
        base, clus, remod = run_tissue(args.indir, args.outdir, tissue, args,
                                       fmts, group_by, contrasts, layer3)
        baselines.append(base)
        clusters.append(clus)
        if remod is not None:
            remodels.append(remod)
    write_tables(args.outdir, baselines, clusters, remodels, layer3)
    if fingerprint is not None:
        with open(stamp_path, "w") as fh:
            json.dump(fingerprint, fh, indent=1)
    logger.info(f"done -> {args.outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
