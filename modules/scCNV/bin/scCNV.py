#!/usr/bin/env python3
"""Single-cell RNA-seq copy-number variation inference (scCNV).

Infers per-cell and per-cell-type copy-number profiles from a clustered
scRNA-seq AnnData object plus a gene annotation (GTF). Two engines are
available through ``--method``:

* ``infercnv`` (default): moving-window expression smoothing against normal
  reference cells (inferCNV algorithm, via infercnvpy).
* ``copykat``: Bayesian genome-wide aneuploidy / subclone inference
  (CopyKAT, via infercnvpy's R bridge; needs an env with rpy2 + R copykat).

Inputs
  --h5ad-auto     scanpy auto h5ad (obs annotations + full-gene ``raw`` slot,
                  or full-gene ``X`` when there is no raw slot).
  --h5ad-counts   merged h5ad with raw integer counts (copykat only).
  --gtf           gene-level GTF used for genomic positions.

Outputs (under --out-dir, files prefixed by --out-prefix)
  <prefix>_cnv_scores.tsv             per-cell annotations + cnv_leiden /
                                      cnv_score / cnv_burden
  <prefix>_cnv_celltype_summary.tsv   per cell-type burden statistics
  <prefix>_cnv_cluster_summary.tsv    per CNV cluster statistics
  <prefix>_cnv_celltype_chrom.tsv     per cell-type chromosome mean CNV
                                      (infercnv method only)
  <prefix>_cnv_sample_summary.tsv     per-sample burden statistics
  <prefix>_scCNV.h5ad                 slim CNV-only AnnData (X_cnv,
                                      cnv_pca, cnv_umap, obs annotations)
  <prefix>_cnv_*.{fmt}                heatmaps / UMAPs / boxplots
  README.md                           per-run methods note

setup_logger() is copied verbatim from src/common/util/LogUtil.py; the script
is self-contained per modules.md 脚本撰写规范 #0.

Usage:
  python scCNV.py --h5ad-auto Muscle_scTE_auto.h5ad --gtf gencode.vM38.gtf \
      --out-dir out/Muscle/scTE --out-prefix Muscle_scTE \
      --annotation-key cell_type --cluster-key leiden --format png --format pdf
"""
from __future__ import annotations

import argparse
import gzip
import json
import logging
import os
import re
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, TextIO, Tuple

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
import numpy as np
import pandas as pd
from scipy import sparse

PlotFormat = str
VALID_FORMATS: Tuple[str, ...] = (
    "png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg", "jpeg", "pgf",
    "raw", "rgba",
)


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


logger = setup_logger("scCNV", stream=sys.stdout)


# ---------------------------------------------------------------------------
# Genome annotation
# ---------------------------------------------------------------------------
_ATTR_RE = re.compile(r'(\S+)\s+"([^"]*)"')
_CANON_CHROM_RE = re.compile(r"^(?:\d+|X|Y|M)$")


def normalize_chromosome(name: str) -> Optional[str]:
    """Map a GTF sequence name to ``chr<1-19/22|X|Y|M>`` form.

    Returns None for non-canonical sequences (scaffolds, patches) which are
    excluded from CNV windows. ``MT`` / ``M`` map to ``chrM``.
    """
    s = str(name).strip()
    if s[:3].lower() == "chr":
        s = s[3:]
    u = s.upper()
    if u in ("M", "MT"):
        return "chrM"
    if u in ("X", "Y"):
        return f"chr{u}"
    if re.fullmatch(r"\d+", s):
        return f"chr{int(s)}"
    return None


def parse_gtf_gene_table(gtf_path: str) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Stream a GTF and return one row per canonical-chromosome gene.

    Parameters
    ----------
    gtf_path : str
        GTF path (.gtf or .gtf.gz).

    Returns
    -------
    pd.DataFrame
        Columns: gene_id (version stripped), gene_name, chromosome, start,
        end. Rows are not deduplicated.
    dict
        Counters: n_gene_rows, n_non_canonical_chrom.
    """
    opener = gzip.open if gtf_path.endswith(".gz") else open
    rows: List[Tuple[str, str, str, int, int]] = []
    n_non_canonical = 0
    with opener(gtf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            chrom = normalize_chromosome(fields[0])
            if chrom is None:
                n_non_canonical += 1
                continue
            attrs = dict(_ATTR_RE.findall(fields[8]))
            gene_id = re.sub(r"\.\d+$", "", attrs.get("gene_id", ""))
            gene_name = attrs.get("gene_name", "")
            if not gene_id and not gene_name:
                continue
            try:
                start = int(fields[3])
                end = int(fields[4])
            except ValueError:
                continue
            rows.append((gene_id, gene_name, chrom, start, end))
    if not rows:
        raise ValueError(
            f"GTF {gtf_path} yielded no gene rows on canonical chromosomes; "
            "check the annotation format (expects GENCODE/Ensembl style GTF).")
    df = pd.DataFrame(rows, columns=["gene_id", "gene_name", "chromosome", "start", "end"])
    return df, {"n_gene_rows": len(df), "n_non_canonical_chrom": n_non_canonical}


def _build_lookup(gtf_df: pd.DataFrame, field: str) -> Tuple[pd.DataFrame, int]:
    """Index the GTF gene table by one identifier field, dropping duplicates."""
    sub = gtf_df.loc[gtf_df[field].astype(bool), ["chromosome", "start", "end", field]].copy()
    dup = sub[field].duplicated(keep=False)
    n_dup_keys = int(sub.loc[dup, field].nunique())
    sub = sub.loc[~dup].drop_duplicates(subset=[field], keep="first")
    return sub.set_index(field), n_dup_keys


def attach_gene_positions(
    adata: ad.AnnData,
    gtf_df: pd.DataFrame,
    gene_field: str,
) -> Dict[str, Any]:
    """Subset adata to GTF-annotated genes and add chromosome/start/end columns.

    Parameters
    ----------
    adata : ad.AnnData
        Working AnnData (modified in place).
    gtf_df : pd.DataFrame
        Output of parse_gtf_gene_table.
    gene_field : str
        ``auto`` picks whichever of gene_name / gene_id overlaps more var_names.

    Returns
    -------
    dict
        Matching statistics for logging / the run README.
    """
    var_names = pd.Index(adata.var_names.astype(str))
    if not var_names.is_unique:
        raise ValueError(
            "adata.var_names must be unique for CNV inference "
            f"({int(var_names.duplicated().sum())} duplicated identifiers).")
    lookups: Dict[str, Tuple[pd.DataFrame, int]] = {}
    overlaps: Dict[str, int] = {}
    for field in ("gene_name", "gene_id"):
        lk, n_dup = _build_lookup(gtf_df, field)
        lookups[field] = (lk, n_dup)
        overlaps[field] = int(var_names.isin(lk.index).sum())

    if gene_field == "auto":
        field = "gene_name" if overlaps["gene_name"] >= overlaps["gene_id"] else "gene_id"
        logger.info(
            "GTF gene identifier auto-selected: %s (matches gene_name=%d, gene_id=%d)",
            field, overlaps["gene_name"], overlaps["gene_id"])
    else:
        if gene_field not in lookups:
            raise ValueError(f"unknown --gtf-gene-field {gene_field!r}; expected auto|gene_name|gene_id")
        field = gene_field

    lookup, n_dup_keys = lookups[field]
    matched = var_names.isin(lookup.index)
    n_matched = int(matched.sum())
    if n_matched == 0:
        sample = ", ".join(map(str, var_names[:3]))
        raise ValueError(
            f"no adata var_names matched GTF field {field!r} (var_names sample: {sample}); "
            "check the GTF matches the expression annotation or pass --gtf-gene-field")
    if n_matched < 100:
        raise ValueError(
            f"only {n_matched} genes matched GTF field {field!r}; CNV inference needs "
            "genome-wide gene coverage — check the GTF/expression identifier space")

    if not bool(matched.all()):
        adata._inplace_subset_var(matched)

    pos = lookup.reindex(adata.var_names)
    adata.var["chromosome"] = pos["chromosome"].values
    adata.var["start"] = pos["start"].astype("int64").values
    adata.var["end"] = pos["end"].astype("int64").values

    chrom_order = (
        sorted(adata.var["chromosome"].unique().tolist(), key=_chrom_sort_key))
    chrom_counts = adata.var["chromosome"].value_counts().to_dict()
    logger.info(
        "Gene positions attached: field=%s matched %d/%d genes; chromosomes=%s; "
        "duplicate %s symbols skipped=%d",
        field, n_matched, len(var_names), len(chrom_order), field, n_dup_keys)
    logger.info("Genes per chromosome: %s",
                ", ".join(f"{c}:{int(chrom_counts.get(c, 0))}" for c in chrom_order))
    return {
        "gtf_gene_field": field,
        "gtf_overlap_gene_name": overlaps["gene_name"],
        "gtf_overlap_gene_id": overlaps["gene_id"],
        "n_genes_input": int(len(var_names)),
        "n_genes_matched": n_matched,
        "n_duplicate_symbols_skipped": int(n_dup_keys),
        "chromosomes": chrom_order,
        "genes_per_chromosome": {c: int(chrom_counts.get(c, 0)) for c in chrom_order},
    }


def _chrom_sort_key(name: str) -> Tuple[int, str]:
    """Natural chromosome order: chr1..chr22, chrX, chrY, chrM."""
    body = name[3:] if name.startswith("chr") else name
    if body.isdigit():
        return (int(body), "")
    special = {"X": 90, "Y": 91, "M": 92}
    return (special.get(body, 99), body)


# ---------------------------------------------------------------------------
# Input loading
# ---------------------------------------------------------------------------
def load_expression(
    auto_path: str,
    counts_path: Optional[str],
    method: str,
) -> ad.AnnData:
    """Build the working AnnData for the selected engine.

    infercnv expects log-normalized expression: the auto h5ad ``raw`` slot is
    the full-gene log1p(CP10K) matrix produced by scanpy_auto (``X`` is the
    HVG-only scaled matrix and is only a last-resort fallback). copykat
    expects raw counts: the merged h5ad ``counts`` layer (or ``X``).
    """
    auto = ad.read_h5ad(auto_path)
    if method == "copykat":
        if not counts_path:
            raise ValueError("copykat method requires --h5ad-counts (merged h5ad with raw counts)")
        counts = ad.read_h5ad(counts_path)
        keep = auto.obs_names.isin(counts.obs_names)
        cells = auto.obs_names[keep]
        if len(cells) == 0:
            raise ValueError("no overlapping cells between --h5ad-auto and --h5ad-counts")
        sub = counts[cells]
        mat = sub.layers["counts"] if "counts" in sub.layers else sub.X
        adata = ad.AnnData(
            X=mat.copy(), obs=auto.obs.loc[cells].copy(), var=sub.var.copy())
        adata.obs_names = cells
    else:
        if auto.raw is not None:
            raw = auto.raw.to_adata()
            if not raw.obs_names.equals(auto.obs_names):
                raw = raw[auto.obs_names].copy()
            adata = ad.AnnData(
                X=raw.X.copy(), obs=auto.obs.copy(), var=raw.var.copy())
            logger.info("Using auto.raw (full-gene log-normalized expression): %d cells x %d genes",
                        adata.n_obs, adata.n_vars)
        else:
            logger.warning(
                "auto h5ad has no raw slot; falling back to X (%d genes) — "
                "window resolution may be too coarse for CNV inference",
                auto.n_vars)
            adata = ad.AnnData(
                X=auto.X.copy(), obs=auto.obs.copy(), var=auto.var.copy())
    if "X_umap" not in auto.obsm:
        raise ValueError(
            f"auto h5ad {auto_path} has no obsm['X_umap']; the module plots the "
            "transcriptome UMAP colored by CNV burden — run scanpy clustering "
            "first or supply an h5ad with X_umap")
    adata.obsm["X_umap"] = np.asarray(auto.obsm["X_umap"]).copy()
    return adata


# ---------------------------------------------------------------------------
# CNV inference engines
# ---------------------------------------------------------------------------
def _flatten_csv_values(values: Sequence[str]) -> List[str]:
    out: List[str] = []
    for value in values or []:
        for part in str(value).split(","):
            part = part.strip()
            if part:
                out.append(part)
    return out


def build_exclude_chromosomes(
    exclude_arg: Sequence[str],
    sex_chroms_arg: Sequence[str],
) -> List[str]:
    """Normalize exclude/sex chromosome names; default excludes chrX/chrY/chrM."""
    names = _flatten_csv_values(exclude_arg)
    sex = _flatten_csv_values(sex_chroms_arg)
    if not names and not sex:
        names = ["chrX", "chrY"]
    else:
        names = names + sex
    normalized = {normalize_chromosome(n) for n in names}
    normalized = {n for n in normalized if n}
    normalized.add("chrM")
    return sorted(normalized, key=_chrom_sort_key)


def resolve_annotation_key(
    adata: ad.AnnData,
    annotation_key: str,
    cluster_key: str,
) -> Optional[str]:
    """Return the obs column to use for cell-type grouping (None if absent)."""
    for cand in (annotation_key, "cell_type", cluster_key):
        if cand and cand in adata.obs.columns:
            if cand != annotation_key:
                logger.warning(
                    "annotation key %r not in obs; using %r", annotation_key, cand)
            return cand
    return None


def run_infercnv(
    adata: ad.AnnData,
    args: argparse.Namespace,
    ann_key: Optional[str],
    exclude_chromosomes: List[str],
) -> Dict[str, Any]:
    """Run inferCNVpy inference + CNV-space embedding/clustering."""
    import infercnvpy as cnv

    ref_cats = _flatten_csv_values(args.reference_categories)
    reference_key: Optional[str] = None
    if ref_cats:
        reference_key = args.reference_key if args.reference_key in adata.obs.columns else ann_key
        if not reference_key or reference_key not in adata.obs.columns:
            raise ValueError(
                "reference categories configured, but reference key "
                f"{args.reference_key!r} (and annotation key) is not in obs")
        observed = set(adata.obs[reference_key].astype(str))
        missing = [c for c in ref_cats if c not in observed]
        if missing:
            raise ValueError(
                f"reference categories not found in obs[{reference_key!r}]: {missing}; "
                f"available categories: {sorted(observed)[:20]}")
        logger.info("inferCNV reference cells: %s=%s (n=%d)",
                    reference_key, ref_cats,
                    int(adata.obs[reference_key].astype(str).isin(ref_cats).sum()))
    else:
        logger.warning(
            "no reference_categories configured: inferCNVpy uses the mean of ALL "
            "cells as reference; configure Params.scCNV.reference_categories with "
            "normal cell types for a proper normal baseline")
        reference_key = None
    dynamic_threshold = None if args.dynamic_threshold <= 0 else float(args.dynamic_threshold)
    cnv.tl.infercnv(
        adata,
        reference_key=reference_key,
        reference_cat=ref_cats or None,
        lfc_clip=float(args.lfc_clip),
        window_size=int(args.window_size),
        step=int(args.step),
        dynamic_threshold=dynamic_threshold,
        exclude_chromosomes=exclude_chromosomes,
        chunksize=int(args.chunksize),
        n_jobs=int(args.threads),
    )
    info = {
        "engine": "infercnv",
        "reference_key": reference_key,
        "reference_categories": ref_cats,
        "window_size": int(args.window_size),
        "step": int(args.step),
        "lfc_clip": float(args.lfc_clip),
        "dynamic_threshold": dynamic_threshold,
        "exclude_chromosomes": exclude_chromosomes,
        "n_bins": int(adata.obsm["X_cnv"].shape[1]),
    }
    embed_and_cluster_cnv(adata, args)
    return info


def run_copykat(
    adata: ad.AnnData,
    args: argparse.Namespace,
) -> Dict[str, Any]:
    """Run CopyKAT aneuploidy inference via infercnvpy's R bridge."""
    import infercnvpy as cnv

    if args.organism not in ("human", "mouse"):
        raise ValueError(
            f"copykat requires organism 'human' or 'mouse' (got {args.organism!r}); "
            "set Params.scCNV.organism / genome.organism")
    logger.info(
        "Running CopyKAT (organism=%s, segmentation_cut=%s, distance=%s, "
        "min_genes_chr=%s, cell_line=%s, window_size=%s)",
        args.organism, args.copykat_segmentation_cut, args.copykat_distance,
        args.copykat_min_genes_chr, args.copykat_cell_line, args.copykat_window_size)
    cnv.tl.copykat(
        adata,
        gene_ids="S",
        organism=args.organism,
        segmentation_cut=float(args.copykat_segmentation_cut),
        distance=args.copykat_distance,
        s_name=f"scCNV_{args.out_prefix}",
        min_genes_chr=int(args.copykat_min_genes_chr),
        key_added="cnv",
        inplace=True,
        n_jobs=int(args.threads),
        cell_line=args.copykat_cell_line,
        window_size=int(args.copykat_window_size),
    )
    if "cnv" in adata.obs.columns:
        adata.obs["copykat_prediction"] = adata.obs["cnv"].astype(str).values
        del adata.obs["cnv"]
    embed_and_cluster_cnv(adata, args)
    return {
        "engine": "copykat",
        "organism": args.organism,
        "segmentation_cut": float(args.copykat_segmentation_cut),
        "distance": args.copykat_distance,
        "min_genes_chr": int(args.copykat_min_genes_chr),
        "cell_line": args.copykat_cell_line,
        "window_size": int(args.copykat_window_size),
        "n_bins": int(adata.obsm["X_cnv"].shape[1]),
    }


def embed_and_cluster_cnv(adata: ad.AnnData, args: argparse.Namespace) -> None:
    """Compute CNV burden, CNV-space PCA/neighbors/leiden/UMAP and cluster score."""
    import infercnvpy as cnv

    x_cnv = adata.obsm["X_cnv"]
    n_bins = int(x_cnv.shape[1])
    if n_bins < 3:
        raise ValueError(f"CNV matrix has only {n_bins} bins; too few genes/chromosomes for inference")
    if "cnv_burden" not in adata.obs:
        abs_sum = np.asarray(abs(x_cnv).sum(axis=1)).ravel()
        adata.obs["cnv_burden"] = (abs_sum / n_bins).astype("float32")

    n_comps = max(2, min(int(args.cnv_pca_components),
                         int(min(adata.n_obs, n_bins)) - 1))
    cnv.tl.pca(adata, n_comps=n_comps, random_state=int(args.seed))
    cnv.pp.neighbors(adata, n_neighbors=int(args.cnv_n_neighbors), random_state=int(args.seed))
    cnv.tl.leiden(adata, resolution=float(args.cnv_leiden_resolution),
                  random_state=int(args.seed), key_added="cnv_leiden")
    cnv.tl.umap(adata, random_state=int(args.seed))
    cnv.tl.cnv_score(adata, groupby="cnv_leiden", key_added="cnv_score")
    logger.info(
        "CNV-space embedding done: cnv_pca n_comps=%d, cnv_leiden clusters=%d, "
        "cnv_burden median=%.4f",
        n_comps, adata.obs["cnv_leiden"].nunique(),
        float(np.median(adata.obs["cnv_burden"].values)))


# ---------------------------------------------------------------------------
# Summary tables
# ---------------------------------------------------------------------------
def chrom_blocks(adata: ad.AnnData) -> List[Tuple[str, int, int]]:
    """Return (chromosome, start_bin, end_bin) blocks from uns['cnv']['chr_pos']."""
    x_cnv = adata.obsm["X_cnv"]
    n_bins = int(x_cnv.shape[1])
    chr_pos = (adata.uns.get("cnv") or {}).get("chr_pos") or {}
    if not chr_pos:
        return []
    starts = sorted(
        ((int(v), str(k)) for k, v in chr_pos.items()),
        key=lambda item: item[0])
    blocks: List[Tuple[str, int, int]] = []
    for i, (start, chrom) in enumerate(starts):
        end = starts[i + 1][0] if i + 1 < len(starts) else n_bins
        if end > start:
            blocks.append((chrom, start, min(end, n_bins)))
    return blocks


def summarize_by_group(
    adata: ad.AnnData,
    group_key: str,
    burden_threshold: Optional[float],
) -> pd.DataFrame:
    """Per-group CNV burden statistics sorted by median burden descending."""
    df = pd.DataFrame({
        "group": adata.obs[group_key].astype(str).values,
        "burden": adata.obs["cnv_burden"].astype(float).values,
    })
    agg = df.groupby("group")["burden"].agg(
        n_cells="size", mean_cnv_burden="mean",
        median_cnv_burden="median", sd_cnv_burden="std")
    if burden_threshold is not None and burden_threshold > 0:
        above = df.assign(above=df["burden"] >= burden_threshold)
        agg["frac_burden_geq_threshold"] = (
            above.groupby("group")["above"].mean())
    if "copykat_prediction" in adata.obs.columns:
        pred = pd.DataFrame({
            "group": adata.obs[group_key].astype(str).values,
            "aneuploid": (adata.obs["copykat_prediction"].astype(str).values == "aneuploid"),
        })
        agg["frac_aneuploid"] = pred.groupby("group")["aneuploid"].mean()
    agg = agg.reset_index().rename(columns={"group": group_key})
    agg = agg.sort_values("median_cnv_burden", ascending=False).reset_index(drop=True)
    return agg


def summarize_clusters(adata: ad.AnnData, ann_key: str) -> pd.DataFrame:
    """Per cnv_leiden cluster summary: score, burden stats, top cell types."""
    df = pd.DataFrame({
        "cluster": adata.obs["cnv_leiden"].astype(str).values,
        "score": adata.obs["cnv_score"].astype(float).values,
        "burden": adata.obs["cnv_burden"].astype(float).values,
        "celltype": adata.obs[ann_key].astype(str).values,
    })
    agg = df.groupby("cluster").agg(
        n_cells=("burden", "size"),
        cnv_score=("score", "mean"),
        mean_cnv_burden=("burden", "mean"),
        median_cnv_burden=("burden", "median"),
    )
    top_cell_types = (
        df.groupby(["cluster", "celltype"]).size()
        .reset_index(name="n")
        .sort_values(["cluster", "n"], ascending=[True, False])
        .groupby("cluster")["celltype"]
        .apply(lambda s: "; ".join(s.head(3)))
    )
    agg["top_cell_types"] = top_cell_types
    agg = agg.reset_index().rename(columns={"cluster": "cnv_leiden"})
    agg["_k"] = agg["cnv_leiden"].astype(str)
    agg["_order"] = agg["_k"].map(
        lambda s: int(s) if s.isdigit() else 10**6)
    agg = agg.sort_values(["_order", "_k"]).drop(columns=["_k", "_order"])
    return agg.reset_index(drop=True)


def summarize_samples(adata: ad.AnnData) -> Optional[pd.DataFrame]:
    """Per-sample CNV burden statistics (None when sample_id is absent)."""
    if "sample_id" not in adata.obs.columns:
        return None
    df = pd.DataFrame({
        "sample_id": adata.obs["sample_id"].astype(str).values,
        "burden": adata.obs["cnv_burden"].astype(float).values,
    })
    agg = df.groupby("sample_id")["burden"].agg(
        n_cells="size", mean_cnv_burden="mean",
        median_cnv_burden="median", sd_cnv_burden="std")
    return agg.reset_index()


def summarize_celltype_chrom(
    adata: ad.AnnData,
    group_key: str,
    blocks: List[Tuple[str, int, int]],
    group_order: Sequence[str],
) -> pd.DataFrame:
    """Per cell-type, per-chromosome signed and absolute mean inferred CNV."""
    x_cnv = adata.obsm["X_cnv"].tocsr()
    groups = adata.obs[group_key].astype(str).values
    rows: List[Dict[str, Any]] = []
    for group in group_order:
        mask = groups == group
        n = int(mask.sum())
        if n == 0:
            continue
        sub = x_cnv[mask]
        for chrom, start, end in blocks:
            block = sub[:, start:end]
            width = end - start
            denom = float(n * width)
            signed_sum = float(np.asarray(block.sum()).ravel()[0])
            abs_sum = float(np.asarray(abs(block).sum()).ravel()[0])
            rows.append({
                group_key: group,
                "chromosome": chrom,
                "n_bins": width,
                "mean_cnv": signed_sum / denom,
                "mean_abs_cnv": abs_sum / denom,
            })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------
def _validate_formats(formats: Sequence[str]) -> List[str]:
    out: List[str] = []
    for fmt in formats or ["png"]:
        f = str(fmt).strip().lower()
        if f not in VALID_FORMATS:
            raise ValueError(f"invalid image format {fmt!r}; valid: {', '.join(VALID_FORMATS)}")
        if f not in out:
            out.append(f)
    return out


def save_figure(fig: "Figure", out_base: str, formats: Sequence[str], dpi: int) -> None:
    """Save a figure once per requested image format."""
    for fmt in formats:
        fig.savefig(f"{out_base}.{fmt}", dpi=int(dpi), bbox_inches="tight")
    plt.close(fig)


def group_mean_matrix(adata: ad.AnnData, group_key: str,
                      group_order: Sequence[str]) -> pd.DataFrame:
    """Group-level mean inferred CNV matrix (groups x bins)."""
    x_cnv = adata.obsm["X_cnv"].tocsr()
    groups = adata.obs[group_key].astype(str).values
    data: Dict[str, np.ndarray] = {}
    for group in group_order:
        mask = groups == group
        if not mask.any():
            continue
        mean = x_cnv[mask].mean(axis=0)
        data[group] = np.asarray(mean).ravel()
    return pd.DataFrame(data).T


def _group_sizes(adata: ad.AnnData, group_key: str,
                 group_order: Sequence[str]) -> Dict[str, int]:
    counts = adata.obs[group_key].astype(str).value_counts().to_dict()
    return {g: int(counts.get(g, 0)) for g in group_order}


def plot_chromosome_heatmap(
    adata: ad.AnnData,
    group_key: str,
    group_order: Sequence[str],
    blocks: List[Tuple[str, int, int]],
    out_base: str,
    formats: Sequence[str],
    dpi: int,
    heatmap_vmax: float = 0.0,
) -> None:
    """Chromosome-ordered group mean CNV heatmap with chromosome separators."""
    mat = group_mean_matrix(adata, group_key, group_order)
    if mat.empty:
        return
    labels = [f"{g} (n={_group_sizes(adata, group_key, [g])[g]})" for g in mat.index]
    n_bins = mat.shape[1]
    if heatmap_vmax and heatmap_vmax > 0:
        vmax = float(heatmap_vmax)
    else:
        vals = np.abs(mat.values)
        vmax = float(np.percentile(vals, 99)) if vals.size else 1.0
        if vmax <= 0:
            vmax = 1.0
    width = max(10.0, min(20.0, 0.25 * len(blocks) + 8.0))
    height = max(3.5, 0.32 * len(labels) + 1.8)
    fig, ax = plt.subplots(figsize=(width, height))
    im = ax.imshow(mat.values, aspect="auto", cmap="RdBu_r",
                   vmin=-vmax, vmax=vmax, interpolation="nearest")
    centers: List[float] = []
    names: List[str] = []
    for chrom, start, end in blocks:
        centers.append((start + end - 1) / 2.0)
        names.append(chrom)
        if start > 0:
            ax.axvline(start - 0.5, color="black", linewidth=0.6)
    ax.set_xticks(centers)
    many_chroms = len(names) > 12
    ax.set_xticklabels(names, fontsize=8,
                       rotation=45 if many_chroms else 0,
                       ha="right" if many_chroms else "center")
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=9)
    ax.set_xlabel("Chromosome")
    ax.set_ylabel(group_key)
    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
    cbar.set_label("inferred CNV (window-smoothed log-expression difference)")
    save_figure(fig, out_base, formats, dpi)


def _umap_coords(adata: ad.AnnData, basis: str) -> Optional[np.ndarray]:
    key = f"X_{basis}"
    if key not in adata.obsm:
        return None
    return np.asarray(adata.obsm[key])


def plot_umap_categorical(
    adata: ad.AnnData,
    basis: str,
    color_key: str,
    out_base: str,
    formats: Sequence[str],
    dpi: int,
    title: Optional[str] = None,
) -> None:
    """UMAP colored by a categorical obs column (axes with ticks, no grid)."""
    coords = _umap_coords(adata, basis)
    if coords is None or color_key not in adata.obs.columns:
        return
    series = adata.obs[color_key].astype(str).values
    categories = sorted(pd.unique(series))
    cmap = plt.get_cmap("tab20")
    colors = [cmap(i % 20) for i in range(len(categories))]
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    for cat, color in zip(categories, colors):
        mask = series == cat
        ax.scatter(coords[mask, 0], coords[mask, 1], s=4, alpha=0.65,
                   color=color, label=f"{cat} (n={int(mask.sum())})",
                   linewidths=0, rasterized=True)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.grid(False)
    ax.tick_params(labelsize=8)
    if title:
        ax.set_title(title, fontsize=10)
    handles, lbls = ax.get_legend_handles_labels()
    if 0 < len(lbls) <= 25:
        ax.legend(handles, lbls, fontsize=7, frameon=False,
                  loc="center left", bbox_to_anchor=(1.01, 0.5),
                  markerscale=2.5)
    save_figure(fig, out_base, formats, dpi)


def plot_umap_continuous(
    adata: ad.AnnData,
    basis: str,
    color_key: str,
    out_base: str,
    formats: Sequence[str],
    dpi: int,
    colorbar_label: str,
    title: Optional[str] = None,
) -> None:
    """UMAP colored by a continuous obs column (axes with ticks, no grid)."""
    coords = _umap_coords(adata, basis)
    if coords is None or color_key not in adata.obs.columns:
        return
    values = adata.obs[color_key].astype(float).values
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    order = np.argsort(values)
    sc_plot = ax.scatter(coords[order, 0], coords[order, 1], c=values[order],
                         s=4, cmap="viridis", linewidths=0, rasterized=True)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.grid(False)
    ax.tick_params(labelsize=8)
    if title:
        ax.set_title(title, fontsize=10)
    cbar = fig.colorbar(sc_plot, ax=ax, fraction=0.04, pad=0.02)
    cbar.set_label(colorbar_label)
    save_figure(fig, out_base, formats, dpi)


def plot_burden_by_group(
    adata: ad.AnnData,
    group_key: str,
    group_order: Sequence[str],
    out_base: str,
    formats: Sequence[str],
    dpi: int,
) -> None:
    """Horizontal boxplots of per-cell CNV burden by group (top = highest median)."""
    groups = adata.obs[group_key].astype(str).values
    burden = adata.obs["cnv_burden"].astype(float).values
    order = list(group_order)
    data = [burden[groups == g] for g in order]
    if not data:
        return
    labels = [f"{g} (n={len(d)})" for g, d in zip(order, data)]
    height = max(3.0, 0.4 * len(order) + 1.4)
    fig, ax = plt.subplots(figsize=(7.2, height))
    positions = np.arange(len(order))
    ax.boxplot(data, orientation="horizontal", positions=positions, widths=0.6,
               showfliers=False, patch_artist=True,
               boxprops={"facecolor": "#9ecae1", "edgecolor": "#1f4e79"},
               medianprops={"color": "#1f4e79", "linewidth": 1.5},
               whiskerprops={"color": "#555555"},
               capprops={"color": "#555555"})
    ax.set_yticks(positions)
    ax.set_yticklabels(labels, fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("CNV burden (mean |inferred CNV| per cell)")
    ax.grid(False)
    save_figure(fig, out_base, formats, dpi)


def make_plots(
    adata: ad.AnnData,
    ann_key: str,
    group_order: Sequence[str],
    blocks: List[Tuple[str, int, int]],
    method: str,
    out_dir: str,
    prefix: str,
    formats: Sequence[str],
    dpi: int,
    heatmap_vmax: float,
) -> List[str]:
    """Render all CNV figures; returns the written file paths."""
    written: List[str] = []

    def _base(name: str) -> str:
        return os.path.join(out_dir, f"{prefix}_{name}")

    def _collect(name: str) -> None:
        for fmt in formats:
            written.append(f"{prefix}_{name}.{fmt}")

    if method == "infercnv" and blocks:
        plot_chromosome_heatmap(
            adata, ann_key, group_order, blocks, _base("cnv_heatmap_celltype"),
            formats, dpi, heatmap_vmax)
        _collect("cnv_heatmap_celltype")
        leiden_order = sorted(
            adata.obs["cnv_leiden"].astype(str).unique().tolist(),
            key=lambda s: (int(s) if s.isdigit() else 10**6, s))
        plot_chromosome_heatmap(
            adata, "cnv_leiden", leiden_order, blocks, _base("cnv_heatmap_cnv_leiden"),
            formats, dpi, heatmap_vmax)
        _collect("cnv_heatmap_cnv_leiden")

    plot_umap_categorical(
        adata, "cnv_umap", ann_key, _base("cnv_umap_celltype"), formats, dpi,
        title="CNV-space UMAP by cell type")
    _collect("cnv_umap_celltype")
    plot_umap_categorical(
        adata, "cnv_umap", "cnv_leiden", _base("cnv_umap_cnv_leiden"), formats, dpi,
        title="CNV-space UMAP by CNV leiden cluster")
    _collect("cnv_umap_cnv_leiden")
    plot_umap_continuous(
        adata, "cnv_umap", "cnv_burden", _base("cnv_umap_burden"), formats, dpi,
        colorbar_label="CNV burden (mean |inferred CNV|)",
        title="CNV-space UMAP by CNV burden")
    _collect("cnv_umap_burden")
    plot_umap_continuous(
        adata, "umap", "cnv_burden", _base("cnv_umap_expression_burden"),
        formats, dpi,
        colorbar_label="CNV burden (mean |inferred CNV|)",
        title="Expression UMAP by CNV burden")
    _collect("cnv_umap_expression_burden")
    plot_burden_by_group(
        adata, ann_key, group_order, _base("cnv_burden_by_celltype"),
        formats, dpi)
    _collect("cnv_burden_by_celltype")
    if "copykat_prediction" in adata.obs.columns:
        plot_umap_categorical(
            adata, "cnv_umap", "copykat_prediction",
            _base("cnv_umap_copykat_prediction"), formats, dpi,
            title="CNV-space UMAP by CopyKAT prediction")
        _collect("cnv_umap_copykat_prediction")
    return written


# ---------------------------------------------------------------------------
# Output writing
# ---------------------------------------------------------------------------
def write_scores_table(adata: ad.AnnData, ann_key: str, cluster_key: str,
                       out_path: str) -> None:
    """Write the per-cell CNV score table."""
    cols: List[str] = []
    if "sample_id" in adata.obs.columns:
        cols.append("sample_id")
    if cluster_key in adata.obs.columns:
        cols.append(cluster_key)
    cols.append(ann_key)
    cols += ["cnv_leiden", "cnv_score", "cnv_burden"]
    if "copykat_prediction" in adata.obs.columns:
        cols.append("copykat_prediction")
    df = adata.obs[cols].copy()
    df.index = df.index.rename("cell")
    df = df.reset_index()
    df.to_csv(out_path, sep="\t", index=False, float_format="%.6g")


def write_slim_h5ad(adata: ad.AnnData, out_path: str, provenance: Dict[str, Any]) -> None:
    """Write a CNV-only AnnData (no expression matrix) with CNV embeddings."""
    try:
        ad.settings.allow_write_nullable_strings = True
    except Exception:
        pass
    obs = adata.obs.copy()
    obs.index = pd.Index([str(x) for x in obs.index], dtype=object)
    for col in obs.columns:
        if isinstance(obs[col].dtype, pd.StringDtype):
            obs[col] = obs[col].astype("category")
    obsm: Dict[str, Any] = {}
    for key in ("X_cnv", "cnv_pca", "cnv_umap", "X_umap"):
        if key in adata.obsm:
            obsm[key] = adata.obsm[key]
    uns: Dict[str, Any] = {"scCNV": provenance}
    if isinstance(adata.uns.get("cnv"), dict):
        uns["cnv"] = adata.uns["cnv"]
    slim = ad.AnnData(obs=obs, obsm=obsm, uns=uns)
    slim.write_h5ad(out_path)


def write_run_readme(
    out_path: str,
    args: argparse.Namespace,
    info: Dict[str, Any],
    match_stats: Dict[str, Any],
    n_cells: int,
    ann_key: str,
    cluster_key: str,
    summary: pd.DataFrame,
    exclude_chromosomes: Sequence[str],
) -> None:
    """Write the per-run methods note (口径 + parameters + caveats)."""
    group_lines = [
        f"- {row[ann_key]}: n={int(row['n_cells'])}, "
        f"median burden={row['median_cnv_burden']:.4g}, "
        f"mean burden={row['mean_cnv_burden']:.4g}"
        for _, row in summary.iterrows()
    ]
    lines = [
        f"# scCNV run note — {args.out_prefix}",
        "",
        "## 输入",
        f"- scanpy auto h5ad: `{args.h5ad_auto}`",
        f"- 基因位置 GTF: `{args.gtf}`（基因标识字段 `{match_stats['gtf_gene_field']}`，"
        f"匹配 {match_stats['n_genes_matched']}/{match_stats['n_genes_input']} 个基因）",
        f"- 细胞数: {n_cells}；注释列 `{ann_key}`；聚类列 `{cluster_key}`",
        f"- 染色体: {', '.join(match_stats['chromosomes'])}",
        f"- 排除染色体: {', '.join(exclude_chromosomes)}",
    ]
    if args.method == "copykat":
        lines.append(f"- 计数矩阵: `{args.h5ad_counts}`（merged h5ad 的 counts 层，原始计数）")
    else:
        lines.append("- 表达矩阵: auto h5ad 的 `raw` 槽（全基因 log1p(CP10K)）")
    lines += [
        "",
        "## 方法参数",
        f"- 引擎: {info['engine']}",
    ]
    if info["engine"] == "infercnv":
        lines += [
            f"- 窗口: window_size={info['window_size']} 基因，step={info['step']}",
            f"- logFC 截断: {info['lfc_clip']}；dynamic_threshold: {info['dynamic_threshold']}",
            f"- 参考细胞: {info['reference_key']}={info['reference_categories']} "
            if info["reference_categories"] else
            "- 参考细胞: 未指定参考细胞类型（以全部细胞均值为参考）",
            f"- CNV 矩阵 bin 数: {info['n_bins']}",
        ]
    else:
        lines += [
            f"- organism={info['organism']}, segmentation_cut={info['segmentation_cut']}, "
            f"distance={info['distance']}, min_genes_chr={info['min_genes_chr']}, "
            f"cell_line={info['cell_line']}, window_size={info['window_size']}",
            f"- CNV 矩阵 bin 数: {info['n_bins']}",
        ]
    lines += [
        f"- CNV 空间聚类: PCA {args.cnv_pca_components} 维 → neighbors "
        f"(k={args.cnv_n_neighbors}) → Leiden (resolution={args.cnv_leiden_resolution})",
        "",
        "## 核心口径",
        "- `cnv_burden`（逐细胞）: 该细胞 CNV 矩阵全部 bin 的绝对值均值，"
        "即 `mean(|inferred CNV|)`，越高表示偏离参考细胞的拷贝数变异越大。",
        "- `cnv_score`（CNV 簇级）: infercnvpy `tl.cnv_score` 定义，"
        "`cnv_leiden` 簇内全部细胞 CNV 矩阵元素绝对值的均值；同簇细胞取值相同。",
        "- 推断 CNV 值为表达相对参考的窗口平滑 log 表达差（非绝对拷贝数，"
        "不是直接测量）；参考细胞选择与细胞状态差异会影响数值。",
        "",
        "## 细胞类型汇总",
    ] + group_lines + [
        "",
        "## 注意",
        "- 本模块为表达推断（inferCNV / CopyKAT 原理），受细胞类型特异性表达程序"
        "（如免疫球蛋白簇、性染色体、线粒体）混杂，结论应结合变异检出或核型验证。",
        "- 默认排除性染色体（chrX/chrY）与线粒体染色体（chrM）。",
    ]
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse CLI arguments."""
    p = argparse.ArgumentParser(
        prog="scCNV.py",
        description="Infer copy-number variation from scRNA-seq expression",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-i", "--h5ad-auto", required=True,
                   help="scanpy auto h5ad (obs annotations + full-gene raw slot)")
    p.add_argument("-C", "--h5ad-counts", default="",
                   help="merged h5ad with raw counts (copykat method only)")
    p.add_argument("-g", "--gtf", required=True, help="gene annotation GTF")
    p.add_argument("-o", "--out-dir", required=True, help="output directory")
    p.add_argument("-x", "--out-prefix", required=True,
                   help="output filename prefix (e.g. {tissue}_{counter})")
    p.add_argument("-m", "--method", choices=("infercnv", "copykat"), default="infercnv",
                   help="CNV inference engine")
    p.add_argument("-I", "--gtf-gene-field", choices=("auto", "gene_name", "gene_id"),
                   default="auto", help="GTF identifier field matched to var_names")
    p.add_argument("-a", "--annotation-key", default="cell_type",
                   help="obs column with cell-type annotations")
    p.add_argument("-c", "--cluster-key", default="leiden",
                   help="obs column with expression clustering")
    p.add_argument("-r", "--reference-key", default="cell_type",
                   help="obs column holding normal reference categories")
    p.add_argument("-R", "--reference-categories", nargs="+", default=[],
                   help="normal reference cell-type labels (space or comma separated)")
    p.add_argument("-w", "--window-size", type=int, default=100,
                   help="inferCNV running window size in genes")
    p.add_argument("-s", "--step", type=int, default=10,
                   help="inferCNV running window step in genes")
    p.add_argument("-l", "--lfc-clip", type=float, default=3.0,
                   help="clip log fold changes at this value")
    p.add_argument("-d", "--dynamic-threshold", type=float, default=1.5,
                   help="noise threshold (stddev multiplier); <=0 disables")
    p.add_argument("-z", "--chunksize", type=int, default=1000,
                   help="cells per inferCNV chunk (memory tradeoff)")
    p.add_argument("-e", "--exclude-chromosomes", nargs="+", default=[],
                   help="chromosomes excluded from CNV inference")
    p.add_argument("-X", "--sex-chromosomes", nargs="+", default=[],
                   help="sex chromosome names from genome config (also excluded)")
    p.add_argument("-O", "--organism", default="",
                   help="organism for copykat (human|mouse)")
    p.add_argument("-q", "--copykat-segmentation-cut", type=float, default=0.1,
                   help="CopyKAT segmentation cut (0-1, larger = looser)")
    p.add_argument("--copykat-distance", default="euclidean",
                   help="CopyKAT distance metric")
    p.add_argument("--copykat-min-genes-chr", type=int, default=5,
                   help="CopyKAT minimum genes per chromosome")
    p.add_argument("--copykat-cell-line", choices=("yes", "no"), default="no",
                   help="CopyKAT pure-cell-line synthetic baseline switch")
    p.add_argument("--copykat-window-size", type=int, default=25,
                   help="CopyKAT minimal window size")
    p.add_argument("-p", "--cnv-pca-components", type=int, default=50,
                   help="PCA components on CNV matrix")
    p.add_argument("-n", "--cnv-n-neighbors", type=int, default=15,
                   help="neighbors on CNV PCA")
    p.add_argument("-k", "--cnv-leiden-resolution", type=float, default=1.0,
                   help="Leiden resolution on CNV graph")
    p.add_argument("-t", "--burden-threshold", type=float, default=None,
                   help="optional CNV burden cutoff for frac_burden_geq_threshold")
    p.add_argument("-V", "--heatmap-vmax", type=float, default=0.0,
                   help="heatmap color limit; 0 = auto (99th percentile)")
    p.add_argument("-f", "--format", action="append", dest="formats", default=[],
                   help="image format (repeatable; default png)")
    p.add_argument("-D", "--dpi", type=int, default=300, help="figure dpi")
    p.add_argument("-T", "--threads", type=int, default=4,
                   help="threads for inferCNV / CopyKAT, CNV neighbors")
    p.add_argument("-S", "--seed", type=int, default=0,
                   help="random seed for PCA/neighbors/Leiden/UMAP")
    p.add_argument("-L", "--log", default="", help="optional log file path")
    return p.parse_args(argv)


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main(argv: Optional[Sequence[str]] = None) -> int:
    global logger
    args = parse_args(argv)
    if args.log:
        Path(args.log).parent.mkdir(parents=True, exist_ok=True)
        logger = setup_logger("scCNV", log_file=args.log, stream=sys.stdout)
    logger.info("scCNV start: %s", " ".join(sys.argv))
    start_ts = time.time()
    formats = _validate_formats(args.formats)
    os.makedirs(args.out_dir, exist_ok=True)
    prefix = args.out_prefix

    adata = load_expression(args.h5ad_auto, args.h5ad_counts or None, args.method)
    gtf_df, gtf_stats = parse_gtf_gene_table(args.gtf)
    logger.info("GTF gene rows: %d (non-canonical chromosome rows skipped: %d)",
                gtf_stats["n_gene_rows"], gtf_stats["n_non_canonical_chrom"])
    match_stats = attach_gene_positions(adata, gtf_df, args.gtf_gene_field)

    ann_key = resolve_annotation_key(adata, args.annotation_key, args.cluster_key)
    exclude_chromosomes = build_exclude_chromosomes(
        args.exclude_chromosomes, args.sex_chromosomes)
    logger.info("Excluded chromosomes: %s", ", ".join(exclude_chromosomes))

    if args.method == "copykat":
        info = run_copykat(adata, args)
    else:
        info = run_infercnv(adata, args, ann_key, exclude_chromosomes)

    if ann_key is None:
        ann_key = "cnv_leiden"
    blocks = chrom_blocks(adata) if args.method == "infercnv" else []

    summary = summarize_by_group(adata, ann_key, args.burden_threshold)
    clusters = summarize_clusters(adata, ann_key)
    samples = summarize_samples(adata)

    scores_path = os.path.join(args.out_dir, f"{prefix}_cnv_scores.tsv")
    write_scores_table(adata, ann_key, args.cluster_key, scores_path)
    summary.to_csv(os.path.join(args.out_dir, f"{prefix}_cnv_celltype_summary.tsv"),
                   sep="\t", index=False, float_format="%.6g")
    clusters.to_csv(os.path.join(args.out_dir, f"{prefix}_cnv_cluster_summary.tsv"),
                    sep="\t", index=False, float_format="%.6g")
    if samples is None:
        samples = pd.DataFrame(columns=[
            "sample_id", "n_cells", "mean_cnv_burden",
            "median_cnv_burden", "sd_cnv_burden"])
    samples.to_csv(os.path.join(args.out_dir, f"{prefix}_cnv_sample_summary.tsv"),
                   sep="\t", index=False, float_format="%.6g")
    if args.method == "infercnv":
        chrom_summary = summarize_celltype_chrom(
            adata, ann_key, blocks, list(summary[ann_key]))
        chrom_summary.to_csv(
            os.path.join(args.out_dir, f"{prefix}_cnv_celltype_chrom.tsv"),
            sep="\t", index=False, float_format="%.6g")

    group_order = list(summary[ann_key])
    written = make_plots(
        adata, ann_key, group_order, blocks, args.method, args.out_dir, prefix,
        formats, args.dpi, args.heatmap_vmax)
    logger.info("Figures written: %d", len(written))

    provenance = {
        "engine": info["engine"],
        "method_args": info,
        "gtf": args.gtf,
        "match_stats": match_stats,
        "annotation_key": ann_key,
        "cluster_key": args.cluster_key,
        "burden_threshold": args.burden_threshold,
        "exclude_chromosomes": exclude_chromosomes,
    }
    write_slim_h5ad(adata, os.path.join(args.out_dir, f"{prefix}_scCNV.h5ad"), provenance)
    write_run_readme(
        os.path.join(args.out_dir, "README.md"), args, info, match_stats,
        adata.n_obs, ann_key, args.cluster_key, summary, exclude_chromosomes)
    logger.info(
        "scCNV done for %s: %d cells, %d genes, %d bins, %.1fs",
        prefix, adata.n_obs, adata.n_vars, int(adata.obsm["X_cnv"].shape[1]),
        time.time() - start_ts)
    return 0


if __name__ == "__main__":
    sys.exit(main())
