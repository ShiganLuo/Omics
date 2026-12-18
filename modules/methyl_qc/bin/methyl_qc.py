#!/usr/bin/env python3
"""Methylation QC: aggregate per-sample Bismark coverage files into QC metrics and figures.

Reads per-sample Bismark methylation extractor coverage files (CpG and
optionally CHH), computes per-sample QC metrics (total assayed CpGs, mean
CpG methylation fraction, coverage distribution quartiles, percent of CpGs
at 10x or more, CHH methylation rate as bisulfite-conversion proxy), and
writes a TSV summary plus a multi-panel figure (coverage histogram +
per-sample methylation bar chart) in every requested format.

Usage:
    python methyl_qc.py --samples s1 s2 \\
        --cov-files s1.cov.gz s2.cov.gz \\
        --chh-files s1.chh.cov.gz s2.chh.cov.gz \\
        --outdir out/ --format png --format pdf --dpi 300
"""
from __future__ import annotations

import argparse
import logging
import os
import sys
from typing import Any, Dict, List, Optional, Sequence, TextIO, Tuple

import numpy as np
import pandas as pd

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

VALID_FORMATS: Tuple[str, ...] = (
    "png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg", "jpeg",
    "pgf", "raw", "rgba",
)

# Copied verbatim from modules/sigtest/bin/sigtest.py (module bin scripts
# are self-contained — see modules.md 脚本自包含规范).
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

logger = setup_logger("methyl_qc", stream=sys.stdout)


def read_bismark_cov(path: str) -> pd.DataFrame:
    """Read a Bismark coverage file into a DataFrame.

    Bismark coverage format (6 columns, tab-separated, no header):
    chr, start (0-based), end (1-based), methylation%, count_methylated,
    count_unmethylated.

    Parameters
    ----------
    path : str
        Path to the coverage file (plain or gzipped).

    Returns
    -------
    pd.DataFrame
        Columns: chrom, start, end, meth_pct, n_meth, n_unmeth, coverage.
        Empty DataFrame when the file has no data rows.
    """
    col_names = ["chrom", "start", "end", "meth_pct", "n_meth", "n_unmeth"]
    df = pd.read_csv(
        path, sep="\t", header=None, names=col_names,
        dtype={"chrom": str, "start": np.int64, "end": np.int64,
               "meth_pct": np.float64, "n_meth": np.int64, "n_unmeth": np.int64},
        comment="#",
    )
    if df.empty:
        return pd.DataFrame(columns=col_names + ["coverage"])
    df["coverage"] = df["n_meth"] + df["n_unmeth"]
    return df


def compute_sample_metrics(
    sample_id: str,
    cov_df: pd.DataFrame,
    chh_df: Optional[pd.DataFrame],
) -> Dict[str, Any]:
    """Compute QC metrics for one sample.

    Parameters
    ----------
    sample_id : str
        Sample identifier.
    cov_df : pd.DataFrame
        CpG coverage DataFrame from read_bismark_cov.
    chh_df : Optional[pd.DataFrame]
        CHH coverage DataFrame, or None when CHH files were not provided.

    Returns
    -------
    Dict[str, Any]
        Flat metric dict with keys: sample_id, total_cpgs,
        mean_methylation, cov_q25, cov_q50, cov_q75, pct_cpgs_ge10x,
        chh_methylation_rate.
    """
    total_cpgs = int(len(cov_df))
    if total_cpgs == 0:
        return {
            "sample_id": sample_id,
            "total_cpgs": 0,
            "mean_methylation": np.nan,
            "cov_q25": np.nan,
            "cov_q50": np.nan,
            "cov_q75": np.nan,
            "pct_cpgs_ge10x": np.nan,
            "chh_methylation_rate": np.nan,
        }
    cov = cov_df["coverage"].to_numpy(dtype=float)
    meth = cov_df["meth_pct"].to_numpy(dtype=float)
    q25, q50, q75 = np.percentile(cov, [25, 50, 75])
    pct_ge10 = float(np.mean(cov >= 10) * 100.0)
    mean_meth = float(np.mean(meth))
    chh_rate = float(np.mean(chh_df["meth_pct"].to_numpy(dtype=float))) if chh_df is not None and not chh_df.empty else np.nan
    return {
        "sample_id": sample_id,
        "total_cpgs": total_cpgs,
        "mean_methylation": round(mean_meth, 4),
        "cov_q25": round(float(q25), 2),
        "cov_q50": round(float(q50), 2),
        "cov_q75": round(float(q75), 2),
        "pct_cpgs_ge10x": round(pct_ge10, 2),
        "chh_methylation_rate": round(chh_rate, 4) if not np.isnan(chh_rate) else np.nan,
    }


def write_metrics_tsv(metrics: List[Dict[str, Any]], out_path: str) -> None:
    """Write per-sample metrics to a TSV file.

    Parameters
    ----------
    metrics : List[Dict[str, Any]]
        One dict per sample from compute_sample_metrics.
    out_path : str
        Output TSV path.
    """
    cols = [
        "sample_id", "total_cpgs", "mean_methylation",
        "cov_q25", "cov_q50", "cov_q75", "pct_cpgs_ge10x",
        "chh_methylation_rate",
    ]
    df = pd.DataFrame(metrics, columns=cols)
    df.to_csv(out_path, sep="\t", index=False, na_rep="NA")
    logger.info(f"Wrote metrics TSV: {out_path} ({len(df)} samples)")


def plot_qc(
    metrics: List[Dict[str, Any]],
    cov_dfs: List[pd.DataFrame],
    out_prefix: str,
    formats: List[str],
    dpi: int,
) -> None:
    """Generate the QC figure: coverage histogram + per-sample methylation bars.

    Parameters
    ----------
    metrics : List[Dict[str, Any]]
        Per-sample metric dicts.
    cov_dfs : List[pd.DataFrame]
        Per-sample CpG coverage DataFrames (parallel to metrics).
    out_prefix : str
        Output file prefix (without extension); files are written as
        ``<out_prefix>.<fmt>`` for each format.
    formats : List[str]
        Output formats (matplotlib savefig extensions).
    dpi : int
        Resolution for raster formats (vector formats ignore it).
    """
    n_samples = len(metrics)
    fig, (ax_hist, ax_bar) = plt.subplots(1, 2, figsize=(12, 5))

    # Panel 1: coverage histogram (log10 coverage, overlaid per sample)
    colors = plt.cm.tab10(np.linspace(0, 1, max(n_samples, 1)))
    for i, (m, cov_df) in enumerate(zip(metrics, cov_dfs)):
        if cov_df.empty:
            continue
        cov = cov_df["coverage"].to_numpy(dtype=float)
        cov = cov[cov > 0]
        if len(cov) == 0:
            continue
        log_cov = np.log10(cov)
        ax_hist.hist(
            log_cov, bins=50, alpha=0.5, label=m["sample_id"],
            color=colors[i % len(colors)], edgecolor="none",
        )
    ax_hist.set_xlabel("log10(Coverage)")
    ax_hist.set_ylabel("CpG count")
    ax_hist.set_title("Coverage distribution")
    if n_samples > 1:
        ax_hist.legend(fontsize=8, loc="upper right")

    # Panel 2: per-sample mean methylation bar chart
    sample_ids = [m["sample_id"] for m in metrics]
    mean_meths = [m["mean_methylation"] for m in metrics]
    x = np.arange(n_samples)
    bars = ax_bar.bar(x, mean_meths, color=colors[:n_samples], edgecolor="black", linewidth=0.5)
    ax_bar.set_xticks(x)
    ax_bar.set_xticklabels(sample_ids, rotation=45, ha="right", fontsize=8)
    ax_bar.set_ylabel("Mean CpG methylation (%)")
    ax_bar.set_title("Per-sample methylation")
    ax_bar.set_ylim(0, 100)
    for bar, val in zip(bars, mean_meths):
        if not np.isnan(val):
            ax_bar.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1,
                        f"{val:.1f}", ha="center", va="bottom", fontsize=7)

    fig.tight_layout()
    for fmt in formats:
        out_path = f"{out_prefix}.{fmt}"
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        logger.info(f"Wrote figure: {out_path}")
    plt.close(fig)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments.

    Parameters
    ----------
    argv : Optional[Sequence[str]]
        Argument list; None uses sys.argv[1:].

    Returns
    -------
    argparse.Namespace
        Parsed arguments.
    """
    parser = argparse.ArgumentParser(
        description="Methylation QC: aggregate Bismark coverage files into QC metrics and figures."
    )
    parser.add_argument("--samples", nargs="+", required=True, help="Sample IDs (parallel to --cov-files)")
    parser.add_argument("--cov-files", nargs="+", required=True, help="Per-sample CpG Bismark coverage files")
    parser.add_argument("--chh-files", nargs="*", default=None, help="Per-sample CHH coverage files (optional; absent yields NA column)")
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument("--format", action="append", dest="formats", default=None,
                        help="Output image format (repeatable); default: png")
    parser.add_argument("--dpi", type=int, default=300, help="DPI for raster formats")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Parse arguments and orchestrate QC computation.

    Parameters
    ----------
    argv : Optional[Sequence[str]]
        Argument list; None uses sys.argv[1:].
    """
    args = parse_args(argv)
    formats = args.formats or ["png"]
    bad = [f for f in formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(f"Unsupported image format(s): {bad}; valid: {list(VALID_FORMATS)}")

    os.makedirs(args.outdir, exist_ok=True)
    n = len(args.samples)
    if len(args.cov_files) != n:
        raise ValueError(f"--samples ({n}) and --cov-files ({len(args.cov_files)}) must have the same length")
    chh_files = args.chh_files or []
    if chh_files and len(chh_files) != n:
        raise ValueError(f"--samples ({n}) and --chh-files ({len(chh_files)}) must have the same length")

    metrics: List[Dict[str, Any]] = []
    cov_dfs: List[pd.DataFrame] = []
    for i, sample_id in enumerate(args.samples):
        logger.info(f"Processing sample {sample_id} ({i + 1}/{n})")
        cov_df = read_bismark_cov(args.cov_files[i])
        chh_df = read_bismark_cov(chh_files[i]) if chh_files else None
        m = compute_sample_metrics(sample_id, cov_df, chh_df)
        metrics.append(m)
        cov_dfs.append(cov_df)

    tsv_path = os.path.join(args.outdir, "methyl_qc.tsv")
    write_metrics_tsv(metrics, tsv_path)

    out_prefix = os.path.join(args.outdir, "methyl_qc")
    plot_qc(metrics, cov_dfs, out_prefix, formats, args.dpi)

    logger.info(f"Methylation QC complete: {n} samples processed")


if __name__ == "__main__":
    main()
