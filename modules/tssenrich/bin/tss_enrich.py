#!/usr/bin/env python3
"""ATAC-seq TSS enrichment scoring (ENCODE definition) from deeptools
computeMatrix reference-point outputs.

Reads per-sample matrix.gz files, computes the mean TSS profile per sample,
applies Greenleaf normalization (divide by the mean of edge bins covering
--edge-bp at each end), and reports TSSe = max of the normalized profile.

Outputs:
  <out-tsv>              sample_id, TSSe columns
  <out-profile>          per-bin normalized profile table
  <out-plot-base>.<fmt>  one line per sample, for each requested format

Usage:
    python tss_enrich.py --matrices s1.matrix.gz s2.matrix.gz \
        --out-tsv TSSenrichment.tsv --out-profile TSSenrichment_profile.tsv \
        --out-plot-base TSSenrichment --format png --format svg \
        --dpi 300 --upstream 2000 --downstream 2000 --bin-size 10
"""
from __future__ import annotations

import argparse
import gzip
import logging
import os
import sys
from typing import List, Optional, Sequence, TextIO

import numpy as np
import pandas as pd

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")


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


logger = setup_logger("tss_enrich", stream=sys.stdout)


def sample_id_from_path(path: str) -> str:
    """Derive the sample ID from a ``<sample_id>.matrix.gz`` filename.

    Parameters
    ----------
    path : str
        Matrix file path.

    Returns
    -------
    str
        Sample ID (basename with the ``.matrix.gz`` suffix stripped).
    """
    name = os.path.basename(path)
    suffix = ".matrix.gz"
    return name[: -len(suffix)] if name.endswith(suffix) else name


def read_matrix(path: str) -> np.ndarray:
    """Read a deeptools computeMatrix .gz output into a (n_tss, n_bins) array.

    Skips the ``@`` params line and any ``#`` lines; columns 0-5 are BED
    annotation, columns 6+ are per-bin values. Non-numeric cells become NaN.

    Parameters
    ----------
    path : str
        Path to the gzipped matrix file.

    Returns
    -------
    np.ndarray
        Float array of shape (n_tss, n_bins).
    """
    df = pd.read_csv(path, sep="\t", comment="@", header=None, dtype=str)
    df = df[~df.iloc[:, 0].fillna("").str.startswith("#")]
    return df.iloc[:, 6:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)


def mean_profile(matrix: np.ndarray) -> np.ndarray:
    """Per-bin mean signal across all TSSs.

    Parameters
    ----------
    matrix : np.ndarray
        (n_tss, n_bins) signal matrix.

    Returns
    -------
    np.ndarray
        (n_bins,) mean profile.
    """
    return np.nanmean(matrix, axis=0)


def greenleaf_normalize(profile: np.ndarray, edge_bins: int) -> np.ndarray:
    """Greenleaf normalization: divide by the mean of edge bins.

    Parameters
    ----------
    profile : np.ndarray
        (n_bins,) mean TSS profile.
    edge_bins : int
        Number of bins at each end used for the edge mean.

    Returns
    -------
    np.ndarray
        Normalized profile (same shape).
    """
    edge_bins = max(1, min(edge_bins, profile.shape[0] // 2))
    edge = np.concatenate([profile[:edge_bins], profile[-edge_bins:]])
    edge_mean = float(np.nanmean(edge))
    if not np.isfinite(edge_mean) or edge_mean == 0:
        raise ValueError(
            "Edge-bin mean is zero or NaN; cannot normalize. Check that the "
            "matrix has signal in the flanking regions."
        )
    return profile / edge_mean


def write_scores(path: str, sample_ids: List[str], scores: List[float]) -> None:
    """Write the per-sample TSSe table.

    Parameters
    ----------
    path : str
        Output TSV path.
    sample_ids : list of str
        Sample identifiers.
    scores : list of float
        TSSe values (max of normalized profile).
    """
    df = pd.DataFrame({"sample_id": sample_ids, "TSSe": scores})
    df.to_csv(path, sep="\t", index=False)


def write_profile(
    path: str,
    sample_ids: List[str],
    profiles: List[np.ndarray],
    positions: np.ndarray,
) -> None:
    """Write the per-bin normalized profile table.

    Parameters
    ----------
    path : str
        Output TSV path.
    sample_ids : list of str
        Sample identifiers.
    profiles : list of np.ndarray
        Normalized profiles, one per sample.
    positions : np.ndarray
        Bin center positions in bp relative to the TSS.
    """
    df = pd.DataFrame({"bin": np.arange(1, len(positions) + 1), "position_bp": positions})
    for sid, prof in zip(sample_ids, profiles):
        df[sid] = prof
    df.to_csv(path, sep="\t", index=False)


def plot_profiles(
    out_base: str,
    sample_ids: List[str],
    profiles: List[np.ndarray],
    positions: np.ndarray,
    formats: List[str],
    dpi: int,
) -> List[str]:
    """Draw one normalized TSS profile line per sample and save in each format.

    Parameters
    ----------
    out_base : str
        Output path without extension (``<base>.<fmt>`` per format).
    sample_ids : list of str
        Sample identifiers (legend labels).
    profiles : list of np.ndarray
        Normalized profiles, one per sample.
    positions : np.ndarray
        Bin center positions in bp relative to the TSS.
    formats : list of str
        Output image formats (matplotlib savefig set).
    dpi : int
        Output resolution.

    Returns
    -------
    list of str
        The written file paths.
    """
    fig, ax = plt.subplots(figsize=(8, 5))
    for sid, prof in zip(sample_ids, profiles):
        ax.plot(positions, prof, label=sid)
    ax.axvline(0, color="grey", linestyle="--", linewidth=0.8)
    ax.set_xlabel("Distance from TSS (bp)")
    ax.set_ylabel("Normalized signal")
    ax.legend(frameon=False, fontsize="small")
    fig.tight_layout()
    written = []
    for fmt in formats:
        out_path = f"{out_base}.{fmt}"
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        written.append(out_path)
    plt.close(fig)
    return written


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse CLI arguments for tss_enrich.py."""
    p = argparse.ArgumentParser(
        prog="tss_enrich.py",
        description="ATAC-seq TSS enrichment scoring (ENCODE definition) "
        "from deeptools computeMatrix reference-point outputs.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument(
        "--matrices", nargs="+", required=True, metavar="MATRIX",
        help="per-sample computeMatrix .gz files",
    )
    p.add_argument("--out-tsv", required=True, help="output TSSe table path")
    p.add_argument("--out-profile", required=True, help="output per-bin profile table path")
    p.add_argument(
        "--out-plot-base", required=True,
        help="plot output base path without extension (files are <base>.<fmt>)",
    )
    p.add_argument(
        "--format", action="append", dest="formats", metavar="FMT", default=None,
        help="image format (png/pdf/svg/...). Repeatable. Default: png.",
    )
    p.add_argument("--dpi", type=int, default=300, help="image resolution")
    p.add_argument("--upstream", type=int, default=2000, help="bases upstream of TSS")
    p.add_argument("--downstream", type=int, default=2000, help="bases downstream of TSS")
    p.add_argument("--bin-size", type=int, default=10, help="bin size in bp")
    p.add_argument(
        "--edge-bp", type=int, default=100,
        help="edge bins covering this many bp at each end for Greenleaf "
        "normalization (ENCODE definition: 100)",
    )
    p.add_argument("--log", default=None, help="log file path (default: stdout only)")
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the TSS enrichment scoring workflow from the CLI."""
    global logger
    args = parse_args(argv)
    if args.log is not None:
        args.log = os.path.abspath(args.log)
        os.makedirs(os.path.dirname(args.log), exist_ok=True)
        logger = setup_logger("tss_enrich", log_file=args.log, stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    formats = args.formats if args.formats else ["png"]
    bad = [f for f in formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"Unsupported image format(s): {', '.join(bad)}; "
            f"valid: {', '.join(VALID_FORMATS)}"
        )
    edge_bins = max(1, args.edge_bp // args.bin_size)
    sample_ids: List[str] = []
    profiles: List[np.ndarray] = []
    scores: List[float] = []
    for path in args.matrices:
        sid = sample_id_from_path(path)
        matrix = read_matrix(path)
        profile = mean_profile(matrix)
        norm = greenleaf_normalize(profile, edge_bins)
        sample_ids.append(sid)
        profiles.append(norm)
        scores.append(float(np.nanmax(norm)))
        logger.info(f"{sid}: TSSe = {scores[-1]:.4f}")
    n_bins = profiles[0].shape[0]
    positions = np.arange(n_bins) * args.bin_size - args.upstream + args.bin_size / 2
    os.makedirs(os.path.dirname(os.path.abspath(args.out_tsv)), exist_ok=True)
    write_scores(args.out_tsv, sample_ids, scores)
    write_profile(args.out_profile, sample_ids, profiles, positions)
    written = plot_profiles(
        args.out_plot_base, sample_ids, profiles, positions, formats, args.dpi
    )
    logger.info(f"Wrote {len(written)} figure(s): {', '.join(written)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
