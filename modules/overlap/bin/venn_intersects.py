#!/usr/bin/env python3
"""Venn/UpSet intersection analysis across contrasts (gene/TE, up/down).

Reads per-contrast DESeq2 ``*.name.tsv`` tables (first column = feature name,
``log2FoldChange`` and ``padj`` columns required), splits each contrast into
significant up/down feature sets with the ScreenFeature thresholds, and draws
one intersection figure per panel:

* ``venn_gene_up`` / ``venn_gene_down`` / ``venn_te_up`` / ``venn_te_down``
* 2-6 sets -> Venn diagram (bundled venn.py), 7+ sets -> UpSet-style
  pairwise intersection bar chart
* features shared by ALL contrasts of one panel -> ``<panel>_shared.tsv``

Self-contained by design: works unchanged under Omics/src/ AND under
modules/<tool>/bin/ (modules.md 脚本撰写规范 #0 — a module bin script
imports nothing from outside its own module directory). setup_logger
below is copied verbatim from src/common/util/LogUtil.py; venn.py is the
bundled copy of src/common/statistics_plot/Python/venn.py.

Usage:
    python venn_intersects.py \
        --gene-set "Young_2M_vs_Old_12M=A.TEcount_Gene.name.tsv" \
        --gene-set "Young_2M_vs_MiddleAged_8M=B.TEcount_Gene.name.tsv" \
        --te-set "Young_2M_vs_Old_12M=A.TEcount_TE.name.tsv" \
        --te-set "Young_2M_vs_MiddleAged_8M=B.TEcount_TE.name.tsv" \
        -o results/overlap/GRCm39 -f png -l log/venn.log

Outputs (in --outdir):
    venn_gene_up.<fmt>          one per requested format
    venn_gene_down.<fmt>
    venn_te_up.<fmt>
    venn_te_down.<fmt>
    venn_gene_up_shared.tsv     Feature_Name column, sorted
    venn_gene_down_shared.tsv
    venn_te_up_shared.tsv
    venn_te_down_shared.tsv

Only panels whose family (--gene-set / --te-set) is provided are written.
"""
from __future__ import annotations

import argparse
import logging
import os
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, TextIO, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)
try:
    import venn as venn_lib  # bundled copy of src/common/statistics_plot/Python/venn.py
except ImportError:
    venn_lib = None


# Copied verbatim from src/common/util/LogUtil.py — module bin scripts are
# self-contained (modules.md 脚本撰写规范 #0), so no src.common import.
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


logger = setup_logger("VennIntersects", stream=sys.stdout)

VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")

PANELS = ("gene_up", "gene_down", "te_up", "te_down")
PANEL_TITLES = {
    "gene_up": "Gene Up",
    "gene_down": "Gene Down",
    "te_up": "TE Up",
    "te_down": "TE Down",
}


# ---------------------------------------------------------------------------
# Core functions (pure logic, no CLI concerns)
# ---------------------------------------------------------------------------
def parse_set_args(values: Sequence[str]) -> List[Tuple[str, str]]:
    """Parse repeated ``LABEL=PATH`` arguments into (label, path) pairs.

    Parameters
    ----------
    values : Sequence[str]
        Raw CLI values, each ``LABEL=PATH`` (split on the first ``=``).

    Returns
    -------
    List[Tuple[str, str]]
        (label, path) pairs in declaration order.
    """
    pairs: List[Tuple[str, str]] = []
    for raw in values:
        if "=" not in raw:
            raise ValueError(f"--set value must be LABEL=PATH, got: {raw}")
        label, path = raw.split("=", 1)
        if not label or not path:
            raise ValueError(f"--set value must be LABEL=PATH, got: {raw}")
        pairs.append((label, path))
    return pairs


def load_updown_sets(name_tsv_path: str,
                     padj_cut: float = 0.05,
                     lfc_cut: float = 0.58) -> Dict[str, Set[str]]:
    """Load up/down feature name sets from a TEcount_*.name.tsv file.

    Uses the same thresholds as DESeq2.r ScreenFeature:
    padj < padj_cut and |log2FoldChange| >= lfc_cut.
    Returns ``{"up": set, "down": set}`` using the first column (gene_name).

    Parameters
    ----------
    name_tsv_path : str
        Path to a ``*.name.tsv`` DESeq2 result table.
    padj_cut : float, default=0.05
        Adjusted p-value threshold (strict less-than).
    lfc_cut : float, default=0.58
        Minimum |log2FoldChange| (inclusive).

    Returns
    -------
    Dict[str, Set[str]]
        Feature-name sets for up- and down-regulated features.
    """
    result: Dict[str, Set[str]] = {"up": set(), "down": set()}
    if not os.path.isfile(name_tsv_path):
        raise FileNotFoundError(f"name table not found: {name_tsv_path}")
    df = pd.read_csv(name_tsv_path, sep="\t")
    if df.empty:
        return result
    name_col = df.columns[0]
    if "log2FoldChange" not in df.columns or "padj" not in df.columns:
        raise ValueError(
            f"{name_tsv_path} lacks log2FoldChange/padj columns; "
            f"expected a DESeq2 *.name.tsv table")
    lfc = pd.to_numeric(df["log2FoldChange"], errors="coerce")
    padj = pd.to_numeric(df["padj"], errors="coerce")
    sig = (padj < padj_cut) & (lfc.abs() >= lfc_cut)
    result["up"] = set(df.loc[sig & (lfc > 0), name_col].astype(str))
    result["down"] = set(df.loc[sig & (lfc < 0), name_col].astype(str))
    return result


def _plot_upset(sets: List[Set[str]], labels: List[str], title: str):
    """UpSet-style pairwise intersection bar chart for 7+ sets.

    Parameters
    ----------
    sets : List[Set[str]]
        Feature sets, one per contrast.
    labels : List[str]
        Display labels, same length as *sets*.
    title : str
        Figure title.

    Returns
    -------
    matplotlib.figure.Figure
        The finished figure (caller saves/closes it).
    """
    import itertools
    n = len(sets)
    pairs = list(itertools.combinations(range(n), 2))
    pair_labels = ["{} & {}".format(labels[i], labels[j]) for i, j in pairs]
    inter_sizes = [len(sets[i] & sets[j]) for i, j in pairs]
    x = list(range(len(pairs)))
    fig, ax = plt.subplots(figsize=(max(8, len(pairs) * 0.6), 5))
    ax.bar(x, inter_sizes, color="#4C72B0", edgecolor="white", linewidth=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels(pair_labels, rotation=35, ha="right", fontsize=9)
    ax.set_ylabel("Intersection Size")
    ax.set_title(title, fontsize=13, weight="bold", pad=12)
    for i, s in enumerate(inter_sizes):
        ax.text(i, s + 0.3, str(s), ha="center", va="bottom", fontsize=9)
    ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    return fig


def plot_venn(sets: List[Set[str]], labels: List[str], title: str):
    """Plot a Venn diagram (2-6 sets) or UpSet plot (7+).

    Uses venn.py bundled in bin/ for 2-6 sets.
    Falls back to the pairwise intersection bar chart for 7+ sets or when
    the venn library is unavailable.

    Parameters
    ----------
    sets : List[Set[str]]
        Feature sets, one per contrast.
    labels : List[str]
        Display labels, same length as *sets*.
    title : str
        Figure title.

    Returns
    -------
    matplotlib.figure.Figure
        The finished figure (caller saves/closes it).
    """
    n = len(sets)
    if n <= 6 and venn_lib is not None:
        labels_dict = venn_lib.get_labels(sets, fill=["number"])
        venn_func = getattr(venn_lib, "venn{}".format(n), None)
        if venn_func is None:
            return _plot_upset(sets, labels, title)
        plt.close("all")
        fig, _ax = venn_func(labels_dict, names=labels, figsize=(8, 7), dpi=150)
        fig.suptitle(title, fontsize=14, weight="bold", y=0.98)
        return fig
    return _plot_upset(sets, labels, title)


def save_fig(fig, out_prefix: str, formats: Sequence[str], dpi: int) -> List[str]:
    """Save one figure as ``<out_prefix>.<fmt>`` for each format.

    Parameters
    ----------
    fig : matplotlib.figure.Figure
        Figure to save.
    out_prefix : str
        Output path without extension.
    formats : Sequence[str]
        Image formats (subset of VALID_FORMATS).
    dpi : int
        Raster resolution.

    Returns
    -------
    List[str]
        Written file paths.
    """
    written = []
    for fmt in formats:
        out_path = "{}.{}".format(out_prefix, fmt)
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
        written.append(out_path)
    plt.close(fig)
    return written


def write_shared_tsv(shared: Set[str], out_path: str) -> None:
    """Write the features shared by all sets of one panel.

    Parameters
    ----------
    shared : Set[str]
        Feature names in the all-way intersection.
    out_path : str
        Output TSV path (column ``Feature_Name``).
    """
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write("Feature_Name\n")
        for name in sorted(shared):
            fh.write(f"{name}\n")


def run_panel(panel: str, pairs: Sequence[Tuple[str, str]],
              outdir: str, prefix: str, formats: Sequence[str],
              padj_cut: float, lfc_cut: float, dpi: int) -> None:
    """Compute one panel (family x direction) and write figure + shared list.

    Parameters
    ----------
    panel : str
        One of PANELS (gene_up/gene_down/te_up/te_down).
    pairs : Sequence[Tuple[str, str]]
        (label, name.tsv path) per contrast.
    outdir : str
        Output directory.
    prefix : str
        Output file stem prefix (e.g. ``venn``).
    formats : Sequence[str]
        Image formats.
    padj_cut, lfc_cut : float
        Significance thresholds.
    dpi : int
        Raster resolution.
    """
    direction = panel.rsplit("_", 1)[1]  # "up" / "down"
    sets: List[Set[str]] = []
    labels: List[str] = []
    for label, path in pairs:
        updown = load_updown_sets(path, padj_cut=padj_cut, lfc_cut=lfc_cut)
        sets.append(updown[direction])
        labels.append(label.replace("_vs_", " vs "))

    stem = f"{prefix}_{panel}"
    fig = plot_venn(sets, labels, PANEL_TITLES[panel])
    written = save_fig(fig, os.path.join(outdir, stem), formats, dpi)

    shared = sets[0].copy()
    for s in sets[1:]:
        shared &= s
    shared_path = os.path.join(outdir, f"{stem}_shared.tsv")
    write_shared_tsv(shared, shared_path)

    counts = ", ".join(f"{lb}={len(s)}" for lb, s in zip(labels, sets))
    logger.info(f"{PANEL_TITLES[panel]}: sets[{counts}], shared={len(shared)}")
    for path in written + [shared_path]:
        logger.info(f"  wrote {path}")


# ---------------------------------------------------------------------------
# argparse
# ---------------------------------------------------------------------------
def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="venn_intersects.py",
        description="Venn/UpSet intersection analysis across contrasts "
                    "(gene/TE, up/down) from DESeq2 *.name.tsv tables.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-g", "--gene-set", action="append", dest="gene_sets",
                   default=[], metavar="LABEL=PATH",
                   help="gene-level name.tsv per contrast (repeatable)")
    p.add_argument("-t", "--te-set", action="append", dest="te_sets",
                   default=[], metavar="LABEL=PATH",
                   help="TE-level name.tsv per contrast (repeatable)")
    p.add_argument("-a", "--padj-cut", type=float, default=0.05,
                   help="adjusted p-value cutoff for significance")
    p.add_argument("-c", "--lfc-cut", type=float, default=0.58,
                   help="minimum |log2FoldChange| for significance")
    p.add_argument("-o", "--outdir", type=Path, required=True,
                   help="output directory")
    p.add_argument("-n", "--prefix", default="venn",
                   help="output file stem prefix")
    p.add_argument("-f", "--format", action="append", dest="formats",
                   default=[], metavar="FMT",
                   help="image format (png/pdf/svg/...). Repeatable. "
                        "Default: png.")
    p.add_argument("-d", "--dpi", type=int, default=300,
                   help="raster resolution in dpi")
    p.add_argument("-l", "--log", type=Path, default=None,
                   help="log file path (default: log to stdout)")
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    args = parse_args(argv)
    if args.log:
        args.log.parent.mkdir(parents=True, exist_ok=True)
        global logger
        logger = setup_logger("VennIntersects", log_file=str(args.log),
                              stream=sys.stdout)

    gene_pairs = parse_set_args(args.gene_sets)
    te_pairs = parse_set_args(args.te_sets)
    if not gene_pairs and not te_pairs:
        raise ValueError("no input: pass at least one --gene-set or --te-set")
    for family, pairs in (("gene", gene_pairs), ("te", te_pairs)):
        if pairs and len(pairs) < 2:
            raise ValueError(
                f"{family} panel needs >= 2 contrasts, got {len(pairs)}")

    formats = args.formats if args.formats else ["png"]
    bad = [f for f in formats if f not in VALID_FORMATS]
    if bad:
        raise ValueError(
            f"unsupported image format(s): {', '.join(bad)}; "
            f"valid: {', '.join(VALID_FORMATS)}")

    args.outdir.mkdir(parents=True, exist_ok=True)

    family_pairs = {"gene_up": gene_pairs, "gene_down": gene_pairs,
                    "te_up": te_pairs, "te_down": te_pairs}
    for panel in PANELS:
        pairs = family_pairs[panel]
        if not pairs:
            logger.info(f"skip {panel}: no input sets for this family")
            continue
        run_panel(panel, pairs, str(args.outdir), args.prefix, formats,
                  args.padj_cut, args.lfc_cut, args.dpi)

    logger.info("venn intersection analysis completed")


if __name__ == "__main__":
    main()
