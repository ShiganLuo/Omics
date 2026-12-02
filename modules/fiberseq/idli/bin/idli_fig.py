#!/usr/bin/env python3
"""Figure engine for the IDLI subtool: horizon panels, UMAP, OR heatmap.

Reads the tables written by idli_run.py and renders (Yang et al. Nature
2026, Figs. 1-2 style):
- horizon panels: per footprint type, z-scored footprint-size x position
  enrichment, colour capped at the 0th-95th percentile of |z|;
- UMAP embedding of footprints coloured by Leiden type + type fractions;
- type x anchor-class odds-ratio heatmap, non-significant cells greyed
  (Storey q > 0.1).

Usage:
    python idli_fig.py --outdir out/ --sample s1 --format png --format pdf
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

_FAMILY_BIN = Path(__file__).resolve().parent.parent.parent / "bin"
if str(_FAMILY_BIN) not in sys.path:
    sys.path.insert(0, str(_FAMILY_BIN))
from _fiberlib import setup_logger  # noqa: E402


def read_table(path: Path) -> Optional[pd.DataFrame]:
    if not path.exists():
        return None
    return pd.read_csv(path, sep="\t")


def draw_horizon(hor: pd.DataFrame, out_base: Path, formats: Sequence[str],
                 dpi: int, ncols: int, logger) -> None:
    """Small-multiple horizon panels: x position, y footprint size, z colour."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    types = sorted(hor["footprint_type"].unique().tolist())
    if not types:
        return
    cap = float(np.nanpercentile(hor["z"].astype(float).abs(), 95))
    cap = cap if cap > 0 else 1.0
    nrows = int(np.ceil(len(types) / ncols))
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(2.2 * ncols, 1.8 * nrows),
                             squeeze=False)
    colors = plt.cm.RdBu_r
    im = None
    for k, lab in enumerate(types):
        ax = axes[k // ncols][k % ncols]
        sub = hor[hor["footprint_type"] == lab]
        piv = sub.pivot_table(index="size_bin", columns="pos_bin",
                              values="z", aggfunc="first")
        if piv.empty:
            ax.set_visible(False)
            continue
        im = ax.pcolormesh(piv.columns, piv.index, piv.values,
                           cmap=colors, vmin=-cap, vmax=cap, shading="nearest")
        ax.set_title(f"type {lab}", fontsize=8)
        ax.set_xlim(-70, 70)
        ax.set_ylim(20, 200)
        ax.tick_params(labelsize=6)
        if k // ncols == nrows - 1:
            ax.set_xlabel("position vs anchor mid (bp)", fontsize=7)
        if k % ncols == 0:
            ax.set_ylabel("footprint size (bp)", fontsize=7)
    for k in range(len(types), nrows * ncols):
        axes[k // ncols][k % ncols].set_visible(False)
    if im is None:
        plt.close(fig)
        return
    cbar = fig.colorbar(im, ax=axes, shrink=0.7, pad=0.02)
    cbar.set_label("z (0-95th pct cap)", fontsize=7)
    for fmt in formats:
        out = Path(f"{out_base}.horizon.{fmt}")
        fig.savefig(out, dpi=dpi)
        logger.info(f"wrote {out}")
    plt.close(fig)


def draw_umap(fp: pd.DataFrame, summary: pd.DataFrame, out_base: Path,
              formats: Sequence[str], dpi: int, logger) -> None:
    """UMAP scatter coloured by type + stacked/adjacent fraction bar."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    types = sorted(fp["footprint_type"].unique().tolist())
    fig, axes = plt.subplots(1, 2, figsize=(9, 4),
                             gridspec_kw={"width_ratios": [3, 1]})
    cmap = plt.cm.tab10(np.linspace(0, 1, max(len(types), 2)))
    step = max(1, len(fp) // 20000)
    for lab, col in zip(types, cmap[:len(types)]):
        sub = fp[fp["footprint_type"] == lab][::step]
        axes[0].scatter(sub["umap1"], sub["umap2"], s=1, color=col,
                        alpha=0.4, rasterized=True, label=f"type {lab}")
    axes[0].set_xlabel("UMAP1")
    axes[0].set_ylabel("UMAP2")
    axes[0].legend(fontsize=6, frameon=False, markerscale=4)
    fr = summary.set_index("footprint_type")["fraction"].reindex(types).fillna(0)
    axes[1].bar(range(len(types)), fr.values, color=cmap[:len(types)])
    axes[1].set_xticks(range(len(types)))
    axes[1].set_xticklabels(types, fontsize=7)
    axes[1].set_ylabel("footprint fraction")
    fig.tight_layout()
    for fmt in formats:
        out = Path(f"{out_base}.umap.{fmt}")
        fig.savefig(out, dpi=dpi)
        logger.info(f"wrote {out}")
    plt.close(fig)


def draw_enrichment(enr: pd.DataFrame, out_base: Path, formats: Sequence[str],
                    dpi: int, q_grey: float, logger) -> None:
    """Type x anchor-class log2 OR heatmap; q > threshold cells greyed."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    enr = enr.copy()
    enr["q_storey"] = pd.to_numeric(enr["q_storey"], errors="coerce").fillna(1.0)
    enr["odds_ratio"] = pd.to_numeric(enr["odds_ratio"], errors="coerce")
    enr = enr[np.isfinite(enr["odds_ratio"])]
    if enr.empty:
        return
    enr["log2or"] = np.log2(enr["odds_ratio"].clip(lower=1e-6))
    piv = enr.pivot_table(index="footprint_type", columns="anchor_class",
                          values="log2or", aggfunc="first")
    qv = enr.pivot_table(index="footprint_type", columns="anchor_class",
                         values="q_storey", aggfunc="first")
    if piv.empty:
        return
    cap = float(np.nanpercentile(piv.abs().values, 95)) or 1.0
    fig, ax = plt.subplots(figsize=(max(6, 0.6 * piv.shape[1]),
                                    max(3, 0.5 * piv.shape[0])))
    masked = np.ma.masked_invalid(piv.values)
    grey = np.nan_to_num(qv.reindex_like(piv).values, nan=1.0) > q_grey
    im = ax.pcolormesh(range(piv.shape[1]), range(piv.shape[0]), masked,
                       cmap="RdBu_r", vmin=-cap, vmax=cap, shading="nearest")
    ys, xs = np.where(grey)
    ax.scatter(xs + 0.5, ys + 0.5, marker=".", color="lightgrey", s=8)
    ax.set_xticks(np.arange(piv.shape[1]) + 0.5)
    ax.set_xticklabels(piv.columns, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(np.arange(piv.shape[0]) + 0.5)
    ax.set_yticklabels(piv.index, fontsize=7)
    fig.colorbar(im, ax=ax, shrink=0.8, label="log2 odds ratio")
    fig.tight_layout()
    for fmt in formats:
        out = Path(f"{out_base}.enrichment.{fmt}")
        fig.savefig(out, dpi=dpi)
        logger.info(f"wrote {out}")
    plt.close(fig)


def run(args: argparse.Namespace, logger) -> int:
    base = args.outdir / args.sample
    hor = read_table(Path(f"{base}.idli_horizon.tsv"))
    fp = read_table(Path(f"{base}.idli_footprints.tsv"))
    summary = read_table(Path(f"{base}.idli_type_summary.tsv"))
    enr = read_table(Path(f"{base}.idli_enrichment.tsv"))
    wrote = 0
    if hor is not None and not hor.empty:
        draw_horizon(hor, base, args.format, args.dpi, args.ncols, logger)
        wrote += 1
    if fp is not None and summary is not None and not fp.empty:
        draw_umap(fp, summary, base, args.format, args.dpi, logger)
        wrote += 1
    if enr is not None and not enr.empty:
        draw_enrichment(enr, base, args.format, args.dpi, args.q_grey, logger)
        wrote += 1
    if wrote == 0:
        logger.error("no non-empty IDLI tables found under "
                     f"{args.outdir} for sample {args.sample}")
        return 1
    return 0


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="idli_fig.py",
        description="Render IDLI horizon/UMAP/enrichment figures.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-o", "--outdir", type=Path, required=True,
                   help="directory holding the idli_run.py tables")
    p.add_argument("--sample", type=str, default="sample")
    p.add_argument("-f", "--format", action="append", default=None,
                   help="figure format, repeatable (png/pdf/svg/...)")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--ncols", type=int, default=4,
                   help="horizon panels per row")
    p.add_argument("--q-grey", type=float, default=0.1,
                   help="grey-out cells with Storey q above this")
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("IDLFig",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
