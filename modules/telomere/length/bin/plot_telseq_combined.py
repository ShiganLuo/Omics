#!/usr/bin/env python3
"""Combined multi-sample bar plot for TelSeq telomere length estimates.

Reads each sample's `<sample>_telseq.tsv` (column `telomere_length_kb`) and
draws one bar per sample; `--design` (same flattened comparisons dict as
plot_combined.py) orders control samples leftmost and colors by group.

Usage:
    python plot_telseq_combined.py \
        -s control1=control1_telseq.tsv -s exp1=exp1_telseq.tsv \
        -o out/telseq --out_base combined -F png -F pdf
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

try:
    from .LogUtil import setup_logger
    from .plot_util import save_fig
    from .plot_combined import _order_by_design, _design_sample_map, _group_colors
except ImportError:
    from LogUtil import setup_logger
    from plot_util import save_fig
    from plot_combined import (_order_by_design, _design_sample_map,
                               _group_colors)

logger = setup_logger("plot_telseq_combined", stream=sys.stdout)


def load_tl(tsv: str) -> Optional[float]:
    """Read column telomere_length_kb from a one-row telseq TSV."""
    with open(tsv) as f:
        header = f.readline().rstrip("\n").split("\t")
        row = f.readline().rstrip("\n").split("\t")
    if not row or "telomere_length_kb" not in header:
        return None
    v = row[header.index("telomere_length_kb")]
    if v in ("NA", "nan", ""):
        return None
    try:
        return float(v)
    except ValueError:
        return None


def plot_bars(pairs: List[Tuple[str, str]], out_base: str,
              formats: Optional[List[str]] = None,
              design: Optional[Dict] = None,
              dpi: int = 300) -> List[str]:
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    pairs = _order_by_design(pairs, design)
    order, group_of, role_of = _design_sample_map(design)
    labels: List[str] = []
    vals: List[Optional[float]] = []
    for label, tsv in pairs:
        labels.append(label)
        vals.append(load_tl(tsv))
    colors, _ = _group_colors(labels, group_of)

    fig, ax = plt.subplots(figsize=(max(6.0, 1.0 + 0.8 * len(labels)), 4.6))
    xs = range(len(labels))
    heights = [v if v is not None else 0.0 for v in vals]
    ax.bar(xs, heights, color=colors, alpha=0.75, width=0.65)
    for x, v in zip(xs, vals):
        if v is not None:
            ax.annotate(f"{v:,.2f}", (x, v), xytext=(0, 5),
                        textcoords="offset points", ha="center", fontsize=8)
        else:
            ax.annotate("NA", (x, 0), xytext=(0, 5),
                        textcoords="offset points", ha="center", fontsize=8)
    ax.set_xticks(list(xs))
    ticklabels = [lab if lab not in group_of
                  else f"{lab}\n{group_of[lab]} · {role_of[lab]}"
                  for lab in labels]
    ax.set_xticklabels(ticklabels, rotation=45, ha="right")
    for tick, color in zip(ax.get_xticklabels(), colors):
        tick.set_color(color)
    ax.set_ylabel("Mean telomere length (kb)")
    ax.set_title("TelSeq telomere length")
    ax.spines[["top", "right"]].set_visible(False)
    top = max([v for v in vals if v is not None] or [1.0])
    ax.set_ylim(0, top * 1.2)
    if design:
        seen, handles = set(), []
        for lab, c in zip(labels, colors):
            g = group_of.get(lab, lab)
            if g in seen:
                continue
            seen.add(g)
            handles.append(Patch(facecolor=c, edgecolor=c, alpha=0.75,
                                 label=g if lab in group_of else lab))
        fig.legend(handles=handles, loc="upper center",
                   ncol=max(1, len(handles)), frameon=False,
                   bbox_to_anchor=(0.5, 1.0))
        fig.tight_layout(rect=(0, 0, 1, 0.92))
    else:
        fig.tight_layout()
    written = save_fig(fig, out_base, formats, dpi=dpi)
    plt.close(fig)
    return written


def main() -> None:
    p = argparse.ArgumentParser(description="Combined TelSeq length bar plot")
    p.add_argument("-s", "--sample", action="append", required=True,
                   metavar="LABEL=TSV", help="label + per-sample telseq TSV")
    p.add_argument("-D", "--design", default="",
                   help="flattened comparisons design JSON (control-first order)")
    p.add_argument("-o", "--outdir", default="results")
    p.add_argument("-b", "--out_base", default="combined")
    p.add_argument("-F", "--format", action="append", dest="formats",
                   metavar="FMT", help="output figure format(s), repeatable")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("-l", "--log", default="")
    args = p.parse_args()

    if args.log:
        global logger
        Path(args.log).parent.mkdir(parents=True, exist_ok=True)
        logger = setup_logger("plot_telseq_combined", log_file=args.log,
                              stream=sys.stdout)

    design = None
    if args.design:
        try:
            design = json.loads(args.design)
        except json.JSONDecodeError as e:
            raise SystemExit(f"--design is not valid JSON ({e})")

    pairs = []
    for spec in args.sample:
        label, _, tsv = spec.partition("=")
        pairs.append((label, tsv))
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    written = plot_bars(pairs, str(out / args.out_base), args.formats,
                        design, dpi=args.dpi)
    for w in written:
        logger.info(f"Wrote: {w}")


if __name__ == "__main__":
    main()
