#!/usr/bin/env python3
"""Plot fig_repeatome_mod_channels: three-channel repeatome comparison.

One axis per panel; modification channels are distinguished by colour:
  A  unit-level spectrum (one shared log2FC axis, rows dodged by channel)
  B  TE-family layer (significant families per channel, classes dodged)
  C  per-window log2FC distributions

Channels are discovered from the table sets present in --indir
(class_summary_<tag>.tsv / te_family_quant_<tag>.tsv / random_windows_<tag>.tsv).
The two comparison groups come from --groups (first label = reference/control,
second = experimental); when omitted, the first two sample prefixes in the
random_windows header are used in column order.
"""
from __future__ import annotations

import argparse
import csv
import json
import logging
import math
import os
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

PlotFormat = str
VALID_FORMATS = ["png", "pdf", "svg", "ps", "eps", "tif", "tiff",
                 "jpg", "jpeg", "pgf", "raw", "rgba"]

# (mod name, tag suffix, metric slug, display label, colour)
CHANNEL_DEFS = [
    ("m6A", "_m6A", "m6a", "Hia5-m6A", "#2b6cb0"),
    ("5mC", "_5mC", "5mc", "5mC", "#d97706"),
    ("5hmC", "_5hmC", "5hmc", "5hmC", "#2f855a"),
    ("5mC+5hmC", "_5mC_5hmC", "5mc_5hmc", "5mC+5hmC", "#7c3aed"),
]

TE_CLASSES = ["LINE", "SINE", "LTR", "DNA", "Unknown"]
SAT_CLASSES = ["otherSat", "majorSat", "SST1", "GSAT", "alphaSat", "TAR1"]
TELOCEN_CLASSES = ["subtelomere", "cen_flank", "cen_core"]
COL_LINE = "#9aa1a9"
SEED = 20261213


def load_tsv(path: str) -> List[Dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fnum(row: Dict[str, str], key: str) -> Optional[float]:
    v = row.get(key, "")
    if v in ("", "NA", None):
        return None
    return float(v)


def discover_channels(indir: str):
    chans = []
    for mod, tag, slug, label, colour in CHANNEL_DEFS:
        files = {
            "cs": os.path.join(indir, f"class_summary{tag}.tsv"),
            "fam": os.path.join(indir, f"te_family_quant{tag}.tsv"),
            "win": os.path.join(indir, f"random_windows{tag}.tsv"),
        }
        if all(os.path.exists(p) for p in files.values()):
            chans.append(dict(mod=mod, tag=tag, slug=slug, label=label,
                              colour=colour, files=files))
    if not chans:
        raise SystemExit(
            "No repeatome channel tables found in " + indir +
            " (need class_summary_<tag>.tsv, te_family_quant_<tag>.tsv, "
            "random_windows_<tag>.tsv for at least one mod channel)")
    return chans


def sample_prefixes(header_keys: Sequence[str]) -> List[str]:
    prefixes = []
    for col in header_keys:
        if "." in col:
            p = col.split(".", 1)[0]
            if p not in prefixes:
                prefixes.append(p)
    return prefixes


def resolve_groups(indir: str, win_table: List[Dict[str, str]],
                   groups_arg: Optional[str]):
    groups = None
    if groups_arg:
        try:
            groups = json.loads(groups_arg)
        except json.JSONDecodeError:
            groups = None
    if isinstance(groups, dict) and len(groups) >= 2:
        labels = list(groups)
        ctrl, exp = labels[0], labels[1]
        return ctrl, exp, list(groups[ctrl]), list(groups[exp])
    prefixes = sample_prefixes(list(win_table[0].keys()))
    if len(prefixes) < 2:
        raise SystemExit("Cannot determine two comparison groups from table headers")
    ctrl, exp = prefixes[0], prefixes[1]
    return ctrl, exp, [ctrl], [exp]


def cs_lookup(cs_rows: List[Dict[str, str]], unit_type: str,
              klass: str, metric: str) -> Optional[Dict[str, str]]:
    hits = [r for r in cs_rows if r["unit_type"] == unit_type
            and r["class"] == klass and r["metric"] == metric]
    if len(hits) == 1:
        return hits[0]
    return None


def build_rows(chans: List[dict], tables: dict, ctrl: str, exp: str):
    """Assemble panel-A rows from the class_summary tables present in all channels."""
    specs: List[Tuple[str, str, str, Tuple[str, str]]] = [
        ("Random 5 kb windows", "genome-wide control", "unit",
         ("random_window", "random_window")),
    ]
    for c in TE_CLASSES:
        specs.append((c, "TE classes (pooled)", "te_class", ("te_class", c)))
    for k in SAT_CLASSES:
        specs.append((k, "satellite arrays", "unit", ("sat_array", k)))
    for k in TELOCEN_CLASSES:
        specs.append((k, "telomere / centromere regions", "unit",
                      ("telocen_region", k)))

    rows = []  # list of (label, group, values {color_key: (val, ncomp)})
    for label, group, kind, ref in specs:
        vals = {}
        ok = True
        for ch in chans:
            cs = tables[ch["mod"]]["cs"]
            r = cs_lookup(cs, ref[0], ref[1], f"{ch['slug']}_per_mb")
            if r is None:
                ok = False
                break
            if kind == "te_class":
                v = fnum(r, "pooled_log2fc")
                ncomp = None
            else:
                v = fnum(r, "log2fc_comparable")
                ncomp = int(r["n_units_comparable"])
            if v is None:
                ok = False
                break
            vals[ch["mod"]] = (v, ncomp)
        if ok:
            rows.append((label, group, vals))
    if not rows:
        raise SystemExit("No panel-A row has comparable values in any channel")
    return rows


def build_panel_b(chans: List[dict], tables: dict):
    class_order = TE_CLASSES
    fam_pts = {ch["mod"]: [] for ch in chans}
    for ch in chans:
        for r in tables[ch["mod"]]["fam"]:
            if r["class_id"] not in class_order or r["verdict"] != "comparable":
                continue
            p = fnum(r, f"rate_ratio_p_{ch['slug']}")
            if p is None or p >= 0.05:
                continue
            fam_pts[ch["mod"]].append(dict(
                klass=r["class_id"], val=fnum(r, f"log2fc_{ch['slug']}"),
                fam=r["family_id"], n=int(r["n_elements"])))
    return class_order, fam_pts


def build_panel_c(chans: List[dict], tables: dict, ctrl: str, exp: str,
                  ctrl_samples: List[str], exp_samples: List[str]):
    win_fc = {}
    for ch in chans:
        slug = ch["slug"]
        fc = []
        for r in tables[ch["mod"]]["win"]:
            if r["verdict"] != "comparable":
                continue
            cv = [fnum(r, f"{s}.{slug}_per_mb") for s in ctrl_samples]
            ev = [fnum(r, f"{s}.{slug}_per_mb") for s in exp_samples]
            cv = [x for x in cv if x is not None]
            ev = [x for x in ev if x is not None]
            if not cv or not ev:
                continue
            c = sum(cv) / len(cv)
            e = sum(ev) / len(ev)
            if c > 0 and e > 0:
                fc.append(math.log2(e / c))
        win_fc[ch["mod"]] = fc
    return win_fc


def draw(chans: List[dict], rows: List[tuple], class_order, fam_pts,
         win_fc, ctrl: str, exp: str, dpi: int, out_prefix: str,
         formats: Sequence[str]) -> None:
    nch = len(chans)
    offsets = {}
    for i, ch in enumerate(chans):
        offsets[ch["mod"]] = ((nch - 1) / 2.0 - i) * 0.30 if nch > 1 else 0.0
    colours = {ch["mod"]: ch["colour"] for ch in chans}
    labels = {ch["mod"]: ch["label"] for ch in chans}

    nA = len(rows)
    yposA = np.arange(nA)[::-1]

    allvals = [v for _l, _g, vals in rows for v, _n in vals.values()]
    span = max(allvals) - min(allvals)
    pad = max(0.05, 0.08 * span)
    XLIM_A = (min(-0.05, min(allvals) - pad), max(0.05, max(allvals) + pad))

    nB = len(class_order)
    fvals = [q["val"] for ch in chans for q in fam_pts[ch["mod"]]] or [0.0]
    fpad = max(0.1, 0.10 * (max(fvals) - min(fvals)))
    XLIM_B = (min(fvals) - fpad, max(fvals) + fpad)

    bin_w = 0.075
    allfc = [v for ch in chans for v in win_fc[ch["mod"]]] or [-1.0, 1.0]
    lo_bin = math.floor(min(allfc) / bin_w) * bin_w
    hi_bin = math.ceil(max(allfc) / bin_w) * bin_w
    bins = np.arange(lo_bin, hi_bin + 1e-9, bin_w)
    XLIM_C = (lo_bin - bin_w, hi_bin + bin_w)

    plt.rcParams.update({"font.size": 9.5, "axes.linewidth": 0.8,
                         "xtick.major.width": 0.8, "ytick.major.width": 0.8})
    FIG_W, FIG_H = 13.5, 9.70
    fig = plt.figure(figsize=(FIG_W, FIG_H), dpi=dpi)

    h_bot = 2.40 / FIG_H
    y_bot = 0.85 / FIG_H
    y_a = y_bot + h_bot + 1.25 / FIG_H
    h_a = min(4.40 / FIG_H, 0.93 - y_a,
              max(3.2 / FIG_H, (0.30 * nA + 1.4) / FIG_H))

    axA = fig.add_axes([0.235, y_a, 0.750, h_a])
    axB = fig.add_axes([0.065, y_bot, 0.385, h_bot])
    axC = fig.add_axes([0.535, y_bot, 0.435, h_bot])

    for ax, letter in ((axA, "A"), (axB, "B"), (axC, "C")):
        ax.text(0.0, 1.03, letter, transform=ax.transAxes, fontweight="bold",
                fontsize=13, va="bottom", ha="left")

    # ---- Panel A -----------------------------------------------------------
    for ch in chans:
        for y, (_label, _group, vals) in zip(yposA, rows):
            v = vals[ch["mod"]][0]
            yy = y + offsets[ch["mod"]]
            axA.plot([v], [yy], marker="o", ms=6.3, color=colours[ch["mod"]],
                     markeredgecolor="none", zorder=5)
    axA.axvline(0, color=COL_LINE, lw=0.9, zorder=1)
    axA.set_yticks(yposA)
    axA.set_yticklabels([r[0] for r in rows])
    axA.set_ylim(-0.85, nA - 0.15)
    axA.set_xlim(*XLIM_A)
    step_a = 0.1 if (XLIM_A[1] - XLIM_A[0]) <= 0.9 else 0.2
    axA.xaxis.set_major_locator(mticker.MultipleLocator(step_a))
    axA.set_xlabel(f"log2({exp} / {ctrl}), marks per aligned Mb",
                   fontweight="normal", labelpad=16)
    axA.spines[["top", "right"]].set_visible(False)

    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    tick_xmin = min(t.get_window_extent(rend).x0 for t in axA.get_yticklabels())
    x_frac = (tick_xmin - 14) / (FIG_W * fig.dpi)
    group_wrap = {"telomere / centromere regions": "telomere / centromere\nregions"}
    groups = []
    for i, (_label, group, _vals) in enumerate(rows):
        if not groups or groups[-1][0] != group:
            groups.append((group, []))
        groups[-1][1].append(yposA[i])
    for gname, ys in groups:
        yc = np.mean([(axA.transData.transform((0, y))[1] - axA.bbox.y0)
                      / axA.bbox.height for y in ys])
        fig.text(x_frac,
                 axA.bbox.y0 / (FIG_H * fig.dpi)
                 + yc * axA.bbox.height / (FIG_H * fig.dpi),
                 group_wrap.get(gname, gname), ha="right", va="center",
                 fontsize=9, color="#444444", linespacing=1.15)

    # ---- Panel B -----------------------------------------------------------
    rng = np.random.default_rng(SEED)
    for ch in chans:
        for i, k in enumerate(class_order):
            ybase = nB - 1 - i
            pts = [q for q in fam_pts[ch["mod"]] if q["klass"] == k]
            jitter = rng.uniform(-0.06, 0.06, len(pts))
            for q, jt in zip(pts, jitter):
                axB.plot([q["val"]], [ybase + offsets[ch["mod"]] + jt],
                         marker="o", ms=4.6, color=colours[ch["mod"]],
                         markeredgecolor="none", alpha=0.85, zorder=5)
    axB.axvline(0, color=COL_LINE, lw=0.9, zorder=1)
    axB.set_yticks(range(nB))
    axB.set_yticklabels(class_order[::-1])
    axB.set_ylim(-0.75, nB - 0.25)
    axB.set_xlim(*XLIM_B)
    axB.xaxis.set_major_locator(mticker.MultipleLocator(0.5))
    axB.set_xlabel(f"log2({exp} / {ctrl}) pooled per family, marks per aligned Mb",
                   fontweight="normal", labelpad=16)
    axB.spines[["top", "right"]].set_visible(False)

    # ---- Panel C -----------------------------------------------------------
    for ch in chans:
        axC.hist(win_fc[ch["mod"]], bins=bins, histtype="step", lw=1.8,
                 color=colours[ch["mod"]])
    axC.axvline(0, color=COL_LINE, lw=0.9, zorder=1)
    axC.set_xlim(*XLIM_C)
    axC.xaxis.set_major_locator(mticker.MultipleLocator(0.5))
    axC.set_xlabel(f"log2({exp} / {ctrl}) per 5 kb window, marks per aligned Mb",
                   fontweight="normal", labelpad=16)
    axC.set_ylabel("windows", fontweight="normal", labelpad=6)
    axC.spines[["top", "right"]].set_visible(False)

    # ---- legends -----------------------------------------------------------
    h_top = [plt.Line2D([], [], marker="o", ms=6.3, color=colours[ch["mod"]],
                        ls="none", markeredgecolor="none") for ch in chans]
    l_top = [labels[ch["mod"]] for ch in chans]
    fig.legend(h_top, l_top, loc="center", bbox_to_anchor=(0.60, 0.972),
               ncol=min(4, nch), fontsize=9.2, frameon=False,
               columnspacing=2.0, handletextpad=0.6)

    h_c = [plt.Line2D([], [], color=colours[ch["mod"]], lw=1.8) for ch in chans]
    l_c = [labels[ch["mod"]] for ch in chans]
    axC.legend(h_c, l_c, loc="upper right", fontsize=8.8, frameon=True,
               framealpha=1.0, edgecolor="#c7ccd1", borderpad=0.6)

    fig.canvas.draw()
    for ax in (axA, axB, axC):
        for t in ax.texts:
            if t.get_text():
                b = t.get_window_extent(fig.canvas.get_renderer())
                if b.y1 > FIG_H * fig.dpi:
                    raise RuntimeError(f"panel label {t.get_text()!r} clipped")

    saved = []
    for fmt in formats:
        path = f"{out_prefix}.{fmt}"
        fig.savefig(path, dpi=dpi)
        saved.append(path)
    plt.close(fig)
    return saved


def parse_formats(values: Optional[List[str]]) -> List[str]:
    fmts = values or ["png"]
    bad = [f for f in fmts if f not in VALID_FORMATS]
    if bad:
        raise SystemExit(
            "Invalid image format(s): " + ", ".join(bad) + ". Valid: "
            + ", ".join(VALID_FORMATS))
    # keep order, drop duplicates
    return list(dict.fromkeys(fmts))


def parse_args(argv: Optional[Sequence[str]] = None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--indir", required=True,
                   help="repeatome output directory with the tagged tables")
    p.add_argument("--outdir", default=None,
                   help="output directory (default: --indir)")
    p.add_argument("--groups", default=None,
                   help='JSON {label: [sample, ...]}; first label = control, second = experimental')
    p.add_argument("-f", "--format", action="append", dest="formats",
                   metavar="FMT", choices=VALID_FORMATS,
                   help="image format, repeatable (default: png)")
    p.add_argument("--dpi", type=int, default=300, help="bitmap dpi (default: 300)")
    p.add_argument("--log", default=None, help="log file path")
    return p.parse_args(argv)


def setup_logger(log_file: Optional[str]):
    logger = logging.getLogger("plot_repeatome_mod_channels")
    logger.setLevel(logging.INFO)
    logger.propagate = False
    logger.handlers.clear()
    fmt = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")
    if log_file:
        handler = logging.FileHandler(log_file)
    else:
        handler = logging.StreamHandler()
    handler.setFormatter(fmt)
    logger.addHandler(handler)
    return logger


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    formats = parse_formats(args.formats)
    logger = setup_logger(args.log)
    outdir = args.outdir or args.indir
    os.makedirs(outdir, exist_ok=True)

    chans = discover_channels(args.indir)
    logger.info("channels: " + ", ".join(c["mod"] for c in chans))
    tables = {c["mod"]: {
        "cs": load_tsv(c["files"]["cs"]),
        "fam": load_tsv(c["files"]["fam"]),
        "win": load_tsv(c["files"]["win"]),
    } for c in chans}

    ctrl, exp, ctrl_samples, exp_samples = resolve_groups(
        args.indir, tables[chans[0]["mod"]]["win"], args.groups)
    logger.info(f"groups: control={ctrl} {ctrl_samples}, experimental={exp} {exp_samples}")

    rows = build_rows(chans, tables, ctrl, exp)
    class_order, fam_pts = build_panel_b(chans, tables)
    win_fc = build_panel_c(chans, tables, ctrl, exp, ctrl_samples, exp_samples)

    out_prefix = os.path.join(outdir, "fig_repeatome_mod_channels")
    saved = draw(chans, rows, class_order, fam_pts, win_fc, ctrl, exp,
                 args.dpi, out_prefix, formats)

    logger.info(f"panel A rows: {len(rows)}")
    for i, (label, _group, vals) in enumerate(rows):
        logger.info("  A %-22s %s", label,
                    ", ".join(f"{m}={v[0]:.4f}" for m, v in vals.items()))
    logger.info("panel B families: " + ", ".join(
        f"{m}={len(fam_pts[m])}" for m in fam_pts))
    logger.info("panel C windows: " + ", ".join(
        f"{m}={len(win_fc[m])}" for m in win_fc))
    for path in saved:
        logger.info(f"saved {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
