#!/usr/bin/env python3
"""Cross-cell NES overview: one gene set across the cell types of a contrast.

Read-only: NES / GSEA padj come from <unit>/GSEA/gsea.csv, ORA k/K/padj from
the unit's six go-kegg.r tables (<unit>/go_up.csv, go_down.csv, kegg_up.csv,
kegg_down.csv, gset_up.csv, gset_down.csv) via ora_source (verbatim, padj=1
padding); enrichment is never recomputed.  The data TSV is written first
(every discovered unit, including rows the row gate keeps out of the figure),
then the figure is rendered.

Figure: top title = gene set name; left cell names (y axis, row order =
gsea_NES descending); two ORA padj heat strips hugging the y axis (each cell
prints its padj); right NES lollipop (colour = direction, fill = GSEA padj);
bottom shared 5-entry legend.  Nothing else.

Usage:
    python cross_cell_overview.py \
        --contrast-dir <.../gene/<tissue>/<contrast>> \
        --gsea-tables <...>/<cell>/GSEA/gsea.csv [...] \
        --ora-tables <...>/<cell>/go_up.csv <...>/<cell>/go_down.csv [...] \
        --set KEGG_CELLULAR_SENESCENCE -o <outdir> --dpi 300 -f png

The unit list is the two declared file lists (no directory scan); the unit
name of each table is parsed from its path. --contrast-dir is only used to
validate that every declared table lives under it.

"""
import argparse
import logging
import os
import sys
import typing as _t

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

from discover_cross_cell import decide_product, read_gsea_sets  # noqa: E402
import ora_source  # noqa: E402

RED = "#C44E52"       # positive NES / ORA up significant
BLUE = "#4C72B0"      # negative NES / ORA down significant
GRAY = "#8C8C8C"      # legend dots
LIGHT = "#D0D0D0"     # non-significant heat cell
TXT_MUTED = "#5C5C5C" # non-significant in-cell padj
DARK = "#333333"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "axes.edgecolor": DARK,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.spines.left": True,
    "axes.spines.bottom": True,
    "axes.axisbelow": True,
    "xtick.color": DARK,
    "ytick.color": DARK,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "text.color": "#1A1A1A",
    "legend.frameon": False,
    "legend.borderaxespad": 0.4,
})

TSV_NAME = "cross_cell_NES_overview.tsv"
FIG_STEM = "cross_cell_NES_overview"
TSV_COLUMNS = [
    "cell_type", "gsea_NES", "gsea_pval", "gsea_padj", "gsea_size",
    "direction", "significant_padj05", "ora_up_k", "ora_up_K", "ora_up_padj",
    "ora_down_k", "ora_down_K", "ora_down_padj", "drawn", "note",
]


def fmt_nes(x: float) -> str:
    return f"{float(x):.2f}"


def fmt_padj(p: float) -> str:
    """Two significant digits scientific below 0.01, else three decimals."""
    p = float(p)
    if p <= 0.0:
        return "0.000"
    if p < 0.01:
        mant, exp = f"{p:.1e}".split("e")
        return f"{mant}e{int(exp)}"
    return f"{p:.3f}"


def parse_args(argv: _t.List[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contrast-dir", default="",
                        help="contrast directory every declared table must "
                             "live under (path validation / error context)")
    parser.add_argument("--gsea-tables", nargs="+", default=[],
                        metavar="GSEA_CSV",
                        help="declared GSEA tables, one per unit: "
                             "<unit>/<cell_type>/GSEA/gsea.csv")
    parser.add_argument("--ora-tables", nargs="+", default=[],
                        metavar="ORA_TSV",
                        help="declared ORA tables, six per unit: "
                             "<unit>/<cell_type>/go_up.csv, go_down.csv, "
                             "kegg_up.csv, kegg_down.csv, gset_up.csv, "
                             "gset_down.csv")
    parser.add_argument("--set", required=True, dest="set_name")
    parser.add_argument("-o", "--out", required=True)
    parser.add_argument("-f", "--format", action="append", dest="formats")
    parser.add_argument("--dpi", type=int, default=300)
    parser.add_argument("--sig", type=float, default=0.05,
                        help="padj significance gate")
    parser.add_argument("--row-gate", default="ora_sig",
                        choices=["ora_sig", "all"],
                        help="ora_sig = draw only cells with a significant "
                             "ORA side; all = draw every unit")
    parser.add_argument("-l", "--log", default="")
    return parser.parse_args(argv)


def _logger(name: str, log_path: str) -> logging.Logger:
    if log_path:
        os.makedirs(os.path.dirname(os.path.abspath(log_path)), exist_ok=True)
    logger = logging.getLogger(name)
    if not logger.handlers:
        handler = logging.StreamHandler(sys.stdout)
        handler.setFormatter(logging.Formatter(
            "%(asctime)s | %(levelname)s | %(name)s | %(message)s"))
        logger.addHandler(handler)
    logger.setLevel(logging.INFO)
    return logger


ORA_STEMS = {"go_up": "up", "kegg_up": "up", "gset_up": "up",
             "go_down": "down", "kegg_down": "down", "gset_down": "down"}


def _unit_cell(path: str, kind: str) -> str:
    """Cell-type token of a declared table path (parsed, never scanned)."""
    parts = os.path.normpath(path).split(os.sep)
    if kind == "gsea":                       # <cell_type>/GSEA/gsea.csv
        if len(parts) < 3 or parts[-2] != "GSEA" or parts[-1] != "gsea.csv":
            raise ValueError(f"not a GSEA table path: {path}")
        return parts[-3]
    # <cell_type>/go_up.csv ... gset_down.csv (six tables per unit)
    stem = parts[-1].rsplit(".", 1)[0] if parts else ""
    if len(parts) < 2 or stem not in ORA_STEMS:
        raise ValueError(f"not an ORA table path: {path}")
    return parts[-2]


def _index_tables(paths: _t.List[str], kind: str) -> _t.Dict[str, _t.Any]:
    """unit name -> abspath (gsea) or {direction: [abspath]} (ora)."""
    table: _t.Dict[str, _t.Any] = {}
    for path in paths:
        cell = _unit_cell(path, kind)
        if kind == "gsea":
            if cell in table:
                raise ValueError(f"duplicate gsea table for unit {cell}: "
                                 f"{path} (already {table[cell]})")
            table[cell] = os.path.abspath(path)
            continue
        stem = os.path.basename(path).rsplit(".", 1)[0]
        slots = table.setdefault(cell, {"up": [], "down": []})
        direction = ORA_STEMS[stem]
        abspath = os.path.abspath(path)
        if abspath in slots[direction]:
            raise ValueError(f"duplicate ORA table {stem} for unit {cell}: "
                             f"{path}")
        slots[direction].append(abspath)
    return table


def collect(gsea_tables: _t.List[str], ora_tables: _t.List[str],
            set_name: str, contrast_dir: str, logger: logging.Logger
            ) -> pd.DataFrame:
    """One row per unit of the two declared file lists (no directory scan).

    The rule declares every consumed file in input:; this function only
    parses unit names out of those paths and reads them.
    """
    # NB: keep these maps off the names the row loop rebinds (gsea/ora are
    # also pandas frames read per unit below).
    gsea_map = _index_tables(gsea_tables, "gsea")
    ora_map = _index_tables(ora_tables, "ora")
    if not gsea_map and not ora_map:
        raise ValueError("no declared GSEA/ORA table")
    # ora is allowed to cover fewer units than gsea (a unit with no declared
    # ORA tables carries the "missing ORA tables" note); the reverse would
    # read an undeclared GSEA unit.
    only_ora = sorted(set(ora_map) - set(gsea_map))
    if only_ora:
        raise ValueError(
            f"--ora-tables declare units with no --gsea-tables entry: "
            f"{', '.join(only_ora)}")
    if contrast_dir:
        base = os.path.abspath(contrast_dir)
        if not os.path.isdir(base):
            raise FileNotFoundError(f"--contrast-dir not found: {contrast_dir}")
        ora_paths = [p for slots in ora_map.values()
                     for paths in slots.values() for p in paths]
        for path in list(gsea_map.values()) + ora_paths:
            if os.path.commonpath([base, path]) != base:
                raise ValueError(
                    f"declared table outside --contrast-dir "
                    f"{contrast_dir}: {path}")
    rows = []
    for name in sorted(set(gsea_map) | set(ora_map)):
        gsea_path = gsea_map.get(name)
        ora_entry = ora_map.get(name) or {}
        has_gsea = bool(gsea_path) and os.path.isfile(gsea_path)
        ora_files = ora_entry.get("up", []) + ora_entry.get("down", [])
        has_ora = any(os.path.isfile(p) for p in ora_files)
        if not (has_gsea or has_ora):
            logger.warning(f"{name}: neither GSEA/gsea.csv nor the six ORA "
                           f"tables on disk, skipped")
            continue
        notes = []
        if not has_gsea:
            notes.append("missing GSEA/gsea.csv")
        if not has_ora:
            notes.append("missing ORA tables (go_up/go_down/kegg_up/kegg_down/gset_up/gset_down)")
        row = dict.fromkeys(TSV_COLUMNS)
        row["cell_type"] = name
        row["gsea_NES"] = row["gsea_pval"] = row["gsea_padj"] = np.nan
        row["gsea_size"] = np.nan
        row["ora_up_k"] = row["ora_up_K"] = np.nan
        row["ora_up_padj"] = np.nan
        row["ora_down_k"] = row["ora_down_K"] = np.nan
        row["ora_down_padj"] = np.nan
        if has_gsea:
            gsea = pd.read_csv(gsea_path)
            hit = gsea[gsea["pathway"].map(norm_set) == norm_set(set_name)]
            if hit.empty:
                notes.append("set absent from gsea.csv")
                logger.warning(f"{name}: set {set_name} not in {gsea_path}")
            else:
                r = hit.iloc[0]
                row["gsea_NES"] = float(r["NES"])
                row["gsea_pval"] = float(r["pval"])
                row["gsea_padj"] = float(r["padj"])
                row["gsea_size"] = int(r["size"])
        if has_ora:
            unit_dir = os.path.dirname(ora_files[0])
            pair = ora_source.ora_stats(
                unit_dir + "/go_kegg_sets.gmt",
                gsea_path if has_gsea else "", ora_entry.get("up", []),
                ora_entry.get("down", []), set_name)
            for side in ("up", "down"):
                row[f"ora_{side}_k"] = float(pair[side]["k"])
                row[f"ora_{side}_K"] = float(pair[side]["K"])
                row[f"ora_{side}_padj"] = float(pair[side]["padj"])
        row["note"] = "; ".join(notes)
        if notes:
            logger.warning(f"{name}: skipped fields -> {row['note']}")
        rows.append(row)
    if not rows:
        where = f"under {contrast_dir}" if contrast_dir else "in the declared tables"
        raise ValueError(f"no unit with GSEA/gsea.csv or ORA tables {where}")
    df = pd.DataFrame(rows, columns=TSV_COLUMNS)
    nes = df["gsea_NES"].astype(float)
    df["direction"] = np.where(nes.isna(), "",
                               np.where(nes > 0, "positive", "negative"))
    gp = df["gsea_padj"].astype(float)
    df["significant_padj05"] = np.where(gp.isna(), 0, (gp < 0.05).astype(int))
    df = df.sort_values("gsea_NES", ascending=False,
                        kind="mergesort", na_position="last").reset_index(
                            drop=True)
    where = f" under {contrast_dir}" if contrast_dir else ""
    logger.info(f"units discovered={len(df)}{where} "
                f"(order = gsea_NES descending, from declared tables)")
    return df


def gate(df: pd.DataFrame, row_gate: str, sig: float) -> pd.Series:
    if row_gate == "all":
        return pd.Series(True, index=df.index)
    up = df["ora_up_padj"].astype(float)
    dn = df["ora_down_padj"].astype(float)
    return (up < sig) | (dn < sig)


def text_inventory(fig) -> _t.List[_t.Tuple[str, _t.Any]]:
    items = []
    for t in fig.texts:
        if t.get_visible() and t.get_text().strip():
            items.append(("fig.text", t))
    for leg in getattr(fig, "legends", []):
        for t in leg.get_texts():
            if t.get_visible() and t.get_text().strip():
                items.append(("legend", t))
    for ax in fig.axes:
        for t in ax.texts:
            if t.get_visible() and t.get_text().strip():
                items.append(("ax.text", t))
        for getter, kind in ((ax.get_xticklabels, "xtick"),
                             (ax.get_yticklabels, "ytick")):
            for t in getter():
                if t.get_visible() and t.get_text().strip():
                    items.append((kind, t))
        for axis, kind in ((ax.xaxis, "xlabel"), (ax.yaxis, "ylabel")):
            t = axis.label
            if t.get_visible() and t.get_text().strip():
                items.append((kind, t))
        leg = ax.get_legend()
        if leg is not None:
            for t in leg.get_texts():
                items.append(("legend", t))
    return items


def check_text_overlaps(fig, tag: str) -> _t.List[str]:
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    boxes = []
    for kind, t in text_inventory(fig):
        b = t.get_window_extent(renderer=renderer)
        boxes.append((f"{kind}:{t.get_text()[:46]}", b))
    warns = []
    n_ov = 0
    min_clear = float("inf")
    clears = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            (n1, b1), (n2, b2) = boxes[i], boxes[j]
            ox = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
            oy = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)
            if ox > 0.5 and oy > 0.5:
                n_ov += 1
                warns.append(f"{tag} TEXT_OVERLAP [{n1}] x [{n2}] "
                             f"ox={ox:.1f}px oy={oy:.1f}px")
            else:
                clear = max(-ox, 0.0) + max(-oy, 0.0)
                clears.append((clear, n1, n2))
                min_clear = min(min_clear, clear)
    fb = fig.bbox
    n_out = 0
    for name, b in boxes:
        if (b.x0 < -0.5 or b.y0 < -0.5
                or b.x1 > fb.x1 + 0.5 or b.y1 > fb.y1 + 0.5):
            n_out += 1
            warns.append(f"{tag} OUT_OF_CANVAS [{name}] "
                         f"bbox=({b.x0:.0f},{b.y0:.0f},{b.x1:.0f},{b.y1:.0f}) "
                         f"fig=({fb.x1:.0f}x{fb.y1:.0f})")
    for clear, n1, n2 in sorted(clears)[:3]:
        print(f"[CHECK {tag}] tightest: {clear:.1f}px between [{n1}] "
              f"and [{n2}]")
    print(f"[CHECK {tag}] texts={len(boxes)} "
          f"pairs={len(boxes) * (len(boxes) - 1) // 2} "
          f"overlaps={n_ov} out_of_canvas={n_out} (whitelist=empty) "
          f"min_text_clearance={min_clear:.1f}px")
    return warns


def draw(df: pd.DataFrame, drawn: pd.Series, args: argparse.Namespace,
         out_paths: _t.List[str], logger: logging.Logger) -> _t.List[str]:
    sub = df[drawn].reset_index(drop=True)
    n = len(sub)
    warns = []
    fig = plt.figure(figsize=(13, max(3.8, 2.9 + 0.5 * n)), dpi=args.dpi)
    rend = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height

    def text_px(s: str, fs: int = 8) -> float:
        t = fig.text(0, 0, s, fontsize=fs)
        w = t.get_window_extent(renderer=rend).width
        t.remove()
        return w

    def text_box(s: str, fs: float, x: float, y: float, *,
                 ha: str = "center", va: str = "center"):
        t = fig.text(x, y, s, fontsize=fs, ha=ha, va=va)
        b = t.get_window_extent(renderer=rend)
        t.remove()
        return b

    def place_title(header_boxes, top_default: float) -> float:
        """Official set name centered at the top, never truncated.

        The legacy single-line spot (y=0.976) is kept whenever its ink
        box clears the column headers and the canvas edges -- that keeps
        every short-name figure pixel-identical to earlier deliveries.
        Names too wide for it wrap to <= 2 lines below the canvas top and
        the axes top follows the title down, so the title can never reach
        the header row.
        """
        name = str(args.set_name)
        probe = text_box(name, 11, 0.5, 0.976)

        def collides(a, b) -> bool:
            # same predicate as check_text_overlaps (0.5 px tolerance)
            ox = min(a.x1, b.x1) - max(a.x0, b.x0)
            oy = min(a.y1, b.y1) - max(a.y0, b.y0)
            return ox > 0.5 and oy > 0.5

        out = (probe.x0 < -0.5 or probe.y0 < -0.5
               or probe.x1 > W + 0.5 or probe.y1 > H + 0.5)
        fits = not out and not any(collides(probe, hb) for hb in header_boxes)
        if fits:
            fig.text(0.5, 0.976, name, ha="center", va="center", fontsize=11)
            return top_default
        max_w = 0.92 * W
        for fs in (11, 10.5, 10, 9.5, 9, 8.5):
            lines, cur = [], ""
            for word in name.split(" "):
                cand = word if not cur else f"{cur} {word}"
                if text_box(cand, fs, 0, 0).width <= max_w:
                    cur = cand
                else:
                    if cur:
                        lines.append(cur)
                    cur = word
            if cur:
                lines.append(cur)
            if len(lines) <= 2:
                break
        else:
            raise RuntimeError(f"set name does not fit two lines: {name}")
        t = fig.text(0.5, (H - 12.0) / H, "\n".join(lines), ha="center",
                     va="top", fontsize=fs, linespacing=1.2)
        b = t.get_window_extent(renderer=rend)
        hh = max((hb.height for hb in header_boxes), default=0.0)
        new_top = (b.y0 - 11.0 - hh) / H
        if new_top <= 0.55:
            raise RuntimeError(f"title band leaves no row area: {name}")
        print(f"[{FIG_STEM}] title wrapped to {len(lines)} lines (fs={fs}), "
              f"axes top {top_default:.3f} -> {new_top:.3f}")
        return new_top

    if n == 0:
        place_title([], 0.930)
        logger.warning(
            f"row gate '{args.row_gate}' kept 0 of {len(df)} units: the "
            f"figure carries the title and the legend only (TSV still has "
            f"{len(df)} rows)")
        _legend(fig)
        warns += check_text_overlaps(fig, FIG_STEM)
        for path in out_paths:
            fig.savefig(path, dpi=args.dpi)
        plt.close(fig)
        print(f"[CHECK {FIG_STEM}] n_rows=0 axis=none covered=True "
              f"rows aligned=True (empty row area)")
        return warns

    cells = sub["cell_type"].tolist()
    nes = sub["gsea_NES"].to_numpy(float)
    # NaN NES = the unit's gsea.csv never tested the set: the row keeps its
    # ORA strips and simply carries no lollipop (missing values are never
    # drawn), so axis range and the coverage check use finite values only.
    finite = nes[np.isfinite(nes)]
    dmin = float(finite.min()) if finite.size else float("nan")
    dmax = float(finite.max()) if finite.size else float("nan")
    up_p = sub["ora_up_padj"].to_numpy(float)
    dn_p = sub["ora_down_padj"].to_numpy(float)
    gp = sub["gsea_padj"].to_numpy(float)

    all_pads = list(up_p) + list(dn_p)
    padj_w = [text_px(f"padj = {fmt_padj(x)}") for x in all_pads] \
        or [text_px("padj = 0.000")]
    strip_px = max(padj_w) + 24.0
    gap_px = 30.0
    left_px = (max(text_px(c) for c in cells)
               + (3.0 + 6.0) * args.dpi / 72.0 + 10.0)
    left, strip_w, gap = left_px / W, strip_px / W, gap_px / W
    x_up = left
    x_dn = x_up + strip_w + gap
    x_nes = x_dn + strip_w + gap
    right, top = 0.985, 0.930
    bottom = args.dpi / H          # 1 in: NES ticks + xlabel + legend row
    if x_nes >= right - 0.25:
        raise RuntimeError(f"NES panel too narrow (x0={x_nes:.3f})")
    print(f"[{FIG_STEM}-layout] canvas={W:.0f}x{H:.0f}px "
          f"names_max={left_px - (3.0 + 6.0) * args.dpi / 72.0 - 10.0:.0f}px "
          f"strip={strip_px:.0f}px gap={gap_px:.0f}px "
          f"columns: names<={left:.3f} up={x_up:.3f} down={x_dn:.3f} "
          f"NES={x_nes:.3f}..{right:.3f}")

    # Column headers sit just above the strips (mirrors draw_strip's
    # ax.text placement); the title must clear their ink boxes.
    header_boxes = [
        text_box("ORA up padj", 8, x_up + strip_w / 2.0,
                 (top * H + 7.0) / H, va="bottom"),
        text_box("ORA down padj", 8, x_dn + strip_w / 2.0,
                 (top * H + 7.0) / H, va="bottom"),
    ]
    top = place_title(header_boxes, top)

    ax_up = fig.add_axes([x_up, bottom, strip_w, top - bottom])
    ax_dn = fig.add_axes([x_dn, bottom, strip_w, top - bottom])
    ax_nes = fig.add_axes([x_nes, bottom, right - x_nes, top - bottom])
    panel_axes = [ax_up, ax_dn, ax_nes]
    for ax in panel_axes:
        ax.set_ylim(n - 0.5, -0.5)
        ax.tick_params(axis="x", length=3, width=0.8)
        ax.tick_params(axis="y", length=3, width=0.8)

    ax_up.set_yticks(np.arange(n))
    ax_up.set_yticklabels(cells, fontsize=8)
    ax_up.tick_params(axis="y", length=3, pad=6)

    def draw_strip(ax, pads, colour, header, yaxis: bool) -> None:
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(n - 0.5, -0.5)
        ax.set_xticks([])
        if not yaxis:
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)
        fig.canvas.draw()
        ab = ax.get_window_extent(renderer=rend)
        dx = 0.5 / ab.width
        dy = 0.5 * n / ab.height
        for i, pv in enumerate(pads):
            sig = float(pv) < args.sig
            ax.add_patch(Rectangle((dx, i - 0.5 + dy), 1.0 - 2.0 * dx,
                                   1.0 - 2.0 * dy,
                                   facecolor=(colour if sig else LIGHT),
                                   edgecolor="none", zorder=2))
            if sig:
                ax.text(0.5, i, f"padj = {fmt_padj(pv)}", ha="center",
                        va="center", fontsize=8, color="white", zorder=5)
            else:
                ax.text(0.5, i, f"padj = {fmt_padj(pv)}\nns", ha="center",
                        va="center", fontsize=8, color=TXT_MUTED, zorder=5)
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(n - 0.5, -0.5)
        ax.text(0.5, 1.0 + 7.0 / ab.height, header, transform=ax.transAxes,
                ha="center", va="bottom", fontsize=8, zorder=5)

    draw_strip(ax_up, up_p, RED, "ORA up padj", yaxis=True)
    draw_strip(ax_dn, dn_p, BLUE, "ORA down padj", yaxis=False)

    ax_nes.axvline(0.0, color="0.35", lw=0.9, zorder=1)
    for i, v in enumerate(nes):
        col = RED if v > 0 else BLUE
        ax_nes.plot([0.0, v], [i, i], color=col, lw=1.6, zorder=2,
                    solid_capstyle="round")
        ax_nes.plot([v], [i], marker="o", ms=8, ls="none",
                    mfc=(col if gp[i] < args.sig else "white"), mec=col,
                    mew=1.2, zorder=3)
    xlim = [-1.15, 1.85]
    if finite.size and dmin < xlim[0]:
        xlim[0] = float(np.floor(dmin)) - 0.15
    if finite.size and dmax > xlim[1]:
        xlim[1] = float(np.ceil(dmax)) + 0.15
    ax_nes.set_xlim(*xlim)
    ax_nes.set_xticks([t for t in range(int(np.floor(xlim[0])),
                                        int(np.ceil(xlim[1])) + 1)
                       if xlim[0] <= t <= xlim[1]])
    ax_nes.set_yticks([])
    ax_nes.set_xlabel("NES (positive = up in middle age)", labelpad=6,
                      fontweight="normal", fontsize=9)

    _legend(fig)

    fig.canvas.draw()
    lim = ax_nes.get_xlim()
    ok = bool(finite.size == 0 or (dmin >= lim[0] and dmax <= lim[1]))
    print(f"[CHECK {FIG_STEM}] panel=NES data=({dmin:.4f},"
          f"{dmax:.4f}) axis=({lim[0]:.4f},{lim[1]:.4f}) covered={ok}")
    if not ok:
        warns.append(f"{FIG_STEM} PANEL_RANGE NES data outside axis")
    boxes = [ax.get_window_extent(renderer=rend) for ax in panel_axes]
    aligned = all(abs(b.y0 - boxes[0].y0) < 0.5
                  and abs(b.y1 - boxes[0].y1) < 0.5 for b in boxes)
    print(f"[CHECK {FIG_STEM}] strips/panel rows aligned={aligned} "
          f"(y=({boxes[0].y0:.1f},{boxes[0].y1:.1f})px for all 3 columns)")
    if not aligned:
        warns.append(f"{FIG_STEM} ROW_ALIGNMENT heatmap strips and NES "
                     "panel differ")

    warns += check_text_overlaps(fig, FIG_STEM)
    for path in out_paths:
        fig.savefig(path, dpi=args.dpi)
    plt.close(fig)
    n_sig = int((up_p < args.sig).sum() + (dn_p < args.sig).sum())
    print(f"[{FIG_STEM}] rows={n}/{len(df)} gate={args.row_gate} "
          f"sig={args.sig} | grey_cells={2 * n - n_sig} "
          f"ns_labels={2 * n - n_sig} | lollipops={n} "
          f"(filled=GSEA padj<{args.sig}, hollow=n.s.) | legend=5 entries "
          f"| title={args.set_name}")
    return warns


def _legend(fig) -> None:
    handles = [
        Rectangle((0, 0), 1, 1, facecolor=RED, edgecolor="none"),
        Rectangle((0, 0), 1, 1, facecolor=BLUE, edgecolor="none"),
        Rectangle((0, 0), 1, 1, facecolor=LIGHT, edgecolor="none"),
        Line2D([0], [0], marker="o", ms=7, ls="none", mfc=GRAY, mec=GRAY),
        Line2D([0], [0], marker="o", ms=7, ls="none", mfc="white", mec=GRAY,
               mew=1.2),
    ]
    labels = ["ORA up padj < 0.05 (padj shown)",
              "ORA down padj < 0.05 (padj shown)",
              "ORA padj >= 0.05 (ns, padj shown)",
              "GSEA padj < 0.05",
              "GSEA padj >= 0.05"]
    fig.legend(handles, labels, loc="lower center", ncol=5, frameon=False,
               fontsize=8, handlelength=1.3, columnspacing=1.6,
               handletextpad=0.6, bbox_to_anchor=(0.5, 0.008))


def _num(value: _t.Any, fmt: _t.Callable[[float], str]) -> str:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return ""
    return "" if v != v else fmt(v)          # NaN -> blank cell


_ID_SUFFIX = __import__("re").compile(r" \((?:GO:[0-9]+|[a-z]{3}[0-9]+|gset(?::[0-9]+)?)\)$")


def norm_set(name):
    """Comparison key that ignores the per-unit '(ID)' collision suffix."""
    return _ID_SUFFIX.sub("", str(name))

def _resolve_set(token_or_name: str, gsea_tables) -> str:
    """Accept the .smk's path token as well as the official set name.

    Candidates come from EVERY unit's gsea.csv (pathway column), not just
    the first unit: the first unit's gsea.csv may simply not test this set
    (absent from its GMT), and a first-table-only scan then resolves
    nothing, ``collect`` matches no row, and the panel comes out empty
    while the run still exits 0.  The ORA tables' Description column is a
    different naming space (raw annotation names) and must not join the
    candidate pool.
    """
    import csv as _csv
    candidates = []
    for path in (gsea_tables or []):
        try:
            with open(path, newline="") as fh:
                for row in _csv.DictReader(fh):
                    name = row.get("pathway")
                    if name and name not in candidates:
                        candidates.append(name)
        except OSError:
            pass
    if token_or_name in candidates:
        return token_or_name
    tok = str(token_or_name).replace(" ", "_").replace("/", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "")
    hits = [c for c in candidates
            if str(c).replace(" ", "_").replace("/", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "") == tok]
    if len(hits) == 1:
        return hits[0]
    import re as _re
    tok = _re.sub(r"[ _]\((?:GO:[0-9]+|[a-z]{3}[0-9]+)\)$", "",
                  str(token_or_name))
    hits = [c for c in candidates
            if _re.sub(r"[ _]\((?:GO:[0-9]+|[a-z]{3}[0-9]+)\)$", "",
                       str(c)).replace(" ", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "") == tok.replace(" ", "_").replace(",", "_").replace(chr(39), "").replace(chr(34), "")]
    return hits[0] if len(hits) == 1 else token_or_name


def main(argv: _t.Optional[_t.List[str]] = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    formats = args.formats or ["png"]
    logger = _logger("cross_cell_overview", args.log)
    os.makedirs(args.out, exist_ok=True)

    args.set_name = _resolve_set(args.set_name, args.gsea_tables)
    df = collect(args.gsea_tables, args.ora_tables, args.set_name,
                 args.contrast_dir, logger)
    drawn = gate(df, args.row_gate, args.sig)
    n_tested = int(df["gsea_NES"].astype(float).notna().sum())
    product, reason = decide_product(n_tested, int(drawn.sum()))
    if product != "figure":
        raise ValueError(
            f"cross-cell panel refused: {reason} "
            f"(n_tested={n_tested}, n_drawn={int(drawn.sum())}, "
            f"row_gate={args.row_gate}, sig={args.sig}); the index decides "
            f"product ownership -- rebuild cross_cell_index.tsv so this "
            f"combination is skipped instead of scheduled")
    df["drawn"] = drawn.to_numpy(bool)
    df = df[TSV_COLUMNS]
    tsv_path = os.path.join(args.out, TSV_NAME)
    df.to_csv(tsv_path, sep="\t", index=False)
    print(f"[DATA] {TSV_NAME}: rows={len(df)} drawn={int(drawn.sum())} "
          f"gate={args.row_gate} sig={args.sig}")

    out_paths = [os.path.join(args.out, f"{FIG_STEM}.{fmt}")
                 for fmt in formats]
    warns = draw(df, df["drawn"].to_numpy(bool), args, out_paths, logger)
    print(f"[{FIG_STEM}] outputs: {TSV_NAME}, "
          + ", ".join(os.path.basename(p) for p in out_paths))
    print("=== SELF-CHECK SUMMARY ===")
    print(f"overlap/out-of-canvas warnings = {len(warns)} "
          f"(whitelist is empty; target = 0)")
    for w in warns:
        print("  " + w)
    return 1 if warns else 0


if __name__ == "__main__":
    sys.exit(main())
