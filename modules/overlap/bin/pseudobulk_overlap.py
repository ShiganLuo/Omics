#!/usr/bin/env python3
"""Overlap of differential units across pseudobulk DEG comparisons (Venn + tables).

Reads one pseudobulk DEG table per contrast (``--deg-inputs``: JSON dict of
contrast label -> table path, the config-native shape), keeps the rows that
pass the presence criteria (``pval_adj < --padj`` AND
``|log2FC| >= --lfc``), aggregates them into counting units (``--unit`` with
``--aggregate any_cell_type`` = a unit counts when >= 1 of its cell-type rows
passes), decomposes the resulting sets into mutually exclusive Venn regions and
writes, under ``--outdir``:

  overlap_counts.tsv   region sizes, 2-set shared regions split into
                       same-direction / opposite-direction
  region_members.tsv   one row per region x unit (unit, family, per-set median
                       log2FC, same/opposite); ``#`` header carries the criteria
  venn.<fmt>           one figure per --format; drawn for 2-4 sets, tables only
                       for >= 5 sets

log2FC = log2(experimental/control); the sign is never flipped.
Feature universe: for ``--unit te_subfamily`` rows must be TE rows, selected by
the TE name-prefix classification (extendable with ``--te-prefix`` /
``--family-map``); ``--unit gene`` keeps every row and only warns when the table
looks mixed. TE vs gene tables are produced pre-split by the pipeline
(``deg_pseudobulk_te/`` vs ``deg_pseudobulk_gene/``).

Usage:
    python pseudobulk_overlap.py --analysis aging_shared \\
        --outdir out/aging_shared --padj 0.05 --lfc 1.0 --unit te_subfamily \\
        --aggregate any_cell_type --dpi 300 --format png \\
        --deg-inputs '{"age_effect.youth_vs_middle": "/path/A.csv",
                       "ovariectomy.intact_vs_ovx": "/path/B.csv"}'

    # family-level units need an explicit unit -> family map:
    python pseudobulk_overlap.py ... --unit te_family \\
        --family-map subfamily_to_family.json

Every render runs a structural self-check (text overlap probe, bounds probe,
list-block vs shape intersection, row spacing, figure count vs table row
count); a failed check aborts before the figure is saved.
"""
from __future__ import annotations

import argparse
import itertools
import json
import logging
import math
import os
import re
import sys
import textwrap
from collections import deque
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse
from matplotlib.text import Text
from matplotlib.path import Path

# setup_logger / PlotFormat copied verbatim from src/common/util/LogUtil.py
from typing import Literal, TextIO

PlotFormat = Literal["png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                     "jpeg", "pgf", "raw", "rgba"]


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


# Same single-source table as src/common/util/LogUtil.py::PlotFormat /
# modules/DESeq2/bin/te_subfamily_bar.py::VALID_FORMATS (module scripts are
# self-contained, so the tuple is copied here).
PlotFormat = str
VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")

# TE name prefixes (case-sensitive). Source: the leading name runs observed in
# the pipeline's scTE pseudobulk DEG tables plus the RepeatMasker class/family
# prefixes used by modules/sv/README.md 4.1 家族归类(前缀规则). Extend with
# --te-prefix for other nomenclatures; a table where nothing matches fails
# fast instead of silently treating gene rows as TE units.
# Presentation-only defaults (appearance, not analysis口径).
FIGSIZE = (16.0, 9.0)
PALETTE = ("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b",
           "#e377c2", "#7f7f7f")
LIST_X = 0.505
# base_figure's axes rect (left, bottom, width, height) as a w/h ratio in
# display space; set_equal_limits keeps the Venn data aspect at or above it so
# the aspect adjustment only ever shrinks the axes box.
BOX_ASPECT = (0.43 * FIGSIZE[0]) / (0.80 * FIGSIZE[1])
FS_HEADER = 12.5
FS_COUNT = 11.0
FS_TE = 10.5
LINE_FACTOR = 1.38
BLOCK_GAP_PT = 16.0
TE_WRAP = 95
HEADER_WRAP = 70
LABEL_WRAP = 14
TOP_N = 8
LIST_ALL_MAX = 20
MAX_DRAWN_REGIONS = 8

# Classic four-ellipse Venn layout (four ellipses rotated 45 degrees apart with
# offset centres) — searched so that (a) all 15 regions exist, (b) every set's
# exclusive region is a SINGLE lobe, and (c) the four lobes sit 90 degrees apart.
FOUR_CANDIDATES = [(1.2, 0.66, 0.25, 45.0, True)]

logger = setup_logger("pseudobulk_overlap", stream=sys.stdout)


class CheckFailure(Exception):
    """Structural self-check failed; the figure must not be delivered."""


# ------------------------------------------------------------------ CLI -----
def _get_logger(log_file: Optional[str] = None) -> logging.Logger:
    """Reconfigure the module logger; mkdir for --log at the call site."""
    if log_file:
        parent = os.path.dirname(os.path.abspath(log_file))
        os.makedirs(parent, exist_ok=True)
        return setup_logger("pseudobulk_overlap", log_file=log_file,
                            stream=sys.stdout)
    return setup_logger("pseudobulk_overlap", stream=sys.stdout)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse the CLI contract consumed by pseudobulk_overlap.smk."""
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-a", "--analysis", required=True,
                   help="analysis name (design overlap key); used in log lines "
                        "and table headers")
    p.add_argument("-o", "--outdir", required=True,
                   help="output directory for overlap_counts.tsv, "
                        "region_members.tsv and venn.<fmt>")
    p.add_argument("-p", "--padj", type=float, required=True,
                   help="presence FDR threshold on the DESeq2 padj column, "
                        "strict < (e.g. 0.05; read from "
                        "Params.pseudobulk_overlap.pseudobulk_overlap_run"
                        ".padj_cut)")
    p.add_argument("-l", "--lfc", type=float, required=True,
                   help="presence effect-size threshold on |log2FC|, >= "
                        "(e.g. 1.0; config key ...pseudobulk_overlap_run"
                        ".lfc_cut)")
    p.add_argument("-u", "--unit", required=True,
                   choices=["te_subfamily", "te_family", "gene"],
                   help="counting unit (config key ...pseudobulk_overlap_run"
                        ".unit); te_family additionally needs --family-map")
    p.add_argument("-g", "--aggregate", required=True,
                   choices=["any_cell_type"],
                   help="presence aggregation across cell types; any_cell_type "
                        "= >=1 passing cell-type row (config key ..."
                        "pseudobulk_overlap_run.aggregate)")
    p.add_argument("-d", "--dpi", type=int, required=True,
                   help="figure dpi for raster formats (e.g. 300; config key "
                        "...pseudobulk_overlap_run.dpi)")
    p.add_argument("-s", "--deg-inputs", dest="deg_inputs", required=True,
                   metavar="JSON",
                   help="JSON dict of contrast label -> pseudobulk DEG table "
                        "path (config key deg_inputs, passed verbatim)")
    p.add_argument("-f", "--format", action="append", dest="formats",
                   metavar="FMT", required=True,
                   help=f"figure format, repeatable (config key ..."
                        f"pseudobulk_overlap_run.formats); valid: "
                        f"{', '.join(VALID_FORMATS)}")
    p.add_argument("-m", "--family-map", dest="family_map", metavar="PATH",
                   default=None,
                   help="unit -> family map (JSON object, or TSV/CSV with a "
                        "header row: unit<tab>family); required for "
                        "--unit te_family")
    p.add_argument("-t", "--te-prefix", action="append", dest="te_prefixes",
                   metavar="PREFIX", default=None,
                   help="explicit TE name prefix (repeatable); row filtering "
                        "uses only explicit sources (this flag / --family-map) — "
                        "with neither, every row of the table is a unit")
    p.add_argument("-L", "--log", dest="log", metavar="PATH", default=None,
                   help="optional log file (default: log to stdout only)")
    args = p.parse_args(argv)

    formats = list(dict.fromkeys(args.formats))
    bad = [f for f in formats if f not in VALID_FORMATS]
    if bad:
        p.error(f"invalid --format value(s): {', '.join(bad)}; "
                f"valid formats: {', '.join(VALID_FORMATS)}")
    args.formats = formats
    if args.padj <= 0 or args.padj > 1:
        p.error(f"--padj must be in (0, 1], got {args.padj}")
    if args.lfc < 0:
        p.error(f"--lfc must be >= 0, got {args.lfc}")
    if args.dpi <= 0:
        p.error(f"--dpi must be > 0, got {args.dpi}")
    return args


def parse_deg_inputs(raw: str) -> List[Tuple[str, str]]:
    """Parse --deg-inputs (JSON dict label -> table path) into ordered pairs.

    The JSON dict is the config-native shape of ``deg_inputs``; it is passed
    through without a bespoke serialization format.
    """
    try:
        data = json.loads(raw)
    except ValueError as exc:
        raise SystemExit(
            f"--deg-inputs must be a JSON object of label -> table path "
            f"(the deg_inputs config dict, json.dumps-ed): {exc}")
    if not isinstance(data, dict) or not data:
        raise SystemExit("--deg-inputs must be a non-empty JSON object of "
                         "label -> table path")
    specs: List[Tuple[str, str]] = []
    for label, path in data.items():
        if not isinstance(path, str) or not path.strip():
            raise SystemExit(f"--deg-inputs[{label!r}] must be a table path "
                             f"string, got {path!r}")
        specs.append((str(label), path))
    if len(specs) < 2:
        raise SystemExit(f"at least 2 entries are required in --deg-inputs, "
                         f"got {len(specs)} (an overlap needs >= 2 contrasts)")
    return specs


# ----------------------------------------------------------------- data -----
def load_family_map(path: Optional[str]) -> Dict[str, str]:
    """Load a unit -> family map from JSON or a headered two-column table."""
    if not path:
        return {}
    if not os.path.isfile(path):
        raise SystemExit(f"--family-map not found: {path}")
    if path.endswith(".json"):
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
        if not isinstance(data, dict):
            raise SystemExit(f"--family-map JSON must be an object unit -> family: {path}")
        return {str(k): str(v) for k, v in data.items()}
    df = pd.read_csv(path, sep=None, engine="python")
    if df.shape[1] < 2:
        raise SystemExit(f"--family-map table needs >= 2 columns "
                         f"(unit, family): {path}")
    out = {str(u): str(f) for u, f in zip(df.iloc[:, 0], df.iloc[:, 1])
           if not pd.isna(u) and not pd.isna(f)}
    if not out:
        raise SystemExit(f"--family-map is empty: {path}")
    return out


def load_deg_tables(specs: Sequence[Tuple[str, str]]) -> Dict[str, pd.DataFrame]:
    """Read one pseudobulk DEG table per set and restrict it to its comparison."""
    required = ("gene", "cell_type", "comparison", "baseMean", "log2FC",
                "pval", "pval_adj")
    tables: Dict[str, pd.DataFrame] = {}
    for label, path in specs:
        if not os.path.isfile(path):
            raise SystemExit(
                f"DEG table for set {label!r} not found: {path} "
                f"(fill deg_inputs in the config)")
        df = pd.read_csv(path)
        missing = [c for c in required if c not in df.columns]
        if missing:
            raise SystemExit(
                f"set {label!r}: {path} lacks column(s) {missing}; expected the "
                f"all_pseudobulk_DEG.csv layout {list(required)}")
        tables[label] = _restrict_to_comparison(df, label, path)
    return tables


def _restrict_to_comparison(df: pd.DataFrame, label: str, path: str) -> pd.DataFrame:
    """Keep the rows whose comparison column equals the set label."""
    values = [str(v) for v in pd.unique(df["comparison"].dropna())]
    if label in values:
        return df[df["comparison"] == label]
    if len(values) == 1:
        logger.warning(
            "set %r: label not found in the comparison column of %s; using the "
            "table's only comparison %r", label, path, values[0])
        return df
    raise SystemExit(
        f"set {label!r}: the comparison column of {path} holds {len(values)} "
        f"values and none equals the label; e.g. {values[:5]} — point "
        f"deg_inputs at a table whose comparison column carries the derived "
        f"contrast string")


def _assign_units(df: pd.DataFrame, label: str, unit: str,
                  te_prefixes: Tuple[str, ...],
                  family_map: Dict[str, str]) -> pd.DataFrame:
    """Attach the ``_unit`` column and enforce the row universe for `unit`."""
    if unit == "te_family":
        mapped = df["gene"].map(family_map)
        keep = mapped.notna()
        if (~keep).any():
            unknown = sorted({str(v) for v in df.loc[~keep, "gene"]})
            logger.warning(
                "set %r: dropped %d row(s) absent from --family-map "
                "(unit=te_family): %s%s", label, int((~keep).sum()),
                unknown[:10], " ..." if len(unknown) > 10 else "")
        out = df[keep].copy()
        out["_unit"] = mapped[keep].astype(str)
        return out

    explicit = bool(te_prefixes) or bool(family_map)
    is_te = df["gene"].astype(str).map(
        lambda n: n.startswith(te_prefixes) or n in family_map)
    if unit == "te_subfamily":
        if not explicit:
            out = df.copy()
            out["_unit"] = out["gene"].astype(str)
            return out
        if not bool(is_te.any()):
            raise SystemExit(
                f"unit={unit}: no row of set {label!r} matches the TE name "
                f"prefixes — the table looks like a gene table; point "
                f"deg_inputs at deg_pseudobulk_te/..., use --unit gene, or "
                f"extend the classification with --te-prefix / --family-map")
        if bool((~is_te).any()):
            dropped = sorted({str(v) for v in df.loc[~is_te, "gene"]})
            logger.warning(
                "set %r: dropped %d non-TE row(s) for unit=%s: %s%s", label,
                int((~is_te).sum()), unit, dropped[:10],
                " ..." if len(dropped) > 10 else "")
        df = df[is_te]
    elif explicit and bool(is_te.any()):
        logger.warning(
            "set %r: %d row(s) look TE-prefixed but are kept for unit=gene; "
            "point deg_inputs at deg_pseudobulk_gene/... for a clean gene "
            "table", label, int(is_te.sum()))
    out = df.copy()
    out["_unit"] = out["gene"].astype(str)
    return out


def collect_presence_sets(tables: Dict[str, pd.DataFrame], labels: Sequence[str],
                          args: argparse.Namespace,
                          family_map: Dict[str, str]
                          ) -> Tuple[Dict[str, set], Dict[str, Dict[str, float]],
                                     Dict[str, str]]:
    """Build the presence set and per-unit median log2FC for every contrast.

    presence: a row passes when pval_adj < --padj AND |log2FC| >= --lfc;
    aggregate any_cell_type: a unit belongs to the set when >= 1 of its rows
    passes. Returns (sets, medians, families).
    """
    te_prefixes = tuple(args.te_prefixes or ())
    sets: Dict[str, set] = {}
    med: Dict[str, Dict[str, float]] = {}
    for label in labels:
        df = tables[label]
        passing = df[df["pval_adj"].notna()
                     & (df["pval_adj"] < args.padj)
                     & (df["log2FC"].abs() >= args.lfc)]
        if passing.empty:
            logger.warning("set %r: no row passes padj <%s & |log2FC| >= %s",
                           label, args.padj, args.lfc)
            sets[label] = set()
            med[label] = {}
            continue
        passing = _assign_units(passing, label, args.unit, te_prefixes, family_map)
        sets[label] = set(passing["_unit"])
        med[label] = passing.groupby("_unit")["log2FC"].median().to_dict()
    union = set().union(*sets.values()) if sets else set()
    if not union:
        raise SystemExit(
            f"no unit passes the presence criteria in any set "
            f"(padj < {args.padj}, |log2FC| >= {args.lfc}); check --padj/--lfc "
            f"and the deg_inputs tables")
    if args.unit == "te_family":
        families = {u: u for u in union}
    elif args.unit == "te_subfamily":
        families = {u: family_map.get(u, "") for u in union}
    else:
        families = {u: "" for u in union}
    logger.info("presence: %d unit(s) across %d set(s) [%s, padj<%s, "
                "|log2FC|>=%s, %s]", len(union), len(labels), args.unit,
                args.padj, args.lfc, args.aggregate)
    return sets, med, families


# -------------------------------------------------------------- regions -----
def _region_name(combo: Sequence[str], n: int) -> str:
    """Human-readable region name from the set labels it spans."""
    if len(combo) == 1:
        return f"{combo[0]} only"
    if len(combo) == n and n > 2:
        return f"Shared by all {n} comparisons"
    return "Shared: " + " and ".join(combo)


def build_regions(sets: Dict[str, set], labels: Sequence[str]) -> List[Dict[str, Any]]:
    """Decompose the sets into mutually exclusive regions.

    Region = units inside exactly `combo` and outside every other set. Two-set
    analyses keep all three regions (figure order: only A, only B, shared);
    larger analyses drop empty regions and order by size (figure order).
    """
    n = len(labels)
    regions: List[Dict[str, Any]] = []
    for r in range(1, n + 1):
        for combo in itertools.combinations(labels, r):
            inter = set.intersection(*[sets[c] for c in combo])
            others = [c for c in labels if c not in combo]
            if others:
                inter = inter - set.union(*[sets[c] for c in others])
            if not inter and n != 2:
                continue
            regions.append(dict(
                key="&".join(combo), name=_region_name(combo, n),
                members=inter, comps=list(combo),
                direction=(combo[0], combo[1]) if r == 2 else None))
    if n >= 3:
        regions.sort(key=lambda d: (-len(d["members"]), d["name"]))
    return regions


def region_records(members: set, comps: Sequence[str],
                   med: Dict[str, Dict[str, float]],
                   direction: Optional[Tuple[str, str]]) -> List[Tuple[str, float, str]]:
    """Region rows ordered by max |median log2FC| over the involved sets (desc).

    The direction flag compares the signs of the two set medians for 2-set
    regions; blank when the region is not a two-set shared region.
    """
    rows: List[Tuple[str, float, str]] = []
    for unit_name in members:
        vals = [abs(med[c][unit_name]) for c in comps if unit_name in med[c]]
        peak = max(vals) if vals else 0.0
        flag = ""
        if direction is not None:
            a, b = direction
            sa = np.sign(med[a][unit_name])
            sb = np.sign(med[b][unit_name])
            flag = "same-direction" if sa == sb else "opposite-direction"
        rows.append((unit_name, peak, flag))
    rows.sort(key=lambda r: (-r[1], r[0]))
    return rows


def prepare_regions(sets: Dict[str, set], med: Dict[str, Dict[str, float]],
                    labels: Sequence[str]) -> List[Dict[str, Any]]:
    """Build regions and attach their sorted member rows."""
    regions = build_regions(sets, labels)
    for reg in regions:
        reg["rows"] = region_records(reg["members"], reg["comps"], med,
                                      reg["direction"])
    return regions


# -------------------------------------------------------------- writers -----
def _criteria_comments(labels: Sequence[str], args: argparse.Namespace) -> List[str]:
    """Header lines documenting the statistics for both TSVs."""
    return [
        f"# pseudobulk_overlap analysis: {args.analysis}",
        f"# sets ({len(labels)}): " + ", ".join(labels),
        "# presence = DEG row with pval_adj < "
        f"{args.padj} AND |log2FC| >= {args.lfc} "
        "(columns of the pseudobulk DEG table);",
        "# aggregate = any_cell_type: a unit is a set member when >= 1 of its "
        "cell-type rows passes presence;",
        f"# unit = {args.unit}; log2FC = log2(experimental/control), sign "
        "never flipped;",
        "# region = unit belongs to exactly the listed sets and to no other "
        "set of this analysis;",
        "# direction = sign of the median log2FC over the set's passing rows; "
        "same-direction /",
        "#   opposite-direction compares the two medians of a 2-set shared "
        "region (blank elsewhere);",
        "# med_lfc_<set> = median log2FC over that set's passing rows (blank "
        "when the unit is absent);",
        "# row order = figure order (regions, then members by max |med_lfc| "
        "descending).",
    ]


def write_counts(path: str, regions: Sequence[Dict[str, Any]],
                 labels: Sequence[str], args: argparse.Namespace) -> None:
    """Write overlap_counts.tsv: region sizes with the 2-set direction split."""
    lines = _criteria_comments(labels, args)
    lines.append("region\tn_sets\tn_members\tsame_direction\topposite_direction")
    for reg in regions:
        rows = reg["rows"]
        if reg["direction"] is not None:
            same = sum(1 for _, _, f in rows if f == "same-direction")
            opposite = sum(1 for _, _, f in rows if f == "opposite-direction")
        else:
            same = opposite = ""
        lines.append("\t".join([
            reg["name"], str(len(reg["comps"])), str(len(reg["members"])),
            str(same), str(opposite)]))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


def write_members(path: str, regions: Sequence[Dict[str, Any]],
                  med: Dict[str, Dict[str, float]],
                  families: Dict[str, str], labels: Sequence[str],
                  args: argparse.Namespace) -> int:
    """Write region_members.tsv (one row per region x unit); returns row count."""
    lines = _criteria_comments(labels, args)
    header = ["region", "n_sets", "unit", "family"]
    header += [f"med_lfc_{label}" for label in labels]
    header.append("direction")
    lines.append("\t".join(header))
    total = 0
    for reg in regions:
        for unit_name, _peak, flag in reg["rows"]:
            vals = [f"{med[label][unit_name]:.4f}" if unit_name in med[label] else ""
                    for label in labels]
            lines.append("\t".join(
                [reg["name"], str(len(reg["comps"])), unit_name,
                 families.get(unit_name, "")] + vals + [flag]))
            total += 1
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return total


# ------------------------------------------------------------- geometry -----
def _lens_area(d: float, r_a: float, r_b: float) -> float:
    """Area of the lens where two circles (radii r_a, r_b, distance d) overlap."""
    if d >= r_a + r_b:
        return 0.0
    if d <= abs(r_a - r_b):
        return math.pi * min(r_a, r_b) ** 2
    t1 = r_a * r_a * math.acos((d * d + r_a * r_a - r_b * r_b) / (2 * d * r_a))
    t2 = r_b * r_b * math.acos((d * d + r_b * r_b - r_a * r_a) / (2 * d * r_b))
    t3 = 0.5 * math.sqrt((-d + r_a + r_b) * (d + r_a - r_b)
                         * (d - r_a + r_b) * (d + r_a + r_b))
    return t1 + t2 - t3


def venn2_circles(n_a: int, n_b: int, n_ab: int) -> Tuple[Circle, Circle]:
    """Two circles whose exclusive/lens areas follow the three region sizes."""
    area_a, area_b = n_a + n_ab, n_b + n_ab
    scale = max(area_a, area_b, 1)
    r_a = math.sqrt(max(area_a, 0.04 * scale) / math.pi)
    r_b = math.sqrt(max(area_b, 0.04 * scale) / math.pi)
    if n_ab <= 0:
        d = r_a + r_b
    else:
        lo, hi = abs(r_a - r_b) + 1e-9, r_a + r_b - 1e-9
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if _lens_area(mid, r_a, r_b) > n_ab:
                lo = mid
            else:
                hi = mid
        d = 0.5 * (lo + hi)
    return Circle((0.0, 0.0), r_a), Circle((d, 0.0), r_b)


def venn2_points(circles: Sequence[Circle]) -> Tuple[Any, Any, Any, Any]:
    """Anchor points (data coords) for the three regions of a 2-circle Venn."""
    (c0, r0), (c1, r1) = (circles[0].center, circles[0].radius), \
                         (circles[1].center, circles[1].radius)
    c0, c1 = np.array(c0), np.array(c1)
    u = _unit(c0, c1)
    d = float(np.hypot(*(c1 - c0)))
    lo, hi = max(0.0, r1 - d), r0
    s0 = 0.5 * (lo + hi) if hi > lo else 0.6 * r0
    p_a = c0 - u * s0
    lo, hi = max(0.0, r0 - d), r1
    s1 = 0.5 * (lo + hi) if hi > lo else 0.6 * r1
    p_b = c1 + u * s1
    p_ab = 0.5 * (c0 + c1)
    return p_a, p_b, p_ab, (c0, c1, r0, r1)


def _unit(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    d = np.array([q[0] - p[0], q[1] - p[1]])
    return d / np.hypot(*d)


def inside(p: np.ndarray, c: np.ndarray, r: float, eps: float = 0.0) -> bool:
    return bool(np.hypot(p[0] - c[0], p[1] - c[1]) <= r - eps)


def probe_venn2_points(pts: Sequence[np.ndarray],
                       geom: Tuple[np.ndarray, np.ndarray, float, float]) -> bool:
    """Region-landing check: each anchor sits in its own region of the Venn."""
    c0, c1, r0, r1 = geom
    p_a, p_b, p_ab = pts
    ok = inside(p_a, c0, r0, 0.05 * r0) and not inside(p_a, c1, r1, -0.05 * r1)
    ok &= inside(p_b, c1, r1, 0.05 * r1) and not inside(p_b, c0, r0, -0.05 * r0)
    ok &= inside(p_ab, c0, r0, 0.02 * r0) and inside(p_ab, c1, r1, 0.02 * r1)
    return bool(ok)


def ellipse_params(cfg: Sequence[float]) -> List[Dict[str, Any]]:
    """Four rotated ellipse descriptors from a (a, b, d, base, radial) tuple."""
    a, b, d, base, radial = cfg
    out = []
    for i in range(4):
        phi = math.radians(base + 90.0 * i)
        ctr = (d * math.cos(phi), d * math.sin(phi))
        rot = base + 90.0 * i + (0.0 if radial else 90.0)
        out.append(dict(a=a, b=b, ctr=ctr, rot=rot))
    return out


def venn3_params(side: float = 1.2) -> List[Dict[str, Any]]:
    """Three equal circles on an equilateral triangle (centroid at origin)."""
    r = 1.0
    radius = side / math.sqrt(3.0)
    out = []
    for i in range(3):
        phi = math.radians(90.0 + 120.0 * i)
        out.append(dict(a=r, b=r,
                        ctr=(radius * math.cos(phi), radius * math.sin(phi)),
                        rot=0.0))
    return out


def classify_grid(params: Sequence[Dict[str, Any]], n: int = 900,
                  extent: float = 2.0) -> Tuple[np.ndarray, List[np.ndarray],
                                                Tuple[np.ndarray, np.ndarray]]:
    """Rasterize the shapes: per-cell bitmask code plus the per-shape masks."""
    xs = np.linspace(-extent, extent, n)
    ys = np.linspace(-extent, extent, n)
    X, Y = np.meshgrid(xs, ys)
    code = np.zeros(X.shape, dtype=int)
    masks = []
    for i, p in enumerate(params):
        t = math.radians(p["rot"])
        xr = (X - p["ctr"][0]) * math.cos(t) + (Y - p["ctr"][1]) * math.sin(t)
        yr = -(X - p["ctr"][0]) * math.sin(t) + (Y - p["ctr"][1]) * math.cos(t)
        m = (xr / p["a"]) ** 2 + (yr / p["b"]) ** 2 <= 1.0
        masks.append(m)
        code += m.astype(int) * (1 << i)
    return code, masks, (xs, ys)


def count_components(mask: np.ndarray) -> int:
    """Number of 4-connected True components (pure numpy/python)."""
    labels = np.zeros(mask.shape, dtype=np.int32)
    height, width = mask.shape
    n = 0
    for y0, x0 in zip(*np.where(mask)):
        if labels[y0, x0]:
            continue
        n += 1
        labels[y0, x0] = n
        queue = deque([(int(y0), int(x0))])
        while queue:
            y, x = queue.popleft()
            for ny, nx in ((y - 1, x), (y + 1, x), (y, x - 1), (y, x + 1)):
                if 0 <= ny < height and 0 <= nx < width and mask[ny, nx] \
                        and not labels[ny, nx]:
                    labels[ny, nx] = n
                    queue.append((ny, nx))
    return n


def pick_four_layout() -> Tuple[Sequence[float], List[Dict[str, Any]],
                                np.ndarray, List[np.ndarray],
                                Tuple[np.ndarray, np.ndarray]]:
    """First four-ellipse candidate satisfying the layout constraints."""
    for cfg in FOUR_CANDIDATES:
        params = ellipse_params(cfg)
        code, masks, grid = classify_grid(params, n=700, extent=1.8)
        present = set(np.unique(code)) - {0}
        if len(present) != 15:
            continue
        angs, ok = [], True
        for i in range(4):
            m = code == (1 << i)
            if count_components(m) != 1:
                ok = False
                break
            yy, xx = np.where(m)
            angs.append(math.degrees(math.atan2(grid[1][yy].mean(),
                                                grid[0][xx].mean())))
        if not ok:
            continue
        sep = min(abs((angs[i] - angs[j] + 180) % 360 - 180)
                  for i in range(4) for j in range(i + 1, 4))
        if sep < 60:
            continue
        return cfg, params, code, masks, grid
    raise CheckFailure("no 4-ellipse candidate satisfies the layout constraints")


def region_anchor(code: np.ndarray, grid: Tuple[np.ndarray, np.ndarray],
                  target_code: int) -> Optional[Tuple[float, float]]:
    """Pixel deep inside the region whose bitmask equals target_code.

    Repeatedly erodes the region until only its medial pixels survive, then
    takes the survivor closest to the survivor centroid — this keeps crescent /
    annular regions from anchoring on top of a neighbouring region.
    """
    m = code == target_code
    if int(m.sum()) == 0:
        return None
    mm = m.copy()
    while mm.sum() > 1:
        e = mm.copy()
        e[1:, :] &= mm[:-1, :]
        e[:-1, :] &= mm[1:, :]
        e[:, 1:] &= mm[:, :-1]
        e[:, :-1] &= mm[:, 1:]
        if not e.any():
            break
        mm = e
    ys, xs = np.where(mm)
    cx, cy = xs.mean(), ys.mean()
    i = int(np.argmin((xs - cx) ** 2 + (ys - cy) ** 2))
    return float(grid[0][xs[i]]), float(grid[1][ys[i]])


def _min_filter1d(values: np.ndarray, k: int) -> np.ndarray:
    """Sliding-window minimum of width k (deque, O(len))."""
    k = max(1, int(k))
    out = np.empty(len(values) - k + 1, dtype=values.dtype)
    dq: deque = deque()
    for i, v in enumerate(values):
        while dq and dq[-1][1] >= v:
            dq.pop()
        dq.append((i, v))
        if dq[0][0] <= i - k:
            dq.popleft()
        if i >= k - 1:
            out[i - k + 1] = dq[0][1]
    return out


def box_erode(mask: np.ndarray, h: int, w: int) -> np.ndarray:
    """True where an h x w box fits entirely inside the mask (top-left corner)."""
    h = max(1, int(h))
    w = max(1, int(w))
    m = mask.astype(np.uint8)
    if h > m.shape[0] or w > m.shape[1]:
        return np.zeros((max(1, m.shape[0] - h + 1), max(1, m.shape[1] - w + 1)),
                        dtype=bool)
    rows = np.stack([_min_filter1d(m[i], w) for i in range(m.shape[0])])
    cols = np.stack([_min_filter1d(rows[:, j], h) for j in range(rows.shape[1])])
    return cols.T > 0


# ------------------------------------------------------------ rendering -----
def base_figure(dpi: int = 300) -> Tuple[Any, Any]:
    """Blank 16:9 canvas with the left Venn axes (aspect equal, no frame)."""
    fig = plt.figure(figsize=FIGSIZE, dpi=dpi)
    ax = fig.add_axes([0.03, 0.10, 0.43, 0.80])
    ax.set_axis_off()
    ax.set_aspect("equal")
    return fig, ax


def fig_text(fig: Any, x: float, y: float, s: str, **kw: Any) -> Text:
    return fig.text(x, y, s, **kw)


def wrap_label(s: str) -> str:
    """Wrap a set label on identifier boundaries, never mid-word.

    Design contrast strings (``age_effect.ovary_youth_vs_...``) are split after
    ``. _ - /`` and greedily packed to LABEL_WRAP; an over-long single token is
    hard-broken only as a last resort.
    """
    lines: List[str] = []
    for raw in s.split("\n"):
        tokens = re.split(r"(?<=[._/-])", raw)
        current = ""
        for token in tokens:
            if not current:
                current = token
            elif len(current) + len(token) <= LABEL_WRAP:
                current += token
            else:
                lines.append(current)
                current = token
        if current:
            lines.append(current)
    wrapped: List[str] = []
    for line in lines:
        if len(line) <= LABEL_WRAP:
            wrapped.append(line)
        else:
            wrapped.extend(textwrap.wrap(line, width=LABEL_WRAP,
                                         break_long_words=True) or [line])
    return "\n".join(wrapped)


def place_label(fig: Any, x: float, y: float, s: str, ha: str) -> Text:
    """Draw an outside set label and nudge it until it fits the canvas."""
    t = fig_text(fig, x, y, s, fontsize=11.5, ha=ha, va="top",
                 multialignment="center", color="black")
    r = fig.canvas.get_renderer()
    W, H = fig.bbox.width, fig.bbox.height
    for _ in range(30):
        b = t.get_window_extent(renderer=r)
        dx = dy = 0.0
        if b.x0 < 3:
            dx = 3 - b.x0
        elif b.x1 > W - 3:
            dx = (W - 3) - b.x1
        if b.y0 < 3:
            dy = 3 - b.y0
        elif b.y1 > H - 3:
            dy = (H - 3) - b.y1
        if dx == 0 and dy == 0:
            break
        x0, y0 = t.get_position()
        t.set_position((x0 + dx / W, y0 + dy / H))
    return t


def wrap_te_names(rows: Sequence[Tuple[str, float, str]]) -> List[str]:
    """Member listing: <= 20 units list every name, more give top 8 + '+N more'."""
    if len(rows) <= LIST_ALL_MAX:
        names = [n for n, _, _ in rows]
        return textwrap.wrap(", ".join(names), width=TE_WRAP) or [""]
    names = [n for n, _, _ in rows[:TOP_N]]
    lines = textwrap.wrap(", ".join(names), width=TE_WRAP) or [""]
    lines.append(f"+{len(rows) - TOP_N} more")
    return lines


def draw_list_block(fig: Any, y_pt: float, region: Dict[str, Any],
                    te_lines: Sequence[str]) -> Tuple[float, List[Text]]:
    """Draw one region block in the right column; returns the new y offset."""
    texts: List[Text] = []
    y_pt += BLOCK_GAP_PT
    for hline in textwrap.wrap(region["name"], width=HEADER_WRAP):
        t = fig_text(fig, LIST_X, 1 - y_pt / (FIGSIZE[1] * 72), hline,
                     fontsize=FS_HEADER, fontweight="bold", ha="left",
                     va="top", color="black")
        texts.append(t)
        y_pt += FS_HEADER * LINE_FACTOR
    count_line = f"n = {len(region['members'])}"
    if region["direction"] is not None:
        same = sum(1 for _, _, f in region["rows"] if f == "same-direction")
        opposite = sum(1 for _, _, f in region["rows"]
                       if f == "opposite-direction")
        count_line += f"   same-direction {same} / opposite-direction {opposite}"
    t = fig_text(fig, LIST_X, 1 - y_pt / (FIGSIZE[1] * 72), count_line,
                 fontsize=FS_COUNT, ha="left", va="top", color="#333333")
    texts.append(t)
    y_pt += FS_COUNT * LINE_FACTOR
    for line in te_lines:
        t = fig_text(fig, LIST_X, 1 - y_pt / (FIGSIZE[1] * 72), line,
                     fontsize=FS_TE, ha="left", va="top", color="black")
        texts.append(t)
        y_pt += FS_TE * LINE_FACTOR
    return y_pt, texts


def run_structural_checks(fig: Any, ax: Any, drawn_counts: Dict[str, Text],
                          regions: Sequence[Dict[str, Any]],
                          list_texts: Sequence[Text],
                          label_texts: Sequence[Text]) -> Dict[str, int]:
    """Text bounds/overlap, row spacing, list-vs-shape and count consistency.

    Raises CheckFailure with every problem found; the figure is then discarded.
    """
    r = fig.canvas.get_renderer()
    fb = fig.bbox
    problems: List[str] = []

    texts = [t for t in fig.findobj(Text) if t.get_text().strip() and t.get_visible()]
    boxes = [(t, t.get_window_extent(renderer=r)) for t in texts]

    for t, b in boxes:
        if b.x0 < 3 or b.y0 < 3 or b.x1 > fb.width - 3 or b.y1 > fb.height - 3:
            problems.append(f"OUT-OF-BOUNDS: {t.get_text()[:50]!r} {b}")

    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            t1, b1 = boxes[i]
            t2, b2 = boxes[j]
            ox = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
            oy = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)
            if ox > 0 and oy > 0:
                problems.append(
                    f"TEXT-OVERLAP: {t1.get_text()[:32]!r} x {t2.get_text()[:32]!r} "
                    f"({ox:.1f}x{oy:.1f} px)")

    col = [(t, b) for t, b in boxes if b.x0 >= LIST_X * fb.width - 1]
    col.sort(key=lambda tb: -tb[1].y1)
    for k in range(len(col) - 1):
        t1, b1 = col[k]
        t2, b2 = col[k + 1]
        if b1.x0 < b2.x1 and b2.x0 < b1.x1:
            gap = b1.y0 - b2.y1
            if gap < 0:
                problems.append(f"ROW-SPACING: {t1.get_text()[:28]!r} / "
                                f"{t2.get_text()[:28]!r} gap={gap:.1f}")

    patches = [p for p in ax.patches if hasattr(p, "get_path")]
    paths = [(p, p.get_path().transformed(p.get_transform())) for p in patches]
    for t in list(list_texts) + list(label_texts):
        b = t.get_window_extent(renderer=r)
        corners = [(b.x0, b.y0), (b.x1, b.y0), (b.x0, b.y1), (b.x1, b.y1),
                   ((b.x0 + b.x1) / 2, b.y0), ((b.x0 + b.x1) / 2, b.y1),
                   (b.x0, (b.y0 + b.y1) / 2), (b.x1, (b.y0 + b.y1) / 2)]
        for _p, path in paths:
            if path.contains_points(np.array(corners), radius=-3).any():
                problems.append(f"TEXT-IN-VENN: {t.get_text()[:40]!r} touches "
                                f"a set shape")

    region_rows = {reg["name"]: len(reg["members"]) for reg in regions}
    for name, txt in drawn_counts.items():
        val = int(txt.get_text())
        if region_rows.get(name) != val:
            problems.append(f"COUNT-MISMATCH: figure {name}={val} vs table "
                            f"{region_rows.get(name)}")

    if problems:
        raise CheckFailure("\n".join(problems))
    return dict(n_texts=len(boxes), n_list=len(list_texts),
                n_labels=len(label_texts), n_counts=len(drawn_counts))


def place_count_text(ax: Any, fig: Any, code: np.ndarray,
                     grid: Tuple[np.ndarray, np.ndarray], bits: int,
                     label: str, ppu: float,
                     placed: Sequence[Tuple[float, float]]) -> Tuple[Optional[Text],
                                                                     Optional[Tuple[float, float]]]:
    """Fit a count label inside its region: shrink the font, then verify.

    Valid centres come from an h x w box erosion of the region mask; among them
    the centre farthest from already-placed counts wins (closest to the region
    centroid when nothing is placed yet). Returns (text, anchor) or (None, None)
    when no font size fits.
    """
    xs, ys = grid
    cell = float(xs[1] - xs[0])
    region_mask = code == bits
    if int(region_mask.sum()) == 0:
        return None, None
    renderer = fig.canvas.get_renderer()
    yy, xx = np.where(region_mask)
    centroid = (float(xs[xx].mean()), float(ys[yy].mean()))
    area_px = int(region_mask.sum()) * (cell * ppu) ** 2
    fs = float(np.clip(7.0 + 0.05 * math.sqrt(area_px), 9.0, 15.0))
    while fs >= 7.5:
        probe = ax.text(0.0, 0.0, label, fontsize=fs, fontweight="bold",
                        ha="center", va="center", zorder=10)
        bb = probe.get_window_extent(renderer=renderer)
        probe.remove()
        wc = int(np.ceil(bb.width / (cell * ppu))) + 1
        hc = int(np.ceil(bb.height / (cell * ppu))) + 1
        valid = box_erode(region_mask, hc, wc)
        if valid.any():
            ii, jj = np.where(valid)
            ci = np.clip(ii + hc // 2, 0, len(ys) - 1)
            cj = np.clip(jj + wc // 2, 0, len(xs) - 1)
            cx, cy = xs[cj], ys[ci]
            if placed:
                dmin = np.full(cx.shape, np.inf)
                for px, py in placed:
                    dmin = np.minimum(dmin, np.hypot(cx - px, cy - py))
                k = int(np.argmax(dmin))
            else:
                k = int(np.argmin(np.hypot(cx - centroid[0],
                                           cy - centroid[1])))
            anchor = (float(cx[k]), float(cy[k]))
            t = ax.text(anchor[0], anchor[1], label, fontsize=fs,
                        fontweight="bold", ha="center", va="center",
                        color="#111111", zorder=10,
                        bbox=dict(facecolor="white", alpha=0.55,
                                  edgecolor="none", pad=1.5))
            bb = t.get_window_extent(renderer=renderer)
            inv = ax.transData.inverted()
            for gx, gy in ((bb.x0, bb.y0), (bb.x1, bb.y0), (bb.x0, bb.y1),
                           (bb.x1, bb.y1)):
                dx, dy = inv.transform((gx, gy))
                ix = int(round((dx - xs[0]) / cell))
                iy = int(round((dy - ys[0]) / cell))
                if not (0 <= ix < len(xs) and 0 <= iy < len(ys)) \
                        or code[iy, ix] != bits:
                    t.remove()
                    break
            else:
                return t, anchor
        fs -= 0.5
    return None, None


def save_figure(fig: Any, out_prefix: str, formats: Sequence[str],
                dpi: int) -> List[str]:
    """Write <out_prefix>.<fmt> for every requested format."""
    paths = []
    for fmt in formats:
        path = f"{out_prefix}.{fmt}"
        fig.savefig(path, dpi=dpi)
        paths.append(path)
    return paths


def set_equal_limits(ax: Any, x_lo: float, x_hi: float, y_half: float) -> None:
    """Explicit symmetric limits for a Venn axes (aspect equal).

    Without them matplotlib never autoscales patches and the circles render
    outside the visible range. The y range is widened until the data aspect is
    at least as tall as the axes box, so the aspect adjustment can only shrink
    the box — never push it under the right-hand list column.
    """
    half_x = 0.5 * (x_hi - x_lo)
    mid_x = 0.5 * (x_lo + x_hi)
    y_half = max(y_half, half_x / BOX_ASPECT)
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(-y_half, y_half)


def draw_two_set_figure(regions: Sequence[Dict[str, Any]], labels: Sequence[str],
                        args: argparse.Namespace) -> Dict[str, int]:
    """2-set Venn: proportional circles, region counts, list blocks, checks."""
    lab_a, lab_b = labels
    reg_a, reg_b, reg_ab = regions[0], regions[1], regions[2]
    n_a, n_b, n_ab = (len(reg_a["members"]), len(reg_b["members"]),
                      len(reg_ab["members"]))
    fig, ax = base_figure(args.dpi)
    circles = list(venn2_circles(n_a, n_b, n_ab))
    cols = [PALETTE[i % len(PALETTE)] for i in range(2)]
    for circle, col in zip(circles, cols):
        circle.set_facecolor(col)
        circle.set_alpha(0.30)
        circle.set_edgecolor(col)
        circle.set_linewidth(2.5)
        ax.add_patch(circle)
    geom_pad = 0.35 * max(circles[0].radius, circles[1].radius)
    set_equal_limits(ax,
                     circles[0].center[0] - circles[0].radius - geom_pad,
                     circles[1].center[0] + circles[1].radius + geom_pad,
                     max(circles[0].radius, circles[1].radius) + geom_pad)

    pts = venn2_points(circles)
    geom = pts[3]
    if not probe_venn2_points(pts[:3], geom):
        raise CheckFailure("venn2 region anchor probe failed")

    anchors = {labels[0]: pts[0], labels[1]: pts[1], "&".join(labels): pts[2]}
    drawn_counts: Dict[str, Text] = {}
    for reg in regions:
        p = anchors[reg["key"]]
        kw = dict(fontsize=17, fontweight="bold", ha="center", va="center",
                  color="#111111")
        if reg["direction"] is not None:
            t = ax.text(p[0], p[1] + 0.10 * geom[3], str(len(reg["members"])),
                        **kw)
            same = sum(1 for _, _, f in reg["rows"] if f == "same-direction")
            opposite = sum(1 for _, _, f in reg["rows"]
                           if f == "opposite-direction")
            ax.text(p[0], p[1] - 0.16 * geom[3],
                    f"same-direction {same}\nopposite-direction {opposite}",
                    fontsize=9.5, ha="center", va="center", color="#222222",
                    linespacing=1.3)
        else:
            t = ax.text(p[0], p[1], str(len(reg["members"])), **kw)
        drawn_counts[reg["name"]] = t

    inv = fig.transFigure.inverted()
    c0, c1, r0, r1 = geom
    ylow = min(c0[1] - r0, c1[1] - r1)
    x0f, y0f = inv.transform(ax.transData.transform(
        (c0[0] - 0.45 * r0, ylow - 0.10 * max(r0, r1))))
    x1f, y1f = inv.transform(ax.transData.transform(
        (c1[0] + 0.45 * r1, ylow - 0.10 * max(r0, r1))))
    label_texts = [place_label(fig, x0f, y0f, wrap_label(lab_a), "right"),
                   place_label(fig, x1f, y1f, wrap_label(lab_b), "left")]

    list_texts: List[Text] = []
    y_pt = 14.0
    for reg in regions:
        y_pt, block = draw_list_block(fig, y_pt, reg, wrap_te_names(reg["rows"]))
        list_texts.extend(block)

    stats = run_structural_checks(fig, ax, drawn_counts, regions, list_texts,
                                  label_texts)
    save_figure(fig, os.path.join(args.outdir, "venn"), args.formats, args.dpi)
    plt.close(fig)
    return stats


def draw_multi_set_figure(regions: Sequence[Dict[str, Any]],
                          labels: Sequence[str],
                          args: argparse.Namespace) -> Dict[str, int]:
    """3- and 4-set Venn on the ellipse layouts (grid-classified anchors)."""
    n = len(labels)
    fig, ax = base_figure(args.dpi)
    if n == 3:
        params = venn3_params()
        code, _masks, grid = classify_grid(params, n=700, extent=1.8)
        present = set(np.unique(code)) - {0}
        if len(present) != 7:
            raise CheckFailure(f"3-circle layout yields {len(present)} regions, "
                               f"expected 7")
    else:
        _cfg, params, code, _masks, grid = pick_four_layout()
    lim = 2.0
    set_equal_limits(ax, -lim, lim, lim)

    for i, p in enumerate(params):
        ell = Ellipse(p["ctr"], 2 * p["a"], 2 * p["b"], angle=p["rot"],
                      facecolor=PALETTE[i % len(PALETTE)], alpha=0.28,
                      edgecolor=PALETTE[i % len(PALETTE)], linewidth=2.5,
                      zorder=2 + i)
        ax.add_patch(ell)

    ppu = float(ax.transData.transform((1.0, 0.0))[0]
                - ax.transData.transform((0.0, 0.0))[0])
    drawn: List[Tuple[Dict[str, Any], Text, Tuple[float, float]]] = []
    placed: List[Tuple[float, float]] = []
    targets = regions[:MAX_DRAWN_REGIONS]
    expected = sorted((len(r["members"]) for r in regions),
                      reverse=True)[:len(targets)]
    assert [len(r["members"]) for r in targets] == expected, \
        (len(regions), len(targets))
    for reg in targets:
        bits = 0
        for i, label in enumerate(labels):
            if label in reg["comps"]:
                bits |= 1 << i
        text, anchor = place_count_text(ax, fig, code, grid, bits,
                                        str(len(reg["members"])), ppu, placed)
        if text is None or anchor is None:
            raise CheckFailure(f"count for {reg['name']} cannot fit inside "
                               f"its region")
        drawn.append((reg, text, anchor))
        placed.append(anchor)
    drawn_counts = {reg["name"]: text for reg, text, _anchor in drawn}

    inv = fig.transFigure.inverted()
    bnd = np.array([
        np.array([p["ctr"][0] + p["a"] * math.cos(t) * math.cos(math.radians(p["rot"]))
                  - p["b"] * math.sin(t) * math.sin(math.radians(p["rot"])),
                  p["ctr"][1] + p["a"] * math.cos(t) * math.sin(math.radians(p["rot"]))
                  + p["b"] * math.sin(t) * math.cos(math.radians(p["rot"]))])
        for p in params
        for t in np.linspace(0, 2 * math.pi, 720)])
    label_texts: List[Text] = []
    for i in range(n):
        yy, xx = np.where(code == (1 << i))
        if len(xx) == 0:
            continue
        cx, cy = grid[0][xx].mean(), grid[1][yy].mean()
        norm = math.hypot(cx, cy) or 1.0
        u = np.array([cx, cy]) / norm
        bmax = float(np.max(bnd @ u))
        anchor = u * (bmax + 0.50)
        xf, yf = inv.transform(ax.transData.transform(tuple(anchor)))
        xf = min(max(xf, 0.045), 0.465)
        yf = min(max(yf, 0.06), 0.94)
        lab = fig_text(fig, xf, yf, wrap_label(labels[i]), fontsize=11.5,
                       ha="center", va="center", multialignment="center",
                       color="black")
        label_texts.append(lab)

    list_regions = ([r for r in regions if len(r["comps"]) == 1]
                    + [r for r in regions if len(r["comps"]) == n])
    if not list_regions:
        raise CheckFailure("no region block available for the list column")
    list_texts: List[Text] = []
    y_pt = 14.0
    for reg in list_regions:
        y_pt, block = draw_list_block(fig, y_pt, reg, wrap_te_names(reg["rows"]))
        list_texts.extend(block)

    stats = run_structural_checks(fig, ax, drawn_counts, regions, list_texts,
                                  label_texts)
    save_figure(fig, os.path.join(args.outdir, "venn"), args.formats, args.dpi)
    plt.close(fig)
    return stats


def draw_venn(regions: Sequence[Dict[str, Any]], labels: Sequence[str],
              args: argparse.Namespace) -> Dict[str, int]:
    """Dispatch the figure by set count (2 -> circles, 3/4 -> ellipses)."""
    if len(labels) == 2:
        return draw_two_set_figure(regions, labels, args)
    return draw_multi_set_figure(regions, labels, args)


# ---------------------------------------------------------------- main ------
def main(argv: Optional[Sequence[str]] = None) -> int:
    """Parse args -> load -> compute -> write tables -> draw figure."""
    global logger
    args = parse_args(argv)
    logger = _get_logger(args.log)
    logger.info("Command: " + " ".join(sys.argv))
    if args.unit == "te_family" and not args.family_map:
        logger.error(
            "unit=te_family requires --family-map (unit -> family map); the "
            "module rule pseudobulk_overlap_run does not pass it yet — add "
            "Params.pseudobulk_overlap.pseudobulk_overlap_run.family_map to "
            "the config and ['--family-map', params.family_map] to the rule "
            "command in pseudobulk_overlap.smk")
        return 2
    set_specs = parse_deg_inputs(args.deg_inputs)
    labels = [label for label, _ in set_specs]
    family_map = load_family_map(args.family_map)
    tables = load_deg_tables(set_specs)
    sets, med, families = collect_presence_sets(tables, labels, args, family_map)
    regions = prepare_regions(sets, med, labels)
    os.makedirs(args.outdir, exist_ok=True)
    write_counts(os.path.join(args.outdir, "overlap_counts.tsv"), regions,
                 labels, args)
    total = write_members(os.path.join(args.outdir, "region_members.tsv"),
                          regions, med, families, labels, args)
    assert total == sum(len(r["members"]) for r in regions), (total, regions)
    if 2 <= len(labels) <= 4:
        stats = draw_venn(regions, labels, args)
        logger.info("structural self-checks passed: %s", stats)
    else:
        logger.info("%d sets: tables only (the Venn figure is drawn for 2-4 "
                    "sets)", len(labels))
    logger.info("done: %d regions, %d member rows -> %s", len(regions), total,
                args.outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())