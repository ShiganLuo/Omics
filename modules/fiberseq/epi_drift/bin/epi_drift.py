#!/usr/bin/env python3
"""Epigenetic drift analysis (fig9): per-fiber CpG-modification fraction
variance between two groups over random windows, plus the fig9-style
two-panel plot.

The modification counted is selected by --mod: ``5mC`` (default),
``5hmC`` or ``5mC+5hmC`` (both combined, matching telocen_norm's
C+m/C+h, G-m/G-h "mCpG" convention).  The pipeline passes one value per
invocation; run it per mod to produce one result set per modification.

Port of conclusion_figures/plot_fig9_drift.py (data half) and
plot_fig9_replot.py (plot half) to a single reusable module script; group
labels come from --groups JSON instead of hardcoded youth/aged.

Per window: fibers covering >=50% of the window give a CpG-modification
fraction (marks of the selected mod code / covered bp); groups with
>= --min-fibers fibers are kept and subsampled to --subsample fibers per
side; per-group mean and variance are reported.  Drift = variance of the
per-fiber CpG-modification fraction.

RNG: window draws use one global RNG from --seed; the per-window fiber
subsample uses a window-keyed RNG so results do not depend on iteration
order (the original script shuffled with a global RNG — same method,
order-independent reproducibility).

The window computation is cached in a per-mod stamp file next to the outputs
(input file stats + compute parameters + the window rows themselves —
Snakemake removes declared outputs before re-running a job, so the cache
carries the data).  A matching stamp replays the outputs instead of
recomputing; plotting re-renders on every run.  --force-rerun recomputes
even when the stamp matches.

Outputs:
  <windows-out>     chrom start end mean_<A> mean_<B> var_<A> var_<B>
  <summary-out>     JSON: groups, n, signs, sign_test_p, median_var_ratio, params
  <out-base>.<fmt>  left: log2 variance ratio histogram + median line;
                    right: drift vs mean-shift scatter

Usage:
  python epi_drift.py \
      --bams '{"S1": "S1.fiberseq.fire.sorted.bam", "S2": "S2.fiberseq.fire.sorted.bam"}' \
      --groups '{"group_a": ["S1"], "group_b": ["S2"]}' \
      --mod 5mC \
      --fai genome.fa.fai \
      --windows-out out/epigenetic_drift_5mC_windows.tsv \
      --summary-out out/epigenetic_drift_5mC.json \
      --out-base out/epigenetic_drift_5mC --format png
"""
import argparse
import csv
import hashlib
import json
import math
import os
import random
import re
import statistics
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pysam

_FAMILY_BIN = Path(__file__).resolve().parent.parent.parent / "bin"
if str(_FAMILY_BIN) not in sys.path:
    sys.path.insert(0, str(_FAMILY_BIN))
from _fiberlib import setup_logger  # noqa: E402

logger = setup_logger("epi_drift", stream=sys.stdout)

PlotFormat = str

VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")

MODS = ("5mC", "5hmC", "5mC+5hmC")
MOD_MM_CODES = {"5mC": "m", "5hmC": "h", "5mC+5hmC": "mh"}
MOD_LABELS = {"5mC": "m5CpG", "5hmC": "5hmCpG", "5mC+5hmC": "mCpG"}
MOD_TAGS = {"5mC": "_5mC", "5hmC": "_5hmC", "5mC+5hmC": "_5mC_5hmC"}

Row = Tuple[str, int, int, float, float, float, float]


def mm_positions(entry: str, seq: str) -> List[int]:
    """MM tag entry -> read positions of modified bases.

    Parameters
    ----------
    entry : str
        One MM tag entry, e.g. ``C+m,5,3``.
    seq : str
        Read query sequence.

    Returns
    -------
    List[int]
        Read offsets of modified bases; empty when the entry is malformed.
    """
    m = re.match(r"([ACGTN])([+-])([a-z]+)(\.?)", entry)
    if not m:
        return []
    base = m.group(1)
    nums = entry[m.end():].lstrip(",?")
    try:
        deltas = [int(x) for x in nums.split(",") if x != ""]
    except ValueError:
        return []
    idx = [i for i, c in enumerate(seq) if c.upper() == base]
    out, cur = [], -1
    for d in deltas:
        cur = d if not out else cur + 1 + d
        if 0 <= cur < len(idx):
            out.append(idx[cur])
        else:
            break
    return out


def parse_json_map(text: str, what: str) -> Dict[str, Any]:
    """Parse a JSON object argument (config-native dict form).

    Parameters
    ----------
    text : str
        JSON object text, e.g. '{"youth": ["s1"], "aged": ["s2"]}'.
    what : str
        Argument name used in error messages.

    Returns
    -------
    Dict[str, Any]
        Parsed mapping.

    Raises
    ------
    ValueError
        If text is not a JSON object.
    """
    try:
        val = json.loads(text)
    except ValueError as e:
        raise ValueError(f"--{what} expects a JSON object: {e}")
    if not isinstance(val, dict):
        raise ValueError(f"--{what} expects a JSON object, got {type(val).__name__}")
    return val


def parse_groups(text: str) -> Dict[str, List[str]]:
    """Parse --groups: JSON object label -> [samples]; exactly 2 groups.

    Raises
    ------
    ValueError
        If the mapping does not hold exactly two groups.
    """
    groups = parse_json_map(text, "groups")
    if len(groups) != 2:
        raise ValueError(
            f"exactly 2 groups required (got {len(groups)}); "
            "the comparison is a paired two-group design")
    return groups


def resolve_group_bams(bams: Dict[str, str], groups: Dict[str, List[str]]) -> Dict[str, List[str]]:
    """Map each group label to its BAM paths, rejecting unknown sample names.

    Raises
    ------
    ValueError
        If a group references samples missing from --bams.
    """
    for label, slist in groups.items():
        missing = [s for s in slist if s not in bams]
        if missing:
            raise ValueError(f"group {label!r} references samples without "
                             f"--bam: {missing}")
    return {label: [bams[s] for s in groups[label]] for label in groups}


def load_fai(path: str) -> Dict[str, int]:
    """Load a .fai index into chromosome -> length."""
    fai = {}
    for line in open(path):
        f = line.split("\t")
        fai[f[0]] = int(f[1])
    return fai


def select_chroms(fai: Dict[str, int], chrom_prefix: str, min_chrom_len: int) -> List[str]:
    """Chromosomes eligible for window sampling, sorted.

    Raises
    ------
    ValueError
        If no chromosome passes the prefix and length filters.
    """
    chroms = [c for c in sorted(fai)
              if c.startswith(chrom_prefix) and fai[c] > min_chrom_len]
    if not chroms:
        raise ValueError(
            f"no chromosomes pass --chrom-prefix {chrom_prefix!r} + "
            f"--min-chrom-len {min_chrom_len}; check the reference")
    return chroms


def sample_windows(chroms: List[str], fai: Dict[str, int], win: int,
                   n_windows: int, seed: int) -> List[Tuple[str, int, int]]:
    """Draw random [start, end) windows (>1 Mb from chromosome ends)."""
    rng = random.Random(seed)
    windows = []
    for _ in range(n_windows):
        c = rng.choice(chroms)
        s = rng.randint(1000000, fai[c] - win - 1000000)
        windows.append((c, s, s + win))
    return windows


def fiber_fracs(bams: List[str], chrom: str, s: int, e: int,
                mod: str = "5mC") -> List[float]:
    """Per-fiber CpG-modification fraction over [s, e), pooled over the
    group's BAMs.

    Fibers covering <50% of the window are dropped.  Only MM entries whose
    modification code maps to ``mod`` count as marks (C+<code> /
    G-<code>, matching telocen_norm's C+m/C+h, G-m/G-h convention).
    """
    out = []
    mod_codes = MOD_MM_CODES[mod]
    for path in bams:
        af = pysam.AlignmentFile(path, "rb")
        for r in af.fetch(chrom, s, e):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            cov = 0
            marks = 0
            ref_of_read = {}
            ref, read = r.reference_start, 0
            for op, ln in (r.cigartuples or []):
                if op in (0, 7, 8):
                    for i in range(ln):
                        ref_of_read[read + i] = ref + i
                    read += ln
                    ref += ln
                elif op in (2, 3):
                    ref += ln
                else:
                    read += ln
            for a, b in r.get_blocks():
                cov += max(0, min(b, e) - max(a, s))
            if cov < 0.5 * (e - s):
                continue
            seq = r.query_sequence or ""
            if r.has_tag("MM"):
                for part in str(r.get_tag("MM")).split(";"):
                    if (len(part) > 2 and part[:2] in ("C+", "G-")
                            and part[2] in mod_codes):
                        for p in mm_positions(part, seq):
                            x = ref_of_read.get(p)
                            if x is not None and s <= x < e:
                                marks += 1
            out.append(marks / cov if cov else 0.0)
        af.close()
    return out


def compute_drift(group_bams: Dict[str, List[str]], label_a: str, label_b: str,
                  windows: List[Tuple[str, int, int]], args: argparse.Namespace) -> List[Row]:
    """Per-window group means and variances of the per-fiber
    CpG-modification fraction.

    Windows where either group has < --min-fibers fibers (before subsampling)
    or both variances are zero are dropped.  Fiber subsampling is keyed by
    window coordinates so results do not depend on iteration order.
    """
    rows = []
    for chrom, s, e in windows:
        fa = fiber_fracs(group_bams[label_a], chrom, s, e, args.mod)
        fb = fiber_fracs(group_bams[label_b], chrom, s, e, args.mod)
        if len(fa) < args.min_fibers or len(fb) < args.min_fibers:
            continue
        wrng = random.Random(f"{args.seed}:{chrom}:{s}")
        wrng.shuffle(fa)
        wrng.shuffle(fb)
        fa = fa[:args.subsample]
        fb = fb[:args.subsample]
        va, vb = statistics.variance(fa), statistics.variance(fb)
        ma, mb = statistics.mean(fa), statistics.mean(fb)
        if va == 0 and vb == 0:
            continue
        rows.append((chrom, s, e, ma, mb, va, vb))
    return rows


def write_windows_tsv(rows: List[Row], label_a: str, label_b: str, path: str) -> None:
    """Write the window table: chrom/start/end/mean/var per group."""
    out_dir = os.path.dirname(path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(path, "w") as fh:
        fh.write(f"chrom\tstart\tend\tmean_{label_a}\tmean_{label_b}"
                 f"\tvar_{label_a}\tvar_{label_b}\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def summarize_drift(rows: List[Row], labels: List[str],
                    args: argparse.Namespace) -> Dict[str, Any]:
    """Summary dict: groups, window count, signs, sign-test p, median variance
    ratio and the compute parameters.

    Raises
    ------
    RuntimeError
        If no window passed the min-fibers filter.
    """
    ratios = [(r[6] + 1e-12) / (r[5] + 1e-12) for r in rows]
    signs = sum(1 for r in rows if r[6] > r[5])
    n = len(rows)
    if n == 0:
        raise RuntimeError("no windows passed the min-fibers filter")
    k = min(signs, n - signs)
    p = 2 * sum(math.comb(n, i) for i in range(0, k + 1)) / 2 ** n
    p = min(1.0, p)
    return {
        "groups": labels,
        "n": n,
        "signs": signs,
        "sign_test_p": p,
        "median_var_ratio": statistics.median(ratios),
        "params": {
            "mod": args.mod, "win": args.win,
            "min_fibers": args.min_fibers,
            "subsample": args.subsample, "n_windows": args.n_windows,
            "seed": args.seed, "min_chrom_len": args.min_chrom_len,
            "chrom_prefix": args.chrom_prefix,
        },
    }


def write_summary_json(summary: Dict[str, Any], path: str) -> None:
    """Write the summary dict as JSON (indent=1)."""
    out_dir = os.path.dirname(path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(path, "w") as fh:
        json.dump(summary, fh, indent=1)


def compute_windows(group_bams: Dict[str, List[str]], label_a: str, label_b: str,
                    args: argparse.Namespace) -> List[Row]:
    """Run the windowed drift computation, returning the window rows."""
    fai = load_fai(args.fai)
    chroms = select_chroms(fai, args.chrom_prefix, args.min_chrom_len)
    windows = sample_windows(chroms, fai, args.win, args.n_windows, args.seed)
    logger.info(f"{len(windows)} candidate windows on {len(chroms)} chroms")
    return compute_drift(group_bams, label_a, label_b, windows, args)


def run_fingerprint(args: argparse.Namespace, bams: Dict[str, str],
                    groups: Dict[str, List[str]]) -> str:
    """Cache key: input files (path/size/mtime) + compute parameters.

    Plot parameters (out-base/format/dpi) are excluded — they do not affect
    the windows table or summary JSON.
    """
    parts = []
    for sample in sorted(bams):
        st = os.stat(bams[sample])
        parts.append(f"{sample}={os.path.abspath(bams[sample])}"
                     f"|{st.st_size}|{st.st_mtime_ns}")
    st = os.stat(args.fai)
    parts.append(f"fai={os.path.abspath(args.fai)}|{st.st_size}|{st.st_mtime_ns}")
    parts.append(f"groups={json.dumps(groups, sort_keys=True)}")
    for key in ("mod", "win", "min_fibers", "subsample", "n_windows", "seed",
                "min_chrom_len", "chrom_prefix"):
        parts.append(f"{key}={getattr(args, key)}")
    return hashlib.sha1("\n".join(parts).encode()).hexdigest()


def load_cache(cache_path: str, fingerprint: str) -> Optional[List[Row]]:
    """Cached window rows when the stamp matches; None otherwise.

    The cache carries the rows themselves because Snakemake removes declared
    outputs before re-running a job, so the outputs cannot serve as the cache.
    """
    if not os.path.isfile(cache_path):
        return None
    with open(cache_path, encoding="utf-8") as fh:
        data = json.load(fh)
    if data.get("fingerprint") != fingerprint or "rows" not in data:
        return None
    return [(r[0], int(r[1]), int(r[2]), float(r[3]), float(r[4]),
             float(r[5]), float(r[6])) for r in data.get("rows", [])]


def write_cache(cache_path: str, fingerprint: str, rows: List[Row]) -> None:
    """Write the window rows + fingerprint atomically."""
    out_dir = os.path.dirname(cache_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    tmp = cache_path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump({"fingerprint": fingerprint, "rows": rows}, fh)
    os.replace(tmp, cache_path)


def validate_formats(formats: List[str]) -> None:
    """Reject unknown save formats early, listing the valid ones.

    Raises
    ------
    SystemExit
        If any format is outside VALID_FORMATS.
    """
    unknown = [f for f in formats if f not in VALID_FORMATS]
    if unknown:
        raise SystemExit(f"unknown format(s) {unknown}; "
                         f"valid: {', '.join(VALID_FORMATS)}")


def validate_mod(mod: str) -> None:
    """Reject mod selections outside 5mC / 5hmC / 5mC+5hmC.

    Raises
    ------
    SystemExit
        If mod is not one of MODS.
    """
    if mod not in MODS:
        raise SystemExit(f"unknown mod {mod!r}; valid: {', '.join(MODS)}")


def draw_drift_plot(windows_path: str, summary_path: str, out_base: str,
                    image_formats: Optional[List[PlotFormat]] = None,
                    dpi: int = 300) -> None:
    """Render the fig9-style panel pair (title-free) from the outputs.

    Left: histogram of the log2 variance ratio (second / first group) of the
    per-fiber CpG-modification fraction across windows, with the median
    marked.  Right:
    drift vs mean-shift scatter.  Group labels come from the summary JSON.

    Parameters
    ----------
    image_formats : List[str], optional
        Save formats. Default ``["png"]``.
    dpi : int, optional
        Output resolution for raster formats.
    """
    fmts = image_formats or ["png"]
    meta = json.load(open(summary_path))
    label_a, label_b = meta["groups"]
    n, signs, p = meta["n"], meta["signs"], meta["sign_test_p"]

    rows = list(csv.DictReader(open(windows_path), delimiter="\t"))
    var_ratios = [(float(r[f"var_{label_b}"]) + 1e-12)
                  / (float(r[f"var_{label_a}"]) + 1e-12) for r in rows]
    lr = [math.log2(v) for v in var_ratios]

    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4))
    axes[0].hist(lr, bins=40, color="#2E86C1", alpha=0.75)
    axes[0].axvline(0, color="black", lw=1)
    axes[0].axvline(statistics.median(lr), color="#C0392B", lw=1.4, ls="--",
                    label=f"median = {2 ** statistics.median(lr):.3f}")
    axes[0].set_xlabel(f"log2 variance ratio ({label_b} / {label_a})")
    axes[0].set_ylabel("windows")
    axes[0].legend(fontsize=8)
    md = [float(r[f"mean_{label_b}"]) - float(r[f"mean_{label_a}"])
          for r in rows]
    axes[1].scatter(md, lr, s=7, alpha=0.4, color="#7F8C8D")
    axes[1].axhline(0, color="black", lw=0.8)
    axes[1].axvline(0, color="black", lw=0.8)
    axes[1].set_xlabel(f"mean difference ({label_b} - {label_a})")
    axes[1].set_ylabel("log2 variance ratio")
    axes[1].locator_params(axis="x", nbins=5)
    axes[1].ticklabel_format(axis="x", style="sci", scilimits=(0, 0),
                             useOffset=False)
    fig.tight_layout()
    for fmt in fmts:
        out = f"{out_base}.{fmt}"
        fig.savefig(out, dpi=dpi)
        logger.info(f"saved {out}")
    logger.info(f"n={n} {label_b}>{label_a} in {signs}/{n} windows "
                f"(sign-test p={p:.3g}) median_var_ratio="
                f"{statistics.median(var_ratios):.3f}")


def parse_cli() -> argparse.Namespace:
    """Parse and validate the command line."""
    ap = argparse.ArgumentParser(
        description="Per-fiber CpG-modification epigenetic drift over random "
                    "windows (two groups) + fig9-style plot.")
    ap.add_argument("--bams", required=True,
                    help="JSON object: sample -> aligned fiberseq BAM path")
    ap.add_argument("--groups", required=True,
                    help="JSON object: label -> [samples]; exactly 2 groups")
    ap.add_argument("--mod", default="5mC",
                    help="modification to count: 5mC (default), 5hmC, or "
                         "5mC+5hmC combined")
    ap.add_argument("--fai", required=True, help="reference .fai index")
    ap.add_argument("--windows-out", required=True)
    ap.add_argument("--summary-out", required=True)
    ap.add_argument("--out-base", required=True,
                    help="plot path without extension")
    ap.add_argument("--format", action="append", default=None,
                    help="save format, repeatable (default: png)")
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--win", type=int, default=5000)
    ap.add_argument("--min-fibers", type=int, default=20)
    ap.add_argument("--subsample", type=int, default=20)
    ap.add_argument("--n-windows", type=int, default=600)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--min-chrom-len", type=int, default=30000000)
    ap.add_argument("--chrom-prefix", default="",
                    help="only sample windows on chroms starting with this "
                         "(e.g. NC_ for NCBI accessions)")
    ap.add_argument("-l", "--log", default=None, help="log file path")
    ap.add_argument("-F", "--force-rerun", action="store_true",
                    help="recompute the windows even when the cache stamp matches")
    args = ap.parse_args()
    validate_formats(args.format or ["png"])
    validate_mod(args.mod)
    return args


def main() -> None:
    """Orchestrate: parse -> cached compute -> write -> plot."""
    global logger
    args = parse_cli()
    if args.log:
        logger = setup_logger("epi_drift", log_file=str(args.log),
                              stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    logger.info(f"mod={args.mod} ({MOD_LABELS[args.mod]} per-fiber fraction)")
    bams = parse_json_map(args.bams, "bams")
    groups = parse_groups(args.groups)
    group_bams = resolve_group_bams(bams, groups)
    label_a, label_b = list(groups)
    fingerprint = run_fingerprint(args, bams, groups)
    cache_path = os.path.join(os.path.dirname(args.windows_out) or ".",
                              f".epi_drift{MOD_TAGS[args.mod]}_stamp.json")
    rows = None if args.force_rerun else load_cache(cache_path, fingerprint)
    if rows is not None:
        logger.info(f"cache hit ({fingerprint[:12]}), replaying {len(rows)} windows")
    else:
        rows = compute_windows(group_bams, label_a, label_b, args)
        write_cache(cache_path, fingerprint, rows)
    write_windows_tsv(rows, label_a, label_b, args.windows_out)
    summary = summarize_drift(rows, [label_a, label_b], args)
    write_summary_json(summary, args.summary_out)
    logger.info(f"windows={summary['n']} signs={summary['signs']} "
                f"p={summary['sign_test_p']:.3g} "
                f"median_var_ratio={summary['median_var_ratio']:.3f}")
    logger.info(f"wrote {args.windows_out} + {args.summary_out}")
    draw_drift_plot(args.windows_out, args.summary_out, args.out_base,
                    args.format, args.dpi)


if __name__ == "__main__":
    main()
