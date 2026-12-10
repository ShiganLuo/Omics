#!/usr/bin/env python3
"""Depth-normalized telomere/centromere region metrics + fig2-style plot.

Port of conclusion_figures/compute_telocen_normalized_mp.py (data half) and
plot_fig2_telocen_v5.py (plot half) to a single reusable module script;
group labels come from --groups JSON instead of hardcoded youth/aged.

Per (sample, region): aligned_bp from get_blocks clipped to the region;
m5CpG and m6A marks from MM tags mapped to reference positions inside the
region.  Densities per aligned Mb.  Regions classified by BED column 4
(cen_core / cen_flank / subtelomere / telomere_core).  Class-level group
comparison: paired Wilcoxon over regions.

Stats honesty: with n=1 individual per group the Wilcoxon p is a paired
region-level direction-consistency measure, NOT population significance.

The per-region computation is cached in a stamp file next to the outputs
(input file stats + groups + the rows themselves — Snakemake removes
declared outputs before re-running a job, so the cache carries the data).
A matching stamp replays the outputs instead of recomputing; plotting
re-renders on every run.  --force-rerun recomputes even when the stamp
matches.

Outputs:
  <outdir>/region_normalized.tsv       per (region, sample) densities
  <outdir>/class_diff_normalized.tsv   per (class, metric) group comparison
  <outdir>/telocen_normalized.<fmt>    two-panel paired plot (m5CpG and m6A
                                       densities per region class)

Usage:
  python telocen_norm.py \
      --regions Mmul_T2T.telocen_regions.bed \
      --bams '{"S1": "S1.fiberseq.fire.sorted.bam", "S2": "S2.fiberseq.fire.sorted.bam"}' \
      --groups '{"group_a": ["S1"], "group_b": ["S2"]}' \
      --outdir out/ --threads 32 --format png
"""
import argparse
import csv
import hashlib
import json
import math
import os
import re
import statistics
import sys
from multiprocessing import Pool
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon

_FAMILY_BIN = Path(__file__).resolve().parent.parent.parent / "bin"
if str(_FAMILY_BIN) not in sys.path:
    sys.path.insert(0, str(_FAMILY_BIN))
from _fiberlib import setup_logger  # noqa: E402

logger = setup_logger("telocen_norm", stream=sys.stdout)

PlotFormat = str

VALID_FORMATS = ("png", "pdf", "svg", "ps", "eps", "tif", "tiff", "jpg",
                 "jpeg", "pgf", "raw", "rgba")

CLASSES = ["cen_core", "cen_flank", "subtelomere", "telomere_core"]
COLORS = ["#2E86C1", "#C0392B"]

RegionRow = Tuple[str, str, int, int, str, int, int, int]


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


def resolve_group_bams(bams: Dict[str, str], groups: Dict[str, List[str]]) -> None:
    """Validate that every group sample has a BAM.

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


def load_regions(path: str) -> List[Tuple[str, int, int, str]]:
    """Load BED regions: chrom start end region_class (column 4)."""
    regions = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            p = line.split()
            if len(p) >= 4:
                regions.append((p[0], int(p[1]), int(p[2]), p[3]))
    return regions


BAMS: Dict[str, str] = {}
_af: Dict[str, Any] = {}


def _init_worker(bams: Dict[str, str]) -> None:
    """Pool initializer: share the sample -> BAM map with workers."""
    global BAMS
    BAMS = bams


def work(t: Tuple[str, str, int, int, str]) -> RegionRow:
    """One (sample, region) task: aligned bp + m5CpG/m6A mark counts."""
    import pysam
    sample, chrom, s, e, cls = t
    af = _af.get(sample)
    if af is None:
        af = pysam.AlignmentFile(BAMS[sample], "rb")
        _af[sample] = af
    aligned = 0
    mcpg = 0
    m6a = 0
    for r in af.fetch(chrom, s, e):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        for a, b in r.get_blocks():
            lo, hi = max(a, s), min(b, e)
            if hi > lo:
                aligned += hi - lo
        if not r.has_tag("MM"):
            continue
        seq = r.query_sequence
        if not seq:
            continue
        q2r = dict(r.get_aligned_pairs(matches_only=True))
        for entry in r.get_tag("MM").split(";"):
            if len(entry) < 3:
                continue
            base, strand, mod = entry[0], entry[1], entry[2]
            if base == "C" and strand == "+" and mod in "mh":
                kind = "cpg"
            elif base == "G" and strand == "-" and mod in "mh":
                kind = "cpg"
            elif base == "A" and mod == "a":
                kind = "m6a"
            else:
                continue
            for qp in mm_positions(entry, seq):
                rp = q2r.get(qp)
                if rp is not None and s <= rp < e:
                    if kind == "cpg":
                        mcpg += 1
                    else:
                        m6a += 1
    return (cls, chrom, s, e, sample, aligned, mcpg, m6a)


def sample_order_of(groups: Dict[str, List[str]]) -> Dict[str, int]:
    """Stable sample order: first-seen across groups in group order."""
    order: Dict[str, int] = {}
    for label in groups:
        for s in groups[label]:
            order.setdefault(s, len(order))
    return order


def compute_rows(bams: Dict[str, str], regions: List[Tuple[str, int, int, str]],
                 groups: Dict[str, List[str]], threads: int) -> List[RegionRow]:
    """Per-(sample, region) mark counts over all samples, in sample order."""
    logger.info(f"{len(regions)} regions")
    tasks = []
    for sample in bams:
        for chrom, s, e, cls in sorted(regions, key=lambda r: (r[0], r[1])):
            tasks.append((sample, chrom, s, e, cls))
    with Pool(processes=threads, initializer=_init_worker,
              initargs=(bams,)) as pool:
        rows = []
        done = 0
        for row in pool.imap_unordered(work, tasks, chunksize=1):
            rows.append(row)
            done += 1
            if done % 20 == 0:
                logger.info(f"  {done}/{len(tasks)}")
    order = sample_order_of(groups)
    rows.sort(key=lambda r: (order[r[4]], r[1], r[2]))
    return rows


def write_region_tsv(rows: List[RegionRow], path: str) -> None:
    """Write per-(region, sample) densities (cpg/m6a per aligned Mb)."""
    out_dir = os.path.dirname(path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["region_class", "chrom", "start", "end", "sample",
                    "aligned_bp", "mcpg_marks", "m6a_marks",
                    "cpg_per_mb", "m6a_per_mb"])
        for cls, chrom, s, e, sample, aligned, mcpg, m6a in rows:
            w.writerow([cls, chrom, s, e, sample, aligned, mcpg, m6a,
                        f"{mcpg / aligned * 1e6:.4f}" if aligned else "NA",
                        f"{m6a / aligned * 1e6:.4f}" if aligned else "NA"])
    logger.info("wrote region_normalized.tsv")


def compute_class_diff(rows: List[RegionRow],
                       groups: Dict[str, List[str]]) -> List[List[Any]]:
    """Per (class, metric): paired group means and Wilcoxon over regions."""
    labels = list(groups)
    label_a, samples_a = labels[0], groups[labels[0]]
    label_b = labels[1]
    by: Dict[Tuple[str, str], Dict[str, Dict[Tuple[str, int, int], List[float]]]] = {}
    for cls, chrom, s, e, sample, aligned, mcpg, m6a in rows:
        if aligned <= 0:
            continue
        key = (chrom, s, e)
        label = label_a if sample in samples_a else label_b
        for metric, val in (("cpg_per_mb", mcpg / aligned * 1e6),
                            ("m6a_per_mb", m6a / aligned * 1e6)):
            by.setdefault((cls, metric), {}).setdefault(label, {}) \
              .setdefault(key, []).append(val)

    out_rows: List[List[Any]] = []
    for (cls, metric), per in sorted(by.items()):
        pa = {k: statistics.mean(v) for k, v in per.get(label_a, {}).items()}
        pb = {k: statistics.mean(v) for k, v in per.get(label_b, {}).items()}
        keys = sorted(set(pa) & set(pb))
        if not keys:
            continue
        av = [pa[k] for k in keys]
        bv = [pb[k] for k in keys]
        try:
            p = float(wilcoxon(av, bv).pvalue)
        except ValueError:
            p = 1.0
        ma, mb = statistics.mean(av), statistics.mean(bv)
        sa = statistics.stdev(av) if len(av) > 1 else 0.0
        sb = statistics.stdev(bv) if len(bv) > 1 else 0.0
        lfc = math.log2(mb / ma) if ma > 0 and mb > 0 else 0.0
        out_rows.append([cls, metric, len(keys), f"{ma:.6g}", f"{sa:.6g}",
                         f"{mb:.6g}", f"{sb:.6g}", f"{mb - ma:.6g}",
                         f"{lfc:.6g}", f"{p:.6g}"])
    return out_rows


def write_class_diff(out_rows: List[List[Any]], groups: Dict[str, List[str]],
                     path: str) -> None:
    """Write the per-(class, metric) group comparison table."""
    labels = list(groups)
    label_a, label_b = labels
    out_dir = os.path.dirname(path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["region_class", "metric", "n_regions",
                    f"mean_{label_a}", f"sd_{label_a}",
                    f"mean_{label_b}", f"sd_{label_b}",
                    "diff", "log2fc", "wilcoxon_p_paired_regions"])
        w.writerows(out_rows)
    logger.info("wrote class_diff_normalized.tsv")
    for r in out_rows:
        logger.info(f"  {r}")


def run_fingerprint(args: argparse.Namespace, bams: Dict[str, str],
                    groups: Dict[str, List[str]]) -> str:
    """Cache key: input files (path/size/mtime) + groups.

    Plot parameters (outdir layout of the figure, format/dpi) are excluded —
    they do not affect the region rows; --threads does not affect them either.
    """
    parts = []
    st = os.stat(args.regions)
    parts.append(f"regions={os.path.abspath(args.regions)}"
                 f"|{st.st_size}|{st.st_mtime_ns}")
    for sample in sorted(bams):
        st = os.stat(bams[sample])
        parts.append(f"{sample}={os.path.abspath(bams[sample])}"
                     f"|{st.st_size}|{st.st_mtime_ns}")
    parts.append(f"groups={json.dumps(groups, sort_keys=True)}")
    return hashlib.sha1("\n".join(parts).encode()).hexdigest()


def load_cache(cache_path: str, fingerprint: str) -> Optional[List[RegionRow]]:
    """Cached region rows when the stamp matches; None otherwise.

    The cache carries the rows themselves because Snakemake removes declared
    outputs before re-running a job, so the outputs cannot serve as the cache.
    """
    if not os.path.isfile(cache_path):
        return None
    with open(cache_path, encoding="utf-8") as fh:
        data = json.load(fh)
    if data.get("fingerprint") != fingerprint or "rows" not in data:
        return None
    return [(r[0], r[1], int(r[2]), int(r[3]), r[4], int(r[5]), int(r[6]),
             int(r[7])) for r in data["rows"]]


def write_cache(cache_path: str, fingerprint: str,
                rows: List[RegionRow]) -> None:
    """Write the region rows + fingerprint atomically."""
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


def stars(p: float) -> str:
    """Significance stars for the bracket annotation."""
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def collect_plot_data(region_tsv: str,
                      groups: Dict[str, List[str]]
                      ) -> Tuple[Dict[str, Dict[str, Dict[str, Dict[Tuple[str, int, int], List[float]]]]], List[str]]:
    """Per metric -> class -> label -> region-key -> values from the TSV."""
    labels = list(groups)
    label_a, label_b = labels
    sample2label: Dict[str, str] = {}
    for label, slist in groups.items():
        for s in slist:
            sample2label[s] = label
    per: Dict[str, Dict[str, Dict[str, Dict[Tuple[str, int, int], List[float]]]]] = {}
    for r in csv.DictReader(open(region_tsv), delimiter="\t"):
        key = (r["chrom"], int(r["start"]), int(r["end"]))
        label = sample2label.get(r["sample"])
        if label is None:
            continue
        for metric in ("cpg_per_mb", "m6a_per_mb"):
            if r[metric] == "NA":
                continue
            per.setdefault(metric, {}).setdefault(r["region_class"], {}) \
              .setdefault(label, {}).setdefault(key, []).append(float(r[metric]))
    classes = [c for c in CLASSES if any(c in per.get(m, {}) for m in per)]
    for m in per:
        for c in per[m]:
            if c not in classes:
                classes.append(c)
    return per, classes


def draw_panel(ax: Any, metric: str, ylab: str,
               per: Dict[str, Dict[str, Dict[str, Dict[Tuple[str, int, int], List[float]]]]],
               classes: List[str], label_a: str, label_b: str) -> List[Tuple[str, str, int, float, float, float, float]]:
    """One metric panel: paired scatter/bars per class + significance brackets.

    Returns the per-class stats tuples (metric, class, n, mean_a, mean_b,
    ratio, p) for logging.
    """
    stats_out = []
    ymax = 0.0
    for i, cls in enumerate(classes):
        d = per.get(metric, {}).get(cls, {})
        pa = {k: statistics.mean(v) for k, v in d.get(label_a, {}).items()}
        pb = {k: statistics.mean(v) for k, v in d.get(label_b, {}).items()}
        pairs = [(pa[k], pb[k]) for k in sorted(set(pa) & set(pb))]
        if not pairs:
            continue
        av = [p[0] for p in pairs]
        bv = [p[1] for p in pairs]
        ma, mb = statistics.mean(av), statistics.mean(bv)
        sa = statistics.stdev(av) if len(av) > 1 else 0.0
        sb = statistics.stdev(bv) if len(bv) > 1 else 0.0
        try:
            p = float(wilcoxon(av, bv).pvalue)
        except ValueError:
            p = 1.0
        stats_out.append((metric, cls, len(pairs), ma, mb, mb / ma, p))
        ymax = max(ymax, ma + sa, mb + sb, max(av), max(bv))
        for a1, b1 in pairs:
            ax.plot([i - 0.19, i + 0.19], [a1, b1], color="#B8B8B8",
                    lw=0.5, alpha=0.55, zorder=2)
        ax.scatter([i - 0.19] * len(av), av, s=13, color=COLORS[0],
                   alpha=0.85, zorder=3, linewidths=0)
        ax.scatter([i + 0.19] * len(bv), bv, s=13, color=COLORS[1],
                   alpha=0.85, zorder=3, linewidths=0)
        ax.bar(i - 0.19, ma, 0.34, color=COLORS[0], alpha=0.45, zorder=1,
               yerr=sa, capsize=3, error_kw=dict(lw=0.9, ecolor="#333333",
                                                 zorder=4))
        ax.bar(i + 0.19, mb, 0.34, color=COLORS[1], alpha=0.45, zorder=1,
               yerr=sb, capsize=3, error_kw=dict(lw=0.9, ecolor="#333333",
                                                 zorder=4))
        for xoff, val, col in ((i - 0.19, ma + sa, "#1F4E79"),
                               (i + 0.19, mb + sb, "#7B241C")):
            ax.annotate(f"{val:,.0f}", (xoff, val), ha="center",
                        va="bottom", fontsize=6.5, color=col,
                        xytext=(0, 3), textcoords="offset points",
                        zorder=7,
                        bbox=dict(facecolor="white", edgecolor="none",
                                  alpha=0.75, pad=0.6))
        ax.annotate(f"\u00d7{mb / ma:.2f}" if ma else "\u00d7NA",
                    (i, ymax * 0.02), ha="center",
                    va="bottom", fontsize=7.5, color="#333333", zorder=6,
                    bbox=dict(facecolor="white", edgecolor="none",
                              alpha=0.85, pad=0.8))
    ybar = ymax * 1.15
    for i, cls in enumerate(classes):
        d = per.get(metric, {}).get(cls, {})
        pa = {k for k in d.get(label_a, {})}
        pb = {k for k in d.get(label_b, {})}
        pairs_n = len(pa & pb)
        if not pairs_n:
            continue
        av = [statistics.mean(v) for k, v in sorted(d.get(label_a, {}).items())
              if k in pb]
        bv = [statistics.mean(v) for k, v in sorted(d.get(label_b, {}).items())
              if k in pa]
        try:
            p = float(wilcoxon(av, bv).pvalue)
        except ValueError:
            p = 1.0
        ax.plot([i - 0.19, i - 0.19, i + 0.19, i + 0.19],
                [ybar * 0.97, ybar, ybar, ybar * 0.97], color="#333333",
                lw=1.0, zorder=5)
        ax.annotate(stars(p), (i, ybar), ha="center", va="bottom",
                    fontsize=10, fontweight="bold", xytext=(0, 2),
                    textcoords="offset points", zorder=5)
    ax.set_ylim(0, ymax * 1.32)
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels(
        [f"{c}\n(n={len(set(per.get(metric, {}).get(c, {}).get(label_a, {})) & set(per.get(metric, {}).get(c, {}).get(label_b, {})))} regions)"
         for c in classes], fontsize=8)
    ax.set_ylabel(ylab)
    ax.grid(alpha=0.2, axis="y")
    ax.spines[["top", "right"]].set_visible(False)
    return stats_out


def draw_telocen_plot(region_tsv: str, groups: Dict[str, List[str]],
                      out_base: str,
                      image_formats: Optional[List[PlotFormat]] = None,
                      dpi: int = 300) -> None:
    """Render the fig2-style paired panel pair from region_normalized.tsv.

    Two panels (m5CpG per aligned Mb, m6A per aligned Mb): paired points and
    bars per region class with Wilcoxon bracket stars.

    Parameters
    ----------
    image_formats : List[str], optional
        Save formats. Default ``["png"]``.
    dpi : int, optional
        Output resolution for raster formats.
    """
    fmts = image_formats or ["png"]
    labels = list(groups)
    label_a, label_b = labels
    per, classes = collect_plot_data(region_tsv, groups)

    fig, axes = plt.subplots(1, 2, figsize=(11.6, 5.2))
    panels = [("cpg_per_mb", "m5CpG per aligned Mb (endogenous methylation)"),
              ("m6a_per_mb", "Hia5-m6A per aligned Mb (= accessibility footprint)")]
    stats_out = []
    for ax, (metric, ylab) in zip(axes, panels):
        stats_out += draw_panel(ax, metric, ylab, per, classes,
                                label_a, label_b)
    fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc=COLORS[0], alpha=0.45),
                        plt.Rectangle((0, 0), 1, 1, fc=COLORS[1], alpha=0.45)],
               labels=[label_a, label_b], fontsize=8.5, frameon=False,
               loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=2)
    fig.tight_layout(rect=(0, 0.01, 1, 0.955))
    for fmt in fmts:
        out = f"{out_base}.{fmt}"
        fig.savefig(out, dpi=dpi)
        logger.info(f"saved {out}")
    for m, cls, n, ma, mb, ratio, p in stats_out:
        logger.info(f"  {m:10s} {cls:14s} n={n:2d}  {label_a} {ma:.1f}  "
                    f"{label_b} {mb:.1f}  ratio {ratio:.3f}  wilcoxon_p={p:.3g}")


def parse_cli() -> argparse.Namespace:
    """Parse and validate the command line."""
    ap = argparse.ArgumentParser(
        description="Depth-normalized telomere/centromere region metrics "
                    "(two groups) + fig2-style paired plot.")
    ap.add_argument("--regions", required=True, help="BED: chrom start end region_class")
    ap.add_argument("--bams", required=True,
                    help="JSON object: sample -> aligned fiberseq BAM path")
    ap.add_argument("--groups", required=True,
                    help="JSON object: label -> [samples]; exactly 2 groups")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--format", action="append", default=None,
                    help="save format, repeatable (default: png)")
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("-l", "--log", default=None, help="log file path")
    ap.add_argument("-F", "--force-rerun", action="store_true",
                    help="recompute the region rows even when the cache stamp matches")
    args = ap.parse_args()
    validate_formats(args.format or ["png"])
    return args


def main() -> None:
    """Orchestrate: parse -> cached compute -> write -> plot."""
    global logger
    args = parse_cli()
    if args.log:
        logger = setup_logger("telocen_norm", log_file=str(args.log),
                              stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    bams = parse_json_map(args.bams, "bams")
    groups = parse_groups(args.groups)
    resolve_group_bams(bams, groups)
    fingerprint = run_fingerprint(args, bams, groups)
    cache_path = os.path.join(args.outdir, ".telocen_norm_stamp.json")
    rows = None if args.force_rerun else load_cache(cache_path, fingerprint)
    if rows is not None:
        logger.info(f"cache hit ({fingerprint[:12]}), replaying {len(rows)} region rows")
    else:
        rows = compute_rows(bams, load_regions(args.regions), groups, args.threads)
        write_cache(cache_path, fingerprint, rows)
    region_tsv = os.path.join(args.outdir, "region_normalized.tsv")
    write_region_tsv(rows, region_tsv)
    write_class_diff(compute_class_diff(rows, groups), groups,
                     os.path.join(args.outdir, "class_diff_normalized.tsv"))
    draw_telocen_plot(region_tsv, groups,
                      os.path.join(args.outdir, "telocen_normalized"),
                      args.format, args.dpi)


if __name__ == "__main__":
    main()
