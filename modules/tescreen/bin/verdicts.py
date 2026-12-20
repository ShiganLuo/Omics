#!/usr/bin/env python3
"""Join TE locus screening layers and assign final locus verdicts.

The engine merges the locus table (A1) with the stability table (A4), the
read-profile table (A3) and, when provided, the strand table (A2b), then
evaluates the evidence layers:

* strand: element-sense when frac_sense_to_element >= frac_sense_min and
  p_binom_sense < strand_p; host-driven when frac < host_driven_p05.
* 3' shape: enriched when front_half_ratio is below the control P05 of the
  profile table (or the quantile requested on the command line).
* both samples: taken from the stability table.
* termination shape: 3' flank reads < 5' flank reads.
* near full length: taken from the locus table.

Verdict grading (threshold values and grading rules are CLI-controlled):

* element-sense + 3' enrichment + both samples + near full length ->
  autonomous candidate (strong).
* element-sense -> element-sense candidate (strong chain) when at least two
  of {3' enrichment, both samples, termination shape, near full length} are
  positive, otherwise element-sense (evidence low).
* host-driven -> host-driven read-through.
* everything else -> background/intermediate.

When no strand table is supplied the strand layer is skipped and the
verdict is downgraded to the four remaining layers.

Usage:
    env -u PYTHONPATH /home/luosg/miniforge3/bin/python verdicts.py \
        --locus-tsv A_locus_candidates.tsv \
        --stability-tsv A4_stability_celltype.tsv \
        --profile-tsv A3_profile_enrichment.tsv \
        --thresholds-tsv A3_control_thresholds.tsv \
        --strand-tsv A2b_strand_test.tsv \
        --frac-sense-min 0.9 --strand-p 0.05 --front-quantile 0.05 \
        --host-driven-p05 0.06 --bed-levels strong,element_sense \
        --out-verdicts-tsv A_final_verdicts.tsv \
        --out-candidates-bed tescreen_candidates.bed \
        --out-summary-tsv A_final_summary.tsv
"""
from __future__ import annotations

import argparse
import io
import logging
import re
import sys
from typing import Dict, List, Optional, Sequence, TextIO, Tuple

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

STRONG_VERDICT = "自主转录候选(强)"
CHAIN_VERDICT = "元件同向候选(链强)"
LOW_VERDICT = "元件同向(证据少)"
HOST_VERDICT = "host_driven(读穿)"
BG_VERDICT = "背景/中间"
ALL_VERDICTS = [STRONG_VERDICT, CHAIN_VERDICT, LOW_VERDICT,
                HOST_VERDICT, BG_VERDICT]

LEVEL_ALIASES = {
    "strong": {STRONG_VERDICT},
    "element_sense": {CHAIN_VERDICT, LOW_VERDICT},
    "host_driven": {HOST_VERDICT},
    "background": {BG_VERDICT},
}
LEVEL_RANK = {STRONG_VERDICT: 0, CHAIN_VERDICT: 1, LOW_VERDICT: 2,
              HOST_VERDICT: 3, BG_VERDICT: 4}

EVIDENCE_COLS = ["frac_sense_to_element", "p_binom_sense",
                 "flank5_reads", "flank3_reads", "front_half_ratio",
                 "flank_containment", "both_samples", "celltype_concentrated"]


def setup_logger(
    logger_name: str,
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    stream: Optional[TextIO] = None,
) -> logging.Logger:
    """Create and configure a logger with stream/file handlers."""
    log = logging.getLogger(logger_name)
    log.propagate = True
    log.setLevel(level)
    log.handlers.clear()
    fmt = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(name)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    if log_file:
        file_handler = logging.FileHandler(log_file, encoding="utf-8")
        file_handler.setLevel(level)
        file_handler.setFormatter(fmt)
        log.addHandler(file_handler)
    stream_handler = logging.StreamHandler(stream)
    stream_handler.setLevel(level)
    stream_handler.setFormatter(fmt)
    log.addHandler(stream_handler)
    return log


def normalize_csv(values: Sequence[str]) -> List[str]:
    """Flatten repeatable/comma-separated CLI values into one list."""
    out: List[str] = []
    for v in values:
        out.extend(part.strip() for part in v.split(",") if part.strip())
    return out


def read_tsv(path: str, keep_default_na: bool = True) -> pd.DataFrame:
    """Read a TSV, dropping comment and blank lines.

    The evidence tables are read with high-precision float parsing to match
    the numeric representation used by the reference tables.
    """
    with open(path) as fh:
        lines = [line for line in fh
                 if line.strip() and not line.startswith("#")]
    return pd.read_csv(io.StringIO("".join(lines)), sep="\t",
                       keep_default_na=keep_default_na,
                       float_precision="high")


def front_threshold(
    thresholds: pd.DataFrame,
    profile: pd.DataFrame,
    front_quantile: float,
) -> float:
    """Return the control-set front_half_ratio threshold for the quantile."""
    label = f"P{int(round(front_quantile * 100)):02d}"
    if "metric" in thresholds.columns and label in thresholds.columns:
        row = thresholds[thresholds["metric"] == "front_half_ratio"]
        if len(row):
            return float(row.iloc[0][label])
    ctrl = profile[profile["set"] == "control"]
    low = ctrl["low_power"].astype(str).str.lower().isin(
        ["true", "1", "yes"])
    vals = pd.to_numeric(
        ctrl.loc[~low, "front_half_ratio"], errors="coerce").dropna()
    if len(vals) == 0:
        raise SystemExit("[FATAL] no control front_half_ratio values")
    return float(np.quantile(vals, front_quantile))


def sanitize_name(name: str) -> str:
    """Remove quotes and replace spaces, slashes and commas in a BED name."""
    cleaned = name.replace('"', "").replace("'", "")
    return re.sub(r"[\s/,]+", "_", cleaned)


def parse_levels(levels: Sequence[str]) -> List[str]:
    """Expand level aliases into a list of verdict strings."""
    verdicts: List[str] = []
    for level in levels:
        if level in LEVEL_ALIASES:
            verdicts.extend(LEVEL_ALIASES[level])
        elif level in ALL_VERDICTS:
            verdicts.append(level)
        else:
            raise SystemExit(
                f"[FATAL] unknown --bed-levels value: {level!r} "
                f"(allowed: {sorted(LEVEL_ALIASES)} or a verdict string)")
    return list(dict.fromkeys(verdicts))


def grade_verdicts(
    out: pd.DataFrame,
    strand_given: bool,
    frac_sense_min: float,
    strand_p: float,
    front_quantile: float,
    host_driven_p05: float,
    front_thr: float,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray,
           np.ndarray, np.ndarray]:
    """Return L2, L3-shape, L4, L6, 3'-enriched and verdict arrays."""
    n = len(out)
    frac = pd.to_numeric(out["frac_sense_to_element"], errors="coerce")
    p = pd.to_numeric(out["p_binom_sense"], errors="coerce")
    if strand_given:
        element = frac.notna() & (frac >= frac_sense_min) & (p < strand_p)
        host = frac.notna() & (frac < host_driven_p05)
        l2 = np.full(n, "intermediate", dtype=object)
        l2[element.to_numpy()] = "element_sense"
        l2[(host & ~element).to_numpy()] = "host_driven_readthrough"
    else:
        l2 = np.full(n, "skipped", dtype=object)

    front = pd.to_numeric(out["front_half_ratio"], errors="coerce")
    enriched = (front < front_thr).fillna(False).to_numpy()
    l3_shape = np.where(enriched, "enriched_3prime", "not_enriched")

    both = out["both_samples"].fillna(False).astype(bool).to_numpy()
    flank5 = pd.to_numeric(out["flank5_reads"], errors="coerce")
    flank3 = pd.to_numeric(out["flank3_reads"], errors="coerce")
    l6 = (flank3 < flank5).fillna(False).to_numpy()
    near = out["near_full_length"].fillna(False).astype(bool).to_numpy()

    verdict = np.full(n, BG_VERDICT, dtype=object)
    if strand_given:
        for i in range(n):
            if l2[i] == "element_sense":
                if enriched[i] and both[i] and near[i]:
                    verdict[i] = STRONG_VERDICT
                else:
                    positives = (int(enriched[i]) + int(both[i])
                                 + int(l6[i]) + int(near[i]))
                    verdict[i] = (LOW_VERDICT if positives < 2
                                  else CHAIN_VERDICT)
            elif l2[i] == "host_driven_readthrough":
                verdict[i] = HOST_VERDICT
    else:
        strong = enriched & both & l6 & near
        verdict[strong] = STRONG_VERDICT
    return l2, l3_shape, both, l6, enriched, verdict, near


def write_bed(
    out: pd.DataFrame,
    path: str,
    levels: Sequence[str],
) -> int:
    """Write a 0-based BED for the selected verdict levels."""
    selected = out[out["verdict"].isin(levels)].copy()
    selected["_rank"] = selected["verdict"].map(LEVEL_RANK)
    selected = selected.sort_values(
        ["_rank", "n_umi_total"], ascending=[True, False],
        kind="stable")
    with open(path, "w") as fh:
        for _, r in selected.iterrows():
            name = sanitize_name(
                f"{r['family']}_{r['chrom']}_{int(r['span_start'])}")
            fh.write(f"{r['chrom']}\t{int(r['span_start']) - 1}\t"
                     f"{int(r['span_end'])}\t{name}\n")
    return len(selected)


def build_summary(
    out: pd.DataFrame,
    levels: Sequence[str],
    frac_sense_min: float,
    strand_p: float,
    front_quantile: float,
    front_thr: float,
    host_driven_p05: float,
    strand_given: bool,
) -> pd.DataFrame:
    """Build per-family verdict counts plus the key threshold numbers."""
    rows: List[Dict[str, object]] = []
    families = list(dict.fromkeys(out["family"]))
    for fam in families:
        sub = out[out["family"] == fam]
        for verdict in ALL_VERDICTS:
            rows.append({
                "section": "verdict_count",
                "family": fam,
                "verdict": verdict,
                "value": int((sub["verdict"] == verdict).sum()),
                "note": "",
            })
    thresholds = [
        ("frac_sense_min", frac_sense_min,
         "element_sense requires frac_sense_to_element >= this"),
        ("strand_p", strand_p,
         "element_sense requires p_binom_sense < this"),
        ("front_quantile", front_quantile,
         "3' enrichment uses this control-set quantile"),
        ("front_half_ratio_threshold", front_thr,
         "front_half_ratio below this is 3'-enriched"),
        ("host_driven_p05", host_driven_p05,
         "host_driven requires frac_sense_to_element < this"),
        ("n_loci_total", len(out), "loci in the verdict table"),
        ("n_pass_all", int(out["passes_all"].sum()),
         "loci passing the table-level screen"),
    ]
    for verdict, value, note in thresholds:
        rows.append({
            "section": "threshold",
            "family": "ALL",
            "verdict": verdict,
            "value": value,
            "note": note,
        })
    rows.append({
        "section": "threshold",
        "family": "ALL",
        "verdict": "strand_table",
        "value": "present" if strand_given else "absent",
        "note": "strand layer evaluated" if strand_given
                else "strand layer skipped, four-layer verdict",
    })
    rows.append({
        "section": "threshold",
        "family": "ALL",
        "verdict": "bed_levels",
        "value": ",".join(levels),
        "note": "verdict levels written to the BED",
    })
    return pd.DataFrame(
        rows, columns=["section", "family", "verdict", "value", "note"])


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Join TE screening layers and assign locus verdicts.")
    parser.add_argument("-i", "--locus-tsv", required=True,
                        help="Intergenic locus candidate TSV (A1).")
    parser.add_argument("-s", "--stability-tsv", required=True,
                        help="Per-locus stability/cell-type TSV (A4).")
    parser.add_argument("-p", "--profile-tsv", required=True,
                        help="Read-profile TSV (A3).")
    parser.add_argument("-t", "--thresholds-tsv", required=True,
                        help="Control-set threshold TSV (A3).")
    parser.add_argument("-u", "--strand-tsv", default=None,
                        help="Optional strand/flank TSV (A2b); when absent the "
                             "strand layer is skipped.")
    parser.add_argument("-f", "--frac-sense-min", type=float, default=0.9,
                        help="Minimum frac_sense_to_element for element_sense "
                             "(default: 0.9).")
    parser.add_argument("-q", "--strand-p", type=float, default=0.05,
                        help="Maximum p_binom_sense for element_sense "
                             "(default: 0.05).")
    parser.add_argument("-Q", "--front-quantile", type=float, default=0.05,
                        help="Control-set quantile for the 3' enrichment "
                             "threshold (default: 0.05).")
    parser.add_argument("-H", "--host-driven-p05", type=float, default=0.06,
                        help="Maximum frac_sense_to_element for host_driven "
                             "(default: 0.06).")
    parser.add_argument("-b", "--bed-levels", default="strong,element_sense",
                        help="Verdict levels for the BED: strong, "
                             "element_sense, host_driven, background "
                             "(default: strong,element_sense).")
    parser.add_argument("-o", "--out-verdicts-tsv", required=True,
                        help="Output final verdict TSV.")
    parser.add_argument("-B", "--out-candidates-bed", required=True,
                        help="Output candidate BED (0-based start).")
    parser.add_argument("-S", "--out-summary-tsv", required=True,
                        help="Output per-family verdict summary TSV.")
    parser.add_argument("-l", "--log", default=None,
                        help="Optional log file path (stdout always logged).")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Run the verdict pipeline end to end."""
    global logger
    args = parse_args(argv)
    logger = setup_logger("verdicts", stream=sys.stdout, log_file=args.log)

    locus = read_tsv(args.locus_tsv)
    stability = read_tsv(args.stability_tsv)
    profile = read_tsv(args.profile_tsv, keep_default_na=False)
    thresholds = read_tsv(args.thresholds_tsv, keep_default_na=False)
    strand = (read_tsv(args.strand_tsv, keep_default_na=False)
              if args.strand_tsv else None)
    strand_given = strand is not None

    locus_cols = list(locus.columns)
    keys = ["family", "chrom", "span_start", "span_end", "te_strand"]
    out = locus.copy()
    if strand_given:
        strand_sub = strand[strand["set"] == "candidate"][
            keys + ["frac_sense_to_element", "p_binom_sense",
                    "flank5_reads", "flank3_reads"]].copy()
        out = out.merge(strand_sub, on=keys, how="left", sort=False)
    profile_sub = profile[profile["set"] == "candidate"][
        keys + ["front_half_ratio", "flank_containment"]].copy()
    out = out.merge(profile_sub, on=keys, how="left", sort=False)
    stability_sub = stability[
        keys + ["both_samples", "celltype_concentrated"]].copy()
    out = out.merge(stability_sub, on=keys, how="left", sort=False)
    if not strand_given:
        for col in ("frac_sense_to_element", "p_binom_sense",
                    "flank5_reads", "flank3_reads"):
            out[col] = np.nan

    front_thr = front_threshold(thresholds, profile, args.front_quantile)
    (l2, l3_shape, both, l6, enriched, verdict, near) = grade_verdicts(
        out, strand_given, args.frac_sense_min, args.strand_p,
        args.front_quantile, args.host_driven_p05, front_thr)
    out["L2_strand"] = l2
    out["L3_shape_3prime"] = l3_shape
    out["L4_both_samples"] = both
    out["verdict"] = verdict
    out["L3_3prime_enriched"] = enriched
    out["L6_termination"] = l6

    out = out[locus_cols + EVIDENCE_COLS + [
        "L2_strand", "L3_shape_3prime", "L4_both_samples", "verdict",
        "L3_3prime_enriched", "L6_termination"]]
    out.to_csv(args.out_verdicts_tsv, sep="\t", index=False)

    levels = parse_levels(normalize_csv([args.bed_levels]))
    n_bed = write_bed(out, args.out_candidates_bed, levels)
    summary = build_summary(
        out, levels, args.frac_sense_min, args.strand_p,
        args.front_quantile, front_thr, args.host_driven_p05,
        strand_given)
    summary.to_csv(args.out_summary_tsv, sep="\t", index=False)

    counts = out["verdict"].value_counts().to_dict()
    logger.info("[front] threshold=%g (quantile=%g)", front_thr,
                args.front_quantile)
    logger.info("[verdicts] %s", counts)
    logger.info("[wrote] %s (%d rows)", args.out_verdicts_tsv, len(out))
    logger.info("[wrote] %s (%d BED rows)", args.out_candidates_bed, n_bed)
    logger.info("[wrote] %s (%d rows)", args.out_summary_tsv, len(summary))


if __name__ == "__main__":
    main()
