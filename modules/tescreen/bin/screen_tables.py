#!/usr/bin/env python3
"""Build TE locus-level screening tables from teposition per-copy outputs.

Stage 1 (A1): merge adjacent same-strand segments into loci, reconcile the
merged read support against the per-copy table, apply the dead-panel UMI
floor and the MAPQ-dominance filter.
Stage 2 (A4): recompute per-sample UMI at locus level, reconcile against the
per-copy support table, fit the per-family TSS residual model, and attach
the both-sample and cell-type-concentration flags for the passing loci.
Stage 3 (B1): annotate regulatory loci (promoter-proximal / upstream_5kb /
downstream_5kb), build the category-specific dead-panel floor, and run the
family-level sense:antisense exact binomial test.

Usage:
    env -u PYTHONPATH /home/luosg/miniforge3/bin/python screen_tables.py \
        --teposition-root /data/16T/luosg/output/luanchao_mulatta/scRNAseq/te/auto_trans \
        --families HERVK-int,L1MDb,MacERV1_int-int,MacERV3_int-int,MacERV4_int-int,MacNERVK1-int \
        --control-families Charlie17,L1M6B,MER50-int,MER51-int \
        --merge-gap 100 --mapq-dominance 0.6 --panel-quantile 0.95 \
        --near-full-quantile 0.90 \
        --out-locus-candidates A_locus_candidates.tsv \
        --out-panel-loci panel_loci_floor.tsv \
        --out-stability A4_stability_celltype.tsv \
        --out-promoter-candidates B_regulatory_candidates.tsv \
        --out-panel-promoter B_panel_floor.tsv
"""
from __future__ import annotations

import argparse
import logging
import os
import sys
from typing import Dict, List, Optional, Sequence, TextIO, Tuple

import numpy as np
import pandas as pd
from scipy.stats import binomtest

logger = logging.getLogger(__name__)

TOTAL_COLS = ["n_reads_total", "n_unique_total", "n_umi_total"]
REG_CATS = ["promoter_proximal", "upstream_5kb", "downstream_5kb"]

A1_LOCUS_COLS = [
    "family", "chrom", "span_start", "span_end", "span_len_bp",
    "n_segments", "te_strand", "primary_category", "dist_tss_bp",
    "n_reads_total", "n_unique_total", "n_umi_total",
]
A1_CAND_EXTRA = [
    "umi_over_panel_P95", "mapq_dominant", "near_full_length",
    "family_span_P90", "passes_all",
]
B1_PANEL_COLS = [
    "family", "chrom", "span_start", "span_end", "span_len_bp",
    "n_segments", "te_strand", "dom_copy_id", "primary_category",
    "gene_id", "gene_name", "gene_strand", "relation",
    "n_reads_total", "n_unique_total", "n_umi_total",
    "floor_class", "near_full_length", "family_span_P90",
]
B1_CAND_COLS = [
    "family", "chrom", "span_start", "span_end", "span_len_bp",
    "n_segments", "te_strand", "dom_copy_id", "primary_category",
    "gene_id", "gene_name", "gene_strand", "relation",
    "n_reads_total", "n_unique_total", "n_umi_total",
    "floor_class", "panel_P95_umi", "over_floor",
    "near_full_length", "family_span_P90",
    "family_pp_sense", "family_pp_antisense", "family_pp_sense_binom_p",
]
A4_COLS = [
    "family", "chrom", "span_start", "span_end", "span_len_bp",
    "n_segments", "te_strand", "n_segments_all_na_support",
    "primary_category", "n_umi_total", "n_umi_youth", "n_umi_middle_age",
    "umi_youth_gt_panel_P95", "umi_middle_age_gt_panel_P95",
    "panel_P95_umi", "dist_tss_bp", "tss_model_intercept",
    "tss_model_slope", "tss_model_pearson_r", "tss_expected_log10_umi",
    "tss_resid", "tss_independent", "both_samples",
    "top_loci_copy_id", "top_loci_n_molecules", "celltype_top1",
    "celltype_top1_share", "celltype_top3", "celltype_top3_share",
    "celltype_concentrated", "n_flags_passed", "n_flags_evaluable",
    "stability_call",
]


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


def load_family(
    root: str, family: str
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, List[str]]:
    """Load one family's per-copy position, read-support and cell-type tables.

    The two sample ids are inferred from the support table's ``n_umi_<sample>``
    columns in file order; the first sample is treated as youth and the
    second as middle age by the stability stage.
    """
    d = os.path.join(root, family)
    pos = pd.read_csv(
        os.path.join(d, "te_position_per_copy.tsv"), sep="\t",
        dtype=str, keep_default_na=False)
    sup = pd.read_csv(
        os.path.join(d, "te_bam_read_support_per_copy.tsv"), sep="\t",
        dtype=str, keep_default_na=False)
    top = pd.read_csv(
        os.path.join(d, "te_reads_top_loci_by_celltype.tsv"), sep="\t",
        dtype=str, keep_default_na=False)

    for c in ("start", "end", "length_bp"):
        pos[c] = pos[c].astype(int)
    pos["dist_tss_bp"] = pd.to_numeric(pos["dist_tss_bp"], errors="coerce")

    samples = [c[len("n_umi_"):] for c in sup.columns
               if c.startswith("n_umi_") and c != "n_umi_total"]
    if len(samples) < 2:
        raise SystemExit(
            f"[FATAL] {family}: need at least two per-sample n_umi columns, "
            f"found {samples}")

    count_cols = ([f"n_reads_{s}" for s in samples]
                  + [f"n_unique_{s}" for s in samples]
                  + [f"n_umi_{s}" for s in samples] + TOTAL_COLS)
    for c in count_cols:
        sup[c] = pd.to_numeric(sup[c], errors="coerce")
    na_mask = sup[count_cols].isna()
    partial = na_mask.any(axis=1) & ~na_mask.all(axis=1)
    if partial.any():
        raise SystemExit(
            f"[FATAL] {family}: support rows with partial NA counts: "
            f"{sup.loc[partial, 'copy_id'].tolist()[:5]}")
    sup["support_all_na"] = na_mask.all(axis=1)
    for c in count_cols:
        sup[c] = sup[c].fillna(0).astype(int)
    for kind in ("reads", "unique", "umi"):
        cols = [f"n_{kind}_{s}" for s in samples]
        total = f"n_{kind}_total"
        if not (sup[cols].sum(axis=1) == sup[total]).all():
            raise SystemExit(
                f"[FATAL] {family}: per-sample {kind} counts do not sum "
                f"to {total}")

    if pos["copy_id"].duplicated().any() or sup["copy_id"].duplicated().any():
        raise SystemExit(f"[FATAL] {family}: duplicate copy_id")
    extra = set(sup["copy_id"]) - set(pos["copy_id"])
    if extra:
        raise SystemExit(
            f"[FATAL] {family}: support copy_id absent from position table: "
            f"{sorted(extra)[:5]}")

    top["n_molecules"] = pd.to_numeric(top["n_molecules"], errors="coerce")
    if top["n_molecules"].isna().any():
        raise SystemExit(
            f"[FATAL] {family}: top-loci table has non-numeric n_molecules")
    top["n_molecules"] = top["n_molecules"].astype(int)
    return pos, sup, top, samples


def merge_loci(
    pos: pd.DataFrame,
    sup: pd.DataFrame,
    family: str,
    samples: Sequence[str],
    merge_gap: int,
) -> pd.DataFrame:
    """Merge adjacent same-strand segments into loci and sum their support."""
    keep = (["copy_id", "support_all_na"]
            + [f"n_reads_{s}" for s in samples]
            + [f"n_unique_{s}" for s in samples]
            + [f"n_umi_{s}" for s in samples] + TOTAL_COLS)
    j = pos.merge(sup[keep], on="copy_id", how="left")
    j["support_all_na"] = j["support_all_na"].fillna(False).astype(bool)
    for c in keep[1:]:
        if c != "support_all_na":
            j[c] = j[c].fillna(0).astype(int)

    loci: List[Dict[str, object]] = []
    for (chrom, strand), g in j.groupby(["chrom", "te_strand"], sort=False):
        g = g.sort_values("start", kind="stable")
        starts = g["start"].to_numpy()
        ends = g["end"].to_numpy()
        groups: List[List[int]] = []
        cur = [0]
        for i in range(1, len(g)):
            if starts[i] - ends[cur[-1]] < merge_gap:
                cur.append(i)
            else:
                groups.append(cur)
                cur = [i]
        groups.append(cur)
        for idxs in groups:
            seg = g.iloc[idxs]
            span_start = int(seg["start"].min())
            span_end = int(seg["end"].max())
            dom = seg.loc[seg["length_bp"].idxmax()]
            valid = seg[seg["dist_tss_bp"].notna()]
            if len(valid):
                best = valid.loc[valid["dist_tss_bp"].abs().idxmin()]
                dist_tss = float(best["dist_tss_bp"])
            else:
                dist_tss = np.nan
            rec: Dict[str, object] = {
                "family": family,
                "chrom": str(chrom),
                "span_start": span_start,
                "span_end": span_end,
                "span_len_bp": span_end - span_start + 1,
                "n_segments": len(seg),
                "te_strand": strand,
                "dom_copy_id": dom["copy_id"],
                "primary_category": dom["primary_category"],
                "gene_id": dom["gene_id"],
                "gene_name": dom["gene_name"],
                "gene_strand": dom["gene_strand"],
                "relation": dom["relation"],
                "dist_tss_bp": dist_tss,
                "n_reads_total": int(seg["n_reads_total"].sum()),
                "n_unique_total": int(seg["n_unique_total"].sum()),
                "n_umi_total": int(seg["n_umi_total"].sum()),
                "copy_ids": list(seg["copy_id"]),
                "n_segments_all_na_support": int(seg["support_all_na"].sum()),
                "copy_ids_all_na_support": list(
                    seg.loc[seg["support_all_na"], "copy_id"]),
            }
            for s in samples:
                rec[f"n_reads_{s}"] = int(seg[f"n_reads_{s}"].sum())
                rec[f"n_unique_{s}"] = int(seg[f"n_unique_{s}"].sum())
                rec[f"n_umi_{s}"] = int(seg[f"n_umi_{s}"].sum())
            loci.append(rec)
    return pd.DataFrame(loci)


def reconcile_total(
    sup: pd.DataFrame, loci_df: pd.DataFrame, family: str
) -> None:
    """Assert merged UMI/unique totals equal the per-copy support totals."""
    seg_umi = int(sup["n_umi_total"].sum())
    seg_uni = int(sup["n_unique_total"].sum())
    loc_umi = int(loci_df["n_umi_total"].sum())
    loc_uni = int(loci_df["n_unique_total"].sum())
    logger.info("[reconcile] %s: per-segment UMI=%d, loci UMI=%d; "
                "per-segment unique=%d, loci unique=%d",
                family, seg_umi, loc_umi, seg_uni, loc_uni)
    if seg_umi != loc_umi or seg_uni != loc_uni:
        raise SystemExit(
            f"[FATAL] {family}: merged totals disagree with per-copy totals "
            f"(UMI {loc_umi} vs {seg_umi}, unique {loc_uni} vs {seg_uni})")


def reconcile_per_sample(
    sup: pd.DataFrame,
    loci_df: pd.DataFrame,
    family: str,
    pos: pd.DataFrame,
    samples: Sequence[str],
) -> None:
    """Assert per-sample locus sums equal per-copy sums, total and intergenic."""
    ok = True
    for s in samples:
        seg = int(sup[f"n_umi_{s}"].sum())
        loc = int(loci_df[f"n_umi_{s}"].sum())
        logger.info("[reconcile] %s: %s per-segment UMI=%d, locus UMI=%d",
                    family, s, seg, loc)
        if seg != loc:
            ok = False
    loci_inter = loci_df[loci_df["primary_category"] == "intergenic"]
    seg_inter_ids = {cid for cids in loci_inter["copy_ids"] for cid in cids}
    sup_inter = sup[sup["copy_id"].isin(seg_inter_ids)]
    seg_cat_inter_ids = set(
        pos.loc[pos["primary_category"] == "intergenic", "copy_id"])
    mixed = sorted(seg_inter_ids - seg_cat_inter_ids)
    if mixed:
        logger.info("[info] %s: non-intergenic segments merged into "
                    "intergenic loci: %d segments", family, len(mixed))
    if len(seg_inter_ids) != int(loci_inter["n_segments"].sum()):
        ok = False
    for s in samples:
        seg = int(sup_inter[f"n_umi_{s}"].sum())
        loc = int(loci_inter[f"n_umi_{s}"].sum())
        logger.info("[reconcile] %s: intergenic-only %s per-segment UMI=%d, "
                    "locus UMI=%d", family, s, seg, loc)
        if seg != loc:
            ok = False
    for c in TOTAL_COLS:
        seg = int(sup_inter[c].sum())
        loc = int(loci_inter[c].sum())
        logger.info("[reconcile] %s: intergenic-only per-segment %s=%d, "
                    "locus %s=%d", family, c, seg, c, loc)
        if seg != loc:
            ok = False
    if not ok:
        raise SystemExit(f"[FATAL] {family}: per-sample reconciliation failed")


def ols_resid(x: np.ndarray, y: np.ndarray) -> Tuple[np.ndarray, float, float]:
    """Return OLS residuals, intercept and slope of y on x."""
    xm, ym = x.mean(), y.mean()
    b = float(((x - xm) * (y - ym)).sum() / ((x - xm) ** 2).sum())
    a = float(ym - b * xm)
    return y - (a + b * x), a, b


def build_a1_tables(
    loci_all: pd.DataFrame,
    families: Sequence[str],
    control_families: Sequence[str],
    mapq_dominance: float,
    panel_quantile: float,
    near_full_quantile: float,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, float, float]:
    """Build the intergenic candidate table and the dead-panel floor table."""
    fam_span = (loci_all.groupby("family")["span_len_bp"]
                .quantile(near_full_quantile).to_dict())
    loci_all["family_span_p90"] = loci_all["family"].map(fam_span)
    loci_all["near_full_length"] = (
        loci_all["span_len_bp"] >= loci_all["family_span_p90"])

    panel = loci_all[loci_all["family"].isin(control_families)].copy()
    panel_inter = panel[panel["primary_category"] == "intergenic"].copy()
    p50 = float(np.percentile(panel_inter["n_umi_total"], 50))
    p95 = float(np.percentile(
        panel_inter["n_umi_total"], panel_quantile * 100))
    logger.info("[panel floor] intergenic loci n=%d, global P50=%g, P%g=%g",
                len(panel_inter), p50, panel_quantile * 100, p95)

    cand = loci_all[loci_all["family"].isin(families)].copy()
    cand_inter = cand[cand["primary_category"] == "intergenic"].copy()
    cand_inter["umi_over_panel_P95"] = cand_inter["n_umi_total"] > p95
    cand_inter["mapq_dominant"] = (
        (cand_inter["n_reads_total"] > 0)
        & (cand_inter["n_unique_total"].astype(float)
           / cand_inter["n_reads_total"].replace(0, 1).astype(float)
           >= mapq_dominance))
    cand_inter["passes_all"] = (cand_inter["umi_over_panel_P95"]
                                & cand_inter["mapq_dominant"])
    cand_inter = cand_inter.sort_values(
        ["passes_all", "n_umi_total"], ascending=[False, False],
        kind="stable").reset_index(drop=True)
    cand_out = cand_inter[A1_LOCUS_COLS + [
        "umi_over_panel_P95", "mapq_dominant", "near_full_length",
        "family_span_p90", "passes_all"]].rename(
        columns={"family_span_p90": "family_span_P90"})

    panel_out = panel_inter.copy()
    panel_out["family_span_P90"] = panel_out["family_span_p90"]
    panel_out = panel_out[A1_LOCUS_COLS + ["near_full_length",
                                           "family_span_P90"]]
    panel_out["panel_P50_umi"] = ""
    panel_out["panel_P95_umi"] = ""
    summary_row = {c: ("PANEL_FLOOR_SUMMARY" if c == "family" else "")
                   for c in panel_out.columns}
    summary_row["n_umi_total"] = ""
    summary_row["panel_P50_umi"] = p50
    summary_row["panel_P95_umi"] = p95
    panel_out = pd.concat([panel_out, pd.DataFrame([summary_row])],
                          ignore_index=True)
    return cand_out, panel_out, cand_inter, p50, p95


def build_b1_tables(
    loci_all: pd.DataFrame,
    families: Sequence[str],
    control_families: Sequence[str],
    panel_quantile: float,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Tuple[float, float]]]:
    """Build regulatory candidate table and its category panel floor table."""
    reg = loci_all[loci_all["primary_category"].isin(REG_CATS)].copy()
    reg["floor_class"] = np.where(
        reg["primary_category"] == "promoter_proximal",
        "promoter_proximal", "updown_5kb")
    panel_reg = reg[reg["family"].isin(control_families)].copy()
    floors: Dict[str, Tuple[float, float]] = {}
    for cls in ("promoter_proximal", "updown_5kb"):
        sub = panel_reg[panel_reg["floor_class"] == cls]
        p50 = float(np.percentile(sub["n_umi_total"], 50))
        p95 = float(np.percentile(sub["n_umi_total"], panel_quantile * 100))
        floors[cls] = (p50, p95)
        logger.info("[panel floor] %s: n=%d loci, P50=%g, P%g=%g",
                    cls, len(sub), p50, panel_quantile * 100, p95)

    cand_reg = reg[reg["family"].isin(families)].copy()
    cand_reg["panel_P95_umi"] = cand_reg["floor_class"].map(
        {k: v[1] for k, v in floors.items()})
    cand_reg["over_floor"] = cand_reg["n_umi_total"] > cand_reg["panel_P95_umi"]

    skew_map: Dict[str, Tuple[int, int, float]] = {}
    for fam in list(families) + list(control_families):
        sub = reg[(reg["family"] == fam)
                  & (reg["primary_category"] == "promoter_proximal")]
        n_s = int((sub["relation"] == "sense").sum())
        n_a = int((sub["relation"] == "antisense").sum())
        n = n_s + n_a
        p = (float(binomtest(n_s, n, 0.5, alternative="two-sided").pvalue)
             if n > 0 else np.nan)
        skew_map[fam] = (n_s, n_a, p)
    cand_reg["family_pp_sense"] = cand_reg["family"].map(
        {k: v[0] for k, v in skew_map.items()})
    cand_reg["family_pp_antisense"] = cand_reg["family"].map(
        {k: v[1] for k, v in skew_map.items()})
    cand_reg["family_pp_sense_binom_p"] = cand_reg["family"].map(
        {k: v[2] for k, v in skew_map.items()})
    cand_reg = cand_reg.sort_values(
        ["n_umi_total", "family"], ascending=[False, True],
        kind="stable").reset_index(drop=True)
    cand_reg["family_span_P90"] = cand_reg["family_span_p90"]
    cand_out = cand_reg[B1_CAND_COLS]

    panel_reg = panel_reg.copy()
    panel_reg["family_span_P90"] = panel_reg["family_span_p90"]
    panel_out = panel_reg.sort_values(
        ["floor_class", "n_umi_total"], ascending=[True, False],
        kind="stable")[B1_PANEL_COLS].reset_index(drop=True)
    summary_rows = []
    for cls in ("promoter_proximal", "updown_5kb"):
        p50, p95 = floors[cls]
        row = {c: "" for c in B1_PANEL_COLS}
        row["family"] = f"PANEL_FLOOR_SUMMARY:{cls}"
        row["floor_class"] = cls
        row["n_umi_total"] = (f"P50={p50};P95={p95};"
                             f"n={int((panel_reg['floor_class'] == cls).sum())}")
        summary_rows.append(row)
    panel_out = pd.concat([panel_out, pd.DataFrame(summary_rows)],
                          ignore_index=True)
    return cand_out, panel_out, floors


def build_a4_table(
    cand: pd.DataFrame,
    loci_by_fam: Dict[str, pd.DataFrame],
    top_by_fam: Dict[str, pd.DataFrame],
    families: Sequence[str],
    samples: Sequence[str],
    p95: float,
) -> pd.DataFrame:
    """Build per-locus stability/cell-type table for passing intergenic loci."""
    models: Dict[str, Dict[str, object]] = {}
    for fam in families:
        sub = cand[(cand["family"] == fam) & cand["dist_tss_bp"].notna()]
        x = np.log10(sub["dist_tss_bp"].abs().to_numpy(dtype=float) + 1.0)
        y = np.log10(sub["n_umi_total"].to_numpy(dtype=float) + 1.0)
        resid, a, b = ols_resid(x, y)
        r = float(np.corrcoef(x, y)[0, 1]) if len(sub) > 1 else np.nan
        models[fam] = {"a": a, "b": b, "r": r, "n": len(sub),
                       "resid": dict(zip(sub.index, resid))}
        logger.info("[tss model] %s: n=%d intercept=%.4f slope=%.4f r=%.4f",
                    fam, len(sub), a, b, r)

    youth, midage = samples[0], samples[1]
    rows: List[Dict[str, object]] = []
    for idx, r0 in cand[cand["passes_all"]].iterrows():
        fam = r0["family"]
        key = (r0["chrom"], int(r0["span_start"]), int(r0["span_end"]),
               r0["te_strand"])
        loc = loci_by_fam[fam].loc[key]
        if isinstance(loc, pd.DataFrame):
            raise SystemExit(
                f"[FATAL] {fam}: candidate locus {key} is not unique")
        if int(loc["n_umi_total"]) != int(r0["n_umi_total"]):
            raise SystemExit(
                f"[FATAL] {fam}: locus {key} UMI mismatch "
                f"rebuild={loc['n_umi_total']} A1={r0['n_umi_total']}")
        umi_y = int(loc[f"n_umi_{youth}"])
        umi_m = int(loc[f"n_umi_{midage}"])
        copy_ids = list(loc["copy_ids"])
        n_seg_na = int(loc["n_segments_all_na_support"])
        if n_seg_na and int(r0["n_umi_total"]) > 0:
            raise SystemExit(
                f"[FATAL] {fam}: locus {key} has UMI>0 with all-NA segments")
        if pd.isna(r0["dist_tss_bp"]) or idx not in models[fam]["resid"]:
            resid, tss_ind = np.nan, "NA"
        else:
            resid = float(models[fam]["resid"][idx])
            tss_ind = bool(resid > 0)
        both = (umi_y > p95) and (umi_m > p95)

        top = top_by_fam[fam]
        hits = [cid for cid in copy_ids if cid in set(top["copy_id"])]
        if hits:
            cid = hits[0]
            sub = top[(top["copy_id"] == cid)
                      & (top["sample"].isin([youth, midage]))]
            per = sub.groupby("cell_type")["n_molecules"].sum().sort_values(
                ascending=False)
            tot = int(per.sum())
            top3 = float(per.head(3).sum()) / tot if tot > 0 else np.nan
            cc = bool(top3 > 0.5) if tot > 0 else "NA"
            ct_name = str(per.index[0]) if len(per) else "NA"
            ct_share = float(per.iloc[0]) / tot if tot > 0 else np.nan
            ct_top3 = ";".join(f"{k}:{int(v)}" for k, v in per.head(3).items())
        else:
            cid, top3, cc, ct_name, ct_share, tot, ct_top3 = (
                "NA", np.nan, "NA", "NA", np.nan, 0, "NA")

        flags = [tss_ind is True, bool(both), cc is True]
        n_flags = int(sum(flags))
        n_eval = 3 - int(tss_ind == "NA") - int(cc == "NA")
        rows.append({
            "family": fam, "chrom": r0["chrom"],
            "span_start": int(r0["span_start"]),
            "span_end": int(r0["span_end"]),
            "span_len_bp": int(r0["span_len_bp"]),
            "n_segments": int(r0["n_segments"]),
            "te_strand": r0["te_strand"],
            "n_segments_all_na_support": n_seg_na,
            "primary_category": r0["primary_category"],
            "n_umi_total": int(r0["n_umi_total"]),
            "n_umi_youth": umi_y, "n_umi_middle_age": umi_m,
            "umi_youth_gt_panel_P95": bool(umi_y > p95),
            "umi_middle_age_gt_panel_P95": bool(umi_m > p95),
            "panel_P95_umi": p95,
            "dist_tss_bp": r0["dist_tss_bp"],
            "tss_model_intercept": models[fam]["a"],
            "tss_model_slope": models[fam]["b"],
            "tss_model_pearson_r": models[fam]["r"],
            "tss_expected_log10_umi": (
                models[fam]["a"] + models[fam]["b"]
                * np.log10(abs(float(r0["dist_tss_bp"])) + 1.0)
                if pd.notna(r0["dist_tss_bp"]) else np.nan),
            "tss_resid": resid, "tss_independent": tss_ind,
            "both_samples": bool(both),
            "top_loci_copy_id": cid, "top_loci_n_molecules": tot,
            "celltype_top1": ct_name, "celltype_top1_share": ct_share,
            "celltype_top3": ct_top3,
            "celltype_top3_share": top3,
            "celltype_concentrated": cc,
            "n_flags_passed": n_flags,
            "n_flags_evaluable": n_eval,
            "stability_call": ("all_3_pass" if n_flags == 3 else
                               "partial" if n_flags > 0 else "none_pass"),
        })
    out = pd.DataFrame(rows, columns=A4_COLS)
    order = cand[cand["passes_all"]].reset_index(drop=True)
    if len(out) != len(order):
        raise SystemExit("[FATAL] stability rows do not match passing loci")
    if not ((out["chrom"].astype(str).values
             == order["chrom"].astype(str).values).all()
            and (out["span_start"].values == order["span_start"].values).all()):
        raise SystemExit("[FATAL] stability row order differs from A1")
    if not (out["n_umi_youth"] + out["n_umi_middle_age"]
            == out["n_umi_total"]).all():
        raise SystemExit(
            "[FATAL] per-sample UMI sum differs from A1 n_umi_total")
    return out


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Build TE locus screening tables from teposition outputs.")
    parser.add_argument("-r", "--teposition-root", required=True,
                        help="Parent directory of per-family teposition runs.")
    parser.add_argument("-f", "--families", required=True, action="append",
                        help="Candidate TE families (comma-joined or repeatable).")
    parser.add_argument("-c", "--control-families", required=True, action="append",
                        help="Dead-panel control families (comma-joined or repeatable).")
    parser.add_argument("-g", "--merge-gap", type=int, default=100,
                        help="Merge same-strand segments closer than this many bp "
                             "(default: 100).")
    parser.add_argument("-d", "--mapq-dominance", type=float, default=0.6,
                        help="Minimum unique/read fraction (default: 0.6).")
    parser.add_argument("-q", "--panel-quantile", type=float, default=0.95,
                        help="Dead-panel floor quantile (default: 0.95).")
    parser.add_argument("-n", "--near-full-quantile", type=float, default=0.90,
                        help="Family span quantile for near-full-length "
                             "(default: 0.90).")
    parser.add_argument("-o1", "--out-locus-candidates", required=True,
                        help="Output intergenic locus candidate TSV (A1).")
    parser.add_argument("-o2", "--out-panel-loci", required=True,
                        help="Output intergenic dead-panel loci TSV (A1).")
    parser.add_argument("-o3", "--out-stability", required=True,
                        help="Output stability/cell-type TSV (A4).")
    parser.add_argument("-o4", "--out-promoter-candidates", required=True,
                        help="Output regulatory candidate TSV (B1).")
    parser.add_argument("-o5", "--out-panel-promoter", required=True,
                        help="Output regulatory dead-panel floor TSV (B1).")
    parser.add_argument("-l", "--log", default=None,
                        help="Optional log file path (stdout always logged).")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Run the table-level screening pipeline end to end."""
    global logger
    args = parse_args(argv)
    logger = setup_logger("screen_tables", stream=sys.stdout,
                          log_file=args.log)
    families = normalize_csv(args.families)
    control_families = normalize_csv(args.control_families)
    if not families:
        raise SystemExit("[FATAL] --families is empty")
    if not control_families:
        raise SystemExit("[FATAL] --control-families is empty")

    loci_frames: List[pd.DataFrame] = []
    loci_by_fam: Dict[str, pd.DataFrame] = {}
    top_by_fam: Dict[str, pd.DataFrame] = {}
    samples: List[str] = []
    for fam in families + control_families:
        pos, sup, top, fam_samples = load_family(args.teposition_root, fam)
        if not samples:
            samples = list(fam_samples)
            logger.info("[samples] youth=%s, middle_age=%s",
                        samples[0], samples[1])
        loci_df = merge_loci(pos, sup, fam, fam_samples, args.merge_gap)
        reconcile_total(sup, loci_df, fam)
        reconcile_per_sample(sup, loci_df, fam, pos, fam_samples)
        loci_by_fam[fam] = loci_df.set_index(
            ["chrom", "span_start", "span_end", "te_strand"])
        top_by_fam[fam] = top
        loci_frames.append(loci_df)
    loci_all = pd.concat(loci_frames, ignore_index=True)

    cand_out, panel_out, cand_inter, p50, p95 = build_a1_tables(
        loci_all, families, control_families, args.mapq_dominance,
        args.panel_quantile, args.near_full_quantile)
    cand_out.to_csv(args.out_locus_candidates, sep="\t", index=False,
                    na_rep="NA")
    panel_out.to_csv(args.out_panel_loci, sep="\t", index=False,
                     na_rep="NA")

    b1_cand, b1_panel, floors = build_b1_tables(
        loci_all, families, control_families, args.panel_quantile)
    b1_cand.to_csv(args.out_promoter_candidates, sep="\t", index=False,
                   na_rep="NA")
    b1_panel.to_csv(args.out_panel_promoter, sep="\t", index=False,
                    na_rep="NA")

    a4 = build_a4_table(cand_out, loci_by_fam, top_by_fam, families,
                         samples, p95)
    a4.to_csv(args.out_stability, sep="\t", index=False, na_rep="NA")

    logger.info("[wrote] %s (%d rows)", args.out_locus_candidates,
                len(cand_out))
    logger.info("[wrote] %s (%d data rows + 1 summary row)",
                args.out_panel_loci, len(panel_out) - 1)
    logger.info("[wrote] %s (%d rows)", args.out_stability, len(a4))
    logger.info("[wrote] %s (%d rows)", args.out_promoter_candidates,
                len(b1_cand))
    logger.info("[wrote] %s (%d data rows + 2 summary rows)",
                args.out_panel_promoter, len(b1_panel) - 2)
    logger.info("[panel] intergenic P50=%g P95=%g; regulatory floors=%s",
                p50, p95, {k: v[1] for k, v in floors.items()})


if __name__ == "__main__":
    main()
