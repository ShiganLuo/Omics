#!/usr/bin/env python3
"""Run the read-level TE locus screens on the sample BAMs.

Stage A2: anchor the read-strand convention on annotated genes, including
gene-body and near/far downstream background windows.
Stage A3 (strand-free): build element-coordinate read profiles
(front/back, tail quintile, flank containment) for candidate and dead-panel
loci, plus the control-set threshold table.
Stage A2b: test element-strand bias in the body and split 5'/3' flanks.
Exemplar profiles: per-region, strand-resolved raw read counts for the
selected exemplars (5' flank / element 5' half / element 3' half / 3' flank).

Usage:
    env -u PYTHONPATH /home/luosg/miniforge3/bin/python screen_reads.py \
        --locus-tsv A_locus_candidates.tsv \
        --panel-tsv panel_loci_floor.tsv \
        --sample-bams '{"21310": "/data/.../21310.bam", "11238": "/data/.../11238.bam"}' \
        --anchor-genes AMH,CYP19A1,GJA1,COL1A2,VIM,DCN,PECAM1,RGS5 \
        --gene-gtf /data/.../Macaca_mulatta.Mmul_10.116.sorted.gtf.gz \
        --mapq-unique 250 --flank-kb 2 --min-body-reads 50 \
        --out-anchor-tsv A2_strand_anchor.tsv \
        --out-strand-tsv A2b_strand_test.tsv \
        --out-profile-tsv A3_profile_enrichment.tsv \
        --out-thresholds-tsv A3_control_thresholds.tsv \
        --out-exemplar-tsv exemplar_locus_profiles.tsv
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import logging
import os
import re
import sys
from bisect import bisect_right
from typing import Dict, List, Optional, Sequence, TextIO, Tuple

import numpy as np
import pandas as pd
import pysam
from scipy.stats import binomtest

logger = logging.getLogger(__name__)

BG_NEAR = (5000, 50000)
BG_FAR = (100000, 145000)
STRONG_BIAS = 0.15
AGREE_FRAC = 0.95
ATTR_RE = re.compile(r'(\S+) "([^"]+)"')

A3_COMMENTS = [
    "A3 (无链版) TE 位点 reads 剖面;候选 = passes_all intergenic 105,"
    "对照 = panel top105 by n_umi_total;两 BAM 合并,primary MAPQ>=250;"
    "不使用 read 链信息",
    "front_half_ratio=n_unique_front/n_unique_body;"
    "tail_quintile_ratio=tail/(tail+middle);flank_containment=body/(body+flank);"
    "flank 为两侧各 2kb 且不含 body;low_power=n_unique_body_A3<50",
    "shared_region_partner=该位点与另一检验位点区域重叠(同链 body 重叠;"
    "异链时 body 间距<=2kb,10x 3' 同一 polyA 端 read 可计入两处),"
    "该位点统计结果不独立",
    "INTERPRETATION|A3 无链版:10x 3' 文库对 polyA 近端(转录本 3' 端)"
    "有覆盖偏好;若元件自主转录并使用元件自身 polyA,预期 reads 富集在元件 3' 端"
    "即 f->1(front_half_ratio 偏低、tail_quintile_ratio 偏高),且 reads 集中在"
    "元件 body 内、侧翼 containment 高。外部启动子起始/读穿产生的 reads 预期"
    "侧翼占比高(containment 低),front/back 无方向偏好(约 0.5)。",
    "INTERPRETATION|判定口径:以候选位点相对对照(4 个惰性家族 intergenic 位点 "
    "top105)分布的偏离为准(P95/P05 阈值),不绝对解读;"
    "front_half_ratio 超上限与超下限分开计数。",
]
A3_THR_COMMENTS = [
    "对照集分布参照(排除 low_power: unique reads<50);"
    "阈值 P95/P05 为候选偏离判定参照",
    A3_COMMENTS[3],
    A3_COMMENTS[4],
]
A2B_COMMENTS = [
    "A2b 元件同向链检验 + A3b 侧翼拆分;两 BAM 合并,"
    "primary(排除 0x100/0x800/0x4) MAPQ>=250",
    "链约定(A2 锚定):10x 3' reads 为 sense 链;te_strand '+' forward 算一致,"
    "te_strand '-' reverse 算一致",
    "frac_sense_to_element=n_sense/body_reads;"
    "p_binom_sense=exact binomial(n_sense vs 0.5,双侧);"
    "侧翼各 2kb 且不含 body,同一 read 可同时计入 body 与侧翼;"
    "flank5/flank3 按 te_strand 定向",
]
A2B_SUMMARY = (
    "对照集 frac_sense_to_element(排除 low_power body<50):median=%.4f "
    "P05=%.4f P95=%.4f;low_power=body unique<50")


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


def open_text(path: str):
    """Open a plain or gzip-compressed text file."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path)


def load_sample_bams(raw: str) -> Dict[str, pysam.AlignmentFile]:
    """Parse sample->BAM JSON and open indexed alignments."""
    try:
        data = json.loads(raw)
    except json.JSONDecodeError:
        with open(raw) as fh:
            data = json.load(fh)
    if isinstance(data, list):
        data = {f"sample{i + 1}": p for i, p in enumerate(data)}
    if not isinstance(data, dict) or not data:
        raise SystemExit("[FATAL] --sample-bams must be a JSON dict or list")
    bams: Dict[str, pysam.AlignmentFile] = {}
    for sample, path in data.items():
        af = pysam.AlignmentFile(path, "rb")
        if not af.has_index():
            raise SystemExit(f"[FATAL] BAM index missing for {path}")
        bams[str(sample)] = af
    return bams


def read_table(path: str) -> pd.DataFrame:
    """Read a TSV, dropping comment and blank lines, preserving NA strings."""
    with open(path) as fh:
        lines = [line for line in fh
                 if line.strip() and not line.startswith("#")]
    return pd.read_csv(io.StringIO("".join(lines)), sep="\t",
                       keep_default_na=False)


def load_sets(
    locus_tsv: str, panel_tsv: str
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load candidate and control locus sets with original string values."""
    cand = read_table(locus_tsv)
    cand["chrom"] = cand["chrom"].astype(str)
    cand = cand[(cand["passes_all"].astype(str) == "True")
                & (cand["primary_category"] == "intergenic")].copy()
    cand = cand.reset_index(drop=True)
    ctrl = read_table(panel_tsv)
    ctrl["chrom"] = ctrl["chrom"].astype(str)
    ctrl = ctrl[(ctrl["primary_category"] == "intergenic")
                & (ctrl["chrom"] != "") & (ctrl["chrom"] != "nan")].copy()
    ctrl["_umi"] = pd.to_numeric(ctrl["n_umi_total"], errors="coerce")
    ctrl = ctrl[ctrl["_umi"].notna()]
    ctrl = ctrl.sort_values("_umi", ascending=False,
                            kind="mergesort").drop(columns="_umi")
    n_top = len(cand)
    if n_top == 0:
        raise SystemExit("[FATAL] no passing intergenic loci")
    ctrl = ctrl.head(n_top).reset_index(drop=True)
    if len(ctrl) != n_top:
        raise SystemExit(
            f"[FATAL] control set {len(ctrl)} does not match candidate set "
            f"{n_top}")
    return cand, ctrl


def parse_gtf(
    gtf: str, genes: Sequence[str]
) -> Tuple[Dict[str, Dict[str, object]], Dict[str, List[Tuple[int, int]]]]:
    """Return gene metadata for the requested genes and all gene intervals."""
    gene_info: Dict[str, Dict[str, object]] = {}
    all_iv: Dict[str, List[Tuple[int, int]]] = {}
    gene_set = set(genes)
    with open_text(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attrs = dict(ATTR_RE.findall(f[8]))
            name = attrs.get("gene_name")
            iv = (int(f[3]), int(f[4]))
            all_iv.setdefault(f[0], []).append(iv)
            if name in gene_set:
                prev = gene_info.get(name)
                if prev is None or (iv[1] - iv[0]) > (
                        int(prev["end"]) - int(prev["start"])):
                    gene_info[name] = {
                        "chrom": f[0], "start": iv[0], "end": iv[1],
                        "strand": f[6],
                        "gene_id": attrs.get("gene_id", ""),
                        "biotype": attrs.get("gene_biotype", ""),
                    }
    for chrom in all_iv:
        all_iv[chrom].sort()
    return gene_info, all_iv


def in_gene_body(
    mid1: int, chrom: str, ivs: Dict[str, List[Tuple[int, int]]]
) -> bool:
    """Return True when a 1-based position lies in any annotated gene body."""
    lst = ivs.get(chrom)
    if not lst:
        return False
    starts = [s for s, _ in lst]
    i = bisect_right(starts, mid1) - 1
    return i >= 0 and lst[i][1] >= mid1


def count_strand_reads(
    bam: pysam.AlignmentFile,
    chrom: str,
    start1: int,
    end1: int,
    min_mapq: int,
    mask_ivs: Optional[Dict[str, List[Tuple[int, int]]]] = None,
) -> Dict[str, object]:
    """Count forward/reverse primary high-MAPQ reads in a 1-based window."""
    chrom_len = bam.get_reference_length(chrom)
    s = max(1, start1)
    e = min(chrom_len, end1)
    n = n_rev = n_masked = 0
    for read in bam.fetch(chrom, s - 1, e):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.mapping_quality < min_mapq:
            continue
        if mask_ivs is not None:
            mid1 = (read.reference_start + read.reference_end) // 2 + 1
            if in_gene_body(mid1, chrom, mask_ivs):
                n_masked += 1
                continue
        n += 1
        if read.is_reverse:
            n_rev += 1
    return {"n": n, "n_rev": n_rev, "n_fwd": n - n_rev,
            "n_masked": n_masked, "window": (s, e)}


def frac_reverse(n_rev: int, n: int) -> float:
    """Reverse-read fraction, NaN when no reads."""
    return (n_rev / n) if n else float("nan")


def frac_sense(n_rev: int, n: int, strand: str) -> float:
    """Fraction of reads on the transcript strand (reverse for '-')."""
    if not n:
        return float("nan")
    return n_rev / n if strand == "-" else (n - n_rev) / n


def fmt(value: float) -> str:
    """Format a fraction to four decimals, NA for missing."""
    return "NA" if value != value else f"{value:.4f}"


def downstream_window(
    start: int, end: int, strand: str, offsets: Tuple[int, int]
) -> Tuple[int, int]:
    """1-based downstream window in transcription direction."""
    lo, hi = offsets
    if strand == "+":
        return end + lo, end + hi
    return start - hi, start - lo


def anchor_columns(samples: Sequence[str]) -> List[str]:
    """Build the anchor TSV column list."""
    cols = ["category", "gene", "chrom", "start", "end", "strand",
            "n_reads", "n_reverse", "frac_reverse", "frac_sense"]
    for sample in samples:
        cols.extend([f"n_reads_{sample}", f"frac_reverse_{sample}"])
    cols.append("note")
    return cols


def run_anchor(
    bams: Dict[str, pysam.AlignmentFile],
    genes: Sequence[str],
    gtf: str,
    min_mapq: int,
    out_tsv: str,
) -> None:
    """Run the strand-anchoring analysis and write the A2 table."""
    samples = list(bams)
    cols = anchor_columns(samples)
    if not genes:
        with open(out_tsv, "w") as fh:
            fh.write("\t".join(cols) + "\n")
        logger.info("[anchor] skipped: no anchor genes requested")
        return
    gene_info, all_iv = parse_gtf(gtf, genes)
    missing = [g for g in genes if g not in gene_info]
    for g in missing:
        logger.warning("[anchor] gene not found in GTF: %s", g)

    out_rows: List[Dict[str, object]] = []
    gene_stats: List[Tuple[str, str, float, int]] = []
    acc = {c: {k: {"n": 0, "n_rev": 0} for k in samples + ["ALL"]}
           for c in ("gene", "background_near", "background_far")}

    def pooled(category: str) -> Dict[str, object]:
        a = acc[category]
        rec: Dict[str, object] = {
            "n": a["ALL"]["n"], "n_rev": a["ALL"]["n_rev"],
            "fr": fmt(frac_reverse(a["ALL"]["n_rev"], a["ALL"]["n"]))}
        for sample in samples:
            rec[f"n_{sample}"] = a[sample]["n"]
            rec[f"fr_{sample}"] = fmt(
                frac_reverse(a[sample]["n_rev"], a[sample]["n"]))
        return rec

    for gene in genes:
        if gene not in gene_info:
            continue
        info = gene_info[gene]
        chrom = str(info["chrom"])
        start = int(info["start"])
        end = int(info["end"])
        strand = str(info["strand"])

        tot = {"n": 0, "n_rev": 0}
        per: Dict[str, Dict[str, object]] = {}
        for sample, bam in bams.items():
            c = count_strand_reads(bam, chrom, start, end, min_mapq)
            per[sample] = c
            tot["n"] += int(c["n"])
            tot["n_rev"] += int(c["n_rev"])
        fs = frac_sense(int(tot["n_rev"]), int(tot["n"]), strand)
        gene_stats.append((gene, strand, fs, int(tot["n"])))
        for sample in samples:
            acc["gene"][sample]["n"] += int(per[sample]["n"])
            acc["gene"][sample]["n_rev"] += int(per[sample]["n_rev"])
        acc["gene"]["ALL"]["n"] += int(tot["n"])
        acc["gene"]["ALL"]["n_rev"] += int(tot["n_rev"])
        row: Dict[str, object] = {
            "category": "gene", "gene": gene, "chrom": chrom, "start": start,
            "end": end, "strand": strand, "n_reads": tot["n"],
            "n_reverse": tot["n_rev"],
            "frac_reverse": fmt(frac_reverse(tot["n_rev"], tot["n"])),
            "frac_sense": fmt(fs),
        }
        for sample in samples:
            row[f"n_reads_{sample}"] = per[sample]["n"]
            row[f"frac_reverse_{sample}"] = fmt(
                frac_reverse(int(per[sample]["n_rev"]),
                             int(per[sample]["n"])))
        row["note"] = f"gene_id={info['gene_id']};biotype={info['biotype']}"
        out_rows.append(row)

        for category, offsets in (("background_near", BG_NEAR),
                                  ("background_far", BG_FAR)):
            bs, be = downstream_window(start, end, strand, offsets)
            btot = {"n": 0, "n_rev": 0, "n_masked": 0}
            bper: Dict[str, Dict[str, object]] = {}
            window = None
            for sample, bam in bams.items():
                c = count_strand_reads(bam, chrom, bs, be, min_mapq, all_iv)
                bper[sample] = c
                window = c["window"]
                btot["n"] += int(c["n"])
                btot["n_rev"] += int(c["n_rev"])
                btot["n_masked"] += int(c["n_masked"])
            overlap = sum(max(0, min(be, iv[1]) - max(bs, iv[0]))
                          for iv in all_iv.get(chrom, []))
            bnote = (f"masked_gene_body_reads={btot['n_masked']};"
                     f"window_gene_overlap_bp={overlap};"
                     f"window_clipped_to={window[0]}-{window[1]}")
            for sample in samples:
                acc[category][sample]["n"] += int(bper[sample]["n"])
                acc[category][sample]["n_rev"] += int(bper[sample]["n_rev"])
            acc[category]["ALL"]["n"] += int(btot["n"])
            acc[category]["ALL"]["n_rev"] += int(btot["n_rev"])
            row = {
                "category": category, "gene": gene, "chrom": chrom,
                "start": window[0], "end": window[1],
                "strand": "downstream_" + strand,
                "n_reads": btot["n"], "n_reverse": btot["n_rev"],
                "frac_reverse": fmt(frac_reverse(btot["n_rev"], btot["n"])),
                "frac_sense": fmt(
                    frac_sense(int(btot["n_rev"]), int(btot["n"]), strand)),
            }
            for sample in samples:
                row[f"n_reads_{sample}"] = bper[sample]["n"]
                row[f"frac_reverse_{sample}"] = fmt(
                    frac_reverse(int(bper[sample]["n_rev"]),
                                 int(bper[sample]["n"])))
            row["note"] = bnote
            out_rows.append(row)

    g = pooled("gene")
    summary_row: Dict[str, object] = {
        "category": "summary_genes", "gene": "ALL", "chrom": ".", "start": 0,
        "end": 0, "strand": ".", "n_reads": g["n"], "n_reverse": g["n_rev"],
        "frac_reverse": g["fr"], "frac_sense": "NA",
    }
    for sample in samples:
        summary_row[f"n_reads_{sample}"] = g[f"n_{sample}"]
        summary_row[f"frac_reverse_{sample}"] = g[f"fr_{sample}"]
    summary_row["note"] = "pooled over all test genes, both BAMs"
    out_rows.append(summary_row)

    conclusive = [(name, strand, fs) for name, strand, fs, n in gene_stats
                  if n > 0]
    n_genes = len(conclusive)
    n_sense_major = sum(1 for _, _, fs in conclusive if fs > 0.5)
    n_sense_95 = sum(1 for _, _, fs in conclusive if fs >= 0.95)
    g_n = int(g["n"])
    sense_num = 0
    for name, strand, fs in conclusive:
        row = next(r for r in out_rows
                   if r["category"] == "gene" and r["gene"] == name)
        sense_num += (int(row["n_reverse"]) if strand == "-"
                      else int(row["n_reads"]) - int(row["n_reverse"]))
    pooled_frac_sense = sense_num / g_n if g_n else float("nan")

    near_sense = []
    far_bias_dir = []
    for name, strand, fs in conclusive:
        row_near = next(r for r in out_rows if r["category"] == "background_near"
                        and r["gene"] == name)
        row_far = next(r for r in out_rows if r["category"] == "background_far"
                       and r["gene"] == name)
        near_sense.append(frac_sense(int(row_near["n_reverse"]),
                                     int(row_near["n_reads"]), strand))
        far_bias_dir.append(frac_reverse(int(row_far["n_reverse"]),
                                         int(row_far["n_reads"])))
    near_all_sense_major = sum(1 for x in near_sense if x == x and x > 0.5)
    far_revs = [x for x in far_bias_dir if x == x]
    far_abs_rev = (sum(far_revs) / len(far_revs)) if far_revs else float("nan")
    far_strong_fixed = bool(
        far_abs_rev == far_abs_rev
        and (far_abs_rev >= 0.5 + STRONG_BIAS or far_abs_rev <= 0.5 - STRONG_BIAS))
    far_flip_consistent = bool(
        len(far_revs) >= 2 and (max(far_revs) - min(far_revs) > 0.3))

    genes_ok = (n_sense_major / n_genes >= AGREE_FRAC) if n_genes else False
    aligner_ok = not far_strong_fixed
    strand_usable = genes_ok and aligner_ok
    per_gene_txt = "; ".join(
        f"{name}(strand={strand},frac_sense={fmt(fs)})"
        for name, strand, fs in conclusive)
    if strand_usable:
        concl = (
            f"链可用:10x 3' 文库 reads 为 sense 链(读段链 == 基因链)。"
            f"{n_sense_major}/{n_genes} 个基因 sense 主向"
            f"({n_sense_95}/{n_genes} 个 frac_sense>=0.95;"
            f"总体 frac_sense={fmt(pooled_frac_sense)})。"
            f"链约定:基因链为 + 时 reads 以 forward(flag 0x10 unset)为主,"
            f"基因链为 - 时 reads 以 reverse(flag 0x10)为主。"
            f"近背景(下游5-50kb)亦呈 sense 偏({near_all_sense_major}/{n_genes} 基因),"
            f"但偏方向随基因链翻转 → 属 3' readthrough 而非比对器链偏;"
            f"远背景(下游100-145kb)绝对 reverse 占比={fmt(far_abs_rev)} 无固定方向强偏,"
            f"故无比对器链偏好,链可用于锚定。"
        )
    else:
        reason = []
        if not genes_ok:
            ratio = (n_sense_major / n_genes) if n_genes else float("nan")
            reason.append(f"基因 sense 同向比例 {n_sense_major}/{n_genes}="
                          f"{ratio:.2f} < 0.95")
        if far_strong_fixed:
            reason.append(
                f"远背景存在固定方向链偏(绝对 reverse 占比={fmt(far_abs_rev)})")
        concl = "链不可用: " + "; ".join(reason) + f"。总体 frac_sense={fmt(pooled_frac_sense)}。"

    conclusion_row: Dict[str, object] = {
        "category": "conclusion", "gene": "ALL", "chrom": ".", "start": 0,
        "end": 0, "strand": ".", "n_reads": g["n"], "n_reverse": g["n_rev"],
        "frac_reverse": g["fr"], "frac_sense": fmt(pooled_frac_sense),
    }
    for sample in samples:
        conclusion_row[f"n_reads_{sample}"] = g[f"n_{sample}"]
        conclusion_row[f"frac_reverse_{sample}"] = g[f"fr_{sample}"]
    conclusion_row["note"] = concl + " || per-gene: " + per_gene_txt

    for category, label in (("background_near", "summary_background_near"),
                            ("background_far", "summary_background_far")):
        b = pooled(category)
        row = {
            "category": label, "gene": "ALL", "chrom": ".", "start": 0,
            "end": 0, "strand": ".", "n_reads": b["n"], "n_reverse": b["n_rev"],
            "frac_reverse": b["fr"], "frac_sense": "NA",
        }
        for sample in samples:
            row[f"n_reads_{sample}"] = b[f"n_{sample}"]
            row[f"frac_reverse_{sample}"] = b[f"fr_{sample}"]
        row["note"] = ("pooled over all background windows, both BAMs; "
                      "gene-body reads masked")
        out_rows.append(row)
    out_rows.append(conclusion_row)

    with open(out_tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in out_rows:
            fh.write("\t".join(str(row.get(c, "")) for c in cols) + "\n")
    logger.info("[anchor] genes=%d, sense-major=%d/%d, usable=%s",
                n_genes, n_sense_major, n_genes, strand_usable)


def collect_profile(
    bams: Dict[str, pysam.AlignmentFile],
    chrom: str,
    s0: int,
    e0: int,
    strand: str,
    contig_len: int,
    flank: int,
    min_mapq: int,
) -> Tuple[np.ndarray, int]:
    """Return element-coordinate read fractions and flank read count."""
    left_lo = max(0, (s0 - 1) - flank)
    right_hi = min(contig_len, e0 + flank)
    length = e0 - s0 + 1
    five = float(s0) if strand == "+" else float(e0)
    sign = 1.0 if strand == "+" else -1.0
    fs: List[float] = []
    n_flank = 0
    for bam in bams.values():
        for read in bam.fetch(chrom, left_lo, right_hi):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < min_mapq:
                continue
            rs, re_ = read.reference_start, read.reference_end
            if rs < e0 and re_ >= s0:
                mid = 0.5 * (rs + 1 + re_)
                f = min(max(sign * (mid - five) / length, 0.0), 1.0)
                fs.append(f)
            else:
                n_flank += 1
    return np.asarray(fs, dtype=float), n_flank


def collect_strand_flanks(
    bams: Dict[str, pysam.AlignmentFile],
    chrom: str,
    s0: int,
    e0: int,
    strand: str,
    contig_len: int,
    flank: int,
    min_mapq: int,
) -> Tuple[int, int, int, int, Tuple[int, int], Tuple[int, int]]:
    """Count body/sense and directional flank reads for one locus."""
    if strand == "+":
        w5 = (s0 - flank, s0 - 1)
        w3 = (e0 + 1, e0 + flank)
    else:
        w5 = (e0 + 1, e0 + flank)
        w3 = (s0 - flank, s0 - 1)
    left_lo = max(0, (s0 - 1) - flank)
    right_hi = min(contig_len, e0 + flank)

    def clip(window: Tuple[int, int]) -> Tuple[int, int]:
        return (max(1, window[0]), min(contig_len, window[1]))

    w5c, w3c = clip(w5), clip(w3)
    n_body = n_sense = n_f5 = n_f3 = 0
    for bam in bams.values():
        for read in bam.fetch(chrom, left_lo, right_hi):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < min_mapq:
                continue
            rs, re_ = read.reference_start, read.reference_end
            if rs < e0 and re_ >= s0:
                n_body += 1
                sense = ((not read.is_reverse) if strand == "+"
                         else read.is_reverse)
                if sense:
                    n_sense += 1
            if w5c[0] <= w5c[1] and rs < w5c[1] and re_ >= w5c[0]:
                n_f5 += 1
            if w3c[0] <= w3c[1] and rs < w3c[1] and re_ >= w3c[0]:
                n_f3 += 1
    return n_body, n_sense, n_f5, n_f3, w5c, w3c


def noverlap(a: Dict[str, object], b: Dict[str, object], gap: int) -> bool:
    """Return True when two loci share a body (or near body when opposite)."""
    if a["chrom"] != b["chrom"]:
        return False
    as_, ae = int(a["span_start"]), int(a["span_end"])
    bs, be = int(b["span_start"]), int(b["span_end"])
    if a["te_strand"] == b["te_strand"]:
        return as_ <= be and bs <= ae
    return (as_ - gap) <= (be + gap) and (bs - gap) <= (ae + gap)


def build_profile_table(
    bams: Dict[str, pysam.AlignmentFile],
    candidate: pd.DataFrame,
    control: pd.DataFrame,
    flank: int,
    min_mapq: int,
    min_body_reads: int,
) -> pd.DataFrame:
    """Build the A3 strand-free read profile table."""
    refs = set(next(iter(bams.values())).references)
    missing = (set(candidate["chrom"]) | set(control["chrom"])) - refs
    if missing:
        raise SystemExit(f"[FATAL] chrom absent from BAM header: {missing}")
    clen = dict(zip(next(iter(bams.values())).references,
                    next(iter(bams.values())).lengths))
    rows: List[Dict[str, object]] = []
    for group, df in (("candidate", candidate), ("control", control)):
        for i, loc in df.iterrows():
            s0, e0 = int(loc["span_start"]), int(loc["span_end"])
            chrom = str(loc["chrom"])
            fs, n_flank = collect_profile(
                bams, chrom, s0, e0, str(loc["te_strand"]),
                int(clen[chrom]), flank, min_mapq)
            n_u = len(fs)
            front = int((fs < 0.5).sum())
            back = n_u - front
            tail = int((fs >= 0.8).sum())
            mid = int(((fs >= 0.4) & (fs < 0.6)).sum())
            mid8 = int(((fs >= 0.4) & (fs < 0.8)).sum())
            rows.append({
                "set": group,
                "locus_id": (f"{loc['family']}|{chrom}:{s0}-{e0}"
                             f"({loc['te_strand']})#{i}"),
                "family": loc["family"],
                "chrom": chrom,
                "span_start": s0,
                "span_end": e0,
                "span_len_bp": e0 - s0 + 1,
                "n_segments": loc["n_segments"],
                "te_strand": loc["te_strand"],
                "primary_category": loc["primary_category"],
                "dist_tss_bp": loc["dist_tss_bp"],
                "n_unique_total_A1": loc["n_unique_total"],
                "n_umi_total_A1": loc["n_umi_total"],
                "n_unique_body_A3": n_u,
                "n_unique_flank_A3": n_flank,
                "n_unique_region_A3": n_u + n_flank,
                "n_unique_front": front,
                "n_unique_back": back,
                "n_unique_tail_f>=0.8": tail,
                "n_unique_middle_0.4-0.6": mid,
                "n_unique_0.4-0.8": mid8,
                "front_half_ratio": (front / n_u) if n_u else np.nan,
                "tail_quintile_ratio": (tail / (tail + mid)) if (tail + mid)
                else np.nan,
                "flank_containment": (n_u / (n_u + n_flank))
                if (n_u + n_flank) else np.nan,
                "p_binom_front": binomtest(front, n_u, 0.5).pvalue if n_u
                else np.nan,
                "p_binom_tail": binomtest(tail, tail + mid, 0.5).pvalue
                if (tail + mid) else np.nan,
                "f_median": float(np.median(fs)) if n_u else np.nan,
                "span_bp_per_unique_body": ((e0 - s0 + 1) / n_u) if n_u
                else np.nan,
                "low_power": n_u < min_body_reads,
            })
    res = pd.DataFrame(rows)
    res.insert(3, "shared_region_partner", "")
    for i, a in res.iterrows():
        partners = [b["locus_id"] for j, b in res.iterrows()
                    if j != i and noverlap(a, b, flank)]
        res.at[i, "shared_region_partner"] = ";".join(partners)
    return res


def build_threshold_table(res: pd.DataFrame) -> pd.DataFrame:
    """Build the control-set distribution threshold table."""
    metrics = ["front_half_ratio", "tail_quintile_ratio",
               "flank_containment"]
    controls = res[res["set"] == "control"]
    control_ok = controls[~controls["low_power"]]
    rows = []
    for metric in metrics:
        vals = control_ok[metric].dropna()
        rows.append({
            "metric": metric,
            "n_control_all": int(controls[metric].notna().sum()),
            "n_control_low_power": int(controls["low_power"].sum()),
            "n_control_used": len(vals),
            "median": vals.median(),
            "mean": vals.mean(),
            "P05": vals.quantile(0.05),
            "P95": vals.quantile(0.95),
            "P99": vals.quantile(0.99),
        })
    thr = pd.DataFrame(rows)
    cand_mask = res["set"] == "candidate"
    thr["n_candidate_valid"] = [
        int(res.loc[cand_mask, metric].notna().sum()) for metric in metrics]
    thr["n_candidate_above_P95"] = [
        int((res.loc[cand_mask, metric] > row["P95"]).sum())
        for metric, row in zip(metrics, thr.to_dict("records"))]
    thr["n_candidate_below_P05"] = [
        int((res.loc[cand_mask, metric] < row["P05"]).sum())
        for metric, row in zip(metrics, thr.to_dict("records"))]
    return thr


def build_strand_table(
    bams: Dict[str, pysam.AlignmentFile],
    profile: pd.DataFrame,
    flank: int,
    min_mapq: int,
    min_body_reads: int,
) -> pd.DataFrame:
    """Build the A2b strand/flank table from the A3 profile rows."""
    clen = dict(zip(next(iter(bams.values())).references,
                    next(iter(bams.values())).lengths))
    rows: List[Dict[str, object]] = []
    for _, loc in profile.iterrows():
        s0, e0 = int(loc["span_start"]), int(loc["span_end"])
        chrom = str(loc["chrom"])
        n_body, n_sense, n_f5, n_f3, w5c, w3c = collect_strand_flanks(
            bams, chrom, s0, e0, str(loc["te_strand"]),
            int(clen[chrom]), flank, min_mapq)
        frac = (n_sense / n_body) if n_body else np.nan
        rows.append({
            "set": loc["set"],
            "locus_id": loc["locus_id"],
            "family": loc["family"],
            "chrom": chrom,
            "span_start": s0,
            "span_end": e0,
            "span_len_bp": e0 - s0 + 1,
            "te_strand": loc["te_strand"],
            "n_unique_body_A3": loc["n_unique_body_A3"],
            "n_umi_total_A1": loc["n_umi_total_A1"],
            "body_reads": n_body,
            "n_sense": n_sense,
            "frac_sense_to_element": frac,
            "p_binom_sense": binomtest(n_sense, n_body, 0.5).pvalue
            if n_body else np.nan,
            "flank5_reads": n_f5,
            "flank3_reads": n_f3,
            "flank5_minus_flank3": n_f5 - n_f3,
            "flank5_window": f"{w5c[0]}-{w5c[1]}",
            "flank3_window": f"{w3c[0]}-{w3c[1]}",
            "low_power": n_body < min_body_reads,
        })
    return pd.DataFrame(rows)


def read_region_counts(
    bams: Dict[str, pysam.AlignmentFile],
    chrom: str,
    span_start: int,
    span_end: int,
    te_strand: str,
    flank: int,
    min_mapq: int,
) -> pd.DataFrame:
    """Count strand-resolved reads in element and flank regions."""
    half = (span_end - span_start + 1) / 2.0
    if te_strand == "+":
        regions = [
            ("5' flank (2 kb)", span_start - flank, span_start - 1),
            ("element 5' half", span_start, span_start + half - 1),
            ("element 3' half", span_start + half, span_end),
            ("3' flank (2 kb)", span_end + 1, span_end + flank),
        ]
    else:
        regions = [
            ("5' flank (2 kb)", span_end + 1, span_end + flank),
            ("element 5' half", span_start + half, span_end),
            ("element 3' half", span_start, span_start + half - 1),
            ("3' flank (2 kb)", span_start - flank, span_start - 1),
        ]
    counts = {r[0]: {"sense": 0, "opposite": 0} for r in regions}
    for bam in bams.values():
        for read in bam.fetch(chrom, max(0, span_start - flank - 1),
                              span_end + flank + 1):
            if read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < min_mapq:
                continue
            rs, re_ = read.reference_start + 1, read.reference_end
            sense = ((not read.is_reverse) if te_strand == "+"
                     else read.is_reverse)
            key = "sense" if sense else "opposite"
            for name, a, b in regions:
                if rs <= b and re_ >= a:
                    counts[name][key] += 1
    out = []
    for name, a, b in regions:
        width = max(1.0, b - a + 1) / 1000.0
        out.append({
            "region": name, "width_kb": width,
            "sense": counts[name]["sense"],
            "opposite": counts[name]["opposite"],
            "sense_per_kb": counts[name]["sense"] / width,
            "opposite_per_kb": counts[name]["opposite"] / width,
        })
    return pd.DataFrame(out)


def exemplar_label(family: str, chrom: str, start: int, end: int) -> str:
    """Build the exemplar label used in the profile table."""
    return f"{family} chr{chrom}:{start}-{end}"


def choose_exemplars(
    strand: Optional[pd.DataFrame],
    candidate: pd.DataFrame,
    explicit: Optional[str],
) -> List[Dict[str, object]]:
    """Resolve explicit exemplars or derive them from the strand table."""
    if explicit:
        try:
            data = json.loads(explicit)
        except json.JSONDecodeError:
            with open(explicit) as fh:
                data = json.load(fh)
        if not isinstance(data, list) or not data:
            raise SystemExit("[FATAL] --exemplar-loci must be a non-empty JSON list")
        out = []
        for item in data:
            for key in ("family", "chrom", "start", "end", "strand"):
                if key not in item:
                    raise SystemExit(
                        f"[FATAL] exemplar missing key {key!r}")
            out.append({
                "label": exemplar_label(str(item["family"]),
                                        str(item["chrom"]),
                                        int(item["start"]),
                                        int(item["end"])),
                "family": str(item["family"]),
                "chrom": str(item["chrom"]),
                "start": int(item["start"]),
                "end": int(item["end"]),
                "strand": str(item["strand"]),
            })
        return out

    if strand is None or strand.empty:
        cand = candidate.copy()
        cand["_umi"] = pd.to_numeric(cand["n_umi_total"], errors="coerce")
        cand = cand.sort_values("_umi", ascending=False, kind="stable").head(3)
        return [{
            "label": exemplar_label(str(r["family"]), str(r["chrom"]),
                                    int(r["span_start"]), int(r["span_end"])),
            "family": str(r["family"]), "chrom": str(r["chrom"]),
            "start": int(r["span_start"]), "end": int(r["span_end"]),
            "strand": str(r["te_strand"]),
        } for _, r in cand.iterrows()]

    cand = strand[strand["set"] == "candidate"].copy()
    cand["_umi"] = pd.to_numeric(cand["n_umi_total_A1"], errors="coerce")
    cand = cand.sort_values("_umi", ascending=False, kind="stable")
    chosen: List[Dict[str, object]] = []
    if len(cand):
        top = cand.iloc[0]
        chosen.append({
            "label": exemplar_label(str(top["family"]), str(top["chrom"]),
                                    int(top["span_start"]), int(top["span_end"])),
            "family": str(top["family"]), "chrom": str(top["chrom"]),
            "start": int(top["span_start"]), "end": int(top["span_end"]),
            "strand": str(top["te_strand"]),
            "locus_id": top["locus_id"],
        })
    rest = cand.iloc[1:].copy()
    rest["_frac"] = pd.to_numeric(rest["frac_sense_to_element"],
                                  errors="coerce")
    rest = rest[rest["_frac"].notna()]
    if len(rest):
        low = rest.loc[rest["_frac"].idxmin()]
        if not chosen or low["locus_id"] != chosen[0]["locus_id"]:
            chosen.append({
                "label": exemplar_label(str(low["family"]), str(low["chrom"]),
                                        int(low["span_start"]), int(low["span_end"])),
                "family": str(low["family"]), "chrom": str(low["chrom"]),
                "start": int(low["span_start"]), "end": int(low["span_end"]),
                "strand": str(low["te_strand"]),
                "locus_id": low["locus_id"],
            })
    return chosen


def write_commented_tsv(
    path: str,
    comments: Sequence[str],
    df: pd.DataFrame,
    blank_after: bool = False,
    **kwargs,
) -> None:
    """Write comment lines followed by a TSV body."""
    with open(path, "w") as fh:
        for line in comments:
            fh.write("#" + line + "\n")
            if blank_after:
                fh.write("\n")
        df.to_csv(fh, sep="\t", index=False, **kwargs)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Run read-level TE locus screens on sample BAMs.")
    parser.add_argument("-i", "--locus-tsv", required=True,
                        help="Intergenic locus candidate TSV (A1).")
    parser.add_argument("-P", "--panel-tsv", required=True,
                        help="Intergenic dead-panel loci TSV (A1).")
    parser.add_argument("-b", "--sample-bams", required=True,
                        help="JSON dict mapping sample id to BAM path (or a "
                             "path to that JSON file).")
    parser.add_argument("-a", "--anchor-genes", default=None, action="append",
                        help="Anchor genes (comma-joined or repeatable); "
                             "omitted skips the anchor stage.")
    parser.add_argument("-G", "--gene-gtf", default=None,
                        help="Gene annotation GTF (plain or gzipped); required "
                             "when --anchor-genes is given.")
    parser.add_argument("-e", "--exemplar-loci", default=None,
                        help="Optional JSON list of exemplars "
                             "({family,chrom,start,end,strand}); default is "
                             "derived from the strand table.")
    parser.add_argument("-m", "--mapq-unique", type=int, default=250,
                        help="MAPQ threshold for unique reads (default: 250).")
    parser.add_argument("-k", "--flank-kb", type=float, default=2.0,
                        help="Flank width in kb on each side (default: 2).")
    parser.add_argument("-M", "--min-body-reads", type=int, default=50,
                        help="Minimum body reads for power (default: 50).")
    parser.add_argument("-A", "--out-anchor-tsv", required=True,
                        help="Output strand-anchor TSV (A2).")
    parser.add_argument("-S", "--out-strand-tsv", required=True,
                        help="Output strand/flank test TSV (A2b).")
    parser.add_argument("-p", "--out-profile-tsv", required=True,
                        help="Output strand-free profile TSV (A3).")
    parser.add_argument("-t", "--out-thresholds-tsv", required=True,
                        help="Output control-set thresholds TSV (A3).")
    parser.add_argument("-E", "--out-exemplar-tsv", required=True,
                        help="Output exemplar region profile TSV.")
    parser.add_argument("-l", "--log", default=None,
                        help="Optional log file path (stdout always logged).")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Run the read-level screening pipeline end to end."""
    global logger
    args = parse_args(argv)
    logger = setup_logger("screen_reads", stream=sys.stdout,
                          log_file=args.log)
    bams = load_sample_bams(args.sample_bams)
    samples = list(bams)
    flank = int(round(args.flank_kb * 1000))

    anchor_genes = normalize_csv(args.anchor_genes or [])
    if anchor_genes and not args.gene_gtf:
        raise SystemExit(
            "[FATAL] --gene-gtf is required when --anchor-genes is given")
    run_anchor(bams, anchor_genes, args.gene_gtf, args.mapq_unique,
               args.out_anchor_tsv)

    candidate, control = load_sets(args.locus_tsv, args.panel_tsv)
    logger.info("[sets] candidate=%d, control=%d", len(candidate), len(control))

    profile = build_profile_table(
        bams, candidate, control, flank, args.mapq_unique,
        args.min_body_reads)
    write_commented_tsv(args.out_profile_tsv, A3_COMMENTS, profile,
                        float_format="%.6g")
    thresholds = build_threshold_table(profile)
    write_commented_tsv(args.out_thresholds_tsv, A3_THR_COMMENTS, thresholds,
                        float_format="%.6g")
    logger.info("[profile] rows=%d, thresholds=%s", len(profile),
                len(thresholds))

    strand = build_strand_table(
        bams, profile, flank, args.mapq_unique, args.min_body_reads)
    controls = strand[strand["set"] == "control"]
    ctrl_ok = controls[~controls["low_power"]]
    ctrl_vals = pd.to_numeric(ctrl_ok["frac_sense_to_element"],
                              errors="coerce").dropna()
    if len(ctrl_vals):
        p05 = ctrl_vals.quantile(0.05)
        med = ctrl_vals.median()
        p95 = ctrl_vals.quantile(0.95)
    else:
        p05 = med = p95 = float("nan")
    comments = list(A2B_COMMENTS) + [
        A2B_SUMMARY % (med, p05, p95)]
    write_commented_tsv(args.out_strand_tsv, comments, strand,
                        blank_after=True, float_format="%.6g")
    logger.info("[strand] rows=%d, control P05=%.4f, median=%.4f, P95=%.4f",
                len(strand), p05, med, p95)

    exemplars = choose_exemplars(strand, candidate, args.exemplar_loci)
    if not exemplars:
        raise SystemExit("[FATAL] no exemplars could be selected")
    frames = []
    for ex in exemplars:
        df = read_region_counts(
            bams, ex["chrom"], int(ex["start"]), int(ex["end"]),
            ex["strand"], flank, args.mapq_unique)
        df.insert(0, "locus", ex["label"])
        frames.append(df)
    exemplar = pd.concat(frames, ignore_index=True)
    exemplar.to_csv(args.out_exemplar_tsv, sep="\t", index=False)
    logger.info("[wrote] %s (%d rows, %d exemplars)",
                args.out_exemplar_tsv, len(exemplar), len(exemplars))

    for bam in bams.values():
        bam.close()


if __name__ == "__main__":
    main()
