#!/usr/bin/env python3
"""Annotate TE subfamily RepeatMasker copies relative to Ensembl gene models.

Reads a RepeatMasker GTF and a gene GTF, classifies every copy of the
requested TE subfamilies into a genomic position category using
strand-aware TSS windows, and writes a per-copy table plus a per-unit
summary table.

Category priority (highest first): promoter_proximal, five_prime_utr,
CDS, three_prime_utr, exon_other, intron, upstream_5kb, downstream_5kb,
intergenic.
"""
import argparse
import gzip
import logging
import os
from bisect import bisect_left
from collections import defaultdict
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

logger = logging.getLogger(__name__)

CAT_ORDER: List[str] = [
    "promoter_proximal", "five_prime_utr", "CDS", "three_prime_utr",
    "exon_other", "intron", "upstream_5kb", "downstream_5kb", "intergenic",
]
CAT_RANK: Dict[str, int] = {c: i for i, c in enumerate(CAT_ORDER)}

PROMOTER_UP: int = 2000
PROMOTER_DOWN: int = 500
FLANK: int = 5000

PER_COPY_COLS: List[str] = [
    "unit", "copy_id", "chrom", "start", "end", "length_bp", "te_strand",
    "primary_category", "gene_id", "gene_name", "gene_strand", "relation",
    "n_genes_hit", "nearest_gene", "dist_tss_bp", "read_through_compatible",
]
SUMMARY_COLS: List[str] = [
    "unit", "primary_category", "n_entries", "n_sense", "n_antisense",
    "pct_of_unit", "n_read_through_compatible",
]

GeneInfo = Dict[str, Any]
Entry = Dict[str, Any]


def open_text(path: str):
    """Open a text file, transparently handling gzip-compressed inputs."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path)


def parse_attrs(attr_str: str) -> Dict[str, str]:
    """Parse a GTF attribute column into a key -> value dict."""
    attrs: Dict[str, str] = {}
    for part in attr_str.strip().split(";"):
        part = part.strip()
        if not part:
            continue
        if " " in part:
            k, v = part.split(" ", 1)
            attrs[k] = v.strip().strip('"')
    return attrs


def merge_intervals(intervals: Sequence[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Merge overlapping or adjacent 1-based intervals into a sorted list."""
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged: List[List[int]] = [[ordered[0][0], ordered[0][1]]]
    for s, e in ordered[1:]:
        if s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged]


def overlaps_merged(merged: Sequence[Tuple[int, int]], start: int, end: int) -> bool:
    """Return True if [start, end] overlaps any interval in a sorted merged list."""
    if not merged:
        return False
    lo, hi = 0, len(merged)
    while lo < hi:
        mid = (lo + hi) // 2
        if merged[mid][1] < start:
            lo = mid + 1
        else:
            hi = mid
    return lo < len(merged) and merged[lo][0] <= end


def parse_gene_gtf(
    path: str,
) -> Tuple[Dict[str, GeneInfo], Dict[str, List[Tuple[int, int, str]]],
           Dict[str, List[Tuple[int, str, str]]], Dict[str, List[int]]]:
    """Stream a gene GTF and build per-gene interval sets plus TSS indexes."""
    gene_info: Dict[str, GeneInfo] = {}
    transcript_tss: Dict[str, Tuple[int, int, str]] = {}

    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            chrom, _src, feature, start_s, end_s, _score, strand, _frame, attr_str = fields
            start, end = int(start_s), int(end_s)
            attrs = parse_attrs(attr_str)
            gene_id = attrs.get("gene_id")
            if not gene_id:
                continue
            gene_name = attrs.get("gene_name", gene_id)

            if gene_id not in gene_info:
                gene_info[gene_id] = {
                    "chrom": chrom, "strand": strand, "gene_name": gene_name,
                    "exons": [], "cds": [], "utr5": [], "utr3": [],
                    "gene_span_start": start, "gene_span_end": end,
                    "exon_span_start": None, "exon_span_end": None,
                }
            gi = gene_info[gene_id]
            if "gene_name" in attrs:
                gi["gene_name"] = gene_name

            if feature == "gene":
                gi["gene_span_start"] = min(gi["gene_span_start"], start)
                gi["gene_span_end"] = max(gi["gene_span_end"], end)
            elif feature == "transcript":
                tid = attrs.get("transcript_id")
                if tid:
                    tss = start if strand == "+" else end
                    tes = end if strand == "+" else start
                    transcript_tss[tid] = (tss, tes, gene_id)
            elif feature == "exon":
                gi["exons"].append((start, end))
                if gi["exon_span_start"] is None:
                    gi["exon_span_start"] = start
                    gi["exon_span_end"] = end
                else:
                    gi["exon_span_start"] = min(gi["exon_span_start"], start)
                    gi["exon_span_end"] = max(gi["exon_span_end"], end)
            elif feature == "CDS":
                gi["cds"].append((start, end))
            elif feature == "five_prime_utr":
                gi["utr5"].append((start, end))
            elif feature == "three_prime_utr":
                gi["utr3"].append((start, end))

    chrom_genes: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
    chrom_tss: Dict[str, List[Tuple[int, str, str]]] = defaultdict(list)
    for gene_id, gi in gene_info.items():
        if gi["exons"]:
            gi["span_start"] = gi["exon_span_start"]
            gi["span_end"] = gi["exon_span_end"]
        else:
            gi["span_start"] = gi["gene_span_start"]
            gi["span_end"] = gi["gene_span_end"]
        gi["exons_merged"] = merge_intervals(gi["exons"])
        gi["cds_merged"] = merge_intervals(gi["cds"])
        gi["utr5_merged"] = merge_intervals(gi["utr5"])
        gi["utr3_merged"] = merge_intervals(gi["utr3"])
        gi["tss_list"] = []
        chrom_genes[gi["chrom"]].append((gi["span_start"], gi["span_end"], gene_id))
    for tid, (tss, tes, gene_id) in transcript_tss.items():
        if gene_id in gene_info:
            gene_info[gene_id]["tss_list"].append(tss)
            chrom_tss[gene_info[gene_id]["chrom"]].append(
                (tss, gene_id, gene_info[gene_id]["strand"]))
    for chrom in chrom_genes:
        chrom_genes[chrom].sort()
    for chrom in chrom_tss:
        chrom_tss[chrom].sort()
    chrom_tss_pos = {c: [t[0] for t in lst] for c, lst in chrom_tss.items()}
    logger.info("Parsed gene GTF: %d genes, %d transcripts",
                len(gene_info), len(transcript_tss))
    return gene_info, chrom_genes, chrom_tss, chrom_tss_pos


def parse_rmsk_gtf(path: str, units: Sequence[str]) -> List[Entry]:
    """Stream a RepeatMasker GTF and collect copies of the requested units."""
    wanted = set(units)
    entries: List[Entry] = []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            chrom, _src, _feat, start_s, end_s, _score, strand, _frame, attr_str = fields
            attrs = parse_attrs(attr_str)
            unit = attrs.get("gene_id")
            if unit not in wanted:
                continue
            entries.append({
                "unit": unit,
                "copy_id": attrs.get("transcript_id"),
                "chrom": chrom[3:] if chrom.startswith("chr") else chrom,
                "start": int(start_s),
                "end": int(end_s),
                "strand": strand,
            })
    logger.info("Parsed rmsk GTF: %d entries for %d units", len(entries), len(wanted))
    return entries


def classify_entry(
    start: int,
    end: int,
    mid: float,
    overlapping: Sequence[str],
    flank: Sequence[Tuple[int, str]],
    gene_info: Dict[str, GeneInfo],
) -> Tuple[Optional[str], str, int]:
    """Resolve the primary category, best gene, and hit count for one copy."""
    hit_rows: List[Tuple[int, float, str, str]] = []
    for gid in overlapping:
        gi = gene_info[gid]
        cat: Optional[str] = None
        for tss in gi["tss_list"]:
            if gi["strand"] == "+":
                w_start, w_end = tss - PROMOTER_UP, tss + PROMOTER_DOWN
            else:
                w_start, w_end = tss - PROMOTER_DOWN, tss + PROMOTER_UP
            if start <= w_end and end >= w_start:
                cat = "promoter_proximal"
                break
        if cat is None and overlaps_merged(gi["utr5_merged"], start, end):
            cat = "five_prime_utr"
        if cat is None and overlaps_merged(gi["cds_merged"], start, end):
            cat = "CDS"
        if cat is None and overlaps_merged(gi["utr3_merged"], start, end):
            cat = "three_prime_utr"
        if cat is None and overlaps_merged(gi["exons_merged"], start, end):
            cat = "exon_other"
        if cat is None:
            cat = "intron"
        d_tss = min((abs(mid - t) for t in gi["tss_list"]), default=float("inf"))
        hit_rows.append((CAT_RANK[cat], d_tss, gid, cat))

    if hit_rows:
        hit_rows.sort()
        _rank, _dtss, best_gid, best_cat = hit_rows[0]
        return best_gid, best_cat, len(overlapping)

    if flank:
        prom_hits: List[Tuple[float, int, str]] = []
        for gap, gid in flank:
            gi = gene_info[gid]
            for tss in gi["tss_list"]:
                if gi["strand"] == "+":
                    w_start, w_end = tss - PROMOTER_UP, tss + PROMOTER_DOWN
                else:
                    w_start, w_end = tss - PROMOTER_DOWN, tss + PROMOTER_UP
                if start <= w_end and end >= w_start:
                    prom_hits.append((abs(mid - tss), gap, gid))
                    break
        if prom_hits:
            prom_hits.sort()
            _d, _g, best_gid = prom_hits[0]
            return best_gid, "promoter_proximal", len(flank)
        flank_sorted = sorted(flank)
        _gap, best_gid = flank_sorted[0]
        gi = gene_info[best_gid]
        if gi["strand"] == "+":
            best_cat = "upstream_5kb" if end < gi["span_start"] else "downstream_5kb"
        else:
            best_cat = "upstream_5kb" if start > gi["span_end"] else "downstream_5kb"
        return best_gid, best_cat, len(flank)

    return None, "intergenic", 0


def find_nearest_tss(
    mid: float,
    tss_list: Sequence[Tuple[int, str, str]],
    tss_pos: Sequence[int],
    gene_info: Dict[str, GeneInfo],
) -> Tuple[Optional[str], Optional[int]]:
    """Return the nearest gene by TSS and the signed distance in bp."""
    if not tss_pos:
        return None, None
    idx = bisect_left(tss_pos, mid)
    best_d = float("inf")
    nearest_gene: Optional[str] = None
    nearest_tss: Optional[int] = None
    for j in (idx - 1, idx):
        if 0 <= j < len(tss_pos):
            d = abs(mid - tss_pos[j])
            if d < best_d:
                best_d = d
                nearest_gene = tss_list[j][1]
                nearest_tss = tss_list[j][0]
    if nearest_gene is None or nearest_tss is None:
        return None, None
    sign = 1 if gene_info[nearest_gene]["strand"] == "+" else -1
    return nearest_gene, int(round((mid - nearest_tss) * sign))


def annotate_entries(
    entries: Sequence[Entry],
    gene_info: Dict[str, GeneInfo],
    chrom_genes: Dict[str, List[Tuple[int, int, str]]],
    chrom_tss: Dict[str, List[Tuple[int, str, str]]],
    chrom_tss_pos: Dict[str, List[int]],
) -> List[Dict[str, Any]]:
    """Annotate every TE copy with its position category and host gene."""
    per_copy_rows: List[Dict[str, Any]] = []
    for e in entries:
        chrom = e["chrom"]
        start, end = e["start"], e["end"]
        mid = (start + end) / 2.0

        overlapping: List[str] = []
        flank: List[Tuple[int, str]] = []
        for gs, ge, gid in chrom_genes.get(chrom, []):
            if gs <= end and ge >= start:
                overlapping.append(gid)
            else:
                gap = (start - ge) if ge < start else (gs - end)
                if gap <= FLANK:
                    flank.append((gap, gid))

        best_gid, best_cat, n_genes_hit = classify_entry(
            start, end, mid, overlapping, flank, gene_info)

        nearest_gene, dist_tss = find_nearest_tss(
            mid, chrom_tss.get(chrom, []), chrom_tss_pos.get(chrom, []), gene_info)

        if best_gid:
            gi = gene_info[best_gid]
            relation = "sense" if e["strand"] == gi["strand"] else "antisense"
            gene_name = gi["gene_name"]
            gene_strand = gi["strand"]
        else:
            relation = "NA"
            gene_name = "NA"
            gene_strand = "NA"

        rtc = 1 if (best_cat in {"five_prime_utr", "CDS", "three_prime_utr",
                                 "exon_other", "intron"} and relation == "sense") else 0

        per_copy_rows.append({
            "unit": e["unit"], "copy_id": e["copy_id"], "chrom": chrom,
            "start": start, "end": end, "length_bp": end - start + 1,
            "te_strand": e["strand"], "primary_category": best_cat,
            "gene_id": best_gid if best_gid else "NA",
            "gene_name": gene_name, "gene_strand": gene_strand,
            "relation": relation, "n_genes_hit": n_genes_hit,
            "nearest_gene": nearest_gene if nearest_gene else "NA",
            "dist_tss_bp": dist_tss if dist_tss is not None else "NA",
            "read_through_compatible": rtc,
        })
    return per_copy_rows


def build_summary(
    per_copy_rows: Sequence[Dict[str, Any]],
    units: Sequence[str],
) -> List[Dict[str, Any]]:
    """Aggregate per-copy rows into per-unit, per-category summary rows."""
    summary_rows: List[Dict[str, Any]] = []
    for u in units:
        u_rows = [r for r in per_copy_rows if r["unit"] == u]
        u_total = len(u_rows)
        for cat in CAT_ORDER:
            c_rows = [r for r in u_rows if r["primary_category"] == cat]
            if not c_rows:
                continue
            n = len(c_rows)
            summary_rows.append({
                "unit": u, "primary_category": cat, "n_entries": n,
                "n_sense": sum(1 for r in c_rows if r["relation"] == "sense"),
                "n_antisense": sum(1 for r in c_rows if r["relation"] == "antisense"),
                "pct_of_unit": round(n / u_total * 100, 1),
                "n_read_through_compatible": sum(
                    1 for r in c_rows if r["read_through_compatible"] == 1),
            })
        summary_rows.append({
            "unit": u, "primary_category": "TOTAL", "n_entries": u_total,
            "n_sense": sum(1 for r in u_rows if r["relation"] == "sense"),
            "n_antisense": sum(1 for r in u_rows if r["relation"] == "antisense"),
            "pct_of_unit": 100.0,
            "n_read_through_compatible": sum(
                1 for r in u_rows if r["read_through_compatible"] == 1),
        })
    return summary_rows


def write_tsv(path: str, cols: Sequence[str], rows: Iterable[Dict[str, Any]]) -> None:
    """Write a list of row dicts as a tab-separated table with a header."""
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")


def normalize_list(values: Sequence[str]) -> List[str]:
    """Flatten repeatable and comma-joined CLI values into one list."""
    out: List[str] = []
    for v in values:
        out.extend(part.strip() for part in v.split(",") if part.strip())
    return out


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Annotate TE subfamily copies relative to gene models.")
    parser.add_argument("--rmsk-gtf", required=True,
                        help="RepeatMasker GTF with TE subfamily copies.")
    parser.add_argument("--gene-gtf", required=True,
                        help="Gene annotation GTF (plain or gzipped).")
    parser.add_argument("--units", required=True, action="append",
                        help="TE subfamily names (comma-joined or repeatable).")
    parser.add_argument("--out-per-copy", required=True,
                        help="Output per-copy annotation TSV.")
    parser.add_argument("--out-summary", required=True,
                        help="Output per-unit summary TSV.")
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Run the annotation pipeline end to end."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    args = parse_args(argv)
    units = normalize_list(args.units)
    gene_info, chrom_genes, chrom_tss, chrom_tss_pos = parse_gene_gtf(args.gene_gtf)
    entries = parse_rmsk_gtf(args.rmsk_gtf, units)
    per_copy_rows = annotate_entries(
        entries, gene_info, chrom_genes, chrom_tss, chrom_tss_pos)
    write_tsv(args.out_per_copy, PER_COPY_COLS, per_copy_rows)
    summary_rows = build_summary(per_copy_rows, units)
    write_tsv(args.out_summary, SUMMARY_COLS, summary_rows)
    logger.info("Wrote %s (%d rows)", args.out_per_copy, len(per_copy_rows))
    logger.info("Wrote %s (%d rows)", args.out_summary, len(summary_rows))


if __name__ == "__main__":
    main()
