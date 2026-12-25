#!/usr/bin/env python3
"""Annotate ecDNA breakpoint-family loci with genes.

For each family in the breakpoint_families TSV, lists all genes overlapping
the family's spanned locus, tagging each as ``full`` (gene entirely inside the
locus) or ``partial`` (gene extends beyond it). Writes a gene-level TSV and an
exon/UTR structure TSV. The GTF is streamed once (plain or gzipped).

Parameters
----------
--families-tsv : TSV from breakpoint_families.py
--ecdna-dir : directory containing <sample>/decoil/reconstruct.ecDNA.filtered.bed
--samples : sample names, repeatable
--gtf : GENCODE GTF (plain or .gz)
--out : output TSV path
--log : optional log file path
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
from collections import defaultdict

from _ecdnalib import setup_logger

logger = setup_logger("annotate_family_genes")


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    p.add_argument("--families-tsv", required=True)
    p.add_argument("--ecdna-dir", required=True)
    p.add_argument("--samples", action="append", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("-l", "--log", default=None, help="Optional log file path")
    return p.parse_args(argv)


def family_spans(families_tsv, ecdna_dir, samples):
    circles = {}
    for s in samples:
        path = os.path.join(ecdna_dir, s, "decoil",
                            "reconstruct.ecDNA.filtered.bed")
        with open(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                f = line.split("\t")
                circles.setdefault((s, f[3]), []).append(
                    (f[0], int(f[1]), int(f[2])))
    spans = {}
    with open(families_tsv) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if not row.get("members"):
                continue
            members = [(m.split(":circ")[0], m.split(":circ")[1])
                       for m in row["members"].split(";")]
            frags = [f for m in members for f in circles[m]]
            spans[row["family"]] = (frags[0][0],
                                    min(f[1] for f in frags),
                                    max(f[2] for f in frags))
    return spans


def open_text(path: str):
    """Open a plain or gzipped text file."""
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def load_family_features(gtf, spans):
    """Stream the GTF once and collect gene / exon / UTR rows per family.

    Returns ``(genes, blocks)`` mapping family id to ordered record lists:
    genes = ``(name, start, end, full|partial)``; blocks =
    ``(gene, block_type, start, end, strand)``.
    """
    by_chrom = defaultdict(list)
    for fam, (chrom, lo, hi) in spans.items():
        by_chrom[chrom].append((fam, lo, hi))
    genes = defaultdict(list)
    blocks = defaultdict(list)
    if not spans:
        return genes, blocks
    with open_text(gtf) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            feature = f[2]
            if feature not in ("gene", "exon", "UTR"):
                continue
            regions = by_chrom.get(f[0])
            if not regions:
                continue
            start, end = int(f[3]), int(f[4])
            hits = [(fam, lo, hi) for fam, lo, hi in regions
                    if end >= lo and start <= hi]
            if not hits:
                continue
            attr = f[8]
            if feature == "gene":
                m = re.search(r'gene_name "([^"]+)"', attr)
                if m:
                    name = m.group(1)
                else:
                    m2 = re.search(r'gene_id "([^"]+)"', attr)
                    if not m2:
                        continue
                    name = m2.group(1)
                for fam, lo, hi in hits:
                    tag = "full" if (start >= lo and end <= hi) else "partial"
                    genes[fam].append((name, start, end, tag))
            else:
                m = re.search(r'gene_name "([^"]+)"', attr)
                if not m:
                    continue
                for fam, lo, hi in hits:
                    blocks[fam].append((m.group(1), feature, start, end, f[6]))
    return genes, blocks


def merge_exons(blocks):
    """Merge exon rows per gene into canonical intron-exon structure."""
    per = {}
    for gene, btype, start, end, strand in blocks:
        per.setdefault(gene, {"exons": [], "UTRs": [], "strand": strand})
        key = "UTRs" if btype == "UTR" else "exons"
        per[gene][key].append((start, end))
    for gene, d in per.items():
        ex = sorted(d["exons"])
        merged = []
        for s, e in ex:
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        d["exons"] = merged
    return per


def main(argv=None):
    args = parse_args(argv)
    logger = setup_logger("annotate_family_genes", log_file=args.log)
    spans = family_spans(args.families_tsv, args.ecdna_dir, args.samples)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    struct_path = os.path.splitext(args.out)[0] + "_structures.tsv"
    genes_by_fam, blocks_by_fam = load_family_features(args.gtf, spans)
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["family", "locus", "gene", "gene_start", "gene_end",
                    "containment"])
        n_blocks = 0
        with open(struct_path, "w", newline="") as fs:
            ws = csv.writer(fs, delimiter="\t")
            ws.writerow(["family", "gene", "block_type", "start", "end",
                         "strand"])
            for fam in sorted(spans, key=int):
                chrom, lo, hi = spans[fam]
                genes = genes_by_fam.get(fam, [])
                logger.info("family %s %s:%s-%s -> %d genes",
                            fam, chrom, f"{lo:,}", f"{hi:,}", len(genes))
                for name, gs, ge, tag in genes:
                    w.writerow([fam, f"{chrom}:{lo:,}-{hi:,}", name, gs, ge,
                                tag])
                blocks = merge_exons(blocks_by_fam.get(fam, []))
                for gene, d in blocks.items():
                    for btype in ("exons", "UTRs"):
                        for s, e in d[btype]:
                            ws.writerow([fam, gene, btype, s, e, d["strand"]])
                            n_blocks += 1
    logger.info("Wrote %s (%d structure rows) and %s",
                args.out, n_blocks, struct_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
