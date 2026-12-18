#!/usr/bin/env python3
"""Assign BAM molecules from TE copies to cell types via CB/UB tags.

For each copy in the per-copy read-support table and each sample BAM:
fetch primary alignments overlapping the interval, keep MAPQ-unique reads
carrying both CB and UB tags, and attribute each distinct (CB, UB)
molecule to the cell type of its barcode. Barcodes absent from the
sample's QC-passed cell map are labelled "unassigned".

Outputs: a long cell-type table (including an "all" category), a top-loci
per-cell-type table, and a per-entry checkpoint table for resume support.
"""
import argparse
import json
import logging
import os
import time
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import pysam

logger = logging.getLogger(__name__)

MAPQ_UNIQUE: int = 250
UNASSIGNED: str = "unassigned"
DEFAULT_CATS: List[str] = [
    "promoter_proximal", "upstream_5kb", "downstream_5kb", "intergenic",
]

CELLTYPE_COLS: List[str] = [
    "cell_type", "sample", "primary_category", "n_molecules", "n_cells",
]
TOP_LOCI_COLS: List[str] = [
    "copy_id", "primary_category", "chrom", "start", "end",
    "sample", "cell_type", "n_molecules", "n_cells",
]
CHECKPOINT_COLS: List[str] = [
    "copy_id", "sample", "cell_type", "n_molecules", "cb_list",
]

Entry = Dict[str, str]
CountResult = Dict[str, Tuple[int, Set[str]]]


def read_tsv(path: str) -> List[Dict[str, str]]:
    """Read a tab-separated table into a list of row dicts."""
    rows: List[Dict[str, str]] = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            vals = line.rstrip("\n").split("\t")
            rows.append(dict(zip(header, vals)))
    return rows


def load_cell_map(path: str) -> Tuple[Dict[Tuple[str, str], str], List[str]]:
    """Return dict[(sample_id, barcode)] -> cell_type and ordered cell types."""
    cmap: Dict[Tuple[str, str], str] = {}
    cell_types: Set[str] = set()
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            vals = line.rstrip("\n").split("\t")
            r = dict(zip(header, vals))
            cmap[(r["sample_id"], r["barcode"])] = r["cell_type"]
            cell_types.add(r["cell_type"])
    ordered = sorted(cell_types) + [UNASSIGNED]
    return cmap, ordered


def load_entries(per_copy_tsv: str) -> List[Entry]:
    """Load per-copy rows from the read-support table."""
    return read_tsv(per_copy_tsv)


def count_entry(
    bam: pysam.AlignmentFile,
    sample_id: str,
    cmap: Dict[Tuple[str, str], str],
    chrom: str,
    start: int,
    end: int,
) -> Optional[CountResult]:
    """Return dict[cell_type] -> (n_molecules, set_of_cbs) for one entry.

    A molecule is a distinct (CB, UB) pair among MAPQ-unique primary reads
    carrying both tags; reads missing either tag are skipped. Returns None
    when the contig is absent from the BAM.
    """
    if chrom not in bam.references:
        return None
    mols: Dict[str, Set[Tuple[str, str]]] = {}
    cbs: Dict[str, Set[str]] = {}
    for read in bam.fetch(chrom, start - 1, end):
        if read.is_secondary or read.is_supplementary:
            continue
        if read.mapping_quality < MAPQ_UNIQUE:
            continue
        ub = read.get_tag("UB") if read.has_tag("UB") else None
        cb = read.get_tag("CB") if read.has_tag("CB") else None
        if ub is None or cb is None:
            continue
        ct = cmap.get((sample_id, cb), UNASSIGNED)
        mols.setdefault(ct, set()).add((cb, ub))
        cbs.setdefault(ct, set()).add(cb)
    out: CountResult = {}
    for ct, m in mols.items():
        out[ct] = (len(m), cbs.get(ct, set()))
    return out


def load_checkpoint(
    checkpoint_tsv: str,
    entries: Sequence[Entry],
) -> Tuple[Set[str], Dict[Tuple[str, str, str], List[Any]]]:
    """Reload a checkpoint table into done copy_ids and aggregate counts."""
    done: Set[str] = set()
    agg: Dict[Tuple[str, str, str], List[Any]] = {}
    if not os.path.exists(checkpoint_tsv):
        return done, agg
    cat_by_copy = {e["copy_id"]: e["primary_category"] for e in entries}
    with open(checkpoint_tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            vals = line.rstrip("\n").split("\t")
            r = dict(zip(header, vals))
            done.add(r["copy_id"])
            cat = cat_by_copy.get(r["copy_id"])
            if cat is None:
                continue
            key = (r["sample"], cat, r["cell_type"])
            a = agg.setdefault(key, [0, set()])
            a[0] += int(r["n_molecules"])
            if r["cb_list"]:
                a[1].update(r["cb_list"].split(","))
    return done, agg


def process_entries(
    todo: Sequence[Entry],
    bams: Dict[str, pysam.AlignmentFile],
    cmap: Dict[Tuple[str, str], str],
    checkpoint_tsv: str,
    agg: Dict[Tuple[str, str, str], List[Any]],
) -> None:
    """Count pending entries per sample, appending checkpoint rows."""
    samples = list(bams)
    write_header = not os.path.exists(checkpoint_tsv)
    fh = open(checkpoint_tsv, "a")
    try:
        if write_header:
            fh.write("\t".join(CHECKPOINT_COLS) + "\n")
            fh.flush()
        t0 = time.time()
        for i, e in enumerate(todo, 1):
            chrom = e["chrom"]
            start = int(e["start"])
            end = int(e["end"])
            cat = e["primary_category"]
            for sample in samples:
                res = count_entry(bams[sample], sample, cmap, chrom, start, end)
                if res is None:
                    continue
                for ct, (n_mol, cb_set) in res.items():
                    fh.write("\t".join([
                        e["copy_id"], sample, ct, str(n_mol),
                        ",".join(sorted(cb_set)),
                    ]) + "\n")
                    key = (sample, cat, ct)
                    a = agg.setdefault(key, [0, set()])
                    a[0] += n_mol
                    a[1].update(cb_set)
            fh.flush()
            if i % 20 == 0 or i == len(todo):
                elapsed = time.time() - t0
                logger.info("  %d/%d done (%.0fs)", i, len(todo), elapsed)
    finally:
        fh.close()


def add_all_category(
    agg: Dict[Tuple[str, str, str], List[Any]],
    samples: Sequence[str],
    cell_types: Sequence[str],
    cats: Sequence[str],
) -> None:
    """Add "all" category rows summing molecules across categories."""
    for sample in samples:
        for ct in cell_types:
            n_mol = 0
            cb_set: Set[str] = set()
            for cat in cats:
                a = agg.get((sample, cat, ct))
                if a is not None:
                    n_mol += a[0]
                    cb_set.update(a[1])
            agg[(sample, "all", ct)] = [n_mol, cb_set]


def write_celltype_table(
    path: str,
    agg: Dict[Tuple[str, str, str], List[Any]],
    samples: Sequence[str],
    cell_types: Sequence[str],
    cats: Sequence[str],
) -> None:
    """Write the long cell-type table including the "all" category."""
    with open(path, "w") as fh:
        fh.write("\t".join(CELLTYPE_COLS) + "\n")
        for ct in cell_types:
            for sample in samples:
                for cat in ["all"] + list(cats):
                    a = agg.get((sample, cat, ct), [0, set()])
                    fh.write("\t".join([
                        ct, sample, cat, str(a[0]), str(len(a[1])),
                    ]) + "\n")


def umi_total(row: Entry) -> int:
    """Return the total UMI count for a row, treating NA as zero."""
    v = row["n_umi_total"]
    return 0 if v == "NA" else int(v)


def write_top_loci(
    path: str,
    entries: Sequence[Entry],
    bams: Dict[str, pysam.AlignmentFile],
    cmap: Dict[Tuple[str, str], str],
    cell_types: Sequence[str],
    top_n: int,
) -> None:
    """Write per-cell-type molecule counts for the top-N copies by UMI total."""
    samples = list(bams)
    top = sorted(entries, key=umi_total, reverse=True)[:top_n]
    logger.info("Top-%d loci by n_umi_total:", top_n)
    for e in top:
        logger.info("  %s (%s) n_umi_total=%s",
                    e["copy_id"], e["primary_category"], e["n_umi_total"])
    with open(path, "w") as fh:
        fh.write("\t".join(TOP_LOCI_COLS) + "\n")
        for e in top:
            chrom = e["chrom"]
            start = int(e["start"])
            end = int(e["end"])
            for sample in samples:
                res = count_entry(bams[sample], sample, cmap, chrom, start, end)
                if res is None:
                    continue
                for ct in cell_types:
                    if ct not in res:
                        continue
                    n_mol, cb_set = res[ct]
                    if n_mol == 0:
                        continue
                    fh.write("\t".join([
                        e["copy_id"], e["primary_category"], chrom,
                        str(start), str(end), sample, ct,
                        str(n_mol), str(len(cb_set)),
                    ]) + "\n")


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description="Assign BAM molecules from TE copies to cell types.")
    parser.add_argument("--per-copy-tsv", required=True,
                        help="Per-copy read-support TSV.")
    parser.add_argument("--cell-map-tsv", required=True,
                        help="Barcode to cell-type map TSV.")
    parser.add_argument("--sample-bams", required=True,
                        help="JSON dict mapping sample id to BAM path.")
    parser.add_argument("--out-celltype-tsv", required=True,
                        help="Output long cell-type table TSV.")
    parser.add_argument("--out-top-loci-tsv", required=True,
                        help="Output top-loci per-cell-type table TSV.")
    parser.add_argument("--out-checkpoint-tsv", required=True,
                        help="Output checkpoint TSV for resume support.")
    parser.add_argument("--cats", action="append", default=None,
                        help="Read-compatible categories (comma-joined or "
                             "repeatable; default: %s)." % ",".join(DEFAULT_CATS))
    parser.add_argument("--top-n", type=int, default=8,
                        help="Number of top loci to report (default: 8).")
    return parser.parse_args(argv)


def normalize_list(values: Sequence[str]) -> List[str]:
    """Flatten repeatable and comma-joined CLI values into one list."""
    out: List[str] = []
    for v in values:
        out.extend(part.strip() for part in v.split(",") if part.strip())
    return out


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Run the cell-type assignment pipeline end to end."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    args = parse_args(argv)
    cats = normalize_list(args.cats) if args.cats else list(DEFAULT_CATS)
    sample_bams: Dict[str, str] = json.loads(args.sample_bams)
    samples = list(sample_bams)

    cmap, cell_types = load_cell_map(args.cell_map_tsv)
    logger.info("Cell map: %d cells, %d cell types + unassigned",
                len(cmap), len(cell_types) - 1)
    entries = load_entries(args.per_copy_tsv)
    logger.info("Entries: %d", len(entries))

    done, agg = load_checkpoint(args.out_checkpoint_tsv, entries)
    if done:
        logger.info("Resuming: %d entries already done", len(done))
    todo = [e for e in entries if e["copy_id"] not in done]
    logger.info("To process: %d", len(todo))

    bams = {s: pysam.AlignmentFile(p, "rb") for s, p in sample_bams.items()}
    try:
        process_entries(todo, bams, cmap, args.out_checkpoint_tsv, agg)
        add_all_category(agg, samples, cell_types, cats)
        write_celltype_table(args.out_celltype_tsv, agg, samples, cell_types, cats)
        logger.info("Wrote %s", args.out_celltype_tsv)
        write_top_loci(args.out_top_loci_tsv, entries, bams, cmap,
                       cell_types, args.top_n)
        logger.info("Wrote %s", args.out_top_loci_tsv)
    finally:
        for bam in bams.values():
            bam.close()


if __name__ == "__main__":
    main()
