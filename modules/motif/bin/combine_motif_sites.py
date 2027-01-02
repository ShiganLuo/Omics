#!/usr/bin/env python3
"""Combine per-region-set motif_scan site BEDs into one BED6 + meta table.

Each input BED comes from motif_scan.py ({set}.motif_sites.bed, BED6 with a
header line, name column ``{matrix}@{region}``). The combined BED6 carries the
motif display name (from the MEME file's MOTIF line) in column 4; the meta
table keeps the raw matrix id and the region-set name for every site.

Usage:
    python combine_motif_sites.py -i promoter.bed peak.bed -s promoter peak \\
        -m motifs.meme -f genome.fa.fai -o outdir/ --prefix motif_sites_combined -l run.log
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from _motiflib import setup_logger  # noqa: E402


def parse_meme_names(path: Path) -> Dict[str, str]:
    """Return matrix id -> display name from MEME ``MOTIF <id> <name>`` lines."""
    names: Dict[str, str] = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("MOTIF"):
                continue
            parts = line.strip().split()
            if len(parts) >= 2:
                names[parts[1]] = parts[2] if len(parts) >= 3 else parts[1]
    return names


def read_chrom_order(path: Optional[Path]) -> Dict[str, int]:
    """Return chrom -> rank from a FASTA .fai index (empty when not given)."""
    if path is None:
        return {}
    order: Dict[str, int] = {}
    with open(path) as fh:
        for i, line in enumerate(fh):
            order[line.split("\t")[0]] = i
    return order


def read_sites(path: Path, set_name: str, names: Dict[str, str]) -> List[tuple]:
    """Read one motif_scan sites BED into combined-row tuples."""
    rows: List[tuple] = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "chrom":
                continue
            matrix = f[3].split("@")[0]
            disp = names.get(matrix, matrix)
            rows.append((f[0], f[1], f[2], disp, f[4], f[5], matrix, set_name))
    return rows


def chrom_sort_key(row: tuple, order: Dict[str, int]):
    """Sort by FASTA index chrom order when available, then start."""
    return (order.get(row[0], len(order)), row[0], int(row[1]))


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("-i", "--inputs", nargs="+", required=True, type=Path,
                    help="per-set motif_sites.bed files in set order")
    ap.add_argument("-s", "--sets", nargs="+", required=True,
                    help="region-set names, same order as --inputs")
    ap.add_argument("-m", "--motif-file", required=True, type=Path,
                    help="MEME motif file (matrix id -> display name)")
    ap.add_argument("-n", "--names-json", default="{}",
                    help="JSON dict of matrix id -> display name overriding MEME names")
    ap.add_argument("-f", "--fai", type=Path, default=None,
                    help="optional genome .fai for chromosome ordering")
    ap.add_argument("-o", "--outdir", required=True, type=Path)
    ap.add_argument("-p", "--prefix", default="motif_sites_combined",
                    help="output file prefix")
    ap.add_argument("-l", "--log", type=Path, default=None)
    args = ap.parse_args(argv)
    if len(args.inputs) != len(args.sets):
        ap.error("--inputs and --sets must have the same length")

    if args.log is not None:
        args.log.parent.mkdir(parents=True, exist_ok=True)
    logger = setup_logger("MotifCombineSites", log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")

    names = parse_meme_names(args.motif_file)
    if not names:
        logger.error(f"no MOTIF lines in {args.motif_file} (MEME format expected)")
        return 1
    overrides = json.loads(args.names_json or "{}")
    names.update({str(k): str(v) for k, v in overrides.items()})
    order = read_chrom_order(args.fai)

    rows: List[tuple] = []
    for path, set_name in zip(args.inputs, args.sets):
        if not path.exists():
            logger.error(f"input not found: {path}")
            return 1
        part = read_sites(path, set_name, names)
        logger.info(f"{set_name}: {len(part)} sites from {path}")
        rows.extend(part)
    rows.sort(key=lambda r: chrom_sort_key(r, order))

    args.outdir.mkdir(parents=True, exist_ok=True)
    bed_path = args.outdir / f"{args.prefix}.bed"
    meta_path = args.outdir / f"{args.prefix}.meta.tsv"
    with open(bed_path, "w") as out:
        for r in rows:
            out.write("\t".join([r[0], r[1], r[2], r[3], r[4], r[5]]) + "\n")
    with open(meta_path, "w") as out:
        out.write("chrom\tstart\tend\tname\tscore\tstrand\tmatrix\tset\n")
        for r in rows:
            out.write("\t".join(r) + "\n")
    counts = Counter((r[6], r[7]) for r in rows)
    logger.info(f"wrote {len(rows)} sites -> {bed_path} , {meta_path}")
    logger.info(f"per matrix x set: {dict(sorted(counts.items()))}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
