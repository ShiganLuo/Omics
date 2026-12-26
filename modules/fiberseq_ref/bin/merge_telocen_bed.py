#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Merge telomere and centromere region BEDs into one telocen_regions.bed.

Inputs (4-column: chrom start end region_class):
  --telomere-bed  telomere_core / subtelomere regions (telomere regions rule)
  --cen-bed       cen_core / cen_flank regions (region_build.py cen)
Output sorted by contig order in the .fai then by start; classes inside one
contig may overlap across classes (telomere vs centromere) but a same-class
overlap is an input bug and raises.

Usage:
    python merge_telocen_bed.py --telomere-bed telomere.bed --cen-bed cen.bed \
        --fai ref.fa.fai -o telocen_regions.bed
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple


def read_bed(path: Path) -> List[Tuple[str, int, int, str]]:
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                raise SystemExit(f"{path}: expected 4 columns: {line[:80]}")
            rows.append((f[0], int(f[1]), int(f[2]), f[3]))
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--telomere-bed", required=True, type=Path)
    ap.add_argument("--cen-bed", required=True, type=Path)
    ap.add_argument("--fai", required=True, type=Path)
    ap.add_argument("-o", "--out", required=True, type=Path)
    args = ap.parse_args()

    order: Dict[str, int] = {}
    lengths: Dict[str, int] = {}
    with open(args.fai) as fh:
        for i, line in enumerate(fh):
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            order[f[0]] = i
            lengths[f[0]] = int(f[1])

    rows = read_bed(args.telomere_bed) + read_bed(args.cen_bed)
    unknown = sorted({r[0] for r in rows} - set(order))
    if unknown:
        raise SystemExit(f"contigs absent from fai: {unknown[:5]}")
    clipped = 0
    fixed = []
    for c, s, e, cl in rows:
        if s < 0:
            raise SystemExit(f"negative start: {c}:{s}-{e} ({cl})")
        if e > lengths[c]:
            # cen_flank windows are emitted without fai clipping; trim to the
            # contig end (e.g. acrocentric centromere arrays near a contig end)
            clipped += 1
            e = lengths[c]
        if e <= s:
            continue
        fixed.append((c, s, e, cl))
    rows = fixed
    if clipped:
        print(f"clipped {clipped} intervals to contig length")

    rows.sort(key=lambda r: (order[r[0]], r[1], r[2]))
    by = defaultdict(list)
    for c, s, e, cl in rows:
        by[(c, cl)].append((s, e))
    for (c, cl), ivs in by.items():
        prev = None
        for s, e in sorted(ivs):
            if prev is not None and s < prev:
                raise SystemExit(
                    f"same-class overlap: {c} {cl} at {s} (< {prev})")
            prev = e

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w") as out:
        for c, s, e, cl in rows:
            out.write(f"{c}\t{s}\t{e}\t{cl}\n")
    counts = defaultdict(int)
    for _, _, _, cl in rows:
        counts[cl] += 1
    print(f"Wrote {args.out} ({len(rows)} regions: {dict(sorted(counts.items()))})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
