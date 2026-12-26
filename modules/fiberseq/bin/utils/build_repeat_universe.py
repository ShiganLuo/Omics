#!/usr/bin/env python3
"""Build the mutually exclusive repeat universe BED used by fiberseq/repeatome.

Sweep-line union of two repeat interval sources into disjoint segments:

- TE elements   (canonical 8-col TE BED with header
                 `#chrom start end subfamily_id score strand family_id class_id`;
                 columns resolved by header name, legacy 7-col GENCODE header
                 `chrom start end strand gene_id family_id class_id` also accepted)
                 -> class_id = class_id, family_id = family_id
- satellite arrays (4-col BED: chrom start end sat_class, e.g. the output of
                 `region_build.py sat`) -> class_id = "sat:<sat_class>",
                 family_id = "NA"

Each output segment (chrom start end source class_id family_id) is labelled:

    te      only TE covers the segment
    sat     only a satellite array covers the segment
    te+sat  both cover it; class_id/family_id report the TE element (the TE
            label wins, same convention as the Mmul_T2T repeat_universe.bed)

Overlaps within one source are resolved deterministically: the interval that
started first wins (ties: the longer one). Adjacent segments with an identical
source/class/family label are merged.

Usage:
    python build_repeat_universe.py \\
        --te-bed  GRCm39_GENCODE_rmsk_TE.lifted.bed \\
        --sat-bed T2T_mhaESC_v1.5.sat_arrays.bed \\
        --fai     GCA_056825265.1_T2T_mhaESC_v1.5_genomic.fa.fai \\
        -o repeat_universe.bed
"""
from __future__ import annotations

import argparse
import logging
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

_BIN_DIR = Path(__file__).resolve().parent.parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from _fiberlib import setup_logger  # noqa: E402


def _get_logger(log_file: Optional[Path] = None) -> logging.Logger:
    if log_file is not None:
        log_file.parent.mkdir(parents=True, exist_ok=True)
        lg = setup_logger("RepeatUniverse", log_file=str(log_file))
    else:
        lg = setup_logger("RepeatUniverse")
    for handler in lg.handlers:
        if type(handler) is logging.StreamHandler:
            handler.setStream(sys.stdout)
    return lg


logger = _get_logger()


def load_te(path: Path) -> Dict[str, List[Tuple[int, int, str, str]]]:
    """Parse the canonical TE bed -> per-chrom (start, end, class, family).

    Columns are resolved by header name when a header line is present
    (canonical `#chrom start end subfamily_id score strand family_id class_id`,
    or legacy 7-col GENCODE `gene_id/family_id/class_id`); headerless input
    falls back to canonical 8-col positions (family_id=6, class_id=7).
    """
    out: Dict[str, List[Tuple[int, int, str, str]]] = defaultdict(list)
    idx: Optional[Dict[str, int]] = None
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#") or f[0].strip().lower() in ("chrom", "chr"):
                names = [x.lstrip("#").strip() for x in f]
                if ("start" in names and "end" in names
                        and "family_id" in names and "class_id" in names):
                    idx = {name: names.index(name) for name in names}
                continue
            try:
                if idx is not None:
                    chrom = f[idx["chrom"]]
                    start, end = int(f[idx["start"]]), int(f[idx["end"]])
                    fam = f[idx["family_id"]]
                    cls = f[idx["class_id"]]
                elif len(f) >= 8:
                    chrom = f[0]
                    start, end = int(f[1]), int(f[2])
                    fam, cls = f[6], f[7]
                elif len(f) >= 7:
                    chrom = f[0]
                    start, end = int(f[1]), int(f[2])
                    fam, cls = f[5], f[6]
                else:
                    continue
            except (ValueError, IndexError):
                continue
            if end <= start:
                continue
            out[chrom].append((start, end, cls.strip() or ".",
                               fam.strip() or "."))
    return out


def load_sat(path: Path) -> Dict[str, List[Tuple[int, int, str]]]:
    """Parse the 4-col satellite array BED -> per-chrom (start, end, class)."""
    out: Dict[str, List[Tuple[int, int, str]]] = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            try:
                start, end = int(f[1]), int(f[2])
            except ValueError:
                continue
            if end <= start:
                continue
            out[f[0]].append((start, end, f[3]))
    return out


def sweep_chrom(
        te: Sequence[Tuple[int, int, str, str]],
        sat: Sequence[Tuple[int, int, str]],
) -> List[Tuple[int, int, str, str, str]]:
    """Disjoint partition of one chrom: (start, end, source, class, family)."""
    # event sweep: +1 at start, -1 at end; active sets are small per point
    events: Dict[int, List[Tuple[int, int, str, str, str]]] = defaultdict(list)
    for s, e, cls, fam in te:
        events[s].append((1, e, "te", cls, fam))
        events[e].append((-1, e, "te", cls, fam))
    for s, e, cls in sat:
        events[s].append((1, e, "sat", cls, ""))
        events[e].append((-1, e, "sat", cls, ""))

    active_te: Dict[Tuple[int, int, str, str], int] = {}
    active_sat: Dict[Tuple[int, int, str], int] = {}
    rows: List[Tuple[int, int, str, str, str]] = []
    points = sorted(events)
    for i, pos in enumerate(points[:-1]):
        nxt = points[i + 1]
        for kind, e, src, cls, fam in events[pos]:
            if src == "te":
                key = (pos if kind == 1 else None, e, cls, fam)
                if kind == 1:
                    active_te[(pos, e, cls, fam)] = active_te.get((pos, e, cls, fam), 0) + 1
                else:
                    # find any active te entry ending at pos with same label
                    for k in [k for k in active_te if k[1] == pos and k[2] == cls and k[3] == fam]:
                        active_te[k] -= 1
                        if active_te[k] <= 0:
                            del active_te[k]
                        break
            else:
                if kind == 1:
                    active_sat[(pos, e, cls)] = active_sat.get((pos, e, cls), 0) + 1
                else:
                    for k in [k for k in active_sat if k[1] == pos and k[2] == cls]:
                        active_sat[k] -= 1
                        if active_sat[k] <= 0:
                            del active_sat[k]
                        break
        if nxt <= pos:
            continue
        te_lab = None
        if active_te:
            k = min(active_te, key=lambda x: (x[0], -(x[1] - x[0])))
            te_lab = (k[2], k[3])
        sat_lab = None
        if active_sat:
            k = min(active_sat, key=lambda x: (x[0], -(x[1] - x[0])))
            sat_lab = k[2]
        if te_lab and sat_lab:
            rows.append((pos, nxt, "te+sat", te_lab[0], te_lab[1]))
        elif te_lab:
            rows.append((pos, nxt, "te", te_lab[0], te_lab[1]))
        elif sat_lab:
            rows.append((pos, nxt, "sat", f"sat:{sat_lab}", "NA"))
    return rows


def merge_rows(rows: List[Tuple[int, int, str, str, str]]
               ) -> List[Tuple[int, int, str, str, str]]:
    """Merge adjacent segments carrying the same source/class/family label."""
    if not rows:
        return rows
    out = [rows[0]]
    for s, e, src, cls, fam in rows[1:]:
        ps, pe, psrc, pcls, pfam = out[-1]
        if pe == s and (src, cls, fam) == (psrc, pcls, pfam):
            out[-1] = (ps, e, psrc, pcls, pfam)
        else:
            out.append((s, e, src, cls, fam))
    return out


def main(argv: Optional[Sequence[str]] = None) -> int:
    global logger
    p = argparse.ArgumentParser(
        prog="build_repeat_universe.py",
        description="Union TE intervals + satellite arrays into a disjoint, "
                    "labelled repeat universe BED (6 columns).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--te-bed", type=Path, required=True,
                   help="canonical TE bed (header: #chrom start end subfamily_id "
                        "score strand family_id class_id)")
    p.add_argument("--sat-bed", type=Path, required=True,
                   help="4-col satellite array bed from region_build.py sat")
    p.add_argument("--fai", type=Path, required=True,
                   help="genome .fai; fixes contig order and validates contigs")
    p.add_argument("-o", "--out", type=Path, required=True)
    p.add_argument("-l", "--log", type=Path, default=None)
    args = p.parse_args(argv)
    logger = _get_logger(args.log)
    logger.info(f"Command: {' '.join(sys.argv)}")

    order: List[str] = []
    lengths: Dict[str, int] = {}
    with open(args.fai) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            order.append(f[0])
            lengths[f[0]] = int(f[1])

    te = load_te(args.te_bed)
    sat = load_sat(args.sat_bed)
    unknown = sorted((set(te) | set(sat)) - set(lengths))
    if unknown:
        raise SystemExit(f"contigs absent from fai: {unknown[:5]}")
    logger.info(f"TE elements: {sum(len(v) for v in te.values())}; "
                f"satellite arrays: {sum(len(v) for v in sat.values())}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    n_rows = 0
    n_src = defaultdict(int)
    with open(args.out, "w") as out:
        out.write("#chrom\tstart\tend\tsource\tclass_id\tfamily_id\n")
        for chrom in order:
            rows = merge_rows(sweep_chrom(te.get(chrom, []), sat.get(chrom, [])))
            for s, e, src, cls, fam in rows:
                if e > lengths[chrom]:
                    e = lengths[chrom]
                if e <= s:
                    continue
                out.write(f"{chrom}\t{s}\t{e}\t{src}\t{cls}\t{fam}\n")
                n_rows += 1
                n_src[src] += 1
    logger.info(f"Wrote {args.out} ({n_rows} segments: "
                f"{dict(sorted(n_src.items()))})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
