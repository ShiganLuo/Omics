#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Genome-level RepeatMasker annotation (per-contig runs, merged .out).

RepeatMasker is run one contig at a time (a whole-genome run keeps a single
multi-hundred-GB ``.cat`` intermediate) and the per-contig tables are merged
into one RepeatMasker-format ``.out`` file. Per-contig index of already
finished contigs (.done) makes the step resumable; big intermediates
(.cat/.cat.gz/.masked/.gff/query .fa) are removed after each contig.

A custom Dfam FamDB (format 3.0) is passed to RepeatMasker through the
``FAMDB_DIR`` environment variable; the directory must contain ``famdb.py``
and ``Libraries/famdb/*.h5`` (see module README).

Usage:
    python repeatmasker_genome.py --fasta ref.fa --fai ref.fa.fai \
        --outdir rm_work --out ref.rm.out --species "Mus musculus" \
        --famdb-dir /path/famdb_runtime --threads 64
"""
from __future__ import annotations

import argparse
import logging
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

_HEADER = (
    "   SW   perc perc perc  query                    position  repeat"
    "              score  div. del. ins.  repeat     class/family  "
    "orient  repeat    ID  *  position in repeat\n"
)


def setup_logging(log_file: Optional[str]) -> logging.Logger:
    handlers = [logging.StreamHandler(sys.stdout)]
    if log_file:
        Path(log_file).parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(log_file))
    logging.basicConfig(level=logging.INFO, handlers=handlers,
                        format="%(asctime)s | %(levelname)s | "
                               "repeatmasker_genome | %(message)s")
    return logging.getLogger("repeatmasker_genome")


def read_fai(fai: Path) -> List[Tuple[str, int, int, int, int]]:
    rows = []
    with open(fai) as fh:
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            rows.append((f[0], int(f[1]), int(f[2]), int(f[3]), int(f[4])))
    return rows


def extract_contig(fasta: Path, name: str, length: int, offset: int,
                   linebases: int, linewidth: int, out_fa: Path) -> None:
    """Write one contig (60-col wrapped) using the .fai byte offset."""
    with open(fasta, "rb") as src, open(out_fa, "wb") as dst:
        src.seek(offset)
        dst.write(f">{name}\n".encode())
        remaining = length
        while remaining > 0:
            chunk = src.read(min(linewidth * 2048, remaining + linewidth))
            if not chunk:
                break
            bases = chunk.replace(b"\n", b"").replace(b"\r", b"")[:remaining]
            if not bases:
                break
            remaining -= len(bases)
            for i in range(0, len(bases), 60):
                dst.write(bases[i:i + 60] + b"\n")


def parse_out_rows(out_file: Path) -> List[str]:
    rows: List[str] = []
    with open(out_file) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 11:
                continue
            try:
                int(f[5])
                int(f[6])
                float(f[1])
            except ValueError:
                continue
            rows.append(line.rstrip("\n"))
    return rows


def run_contig(logger: logging.Logger, fasta: Path, name: str, length: int,
               offset: int, linebases: int, linewidth: int, work: Path,
               species: str, threads: int, famdb_dir: Optional[str],
               repeatmasker: str) -> List[str]:
    cdir = work / name
    cdir.mkdir(parents=True, exist_ok=True)
    out_file = cdir / f"{name}.fa.out"
    done = cdir / ".done"
    if done.exists() and out_file.exists():
        logger.info(f"{name}: already done, reusing {out_file}")
        return parse_out_rows(out_file)
    query = cdir / f"{name}.fa"
    extract_contig(fasta, name, length, offset, linebases, linewidth, query)
    env = dict(os.environ)
    if famdb_dir:
        env["FAMDB_DIR"] = famdb_dir
    cmd = [repeatmasker, "-species", species, "-pa", str(threads),
           "-dir", str(cdir), "-gff", str(query)]
    logger.info(f"{name}: running {' '.join(cmd)}")
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
    with open(cdir / f"{name}.rm.log", "w") as fh:
        fh.write(proc.stdout)
        fh.write(proc.stderr)
    if proc.returncode != 0 or not out_file.exists():
        logger.error(f"{name}: RepeatMasker failed (exit {proc.returncode}); "
                     f"see {cdir / (name + '.rm.log')}")
        raise SystemExit(1)
    rows = parse_out_rows(out_file)
    logger.info(f"{name}: {len(rows)} RepeatMasker rows")
    for pat in ("*.cat", "*.cat.gz", "*.masked", "*.gff", "*.fa"):
        for p in cdir.glob(pat):
            try:
                p.unlink()
            except OSError:
                pass
    done.touch()
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Per-contig RepeatMasker + merged genome .out")
    ap.add_argument("--fasta", required=True, type=Path)
    ap.add_argument("--fai", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path,
                    help="RepeatMasker working directory (per-contig subdirs)")
    ap.add_argument("--out", required=True, type=Path,
                    help="merged RepeatMasker .out output")
    ap.add_argument("--species", required=True)
    ap.add_argument("--famdb-dir", default=None,
                    help="FamDB runtime dir (famdb.py + Libraries/famdb/*.h5); "
                         "exported to RepeatMasker as FAMDB_DIR")
    ap.add_argument("--repeatmasker", default="RepeatMasker")
    ap.add_argument("--threads", type=int, default=64)
    ap.add_argument("-l", "--log", default=None)
    args = ap.parse_args()
    logger = setup_logging(args.log)
    logger.info(f"Command: {' '.join(sys.argv)}")

    entries = read_fai(args.fai)
    args.outdir.mkdir(parents=True, exist_ok=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    total = 0
    with open(args.out, "w") as out:
        out.write(_HEADER)
        for name, length, offset, linebases, linewidth in entries:
            rows = run_contig(logger, args.fasta, name, length, offset,
                              linebases, linewidth, args.outdir,
                              args.species, args.threads, args.famdb_dir,
                              args.repeatmasker)
            for r in rows:
                out.write(r + "\n")
            total += len(rows)
    logger.info(f"Wrote {args.out} ({total} rows, {len(entries)} contigs)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
