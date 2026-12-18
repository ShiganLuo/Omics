#!/usr/bin/env python3
"""Generic samtools BAM filtering engine.

Filters a coordinate-sorted BAM with samtools view (MAPQ threshold + flag
filters + contig keep-list derived from samtools idxstats), sorts and indexes
the result, and appends a mapped-read before/after stats line to a shared TSV.

Usage:
    python bam_filter.py --bam in.bam --out out.bam --stats stats.tsv \
        --sample-id s1 --filters "-F 1804 -f 2" --mapq 30 \
        --remove-chrs chrM MT --samtools samtools --threads 4
"""
from __future__ import annotations

import argparse
import logging
import os
import shlex
import subprocess
import sys
from typing import List, Optional, Sequence, TextIO


def setup_logger(
    logger_name: str,
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    stream: Optional[TextIO] = None,
) -> logging.Logger:
    """Create and configure a logger with stream/file handlers.

    Parameters
    ----------
    logger_name : str
        Logger name.
    level : int, default=logging.INFO
        Logging level.
    log_file : Optional[str], default=None
        Optional log file path. If provided, file logging is enabled.
    stream : Optional[TextIO], default=None
        Console output stream for the stream handler. None keeps the
        logging default (sys.stderr); pass sys.stdout to log to stdout.

    Returns
    -------
    logging.Logger
        Configured logger instance.
    """
    logger = logging.getLogger(logger_name)
    logger.propagate = True
    logger.setLevel(level)
    logger.handlers.clear()
    fmt = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(name)s | %(message)s", datefmt="%Y-%m-%d %H:%M:%S"
    )
    if log_file:
        file_handler = logging.FileHandler(log_file, encoding="utf-8")
        file_handler.setLevel(level)
        file_handler.setFormatter(fmt)
        logger.addHandler(file_handler)
    stream_handler = logging.StreamHandler(stream)
    stream_handler.setLevel(level)
    stream_handler.setFormatter(fmt)
    logger.addHandler(stream_handler)
    return logger


logger = setup_logger("bam_filter", stream=sys.stdout)


def ensure_index(samtools: str, bam: str) -> None:
    """Build the BAM index next to the input when missing (idxstats needs it).

    Parameters
    ----------
    samtools : str
        samtools executable.
    bam : str
        Input BAM path; the index is written as ``<bam>.bai``.
    """
    bai = bam + ".bai"
    if os.path.exists(bai):
        return
    logger.info(f"Index missing, building: {bai}")
    subprocess.run([samtools, "index", bam], check=True)


def read_contigs(samtools: str, bam: str) -> List[str]:
    """Return contig names from samtools idxstats (column 1).

    Parameters
    ----------
    samtools : str
        samtools executable.
    bam : str
        Input BAM path (must be indexed).

    Returns
    -------
    list of str
        Contig names in idxstats order.
    """
    out = subprocess.run(
        [samtools, "idxstats", bam], check=True, capture_output=True, text=True
    ).stdout
    contigs = []
    for line in out.splitlines():
        if not line.strip():
            continue
        contigs.append(line.split("\t")[0])
    return contigs


def count_mapped(samtools: str, bam: str) -> int:
    """Count mapped reads (samtools view -c -F 4).

    Parameters
    ----------
    samtools : str
        samtools executable.
    bam : str
        BAM path.

    Returns
    -------
    int
        Number of mapped reads.
    """
    out = subprocess.run(
        [samtools, "view", "-c", "-F", "4", bam], check=True, capture_output=True, text=True
    ).stdout
    return int(out.strip())


def filter_bam(
    samtools: str,
    bam: str,
    out_bam: str,
    filters: str,
    mapq: int,
    keep_contigs: List[str],
    threads: int,
) -> None:
    """samtools view (filters + keep contigs) piped into samtools sort.

    Parameters
    ----------
    samtools : str
        samtools executable.
    bam : str
        Input BAM path.
    out_bam : str
        Output BAM path (coordinate-sorted).
    filters : str
        Extra samtools view filter flags, e.g. ``"-F 1804 -f 2"``.
    mapq : int
        Minimum MAPQ (``-q``).
    keep_contigs : list of str
        Contig names to retain (positional region args).
    threads : int
        Threads for samtools sort.
    """
    view_cmd = [samtools, "view", "-h", "-q", str(mapq)]
    view_cmd += shlex.split(filters)
    view_cmd += [bam] + keep_contigs
    sort_cmd = [samtools, "sort", "-@", str(threads), "-o", out_bam]
    view = subprocess.Popen(view_cmd, stdout=subprocess.PIPE)
    assert view.stdout is not None
    sort = subprocess.Popen(sort_cmd, stdin=view.stdout)
    view.stdout.close()
    sort.communicate()
    view.wait()
    if view.returncode != 0:
        raise RuntimeError(f"samtools view failed (exit {view.returncode})")
    if sort.returncode != 0:
        raise RuntimeError(f"samtools sort failed (exit {sort.returncode})")


def append_stats(stats_path: str, sample_id: str, before: int, after: int) -> None:
    """Append one stats line; write the header when the file is new/empty.

    Parameters
    ----------
    stats_path : str
        Shared TSV path (appended with O_APPEND, single write).
    sample_id : str
        Sample identifier.
    before : int
        Mapped reads in the input BAM.
    after : int
        Mapped reads in the filtered BAM.
    """
    need_header = not os.path.exists(stats_path) or os.path.getsize(stats_path) == 0
    line = f"{sample_id}\t{before}\t{after}\n"
    with open(stats_path, "a") as fh:
        fh.write(
            ("sample_id\tmapped_before\tmapped_after\n" if need_header else "") + line
        )


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse CLI arguments for bam_filter.py."""
    p = argparse.ArgumentParser(
        prog="bam_filter.py",
        description="Filter a BAM with samtools view (MAPQ + flags + contig "
        "keep-list), sort and index the result, and append a mapped-read "
        "before/after stats line.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--bam", required=True, help="input BAM path")
    p.add_argument("--out", required=True, help="output filtered BAM path")
    p.add_argument("--stats", required=True, help="shared stats TSV path (appended)")
    p.add_argument("--sample-id", required=True, help="sample identifier for the stats line")
    p.add_argument("--filters", required=True, help='samtools view filter flags, e.g. "-F 1804 -f 2"')
    p.add_argument("--mapq", type=int, required=True, help="minimum MAPQ (-q)")
    p.add_argument(
        "--remove-chrs",
        nargs="*",
        default=None,
        metavar="CHR",
        help="contig names to drop from the keep-list (e.g. chrM MT)",
    )
    p.add_argument("--samtools", default="samtools", help="samtools executable")
    p.add_argument("--threads", type=int, default=1, help="threads for samtools sort")
    p.add_argument("--log", default=None, help="log file path (default: stdout only)")
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the BAM filtering workflow from the CLI."""
    global logger
    args = parse_args(argv)
    if args.log is not None:
        args.log = os.path.abspath(args.log)
        os.makedirs(os.path.dirname(args.log), exist_ok=True)
        logger = setup_logger("bam_filter", log_file=args.log, stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    if not os.path.isfile(args.bam):
        logger.error(f"Input BAM not found: {args.bam}")
        return 2
    ensure_index(args.samtools, args.bam)
    contigs = read_contigs(args.samtools, args.bam)
    remove = set(args.remove_chrs or [])
    keep = [c for c in contigs if c not in remove]
    logger.info(
        f"Contigs: {len(contigs)} total, {len(keep)} kept, {len(contigs) - len(keep)} removed"
    )
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    filter_bam(args.samtools, args.bam, args.out, args.filters, args.mapq, keep, args.threads)
    subprocess.run([args.samtools, "index", args.out], check=True)
    before = count_mapped(args.samtools, args.bam)
    after = count_mapped(args.samtools, args.out)
    append_stats(args.stats, args.sample_id, before, after)
    logger.info(f"Done: {before} -> {after} mapped reads; output {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
