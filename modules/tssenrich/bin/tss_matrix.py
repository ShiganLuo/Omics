#!/usr/bin/env python3
"""ATAC-seq TSS matrix engine (bamCoverage + computeMatrix reference-point).

The installed deeptools computeMatrix accepts bigWig signal only, so this
engine first converts the sample BAM to a base-resolution bigWig with
bamCoverage, then runs computeMatrix reference-point over the TSS BED, and
finally removes the temporary bigWig.

Usage:
    python tss_matrix.py --bam s1.bam --tss-bed tss.bed --out s1.matrix.gz \
        --upstream 2000 --downstream 2000 --bin-size 10 --threads 4 \
        --deeptools computeMatrix
"""
from __future__ import annotations

import argparse
import logging
import os
import subprocess
import sys
from typing import Optional, Sequence, TextIO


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


logger = setup_logger("tss_matrix", stream=sys.stdout)


def run_bam_coverage(bam_coverage: str, bam: str, out_bw: str, threads: int) -> None:
    """Convert a BAM to a base-resolution bigWig with bamCoverage.

    Parameters
    ----------
    bam_coverage : str
        bamCoverage executable.
    bam : str
        Input BAM path.
    out_bw : str
        Output bigWig path.
    threads : int
        Number of processors.
    """
    cmd = [
        bam_coverage,
        "--bam", bam,
        "--outFileName", out_bw,
        "--binSize", "1",
        "--numberOfProcessors", str(threads),
    ]
    logger.info("Executing: " + " ".join(cmd))
    subprocess.run(cmd, check=True)


def run_compute_matrix(
    compute_matrix: str,
    tss_bed: str,
    bw: str,
    out_matrix: str,
    upstream: int,
    downstream: int,
    bin_size: int,
    threads: int,
) -> None:
    """Run computeMatrix reference-point over the TSS BED.

    Parameters
    ----------
    compute_matrix : str
        computeMatrix executable.
    tss_bed : str
        TSS BED file.
    bw : str
        Input bigWig signal file.
    out_matrix : str
        Output matrix.gz path.
    upstream : int
        Bases upstream of the reference point (-b).
    downstream : int
        Bases downstream of the reference point (-a).
    bin_size : int
        Bin size in bp (--binSize).
    threads : int
        Number of processors.
    """
    cmd = [
        compute_matrix, "reference-point",
        "-R", tss_bed,
        "-S", bw,
        "-b", str(upstream),
        "-a", str(downstream),
        "--binSize", str(bin_size),
        "--numberOfProcessors", str(threads),
        "-o", out_matrix,
    ]
    logger.info("Executing: " + " ".join(cmd))
    subprocess.run(cmd, check=True)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse CLI arguments for tss_matrix.py."""
    p = argparse.ArgumentParser(
        prog="tss_matrix.py",
        description="Build a per-sample TSS signal matrix: bamCoverage "
        "(BAM -> bigWig) then computeMatrix reference-point (bigWig -> "
        "matrix.gz).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--bam", required=True, help="input BAM path")
    p.add_argument("--tss-bed", required=True, help="TSS BED file")
    p.add_argument("--out", required=True, help="output matrix.gz path")
    p.add_argument("--upstream", type=int, default=2000, help="bases upstream of TSS (-b)")
    p.add_argument("--downstream", type=int, default=2000, help="bases downstream of TSS (-a)")
    p.add_argument("--bin-size", type=int, default=10, help="bin size in bp (--binSize)")
    p.add_argument("--threads", type=int, default=1, help="number of processors")
    p.add_argument("--bam-coverage", default="bamCoverage", help="bamCoverage executable")
    p.add_argument("--compute-matrix", default="computeMatrix", help="computeMatrix executable")
    p.add_argument("--log", default=None, help="log file path (default: stdout only)")
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Run the TSS matrix workflow from the CLI."""
    global logger
    args = parse_args(argv)
    if args.log is not None:
        args.log = os.path.abspath(args.log)
        os.makedirs(os.path.dirname(args.log), exist_ok=True)
        logger = setup_logger("tss_matrix", log_file=args.log, stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    if not os.path.isfile(args.bam):
        logger.error(f"Input BAM not found: {args.bam}")
        return 2
    if not os.path.isfile(args.tss_bed):
        logger.error(f"TSS BED not found: {args.tss_bed}")
        return 2
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    bw = args.out + ".tmp.bw"
    if os.path.exists(bw):
        os.remove(bw)
    try:
        run_bam_coverage(args.bam_coverage, args.bam, bw, args.threads)
        run_compute_matrix(
            args.compute_matrix, args.tss_bed, bw, args.out,
            args.upstream, args.downstream, args.bin_size, args.threads,
        )
    finally:
        if os.path.exists(bw):
            os.remove(bw)
    logger.info(f"Done: matrix written to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
