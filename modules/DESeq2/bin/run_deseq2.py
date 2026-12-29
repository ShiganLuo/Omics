#!/usr/bin/env python3
"""Single-entry engine for the DESeq2 module: group table, DESeq2 run, gene-name annotation.

Stages, executed in order under one receipt command:
1. write_group_tsv.py generates ``group.tsv`` for the contrast;
2. ``Rscript DESeq2.r`` (TEcount or TElocal mode) writes the differential
   tables and figures;
3. gene_id2name.py annotates the Gene-derived tables with gene names.
"""
import argparse
import logging
import os
import subprocess
import sys
from typing import List, Optional

BIN_DIR = os.path.dirname(os.path.abspath(__file__))

logger = logging.getLogger(__name__)


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    """Parse the engine command line.

    Args:
        argv: argument list; None uses ``sys.argv[1:]``.

    Returns:
        Parsed arguments namespace.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", required=True, choices=["TEcount", "TElocal"],
                        help="DESeq2.r analysis mode")
    parser.add_argument("--matrix", required=True, help="count matrix (TSV)")
    parser.add_argument("--outdir", required=True, help="per-contrast output directory")
    parser.add_argument("--prefix", required=True, help="output file prefix (contrast name)")
    parser.add_argument("--control-group", required=True, help="control group label")
    parser.add_argument("--experimental-group", required=True, help="experimental group label")
    parser.add_argument("--control-samples", required=True,
                        help="comma-separated control sample IDs")
    parser.add_argument("--experimental-samples", required=True,
                        help="comma-separated experimental sample IDs")
    parser.add_argument("--gene-annotation", required=True,
                        help="gene annotation table (gene_id, gene_type, gene_name)")
    parser.add_argument("--gtf", required=True, help="GTF annotation file")
    parser.add_argument("--gene-map", required=True, help="gene map cache path (pickle)")
    parser.add_argument("--format", action="append", dest="formats", default=None,
                        help="output image format, repeatable (default: png)")
    parser.add_argument("--dpi", type=int, default=300,
                        help="raster output resolution (default: 300)")
    parser.add_argument("--rscript", default="Rscript",
                        help="Rscript executable (default: Rscript)")
    return parser.parse_args(argv)


def run_command(cmd: List[str]) -> None:
    """Run one stage command and fail with a readable error on a non-zero exit.

    Args:
        cmd: command and arguments.

    Raises:
        RuntimeError: when the subprocess exits non-zero.
    """
    logger.info("Executing: %s", " ".join(str(x) for x in cmd))
    result = subprocess.run(cmd)
    if result.returncode != 0:
        raise RuntimeError(
            f"Stage command failed (exit {result.returncode}): {' '.join(str(x) for x in cmd)}"
        )


def write_group_table(args: argparse.Namespace) -> str:
    """Write ``group.tsv`` mapping samples to control/experimental labels.

    Args:
        args: parsed engine arguments.

    Returns:
        Path of the written group table.
    """
    group_path = os.path.join(args.outdir, "group.tsv")
    run_command([
        sys.executable, os.path.join(BIN_DIR, "write_group_tsv.py"),
        "-o", group_path,
        "-c", args.control_samples,
        "-t", args.experimental_samples,
        "-p", args.control_group,
        "-e", args.experimental_group,
    ])
    return group_path


def run_deseq2(args: argparse.Namespace, group_path: str) -> None:
    """Run DESeq2.r for the contrast, writing tables and figures.

    Args:
        args: parsed engine arguments.
        group_path: path of the group table produced by write_group_table.
    """
    cmd = [
        args.rscript, os.path.join(BIN_DIR, "DESeq2.r"),
        "-m", args.mode,
        "-i", args.matrix,
        "-g", group_path,
        "-p", args.control_group, args.experimental_group,
        "-f", "heatmap", "volcano", "pca",
        "-o", args.outdir,
        "-a", args.gene_annotation,
        "-Tcm", "all",
        "-px", args.prefix,
        "--dpi", str(args.dpi),
    ]
    for fmt in args.formats or ["png"]:
        cmd += ["--format", str(fmt)]
    run_command(cmd)


def annotate_gene_names(args: argparse.Namespace) -> None:
    """Annotate the Gene-level result tables with gene names via gene_id2name.py.

    Args:
        args: parsed engine arguments.
    """
    tables = [
        os.path.join(args.outdir, f"{args.prefix}.{args.mode}_{suffix}.tsv")
        for suffix in ("Gene", "TE", "Gene_TE")
    ]
    run_command([
        sys.executable, os.path.join(BIN_DIR, "gene_id2name.py"),
        "-i", *tables,
        "-g", args.gtf,
        "-m", args.gene_map,
    ])


def main(argv: Optional[List[str]] = None) -> int:
    """Run the three DESeq2 stages in order.

    Args:
        argv: argument list; None uses ``sys.argv[1:]``.

    Returns:
        Process exit code (0 on success).
    """
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s - %(levelname)s - %(message)s")
    args = parse_args(argv)
    os.makedirs(args.outdir, exist_ok=True)
    group_path = write_group_table(args)
    run_deseq2(args, group_path)
    annotate_gene_names(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
