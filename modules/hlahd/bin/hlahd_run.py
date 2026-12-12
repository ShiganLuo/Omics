#!/usr/bin/env python
"""Run HLA-HD once for one paired-end sample and verify the declared result file."""

import argparse
import logging
import os
import shutil
import subprocess


def parse_args() -> argparse.Namespace:
    """Parse CLI: HLA-HD invocation inputs, output contract and optional knobs."""
    p = argparse.ArgumentParser(description="HLA-HD wrapper (one PE sample)")
    p.add_argument("--hlahd", default="hlahd.sh", help="hlahd.sh executable")
    p.add_argument("--fastq1", required=True, help="R1 fastq")
    p.add_argument("--fastq2", required=True, help="R2 fastq")
    p.add_argument("--gene-split", required=True, help="HLA_gene.split.txt")
    p.add_argument("--div-fasta", required=True, help="HLA_Div_fasta dictionary dir")
    p.add_argument("--sample-id", required=True, help="sample id (arbitrary per HLA-HD)")
    p.add_argument("--outdir", required=True, help="HLA-HD output directory (must exist after makedirs)")
    p.add_argument("--threads", type=int, default=8, help="hlahd.sh -t")
    p.add_argument("--cutting-rate", type=float, default=None, help="hlahd.sh -c")
    p.add_argument("--min-tag", type=int, default=None, help="hlahd.sh -m")
    p.add_argument("--mismatch", type=int, default=None, help="hlahd.sh -n")
    p.add_argument("--ambiguous-size", type=int, default=None, help="hlahd.sh -N")
    p.add_argument("--log", default=None, help="log file path")
    return p.parse_args()


def run_hlahd(args: argparse.Namespace, logger: logging.Logger) -> str:
    """Run hlahd.sh, then require the final typing table; return its path."""
    os.makedirs(args.outdir, exist_ok=True)
    sample_dir = os.path.join(args.outdir, args.sample_id)
    if os.path.isdir(sample_dir):
        # hlahd.sh uses a bare mkdir for <OD>/<ID>; a stale tree breaks reruns
        logger.info(f"removing stale HLA-HD tree {sample_dir}")
        shutil.rmtree(sample_dir)

    cmd = [
        args.hlahd, "-t", str(args.threads),
        args.fastq1, args.fastq2,
        args.gene_split, args.div_fasta,
        args.sample_id, args.outdir,
    ]
    if args.cutting_rate is not None:
        cmd += ["-c", str(args.cutting_rate)]
    if args.min_tag is not None:
        cmd += ["-m", str(args.min_tag)]
    if args.mismatch is not None:
        cmd += ["-n", str(args.mismatch)]
    if args.ambiguous_size is not None:
        cmd += ["-N", str(args.ambiguous_size)]
    logger.info("Executing: " + " ".join(cmd))
    subprocess.run(cmd, check=True)

    final = os.path.join(sample_dir, "result", f"{args.sample_id}_final.result.txt")
    if not os.path.exists(final):
        raise RuntimeError(f"HLA-HD finished but the final typing table is missing: {final}")
    logger.info(f"HLA-HD result: {final}")
    return final


def main() -> None:
    """Configure logging, run HLA-HD, verify outputs."""
    args = parse_args()
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(name)s | %(message)s",
        handlers=[logging.FileHandler(args.log, mode="a")] if args.log
        else [logging.StreamHandler()],
    )
    run_hlahd(args, logging.getLogger("hlahd_run"))


if __name__ == "__main__":
    main()
