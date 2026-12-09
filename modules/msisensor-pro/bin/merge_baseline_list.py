#!/usr/bin/env python3
"""Build the msisensor-pro baseline sample list from per-sample baseline outputs.

Writes one line per input: "<basename> \t<path>_all" (byte-compatible with
the historical inline writer; msisensor-pro parses this list format).

Usage:
  python merge_baseline_list.py --output baselines.samples.list \
      --inputs baselines/details/s1.out baselines/details/s2.out
"""
import argparse
import logging
import os
import sys
from typing import List


def setup_logging() -> None:
    """Initialize root logging to stdout."""
    logging.basicConfig(stream=sys.stdout, level=logging.INFO,
                        format="%(asctime)s | %(levelname)s | %(name)s | %(message)s")


def write_list(inputs: List[str], output: str) -> None:
    """Write the baseline samples list.

    Parameters
    ----------
    inputs : List[str]
        Per-sample baseline detail files (order preserved).
    output : str
        Output list path.
    """
    with open(output, "w") as f:
        for path in inputs:
            f.write(f"{os.path.basename(path)} \t{path}_all\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", required=True, help="baseline samples list path")
    ap.add_argument("--inputs", required=True, nargs="+",
                    help="per-sample baseline detail files")
    args = ap.parse_args()
    setup_logging()
    logger = logging.getLogger("merge_baseline_list")
    write_list(args.inputs, args.output)
    logger.info(f"wrote {args.output} ({len(args.inputs)} entries)")


if __name__ == "__main__":
    main()
