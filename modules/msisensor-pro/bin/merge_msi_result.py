#!/usr/bin/env python3
"""Merge per-case msisensor-pro result files into one summary TSV.

Each per-case file holds an msisensor-pro score table whose SECOND line
carries the three summary fields (whitespace-separated). The merge writes
one row per case: case_name + those three fields.

Outputs
-------
TSV with index case_name and columns Total_number_of_sites,
Number_of_unstable_sites, MSI_score (tab-separated).

Usage:
  python merge_msi_result.py \
      --results '{"case1": "/out/case1.g.msi", "case2": "/out/case2.g.msi"}' \
      --output /out/merge.tsv
"""
import argparse
import json
import logging
import sys
from typing import Dict, List

import pandas as pd


def setup_logging() -> None:
    """Initialize root logging to stdout."""
    logging.basicConfig(stream=sys.stdout, level=logging.INFO,
                        format="%(asctime)s | %(levelname)s | %(name)s | %(message)s")


def load_results(results_json: str) -> Dict[str, str]:
    """Parse the --results JSON object (case -> result file).

    Parameters
    ----------
    results_json : str
        JSON object text.

    Returns
    -------
    Dict[str, str]
        Case to path mapping; insertion order is preserved (row order).

    Raises
    ------
    ValueError
        If the payload is not a JSON object.
    """
    try:
        val = json.loads(results_json)
    except ValueError as e:
        raise ValueError(f"--results expects a JSON object: {e}")
    if not isinstance(val, dict):
        raise ValueError(f"--results expects a JSON object, got {type(val).__name__}")
    return val


def read_case_row(path: str) -> List[str]:
    """Return the whitespace-split second line of one per-case result file.

    Parameters
    ----------
    path : str
        Per-case msisensor-pro result file.

    Returns
    -------
    List[str]
        Fields of the summary line.
    """
    with open(path) as fh:
        lines = fh.readlines()
    return lines[1].split()


def build_table(results: Dict[str, str]) -> pd.DataFrame:
    """Assemble the merged table (one row per case).

    Parameters
    ----------
    results : Dict[str, str]
        Case to result-file mapping.

    Returns
    -------
    pandas.DataFrame
        Indexed by case_name with the three summary columns.
    """
    table = pd.DataFrame(columns=["Total_number_of_sites",
                                  "Number_of_unstable_sites", "MSI_score"])
    table.index.name = "case_name"
    for case, path in results.items():
        table.loc[case] = read_case_row(path)
    return table


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True,
                    help="JSON object: case -> per-case result file")
    ap.add_argument("--output", required=True, help="merged TSV path")
    args = ap.parse_args()
    setup_logging()
    logger = logging.getLogger("merge_msi_result")
    results = load_results(args.results)
    table = build_table(results)
    table.to_csv(args.output, sep="\t")
    logger.info(f"wrote {args.output} ({len(table)} cases)")


if __name__ == "__main__":
    main()
