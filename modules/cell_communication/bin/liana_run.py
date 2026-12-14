#!/usr/bin/env python
"""Per-sample ligand-receptor consensus inference with LIANA (liana 1.8.1).

Runs rank_aggregate (consensus of natmi/connectome/logfc/sc/cellphonedb) on
one sample subset of a combined h5ad, with a caller-supplied ligand-receptor
resource.  Expression comes from .raw (full gene universe, matching the
pseudobulk DEG gene universe); .X of the annotated objects is the scaled
HVG matrix and is never used here.

Usage:
    liana_run.py --h5ad A.h5ad --sample-id S1 --resource lr.tsv --out out.tsv --stats-out stats.tsv [--cell-type-key KEY] [--sample-key KEY] [--expr-prop F] [--min-cells N] [--n-perms N] [--seed N] [--threads N] [--log PATH]
    liana_run.py -a A.h5ad -s S1 -r lr.tsv -o out.tsv -S stats.tsv -c cell_type -k sample_id -e 0.1 -m 5 -n 20 -d 1337 -j 2 -l run.log
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
import warnings
from typing import TYPE_CHECKING

_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)
from _ccclib import setup_logger

if TYPE_CHECKING:
    import anndata as ad
    import pandas as pd


def parse_args() -> argparse.Namespace:
    """Parse CLI options; every option carries a unique short flag."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--h5ad", "-a", required=True)
    p.add_argument("--sample-id", "-s", required=True)
    p.add_argument("--resource", "-r", required=True,
                   help="LR resource TSV with ligand/receptor columns")
    p.add_argument("--out", "-o", required=True, help="per-sample LR stats TSV")
    p.add_argument("--stats-out", "-S", required=True,
                   help="coverage / cell-count stats TSV")
    p.add_argument("--cell-type-key", "-c", default="cell_type")
    p.add_argument("--sample-key", "-k", default="sample_id")
    p.add_argument("--expr-prop", "-e", type=float, default=0.1)
    p.add_argument("--min-cells", "-m", type=int, default=10)
    p.add_argument("--n-perms", "-n", type=int, default=500)
    p.add_argument("--seed", "-d", type=int, default=1337)
    p.add_argument("--threads", "-j", type=int, default=1)
    p.add_argument("--log", "-l", default=None,
                   help="Optional log file path; parent directory is created")
    return p.parse_args()


def load_resource(path: str) -> pd.DataFrame:
    """Read the LR resource TSV and normalize ligand/receptor column names."""
    import pandas as pd
    df = pd.read_csv(path, sep=None, engine="python")
    rename = {}
    for col in df.columns:
        low = col.strip().lower()
        if low in ("ligand", "ligand_symbol", "ligand_gene"):
            rename[col] = "ligand"
        elif low in ("receptor", "receptor_symbol", "receptor_gene"):
            rename[col] = "receptor"
    df = df.rename(columns=rename)
    for col in ("ligand", "receptor"):
        if col not in df.columns:
            raise ValueError(
                f"--resource {path} lacks a {col!r} column "
                f"(columns: {list(df.columns)})")
    out = (df[["ligand", "receptor"]]
           .dropna().astype(str).drop_duplicates()
           .reset_index(drop=True))
    if out.empty:
        raise ValueError(f"--resource {path} has no usable ligand-receptor rows")
    return out


def subset_sample(h5ad: str, sample_id: str, sample_key: str,
                  cell_type_key: str) -> ad.AnnData:
    """Read the h5ad, validate the obs keys, and subset to one sample."""
    import anndata as ad
    adata = ad.read_h5ad(h5ad)
    if sample_key not in adata.obs:
        raise ValueError(
            f"--h5ad {h5ad}: obs lacks sample key {sample_key!r}")
    if cell_type_key not in adata.obs:
        raise ValueError(
            f"--h5ad {h5ad}: obs lacks cell-type key "
            f"{cell_type_key!r}")
    sub = adata[adata.obs[sample_key] == sample_id].copy()
    if sub.n_obs == 0:
        raise ValueError(
            f"sample {sample_id!r} absent from {h5ad} "
            f"(obs.{sample_key})")
    if sub.raw is None:
        raise ValueError(
            f"{h5ad} has no .raw — per-sample LIANA needs the full "
            "gene universe in .raw")
    return sub


def match_coverage(sub: ad.AnnData, resource: pd.DataFrame,
                   cell_type_key: str) -> tuple[pd.DataFrame, list[dict]]:
    """Match resource pairs against .raw genes and build coverage stats rows.

    Returns the matched ligand-receptor pair table plus the stats rows
    (cells, cell types, resource coverage, per-cell-type counts).
    """
    genes = set(sub.raw.var_names)
    n_lig = resource["ligand"].isin(genes).sum()
    n_rec = resource["receptor"].isin(genes).sum()
    pairs = resource[resource["ligand"].isin(genes)
                     & resource["receptor"].isin(genes)]
    cell_counts = sub.obs[cell_type_key].value_counts()

    stats_rows = [{"metric": "cells", "value": sub.n_obs},
                  {"metric": "cell_types", "value": len(cell_counts)},
                  {"metric": "resource_pairs", "value": len(resource)},
                  {"metric": "resource_pairs_in_raw",
                   "value": int(len(pairs))},
                  {"metric": "ligands_in_raw", "value": int(n_lig)},
                  {"metric": "receptors_in_raw", "value": int(n_rec)}]
    for cell_type, n in cell_counts.items():
        stats_rows.append({"metric": f"cells::{cell_type}", "value": int(n)})
    return pairs, stats_rows


def run_consensus(sub: ad.AnnData, pairs: pd.DataFrame,
                  args: argparse.Namespace) -> pd.DataFrame:
    """Run LIANA rank_aggregate on the subset and require non-empty LR rows."""
    from liana.method import rank_aggregate
    result = rank_aggregate(
        sub,
        groupby=args.cell_type_key,
        resource=pairs,
        use_raw=True,
        expr_prop=args.expr_prop,
        min_cells=args.min_cells,
        n_perms=args.n_perms,
        seed=args.seed,
        n_jobs=args.threads,
        return_all_lrs=False,
        inplace=False,
        verbose=False,
    )

    if result is None or result.empty:
        raise RuntimeError(
            f"LIANA returned no LR rows for sample {args.sample_id!r} "
            f"(resource pairs in .raw: {len(pairs)}, min_cells={args.min_cells})")
    return result


def write_tables(result: pd.DataFrame, stats_rows: list[dict],
                 args: argparse.Namespace) -> None:
    """Write the per-sample LR stats TSV and the coverage stats TSV."""
    import pandas as pd
    result = result.copy()
    result.insert(0, "sample_id", args.sample_id)
    result.to_csv(args.out, sep="\t", index=False)
    pd.DataFrame(stats_rows).to_csv(args.stats_out, sep="\t", index=False)


def main() -> None:
    """Orchestrate: parse args, subset the sample, run consensus, log totals."""
    args = parse_args()
    warnings.filterwarnings("ignore")
    if args.log:
        os.makedirs(os.path.dirname(os.path.abspath(args.log)), exist_ok=True)
    logger = setup_logger("liana_run", stream=sys.stdout, log_file=args.log)

    resource = load_resource(args.resource)
    sub = subset_sample(args.h5ad, args.sample_id, args.sample_key,
                        args.cell_type_key)
    pairs, stats_rows = match_coverage(sub, resource, args.cell_type_key)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    result = run_consensus(sub, pairs, args)
    write_tables(result, stats_rows, args)
    logger.info(f"sample {args.sample_id}: {len(result)} LR rows "
                f"({len(pairs)} resource pairs in .raw)")


if __name__ == "__main__":
    main()
