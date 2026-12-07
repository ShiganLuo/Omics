#!/usr/bin/env python
"""Per-sample ligand-receptor consensus inference with LIANA (liana 1.8.1).

Runs rank_aggregate (consensus of natmi/connectome/logfc/sc/cellphonedb) on
one sample subset of a combined h5ad, with a caller-supplied ligand-receptor
resource.  Expression comes from .raw (full gene universe, matching the
pseudobulk DEG gene universe); .X of the annotated objects is the scaled
HVG matrix and is never used here.
"""

import argparse
import json
import os
import sys
import warnings


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--h5ad", required=True)
    p.add_argument("--sample-id", required=True)
    p.add_argument("--resource", required=True,
                   help="LR resource TSV with ligand/receptor columns")
    p.add_argument("--out", required=True, help="per-sample LR stats TSV")
    p.add_argument("--stats-out", required=True,
                   help="coverage / cell-count stats TSV")
    p.add_argument("--cell-type-key", default="cell_type")
    p.add_argument("--sample-key", default="sample_id")
    p.add_argument("--expr-prop", type=float, default=0.1)
    p.add_argument("--min-cells", type=int, default=10)
    p.add_argument("--n-perms", type=int, default=500)
    p.add_argument("--seed", type=int, default=1337)
    p.add_argument("--threads", type=int, default=1)
    return p.parse_args()


def load_resource(path):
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


def main():
    args = parse_args()
    warnings.filterwarnings("ignore")
    import anndata as ad
    import pandas as pd
    from liana.method import rank_aggregate

    resource = load_resource(args.resource)
    adata = ad.read_h5ad(args.h5ad)
    if args.sample_key not in adata.obs:
        raise ValueError(
            f"--h5ad {args.h5ad}: obs lacks sample key {args.sample_key!r}")
    if args.cell_type_key not in adata.obs:
        raise ValueError(
            f"--h5ad {args.h5ad}: obs lacks cell-type key "
            f"{args.cell_type_key!r}")
    sub = adata[adata.obs[args.sample_key] == args.sample_id].copy()
    if sub.n_obs == 0:
        raise ValueError(
            f"sample {args.sample_id!r} absent from {args.h5ad} "
            f"(obs.{args.sample_key})")
    if sub.raw is None:
        raise ValueError(
            f"{args.h5ad} has no .raw — per-sample LIANA needs the full "
            "gene universe in .raw")

    genes = set(sub.raw.var_names)
    n_lig = resource["ligand"].isin(genes).sum()
    n_rec = resource["receptor"].isin(genes).sum()
    pairs = resource[resource["ligand"].isin(genes)
                     & resource["receptor"].isin(genes)]
    cell_counts = sub.obs[args.cell_type_key].value_counts()

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    stats_rows = [{"metric": "cells", "value": sub.n_obs},
                  {"metric": "cell_types", "value": len(cell_counts)},
                  {"metric": "resource_pairs", "value": len(resource)},
                  {"metric": "resource_pairs_in_raw",
                   "value": int(len(pairs))},
                  {"metric": "ligands_in_raw", "value": int(n_lig)},
                  {"metric": "receptors_in_raw", "value": int(n_rec)}]
    for cell_type, n in cell_counts.items():
        stats_rows.append({"metric": f"cells::{cell_type}", "value": int(n)})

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

    result = result.copy()
    result.insert(0, "sample_id", args.sample_id)
    result.to_csv(args.out, sep="\t", index=False)
    pd.DataFrame(stats_rows).to_csv(args.stats_out, sep="\t", index=False)
    print(f"sample {args.sample_id}: {len(result)} LR rows "
          f"({len(pairs)} resource pairs in .raw)", file=sys.stderr)


if __name__ == "__main__":
    main()
