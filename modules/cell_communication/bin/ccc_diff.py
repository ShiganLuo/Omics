#!/usr/bin/env python
"""Per-contrast differential ligand-receptor table (one comparison step).

Compares one contrast (control vs experimental, one sample per group) on the
per-sample LIANA tables and writes lr_diff_<contrast>.tsv.

Statistics boundary: every group holds one sample (no biological replicates),
so cross-group differences are effect sizes + within-sample permutation
significance (cellphone_pvals), never group-level p-values.
"""

import argparse
import math
import os
import sys
import warnings


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lr-dir", required=True,
                   help="dir holding liana_<sample_id>.tsv per sample")
    p.add_argument("--contrasts-tsv", required=True,
                   help="index contrasts.tsv (row selected by --contrast)")
    p.add_argument("--contrast", required=True,
                   help="contrast_token of the row to process")
    p.add_argument("--out", required=True)
    p.add_argument("--resource-annotation", default="",
                   help="LR resource TSV carrying evidence/PMID columns")
    p.add_argument("--eps", type=float, default=0.1)
    p.add_argument("--p-cut", type=float, default=0.05)
    return p.parse_args()




def load_resource_annotations(path):
    """Pair-keyed annotation columns from the LR resource TSV (best-effort).

    Keeps evidence/provenance columns (interaction_id, evidence, protein
    locations, human aliases, PMIDs) so every delivered edge can be traced
    to its primary literature; returns None when the file lacks the pair
    columns.
    """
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
    if "ligand" not in df.columns or "receptor" not in df.columns:
        return None
    keep = [c for c in ("interaction_id", "evidence", "human_ligand",
                        "human_receptor", "ligand_location",
                        "receptor_location", "pmids") if c in df.columns]
    if not keep:
        return None
    out = df[["ligand", "receptor"] + keep].copy()
    for c in keep:
        out[c] = out[c].fillna("").astype(str)
    return out.groupby(["ligand", "receptor"], as_index=False).agg(
        {c: (lambda s: ";".join(sorted({x for x in s if x}))) for c in keep})



def load_sample(path):
    import pandas as pd
    df = pd.read_csv(path, sep="\t")
    for col in ("source", "target", "ligand_complex", "receptor_complex",
                "lr_means", "lrscore", "cellphone_pvals"):
        if col not in df.columns:
            raise ValueError(f"{path}: missing LIANA column {col!r}")
    return df


def group_stats(frames):
    import pandas as pd
    keys = ["source", "target", "ligand_complex", "receptor_complex"]
    merged = pd.concat(
        [df[keys + ["lr_means", "lrscore", "cellphone_pvals"]]
         for df in frames], ignore_index=True)
    return merged.groupby(keys, as_index=False).agg(
        lr_means=("lr_means", "mean"),
        lrscore=("lrscore", "mean"),
        pval=("cellphone_pvals", "min"),
        n_samples=("lr_means", "size"),
    )


def main():
    args = parse_args()
    warnings.filterwarnings("ignore")
    import pandas as pd

    keys = ["source", "target", "ligand_complex", "receptor_complex"]
    contrasts = pd.read_csv(args.contrasts_tsv, sep="\t", dtype=str)
    row = contrasts[contrasts["contrast_token"] == args.contrast]
    if row.empty:
        raise ValueError(
            f"{args.contrasts_tsv}: no row with contrast_token="
            f"{args.contrast!r}")
    if len(row) > 1:
        raise ValueError(
            f"{args.contrasts_tsv}: contrast_token {args.contrast!r} "
            f"is not unique")
    row = row.iloc[0]

    cache = {}

    def sample_df(sample_id):
        if sample_id not in cache:
            path = os.path.join(args.lr_dir, f"liana_{sample_id}.tsv")
            if not os.path.isfile(path):
                raise ValueError(
                    f"missing per-sample LR table {path} — run the "
                    "cell_communication_liana rule first")
            cache[sample_id] = load_sample(path)
        return cache[sample_id]

    ctrl = group_stats([sample_df(s)
                        for s in row["control_samples"].split(",")])
    exp = group_stats([sample_df(s)
                       for s in row["experimental_samples"].split(",")])
    both = ctrl.merge(exp, on=keys, how="outer", suffixes=("_ctrl", "_exp"))
    for col, fill in (("lr_means_ctrl", 0.0), ("lr_means_exp", 0.0),
                      ("lrscore_ctrl", 0.0), ("lrscore_exp", 0.0),
                      ("pval_ctrl", 1.0), ("pval_exp", 1.0)):
        both[col] = both[col].fillna(fill)
    both["delta_magnitude"] = (
        (both["lr_means_exp"] + args.eps) / (both["lr_means_ctrl"] + args.eps)
    ).map(math.log2)
    both["delta_specificity"] = both["lrscore_exp"] - both["lrscore_ctrl"]
    both["pval_min"] = both[["pval_ctrl", "pval_exp"]].min(axis=1)
    both["significant"] = both["pval_min"] <= args.p_cut
    both.insert(0, "contrast_label", row["label"])
    both.insert(0, "contrast", row["contrast_token"])
    if args.resource_annotation:
        annot = load_resource_annotations(args.resource_annotation)
        if annot is not None:
            both = both.merge(
                annot,
                left_on=["ligand_complex", "receptor_complex"],
                right_on=["ligand", "receptor"], how="left").drop(
                columns=["ligand", "receptor"])
    both = both.sort_values(
        ["significant", "delta_magnitude"],
        ascending=[False, False]).reset_index(drop=True)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    both.to_csv(args.out, sep="\t", index=False)
    print(f"contrast {row['contrast_token']}: {len(both)} edges, "
          f"{int(both['significant'].sum())} significant", file=sys.stderr)


if __name__ == "__main__":
    main()
