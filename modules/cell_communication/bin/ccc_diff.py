#!/usr/bin/env python
"""Per-contrast differential ligand-receptor table (one comparison step).

Usage:
    ccc_diff.py --lr-dir DIR --contrasts-tsv TSV --contrast TOKEN --out OUT
        [--resource-annotation TSV] [--eps FLOAT] [--p-cut FLOAT] [--log FILE]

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
from typing import TYPE_CHECKING, Callable, Iterable, Optional

if TYPE_CHECKING:
    import pandas as pd

_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:
    sys.path.insert(0, _BIN_DIR)
from _ccclib import setup_logger


def parse_args() -> argparse.Namespace:
    """Parse the command-line options for one contrast comparison."""
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-d", "--lr-dir", required=True,
                   help="dir holding liana_<sample_id>.tsv per sample")
    p.add_argument("-i", "--contrasts-tsv", required=True,
                   help="index contrasts.tsv (row selected by --contrast)")
    p.add_argument("-c", "--contrast", required=True,
                   help="contrast_token of the row to process")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("-r", "--resource-annotation", default="",
                   help="LR resource TSV carrying evidence/PMID columns")
    p.add_argument("-e", "--eps", type=float, default=0.1)
    p.add_argument("-p", "--p-cut", type=float, default=0.05)
    p.add_argument("-l", "--log", default="",
                   help="optional log file (parent dirs are created)")
    return p.parse_args()


def load_resource_annotations(path: str) -> Optional["pd.DataFrame"]:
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


def load_sample(path: str) -> "pd.DataFrame":
    """Read one per-sample LIANA table, validating its required columns."""
    import pandas as pd
    df = pd.read_csv(path, sep="\t")
    for col in ("source", "target", "ligand_complex", "receptor_complex",
                "lr_means", "lrscore", "cellphone_pvals"):
        if col not in df.columns:
            raise ValueError(f"{path}: missing LIANA column {col!r}")
    return df


def group_stats(frames: Iterable["pd.DataFrame"]) -> "pd.DataFrame":
    """Aggregate per-sample tables into one group-level statistics frame."""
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


def select_contrast_row(contrasts_tsv: str, contrast: str) -> "pd.Series":
    """Load contrasts.tsv and return its unique row for one token."""
    import pandas as pd
    contrasts = pd.read_csv(contrasts_tsv, sep="\t", dtype=str)
    row = contrasts[contrasts["contrast_token"] == contrast]
    if row.empty:
        raise ValueError(
            f"{contrasts_tsv}: no row with contrast_token="
            f"{contrast!r}")
    if len(row) > 1:
        raise ValueError(
            f"{contrasts_tsv}: contrast_token {contrast!r} "
            f"is not unique")
    return row.iloc[0]


def cache_sample_loader(lr_dir: str) -> Callable[[str], "pd.DataFrame"]:
    """Return a load-once accessor for liana_<sample_id>.tsv tables."""
    cache = {}

    def sample_df(sample_id: str) -> "pd.DataFrame":
        if sample_id not in cache:
            path = os.path.join(lr_dir, f"liana_{sample_id}.tsv")
            if not os.path.isfile(path):
                raise ValueError(
                    f"missing per-sample LR table {path} — run the "
                    "cell_communication_liana rule first")
            cache[sample_id] = load_sample(path)
        return cache[sample_id]

    return sample_df


def compare_groups(row: "pd.Series",
                   sample_df: Callable[[str], "pd.DataFrame"],
                   eps: float, p_cut: float) -> "pd.DataFrame":
    """Outer-merge control vs experimental stats into effect-size columns."""
    keys = ["source", "target", "ligand_complex", "receptor_complex"]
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
        (both["lr_means_exp"] + eps) / (both["lr_means_ctrl"] + eps)
    ).map(math.log2)
    both["delta_specificity"] = both["lrscore_exp"] - both["lrscore_ctrl"]
    both["pval_min"] = both[["pval_ctrl", "pval_exp"]].min(axis=1)
    both["significant"] = both["pval_min"] <= p_cut
    both.insert(0, "contrast_label", row["label"])
    both.insert(0, "contrast", row["contrast_token"])
    return both


def annotate_edges(both: "pd.DataFrame",
                   resource_annotation: str) -> "pd.DataFrame":
    """Join literature columns onto delivered edges when a resource is given."""
    if resource_annotation:
        annot = load_resource_annotations(resource_annotation)
        if annot is not None:
            both = both.merge(
                annot,
                left_on=["ligand_complex", "receptor_complex"],
                right_on=["ligand", "receptor"], how="left").drop(
                columns=["ligand", "receptor"])
    return both


def rank_edges(both: "pd.DataFrame") -> "pd.DataFrame":
    """Order edges by significance then effect size, both descending."""
    return both.sort_values(
        ["significant", "delta_magnitude"],
        ascending=[False, False]).reset_index(drop=True)


def write_lr_diff(both: "pd.DataFrame", out: str) -> None:
    """Write the lr_diff TSV, creating the output directory first."""
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    both.to_csv(out, sep="\t", index=False)


def prepare_log_path(log: str) -> Optional[str]:
    """Create the parent directory of an optional log file path."""
    if not log:
        return None
    os.makedirs(os.path.dirname(os.path.abspath(log)), exist_ok=True)
    return log


def main() -> int:
    """Run one contrast comparison end to end."""
    args = parse_args()
    warnings.filterwarnings("ignore")
    logger = setup_logger("ccc_diff", stream=sys.stdout,
                          log_file=prepare_log_path(args.log))
    row = select_contrast_row(args.contrasts_tsv, args.contrast)
    both = compare_groups(row, cache_sample_loader(args.lr_dir),
                          args.eps, args.p_cut)
    both = annotate_edges(both, args.resource_annotation)
    ranked = rank_edges(both)
    write_lr_diff(ranked, args.out)
    logger.info("contrast %s: %d edges, %d significant",
                row["contrast_token"], len(ranked),
                int(ranked["significant"].sum()))
    return 0


if __name__ == "__main__":
    main()
