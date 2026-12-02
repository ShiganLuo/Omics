#!/usr/bin/env python3
"""Cell-type-specific transposon demethylation typing across ages.

Methylation side of Zeng et al., Cell 2026 (10.1016/j.cell.2026.02.015):
from a TE-locus methylation long table (one row per TE locus x cell type
x age with an mCG fraction - the same shape fiberseq/mods emits for its
TE axis), computes

- binarized hypomethylation: mCG < --meth-thresh (0.75) -> 1
  (paper: "regions with methylated mCG fractions < 0.75 were assigned a
  value of 1 (hypomethylated)"); loci hypomethylated in >= 1 cell type
  are kept;
- LSI embedding of the binary TE x (cell_type, age) matrix
  (log-TF-IDF + truncated SVD, the ALLCools LSI route) and Leiden
  clustering of TE loci;
- per cluster x cell type: mean mCG per age, early (ages[0] -> ages[1])
  and late (ages[1] -> ages[2]) demethylation drift, i.e. the paper's
  methylation drifting rates.

Usage:
    python te_demeth.py --table te_meth_long.tsv --ages 2mo,9mo,18mo \
        --outdir out/
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from aging_lib import setup_logger, write_tsv  # noqa: E402

REQUIRED = ["chrom", "start", "end", "cell_type", "age", "mcg"]


def lsi_matrix(B: np.ndarray, n_comp: int) -> np.ndarray:
    """log-TF-IDF + truncated SVD (ALLCools-style LSI)."""
    from sklearn.decomposition import TruncatedSVD
    tf = B / np.maximum(B.sum(axis=1, keepdims=True), 1)
    idf = np.log(1 + B.shape[0] / np.maximum(B.sum(axis=0), 1))
    X = np.log1p(tf * idf)
    k = int(min(n_comp, min(X.shape) - 1)) or 1
    svd = TruncatedSVD(n_components=k, random_state=0)
    return svd.fit_transform(X)


def leiden_clusters(E: np.ndarray, resolution: float, seed: int,
                    n_neighbors: int) -> List[str]:
    """Leiden over the LSI embedding (scanpy)."""
    import scanpy as sc
    import anndata as ad
    np.random.seed(seed)
    adata = ad.AnnData(E.astype(np.float32))
    sc.pp.neighbors(adata, n_neighbors=int(min(n_neighbors, E.shape[0] - 1)),
                    metric="cosine", random_state=seed)
    try:
        sc.tl.leiden(adata, resolution=resolution, random_state=seed,
                     flavor="leidenalg", directed=False)
    except TypeError:
        sc.tl.leiden(adata, resolution=resolution, random_state=seed)
    return [str(x) for x in adata.obs["leiden"]]


def run(args: argparse.Namespace, logger) -> int:
    df = pd.read_csv(args.table, sep="\t")
    df.columns = [c.lower() for c in df.columns]
    missing = [c for c in REQUIRED if c not in df.columns]
    if missing:
        logger.error(f"table missing column(s): {missing}; required: "
                     f"{REQUIRED} (+ optional te_subfamily/te_family/"
                     "te_class)")
        return 1
    ages = [a.strip() for a in str(args.ages).split(",") if a.strip()]
    if len(ages) != 3:
        logger.error(f"--ages expects exactly 3 ordered labels "
                     f"(young,mid,old), got: {ages}")
        return 1
    df = df[df["age"].astype(str).isin(ages)]
    df["mcg"] = pd.to_numeric(df["mcg"], errors="coerce")
    df = df.dropna(subset=["mcg"])
    logger.info(f"rows={len(df)} cell_types="
                f"{df['cell_type'].nunique()} ages={ages}")

    df["key"] = df["cell_type"].astype(str) + "@" + df["age"].astype(str)
    keys = sorted(df["key"].unique())
    loci = (df["chrom"].astype(str) + ":" + df["start"].astype(str) + "-"
            + df["end"].astype(str))
    df = df.assign(locus=loci)
    piv = df.pivot_table(index="locus", columns="key", values="mcg",
                         aggfunc="mean")
    M = piv.to_numpy(dtype=float)
    B = (M < args.meth_thresh).astype(np.int8)
    keep = B.max(axis=1) > 0
    piv = piv.loc[keep]
    B = B[keep]
    logger.info(f"TE loci kept (hypomethylated in >=1 cell type): "
                f"{B.shape[0]} / {M.shape[0]}")

    E = lsi_matrix(B, args.n_comp)
    labels = leiden_clusters(E, args.resolution, args.seed, 15)
    cl = pd.Series(labels, index=piv.index, name="te_cluster")

    meta = df.drop_duplicates("locus").set_index("locus")
    out_rows = [[locus, meta.at[locus, "chrom"], meta.at[locus, "start"],
                 meta.at[locus, "end"], cl.loc[locus]]
                + ([meta.at[locus, "te_subfamily"]]
                   if "te_subfamily" in meta.columns else [])
                for locus in piv.index]
    hdr = ["locus", "chrom", "start", "end", "te_cluster"]
    if "te_subfamily" in meta.columns:
        hdr.append("te_subfamily")
    write_tsv(str(Path(args.outdir) / "te_clusters.tsv"), hdr, out_rows)

    drift_rows = []
    df2 = df.assign(te_cluster=df["locus"].map(cl))
    for (ct, grp) in df2.groupby("cell_type"):
        piv_ct = grp.pivot_table(index="te_cluster", columns="age",
                                 values="mcg", aggfunc="mean")
        for tc in sorted(grp["te_cluster"].dropna().unique()):
            vals = [float(piv_ct.at[tc, a])
                    if (a in piv_ct.columns and tc in piv_ct.index)
                    else float("nan") for a in ages]
            early = vals[1] - vals[0]
            late = vals[2] - vals[1]
            drift_rows.append([
                ct, tc,
                int(grp[grp["te_cluster"] == tc]["locus"].nunique()),
                _round_or_none(vals[0]), _round_or_none(vals[1]),
                _round_or_none(vals[2]),
                _round_or_none(early), _round_or_none(late)])
    write_tsv(str(Path(args.outdir) / "te_cluster_drift.tsv"),
              ["cell_type", "te_cluster", "n_loci", f"mcg_{ages[0]}",
               f"mcg_{ages[1]}", f"mcg_{ages[2]}", "drift_early",
               "drift_late"], drift_rows)
    _plot(args, df2, ages, logger)
    logger.info("wrote TE demethylation typing tables")
    return 0


def _round_or_none(v: float) -> Optional[float]:
    return round(float(v), 4) if np.isfinite(v) else None


def _plot(args, df: pd.DataFrame, ages: Sequence[str], logger) -> None:
    if not args.format:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    hm = df.pivot_table(index="te_cluster", columns=["cell_type", "age"],
                        values="mcg", aggfunc="mean")
    if hm.empty:
        return
    fig, ax = plt.subplots(figsize=(max(8, 0.25 * hm.shape[1]),
                                    max(3, 0.4 * hm.shape[0])))
    im = ax.pcolormesh(hm.to_numpy(), cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(np.arange(hm.shape[1]) + 0.5)
    ax.set_xticklabels([f"{a}" for a in hm.columns], rotation=90,
                       fontsize=5)
    ax.set_yticks(np.arange(hm.shape[0]) + 0.5)
    ax.set_yticklabels(hm.index, fontsize=7)
    fig.colorbar(im, ax=ax, shrink=0.8, label="mean mCG")
    fig.tight_layout()
    for fmt in args.format:
        out = Path(args.outdir) / f"te_demeth_heatmap.{fmt}"
        fig.savefig(out, dpi=args.dpi)
        logger.info(f"wrote {out}")
    plt.close(fig)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="te_demeth.py",
        description="TE demethylation typing + drift (Zeng et al. 2026).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-t", "--table", type=Path, required=True,
                   help="TE methylation long TSV (chrom, start, end, "
                        "cell_type, age, mcg; optional te_* annotation)")
    p.add_argument("-a", "--ages", type=str, required=True,
                   help="exactly 3 ordered age labels, comma-separated "
                        "(young,mid,old)")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("--meth-thresh", type=float, default=0.75,
                   help="hypomethylation cutoff (paper: mCG < 0.75)")
    p.add_argument("--n-comp", type=int, default=30, help="LSI components")
    p.add_argument("-r", "--resolution", type=float, default=1.0,
                   help="Leiden resolution over TE loci")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("-f", "--format", action="append", default=None,
                   help="figure format, repeatable")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("TeDemeth",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    if not Path(args.table).exists():
        logger.error(f"input not found: {args.table}")
        return 1
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
