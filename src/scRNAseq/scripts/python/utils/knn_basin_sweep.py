#!/usr/bin/env python3
"""kNN merge-basin sweep: n_neighbors x resolution against a truth population.

Leiden on the kNN graph merges a small population into a neighbouring
community whenever shared gene programs lift their mutual edge count above
the modularity null; how many foreign cells a community absorbs depends on
the (n_pcs, n_neighbors, resolution) combination in a basin-like pattern —
single-point parameter probing is unreliable (observed spread 40..550
absorbed cells across the grid). This sweeps the grid on the STORED
``obsm[rep]`` matrix with engine-identical leiden
(``flavor="igraph", n_iterations=2, directed=False``) and scores every
combination by the purity of the cluster containing a marker-defined truth
population.

Truth rule per cell: clipped-z score of --truth-genes >= --truth-min AND
clipped-z score of --bg-genes <= --bg-max. Background genes are the shared
program that bridges the population to its neighbours (e.g. myofiber
structural genes when auditing an adipocyte island).

Usage:
  apptainer exec --bind /data/16T /data/16T/Database/env/scanpy/scanpy.sif \\
    python knn_basin_sweep.py \\
    -i /data/16T/.../Muscle_scTE_auto.h5ad \\
    -T Plin1,Cidec,Pck1,Cyp2e1,Cfd \\
    -B Ttn,Myh4,Acta1,Ckm,Myl1 \\
    -k 15,30,50 -r 0.5,0.65,0.8,1.0 -o sweep.tsv

Output TSV columns:
  n_neighbors  resolution  n_clusters  truth_n  cluster_n  purity  recall  absorbed
"""
import argparse
import collections
import sys
from pathlib import Path
from typing import Any, Callable, List

import numpy as np

_PROJECT_ROOT = Path(__file__).resolve().parents[5]
assert (_PROJECT_ROOT / "src" / "common" / "util").is_dir(), \
    f"Wrong project root: {_PROJECT_ROOT}"
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from src.common.util.LogUtil import setup_logger

logger = setup_logger("KnnBasinSweep", stream=sys.stdout)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from h5ad_annot_io import GeneSpace


def parse_list(text: str, cast: Callable[[str], Any] = str) -> List[Any]:
    """Parse a comma-separated CLI list.

    Parameters
    ----------
    text : str
    cast : callable, optional
        Element cast (default: str).

    Returns
    -------
    list
    """
    return [cast(x.strip()) for x in text.split(",") if x.strip()]


def truth_mask(gs, truth_genes, bg_genes, truth_min, bg_max):
    """Boolean truth mask from clipped-z marker scores.

    Parameters
    ----------
    gs : GeneSpace
    truth_genes, bg_genes : list of str
    truth_min, bg_max : float
        Score cutoffs for the truth and background sets.

    Returns
    -------
    np.ndarray of bool
    """
    t = gs.set_score(truth_genes, mode="clipped_z")
    b = gs.set_score(bg_genes, mode="clipped_z") if bg_genes else np.zeros_like(t)
    return (t >= truth_min) & (b <= bg_max)


def sweep(args):
    """Run the grid and print one table row per combination."""
    import anndata
    anndata.settings.allow_write_nullable_strings = True
    import scanpy as sc

    ad = sc.read_h5ad(args.input)
    gs = GeneSpace(args.input, layer=args.layer)
    mask = truth_mask(gs, parse_list(args.truth_genes),
                      parse_list(args.bg_genes) if args.bg_genes else [],
                      args.truth_min, args.bg_max)
    n_truth = int(mask.sum())
    logger.info("truth population: %d cells", n_truth)
    if n_truth < 10:
        raise SystemExit("truth population too small — check -T/-B/--truth-min")

    rep = np.asarray(ad.obsm[args.rep], dtype=np.float32)
    n = ad.n_obs
    hold = anndata.AnnData(X=np.zeros((n, 1), dtype=np.float32))
    hold.obsm[args.rep] = np.asarray(rep, dtype=np.float32)

    rows = []
    for k in parse_list(args.n_neighbors, int):
        sc.pp.neighbors(hold, n_neighbors=k, n_pcs=args.n_pcs,
                        use_rep=args.rep)
        for res in parse_list(args.resolution, float):
            key = f"_sweep_{k}_{res}"
            sc.tl.leiden(hold, resolution=res, key_added=key,
                         flavor="igraph", n_iterations=2, directed=False)
            lab = hold.obs[key].to_numpy().astype(str)
            cnt = collections.Counter(lab[mask])
            dom, dom_n = cnt.most_common(1)[0]
            m = lab == dom
            purity = float(mask[m].mean())
            recall = float(dom_n / n_truth)
            absorbed = int(m.sum() - mask[m].sum())
            rows.append((k, res, len(set(lab)), n_truth, int(m.sum()),
                         round(purity, 3), round(recall, 3), absorbed))
            logger.info("k=%d res=%s clusters=%d truth-cluster n=%d "
                        "purity=%.3f recall=%.3f absorbed=%d",
                        k, res, rows[-1][2], rows[-1][4], purity, recall,
                        absorbed)
            del hold.obs[key]

    header = ("n_neighbors", "resolution", "n_clusters", "truth_n",
              "cluster_n", "purity", "recall", "absorbed")
    out = args.output or "knn_basin_sweep.tsv"
    with open(out, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(x) for x in row) + "\n")
    best = sorted(rows, key=lambda r: (-r[5], r[7]))[0]
    logger.info("best (max purity, then min absorbed): k=%s res=%s purity=%s "
                "absorbed=%s — table: %s", best[0], best[1], best[5], best[7],
                out)
    return 0


def build_parser():
    p = argparse.ArgumentParser(
        description="n_neighbors x resolution merge-basin sweep")
    p.add_argument("-i", "--input", required=True, help="annotated h5ad")
    p.add_argument("-T", "--truth-genes", required=True,
                   help="comma-separated genes defining the truth population")
    p.add_argument("-B", "--bg-genes", default="",
                   help="comma-separated shared/bridge genes (truth cells "
                        "must score below --bg-max)")
    p.add_argument("--truth-min", type=float, default=0.1,
                   help="clipped-z truth score cutoff (default: 0.1)")
    p.add_argument("--bg-max", type=float, default=0.2,
                   help="clipped-z background ceiling (default: 0.2)")
    p.add_argument("-k", "--n-neighbors", default="15,30,50",
                   help="comma-separated kNN sizes (default: 15,30,50)")
    p.add_argument("-r", "--resolution", default="0.5,0.65,0.8,1.0",
                   help="comma-separated leiden resolutions "
                        "(default: 0.5,0.65,0.8,1.0)")
    p.add_argument("-R", "--rep", default="X_pca_harmony",
                   help="obsm representation (default: X_pca_harmony)")
    p.add_argument("-P", "--n-pcs", type=int, default=50,
                   help="PCs sliced from the representation (default: 50)")
    p.add_argument("-g", "--layer", default="raw",
                   choices=("raw", "counts"),
                   help="gene-value layer (default: raw)")
    p.add_argument("-o", "--output", default=None,
                   help="output TSV (default: knn_basin_sweep.tsv)")
    p.add_argument("-l", "--log", default=None, help="log file")
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.log:
        Path(args.log).parent.mkdir(parents=True, exist_ok=True)
    return sweep(args)


if __name__ == "__main__":
    sys.exit(main())
