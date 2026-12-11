#!/usr/bin/env python3
"""Block-level cluster identity audit and adjudication for annotated h5ad.

kNN graph clustering (leiden) merges small populations into neighbouring
communities whenever a shared gene program lifts their mutual edge count
above the modularity null (the merge-basin effect; see the scanpy module
README section "UMAP 坐标与 cluster 身份不一致"). The visible symptom is a
cluster whose cells sit in another cluster's UMAP territory. This tool
detects such foreign blocks (DBSCAN components away from the cluster core),
tabulates per-block identity evidence against marker sets, and — in
``adjudicate`` mode — reassigns confirmed foreign cells to the kNN
majority of their neighbourhood, keeping leiden / cell_type / llm_label
columns in sync.

Adjudication is BLOCK-level on purpose: single-cell marker classification
on single-nucleus data tops out around 0.8 accuracy (dropout zeroes set
members, shared genes score inside foreign types), while whole coherent
blocks show decisive per-gene contrasts (marker means dropping to ~0).

Markers JSON: one entry per cell-type label as spelled in the label column,
value = marker gene list:
    {"Smooth muscle cell": ["Myh11", "Mylk", "Npy1r", "Pde3a"],
     "Myofiber": ["Ttn", "Acta1", "Ckm", "Myl1", "Neb"]}

Labels merged for decision purposes (no inter-subtype churn) via
``--treat-as-one``: their gene lists are pooled under the first label.

Usage (audit, read-only):
  apptainer exec --bind /data/16T /data/16T/Database/env/scanpy/scanpy.sif \\
    python cluster_identity_adjudication.py audit \\
    -i /data/16T/.../Muscle_scTE_auto.h5ad -m markers.json \\
    -C leiden -c cell_type --treat-as-one "Mature myofiber,Slow TypeI myofiber,Myofiber"

Usage (adjudicate, writes h5ad with backup and refreshes plain UMAPs):
  apptainer exec --bind /data/16T /data/16T/Database/env/scanpy/scanpy.sif \\
    python cluster_identity_adjudication.py adjudicate \\
    -i /data/16T/.../Muscle_scTE_auto.h5ad -m markers.json \\
    -t 0.6 -p /data/16T/luosg/workflow/Omics/modules/scanpy/bin/plot.py \\
    -d /data/16T/.../Muscle_scTE_auto_reports/plot

Marker panels and DEG figures are NOT regenerated here — run
``modules/scanpy/bin/scRNAseq.py reannotate`` afterwards (it re-renders
annotation-derived outputs from the current labels).
"""
import argparse
import collections
import importlib.util
import json
import shutil
import sys
from datetime import datetime
from pathlib import Path

import numpy as np

_PROJECT_ROOT = Path(__file__).resolve().parents[5]
assert (_PROJECT_ROOT / "src" / "common" / "util").is_dir(), \
    f"Wrong project root: {_PROJECT_ROOT}"
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from src.common.util.LogUtil import setup_logger

logger = setup_logger("ClusterIdentityAdjudication", stream=sys.stdout)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from h5ad_annot_io import GeneSpace, read_obs, read_umap, read_str


def load_markers(path, treat_as_one=None):
    """Load the marker-set JSON and merge labels listed in treat_as_one.

    Parameters
    ----------
    path : str
        Markers JSON (label -> gene list).
    treat_as_one : str or None
        Comma-separated labels pooled into one identity group (pooled under
        the first label).

    Returns
    -------
    dict of str -> list of str
    """
    with open(path) as fh:
        markers = json.load(fh)
    if treat_as_one:
        labels = [x.strip() for x in treat_as_one.split(",") if x.strip()]
        head = labels[0]
        pooled = list(markers.get(head, []))
        for extra in labels[1:]:
            for g in markers.get(extra, []):
                if g not in pooled:
                    pooled.append(g)
            markers.pop(extra, None)
        markers[head] = pooled
    return markers


def cluster_blocks(umap, idx, eps, min_block):
    """Split one cluster's cells into spatial components.

    Parameters
    ----------
    umap : np.ndarray
        (n_cells, 2) coordinates.
    idx : np.ndarray
        Cell indices belonging to the cluster.
    eps : float
        DBSCAN neighbourhood radius in UMAP units.
    min_block : int
        DBSCAN min_samples.

    Returns
    -------
    main_idx, rest : np.ndarray, dict of label -> np.ndarray
        Largest component and the remaining components (noise = key -1).
    """
    from sklearn.cluster import DBSCAN
    lab = DBSCAN(eps=eps, min_samples=min_block).fit(umap[idx]).labels_
    comp = collections.Counter(lab.tolist())
    main_lb = comp.most_common(1)[0][0]
    main_idx = idx[lab == main_lb]
    rest = {lb: idx[lab == lb] for lb in comp if lb != main_lb}
    return main_idx, rest


def outside_knn_vote(conn, leiden, idx, own_cluster):
    """Majority cluster among each cell's neighbours outside its own cluster.

    Parameters
    ----------
    conn : scipy.sparse.csr_matrix
        kNN connectivity.
    leiden : np.ndarray
        Cluster label per cell.
    idx : np.ndarray
        Cells to vote for.
    own_cluster : str
        Cluster label treated as "own".

    Returns
    -------
    dict of str -> int
        Majority-vote target counts (cells with no outside neighbour are
        absent).
    """
    votes = collections.Counter()
    targets = {}
    for i in idx:
        nb = [j for j in conn.indices[conn.indptr[i]:conn.indptr[i + 1]]
              if leiden[j] != own_cluster]
        if nb:
            win = collections.Counter(leiden[nb]).most_common(1)[0][0]
            votes[win] += 1
            targets[i] = win
    return votes, targets


def audit(args, markers, obs, umap, gs):
    """Print per-cluster geometry and per-block identity evidence."""
    leiden = obs[args.cluster_col]
    ctype = obs[args.label_col]
    import h5py
    with h5py.File(args.input, "r") as f:
        conn = f["obsp/connectivities"]
        from scipy import sparse
        conn = sparse.csr_matrix((conn["data"][:], conn["indices"][:],
                                  conn["indptr"][:]))
    scores = {t: gs.set_score(genes, mode="mean_log") for t, genes in markers.items()}
    for cl in sorted(set(leiden), key=lambda x: (len(x), x)):
        if args.clusters and cl not in args.clusters.split(","):
            continue
        idx = np.where(leiden == cl)[0]
        own = collections.Counter(ctype[idx]).most_common(1)[0][0]
        main_idx, rest = cluster_blocks(umap, idx, args.eps, args.min_block)
        med = np.median(umap[idx], axis=0)
        d = np.linalg.norm(umap[idx] - med, axis=1)
        logger.info("cluster %s (%s) n=%d radius p50/p90=%.2f/%.2f blocks=%s",
                    cl, own, len(idx), np.percentile(d, 50),
                    np.percentile(d, 90),
                    {lb: len(v) for lb, v in rest.items()})
        blocks = {"core": main_idx, **{f"block{lb}": v for lb, v in rest.items()}}
        for tag, sel in blocks.items():
            if len(sel) < 3:
                continue
            means = "  ".join(f"{t}={scores[t][sel].mean():.2f}" for t in markers)
            votes, _ = outside_knn_vote(conn, leiden, sel, cl)
            logger.info("  %-8s n=%-5d centroid=%s | %s | outside votes=%s",
                        tag, len(sel),
                        np.round(umap[sel].mean(axis=0), 1).tolist(),
                        means, dict(votes.most_common(5)))
    return 0


def adjudicate(args, markers, obs, umap, gs):
    """Move identity-weak foreign blocks to their outside-kNN majority."""
    import anndata
    anndata.settings.allow_write_nullable_strings = True
    import scanpy as sc
    import h5py
    from scipy import sparse

    leiden = obs[args.cluster_col]
    ctype = obs[args.label_col]
    with h5py.File(args.input, "r") as f:
        conn_g = f["obsp/connectivities"]
        conn = sparse.csr_matrix((conn_g["data"][:], conn_g["indices"][:],
                                  conn_g["indptr"][:]))
    scores = {t: gs.set_score(genes, mode="mean_log") for t, genes in markers.items()}
    ad = sc.read_h5ad(args.input)
    df = ad.obs
    for col in (args.cluster_col, args.label_col, args.llm_col):
        if col in df.columns:
            df[col] = df[col].astype(str)
    label_of = {}
    for cl in set(leiden):
        m = leiden == cl
        label_of[cl] = collections.Counter(ctype[m]).most_common(1)[0][0]

    moved = collections.Counter()
    for cl in sorted(set(leiden), key=lambda x: (len(x), x)):
        if args.clusters and cl not in args.clusters.split(","):
            continue
        idx = np.where(leiden == cl)[0]
        own = label_of[cl]
        own_genes = markers.get(own, [])
        if not own_genes:
            logger.warning("cluster %s: no marker set for label %r — skipped",
                           cl, own)
            continue
        main_idx, rest = cluster_blocks(umap, idx, args.eps, args.min_block)
        core_lvl = scores[own][main_idx].mean()
        for lb, sel in rest.items():
            weak = sel[scores[own][sel] < args.core_threshold * core_lvl]
            if not len(weak):
                continue
            _, targets = outside_knn_vote(conn, leiden, weak, cl)
            for i in weak:
                win = targets.get(i)
                if win is None:
                    d = np.linalg.norm(umap - umap[i], axis=1)
                    d[leiden == cl] = np.inf
                    win = leiden[int(np.argmin(d))]
                df.iat[i, df.columns.get_loc(args.cluster_col)] = win
                df.iat[i, df.columns.get_loc(args.label_col)] = label_of[win]
                if args.llm_col in df.columns:
                    df.iat[i, df.columns.get_loc(args.llm_col)] = label_of[win]
                moved[(cl, win)] += 1
            logger.info("cluster %s block%s: %d/%d cells below %.0f%% of core "
                        "(%.2f) -> reassigned", cl, lb, len(weak), len(sel),
                        args.core_threshold * 100, core_lvl)
    logger.info("total moved: %d | detail: %s",
                sum(moved.values()),
                {f"{a}->{b}": v for (a, b), v in moved.items()})
    if args.dry_run:
        logger.info("dry run — nothing written")
        return 0

    for col in (args.cluster_col, args.label_col, args.llm_col):
        if col in df.columns:
            df[col] = df[col].astype("category")
    ad.uns["cluster_identity_adjudication"] = {
        "time": datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "markers_json": str(Path(args.markers).resolve()),
        "core_threshold": args.core_threshold,
        "eps": args.eps,
        "min_block": args.min_block,
        "moved": {f"{a}->{b}": v for (a, b), v in moved.items()},
    }
    out = args.output or args.input
    if args.backup and out == args.input:
        bak = str(args.input) + ".bak_" + datetime.now().strftime("%Y%m%d")
        shutil.copy2(args.input, bak)
        logger.info("backup: %s", bak)
    ad.write_h5ad(out)
    logger.info("written: %s", out)

    if args.plot_module:
        _refresh_umaps(args, ad)
    return 0


def _refresh_umaps(args, ad):
    """Regenerate plain UMAP figures through the scanpy module plotter."""
    spec = importlib.util.spec_from_file_location(
        "scanpy_plot", Path(args.plot_module).resolve())
    module = importlib.util.module_from_spec(spec)
    module_dir = str(Path(args.plot_module).resolve().parent)
    if module_dir not in sys.path:
        sys.path.insert(0, module_dir)
    spec.loader.exec_module(module)
    plotter = module.ScanpyPlotter(plot_dir=args.plot_dir, dpi=args.dpi)
    cols = [c for c in args.annotation_cols.split(",") if c in ad.obs.columns]
    plotter.plot_annotate(ad, marker_file="", annotate_group=args.cluster_col,
                          annotation_keys=cols, has_rank_genes=False)
    plotter.plot_cluster(ad, cluster_key=args.cluster_col,
                         sample_key=args.sample_col)
    logger.info("plain UMAP figures refreshed under %s", args.plot_dir)


def build_parser():
    p = argparse.ArgumentParser(
        description="Block-level cluster identity audit/adjudication")
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("audit", "adjudicate"):
        sp = sub.add_parser(name)
        sp.add_argument("-i", "--input", required=True,
                        help="annotated h5ad (obs labels + X_umap + connectivities)")
        sp.add_argument("-m", "--markers", required=True,
                        help="markers JSON (label -> gene list)")
        sp.add_argument("-C", "--cluster-col", default="leiden",
                        help="cluster column (default: leiden)")
        sp.add_argument("-c", "--label-col", default="cell_type",
                        help="cell-type label column (default: cell_type)")
        sp.add_argument("-u", "--umap-key", default="X_umap",
                        help="obsm key for geometry (default: X_umap)")
        sp.add_argument("-g", "--layer", default="raw",
                        choices=("raw", "counts"),
                        help="gene-value layer (default: raw)")
        sp.add_argument("-e", "--eps", type=float, default=0.7,
                        help="DBSCAN radius in UMAP units (default: 0.7)")
        sp.add_argument("-b", "--min-block", type=int, default=10,
                        help="DBSCAN min_samples (default: 10)")
        sp.add_argument("-s", "--clusters", default=None,
                        help="comma-separated cluster ids to process "
                             "(default: all)")
        sp.add_argument("-1", "--treat-as-one", default=None,
                        help="comma-separated labels pooled into one identity "
                             "group (no inter-subtype churn)")
        sp.add_argument("-l", "--log", default=None,
                        help="log file (also logs to stdout)")
    ap = sub.choices["adjudicate"]
    ap.add_argument("-t", "--core-threshold", type=float, default=0.6,
                    help="own-marker mean below this fraction of the core "
                         "flags a block as foreign (default: 0.6)")
    ap.add_argument("-o", "--output", default=None,
                    help="write target (default: in-place)")
    ap.add_argument("-n", "--dry-run", action="store_true",
                    help="report the plan and exit without writing")
    ap.add_argument("--no-backup", dest="backup", action="store_false",
                    help="skip the dated in-place backup")
    ap.add_argument("-p", "--plot-module", default=None,
                    help="modules/scanpy/bin/plot.py path (refresh plain UMAPs)")
    ap.add_argument("-d", "--plot-dir", default=None,
                    help="plot output directory (required with -p)")
    ap.add_argument("-k", "--cluster-key", default="leiden",
                    help="cluster key for plotting (default: leiden)")
    ap.add_argument("-S", "--sample-col", default="sample_id",
                    help="sample column for plotting (default: sample_id)")
    ap.add_argument("-a", "--annotation-cols", default="cell_type,llm_label",
                    help="comma-separated annotation columns to plot")
    ap.add_argument("--dpi", type=int, default=300, help="figure dpi")
    ap.add_argument("--llm-col", default="llm_label",
                    help="llm label column kept in sync (default: llm_label)")
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.cmd == "adjudicate" and args.plot_module and not args.plot_dir:
        raise SystemExit("--plot-dir is required with -p/--plot-module")
    if args.log:
        Path(args.log).parent.mkdir(parents=True, exist_ok=True)
        setup_logger("ClusterIdentityAdjudication", stream=sys.stdout,
                     log_file=args.log)
    markers = load_markers(args.markers, args.treat_as_one)
    obs = read_obs(args.input, columns=(args.cluster_col, args.label_col))
    umap = read_umap(args.input, key=args.umap_key)
    gs = GeneSpace(args.input, layer=args.layer)
    if args.cmd == "audit":
        return audit(args, markers, obs, umap, gs)
    return adjudicate(args, markers, obs, umap, gs)


if __name__ == "__main__":
    sys.exit(main())
