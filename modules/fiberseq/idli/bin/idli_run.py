#!/usr/bin/env python3
"""IDLI-style nucleosome distortion typing on single chromatin fibres.

Computational adaptation of Yang et al., Nature 2026 (10.1038/
s41586-026-10418-6, IDLI - Iteratively Defined Lengths of Inaccessibility)
for fibertools element channels:

1. Footprint atlas: protected intervals per fibre = fibre span minus the
   union of its MSP (accessible) blocks - the m6A-methyltransferase-
   protected segments, lengths 20-400 bp.
2. MDR QC: mononucleosome/dinucleosome peak-height ratio of the footprint
   length histogram (scipy find_peaks); libraries below --mdr-min fail.
3. Candidate footprints: length <= --max-footprint (200) with midpoint
   within --flank (500) of an anchor midpoint (epigenomic domains, repeats
   or TF motifs supplied as a BED with class in col4, strand in col6).
4. Per-footprint feature: m6A mark profile over a --window (140) bp window
   centred on the footprint midpoint, binned at --feature-bin (5) bp and
   Gaussian-smoothed at each of --scales (1,5,15) - a resolution ladder
   standing in for the paper's multi-transition-probability NN-HMM
   accessibility (three t values x 140 bp = 420 features there).
5. Leiden clustering (PCA -> correlation kNN -> Leiden, resolution param),
   dropping least-abundant clusters that cumulatively sum to <= 10%.
6. Horizon table: per type, z-scored enrichment of footprint sizes
   (20-200 bp) at positions (+/- 70 bp from anchor midpoint).
7. Enrichment of types over anchor classes: Fisher odds ratios with
   Storey q-values.
8. Triplet co-occurrence: consecutive footprint type triples per fibre,
   log2(observed/expected) with Fisher + BH FDR.

Usage:
    python idli_run.py --msp s1.msp.bed.gz --m6a s1.m6a.bed.gz \
        --anchors anchors.bed --outdir out/ --sample s1
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_FAMILY_BIN = Path(__file__).resolve().parent.parent.parent / "bin"
if str(_FAMILY_BIN) not in sys.path:
    sys.path.insert(0, str(_FAMILY_BIN))
from _fiberlib import (  # noqa: E402
    ChromSweep,
    iter_bed12_blocks,
    setup_logger,
    storey_q,
    write_tsv,
)

Footprint = Tuple[int, str, str, int, int]  # anchor_idx, fiber, chrom, start, end


def load_anchors(path: str) -> List[Tuple[str, int, str, str]]:
    """Anchor BED: (chrom, midpoint, class(col4), strand(col6))."""
    from _fiberlib import open_maybe_gzip
    anchors: List[Tuple[str, int, str, str]] = []
    with open_maybe_gzip(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            try:
                s, e = int(f[1]), int(f[2])
            except ValueError:
                continue
            cls = f[3] if len(f) > 3 else "."
            strand = f[5] if len(f) > 5 and f[5] else "."
            anchors.append((f[0], (s + e) // 2, cls, strand))
    if not anchors:
        raise ValueError(f"no anchors parsed from {path}")
    return anchors


def compute_mdr(lengths: np.ndarray, logger) -> float:
    """Mononucleosome/dinucleosome peak-height ratio (MDR).

    Histogram of footprint lengths over 20-400 bp (5 bp bins); tallest
    scipy find_peaks peak in the mono band (100-200) divided by the tallest
    peak in the di band (260-360). Returns 0.0 when either peak is absent.
    """
    from scipy.signal import find_peaks
    if lengths.size == 0:
        return 0.0
    edges = np.arange(20, 405, 5)
    hist, _ = np.histogram(lengths, bins=edges)
    if hist.sum() == 0:
        return 0.0
    smooth = np.convolve(hist, np.ones(3) / 3.0, mode="same")
    peaks, props = find_peaks(smooth, distance=4)
    if peaks.size == 0:
        return 0.0
    centers = edges[:-1][peaks]
    heights = smooth[peaks]
    mono = [(c, h) for c, h in zip(centers, heights) if 100 <= c <= 200]
    di = [(c, h) for c, h in zip(centers, heights) if 260 <= c <= 360]
    if not mono:
        logger.info("MDR: no mononucleosome-band peak found; hist peaks "
                    f"at {centers.tolist()}")
        return 0.0
    if not di:
        # every protected interval resolves to mono size: footprinting is
        # maximal, MDR is effectively unbounded
        return float("inf")
    h_mono = max(h for _, h in mono)
    h_di = max(h for _, h in di)
    return float(h_mono / h_di) if h_di > 0 else float("inf")


def protected_gaps(span: Tuple[int, int],
                   blocks: Sequence[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Protected intervals = span minus the union of MSP blocks."""
    out: List[Tuple[int, int]] = []
    cur = span[0]
    for bs, be in sorted(blocks):
        if be <= cur:
            continue
        if bs > cur:
            out.append((cur, bs))
        cur = max(cur, be)
    if span[1] > cur:
        out.append((cur, span[1]))
    return out


def footprint_features(blocks_m6a: Sequence[Tuple[int, int]], mid: int,
                       hw: int, bin_bp: int, scales: Sequence[float],
                       reverse: bool) -> np.ndarray:
    """Multi-scale m6A accessibility profile around a footprint midpoint.

    Binary per-base m6A occupancy over [mid-hw, mid+hw), averaged into
    bin_bp bins, then Gaussian-smoothed at each scale; scales concatenate
    into one feature vector (optionally reversed for minus-strand anchors).
    """
    n = 2 * hw
    occ = np.zeros(n, dtype=np.float32)
    for bs, be in blocks_m6a:
        s = max(bs, mid - hw) - (mid - hw)
        e = min(be, mid + hw) - (mid - hw)
        if e > s:
            occ[s:e] = 1.0
    from scipy.ndimage import gaussian_filter1d
    feats: List[np.ndarray] = []
    nb = n // bin_bp
    for sigma in scales:
        sm = gaussian_filter1d(occ, float(sigma), mode="nearest")
        binned = sm[: nb * bin_bp].reshape(nb, bin_bp).mean(axis=1)
        feats.append(binned.astype(np.float32))
    v = np.concatenate(feats)
    return v[::-1].copy() if reverse else v


def collect_anchor_data(args: argparse.Namespace, anchors, logger):
    """Sweep (msp, m6a) channels per anchor; return footprints + features."""
    windows = [(c, m - (args.flank + args.window // 2 + 20),
                m + (args.flank + args.window // 2 + 20))
               for c, m, _cls, _strand in anchors]
    sweep = ChromSweep([str(args.msp), str(args.m6a)], windows)
    rows: List[Footprint] = []
    feats: List[np.ndarray] = []
    gap_lengths: List[int] = []
    hw = args.window // 2
    scales = [float(x) for x in str(args.scales).split(",") if x]
    n_anchor = len(anchors)
    for k, (_chrom, _s, _e), (msp_ov, m6a_ov) in sweep.advance():
        if not msp_ov:
            continue
        m6a_by_fiber: Dict[str, list] = {}
        for r in m6a_ov:
            m6a_by_fiber.setdefault(r.name, []).extend(r.blocks)
        a_mid, a_strand = anchors[k][1], anchors[k][3]
        for r in msp_ov:
            blocks = [b for b in r.blocks if b[1] - b[0] > 0]
            if not blocks:
                continue
            marks = m6a_by_fiber.get(r.name, [])
            for gs, ge in protected_gaps((r.start, r.end), blocks):
                length = ge - gs
                if 20 <= length <= 400:
                    gap_lengths.append(length)
                if not (args.min_footprint <= length <= args.max_footprint):
                    continue
                fmid = (gs + ge) // 2
                if abs(fmid - a_mid) > args.flank:
                    continue
                rows.append((k, r.name, r.chrom, gs, ge))
                feats.append(footprint_features(
                    marks, fmid, hw, args.feature_bin, scales,
                    a_strand == "-"))
        if (k + 1) % 5000 == 0:
            logger.info(f"swept {k + 1}/{n_anchor} anchors "
                        f"({len(rows)} footprints)")
    X = np.vstack(feats) if feats else np.zeros((0, 1), dtype=np.float32)
    return rows, X, np.array(gap_lengths, dtype=np.int64)


def min_fp_of(args: argparse.Namespace) -> int:
    return args.min_footprint


def leiden_footprint_types(X: np.ndarray, resolution: float, seed: int,
                           n_neighbors: int, n_pcs: int
                           ) -> Tuple[List[str], np.ndarray]:
    """PCA -> correlation kNN -> Leiden over footprint feature vectors."""
    import scanpy as sc
    import anndata as ad
    np.random.seed(seed)
    adata = ad.AnnData(X.astype(np.float32))
    n_comp = int(min(n_pcs, X.shape[1], max(1, X.shape[0] - 1)))
    sc.pp.pca(adata, n_comps=n_comp, svd_solver="arpack", random_state=seed)
    sc.pp.neighbors(adata, n_neighbors=int(min(n_neighbors, X.shape[0] - 1)),
                    metric="correlation", random_state=seed)
    try:
        sc.tl.leiden(adata, resolution=resolution, random_state=seed,
                     flavor="leidenalg", directed=False)
    except TypeError:
        sc.tl.leiden(adata, resolution=resolution, random_state=seed)
    labels = [str(x) for x in adata.obs["leiden"]]
    try:
        sc.tl.umap(adata, min_dist=0.5, random_state=seed)
        coords = np.asarray(adata.obsm["X_umap"], dtype=float)
    except Exception:
        coords = np.zeros((len(labels), 2))
    return labels, coords


def filter_small_clusters(labels: List[str], cap: float
                          ) -> Tuple[List[int], List[str]]:
    """Indices of footprints whose cluster survives the low-abundance cap."""
    counts: Dict[str, int] = {}
    for lab in labels:
        counts[lab] = counts.get(lab, 0) + 1
    total = len(labels)
    kept = set(counts)
    cum = 0.0
    for lab, c in sorted(counts.items(), key=lambda kv: kv[1]):
        if cum + c / total <= cap:
            cum += c / total
            kept.discard(lab)
        else:
            break
    idx = [i for i, lab in enumerate(labels) if lab in kept]
    return idx, sorted(kept)


def horizon_rows(idx: Sequence[int], labels: Sequence[str],
                 footprints: Sequence[Footprint], anchors, size_lo: int,
                 size_hi: int, size_bin: int, pos_span: int, pos_bin: int
                 ) -> List[Sequence]:
    """Per-type z-scored footprint size x position enrichment (horizon).

    For each cluster: p_type = cluster footprints inside the (size, pos)
    cell / cluster size; p_background = ALL footprints in the cell / n_all;
    z = (p_type - p_background) / sqrt(p_background (1-p_background) / n_c),
    the binomial enrichment z-score of Yang et al.'s horizon plots.
    """
    sizes = np.array([footprints[i][4] - footprints[i][3] for i in idx])
    mids = np.array([(footprints[i][3] + footprints[i][4]) // 2 for i in idx])
    labs = np.array([labels[i] for i in idx])
    anchor_mids = np.array([anchors[footprints[i][0]][1] for i in idx])
    pos = mids - anchor_mids
    size_bins = np.arange(size_lo, size_hi + size_bin, size_bin)
    pos_bins = np.arange(-pos_span, pos_span + pos_bin, pos_bin)
    rows: List[Sequence] = []
    n_all = len(idx)
    for lab in sorted(set(labs.tolist())):
        m = labs == lab
        n_c = int(m.sum())
        if n_c == 0:
            continue
        for sb in size_bins[:-1]:
            ms = m & (sizes >= sb) & (sizes < sb + size_bin)
            for pb in pos_bins[:-1]:
                all_cell = ((sizes >= sb) & (sizes < sb + size_bin)
                            & (pos >= pb) & (pos < pb + pos_bin))
                p_bg = all_cell.sum() / n_all
                p_c = (ms & (pos >= pb) & (pos < pb + pos_bin)).sum() / n_c
                var = max(p_bg * (1 - p_bg) / n_c, 1e-12)
                z = (p_c - p_bg) / np.sqrt(var)
                rows.append([lab, int(sb), int(pb),
                             int((ms & (pos >= pb) & (pos < pb + pos_bin)).sum()),
                             round(float(p_c), 8), round(float(p_bg), 8),
                             round(float(z), 4)])
    return rows


def enrichment_rows(idx: Sequence[int], labels: Sequence[str],
                    footprints: Sequence[Footprint], anchors, logger
                    ) -> List[Sequence]:
    """Fisher OR of each type x anchor class with Storey q-values."""
    from scipy.stats import fisher_exact
    labs = np.array([labels[i] for i in idx])
    classes = np.array([anchors[footprints[i][0]][2] for i in idx])
    rows: List[Sequence] = []
    pvals: List[float] = []
    for lab in sorted(set(labs.tolist())):
        m_t = labs == lab
        for cls in sorted(set(classes.tolist())):
            m_c = classes == cls
            both = int((m_t & m_c).sum())
            t_only = int((m_t & ~m_c).sum())
            c_only = int((~m_t & m_c).sum())
            neither = int((~m_t & ~m_c).sum())
            try:
                orv, p = fisher_exact([[both, t_only], [c_only, neither]],
                                      alternative="two-sided")
            except ValueError:
                orv, p = 1.0, 1.0
            rows.append([lab, cls, both, t_only, c_only, neither,
                         round(float(orv), 4) if orv == orv else "inf",
                         float(p)])
            pvals.append(float(p))
    if not rows:
        return rows
    qs = storey_q(pvals)
    for row, q in zip(rows, qs):
        row.append(round(float(q), 8))
    return rows


def triplet_rows(idx: Sequence[int], labels: Sequence[str],
                 footprints: Sequence[Footprint]) -> List[Sequence]:
    """Consecutive footprint-type triples per fibre: log2(O/E) + Fisher.

    Following Yang et al.: among fibres with >= 3 classified footprints,
    the central-most footprint and its nearest upstream/downstream
    neighbours form one triplet; expected frequency is the product of the
    marginal type probabilities; enrichment uses Fisher's exact test with
    BH FDR.
    """
    from scipy.stats import fisher_exact
    per_fiber: Dict[str, List[Tuple[int, str]]] = {}
    for i in idx:
        _a, fiber, _c, s, _e = footprints[i]
        per_fiber.setdefault(fiber, []).append((s, labels[i]))
    triples: List[Tuple[str, str, str]] = []
    for fiber, items in per_fiber.items():
        items.sort()
        if len(items) < 3:
            continue
        c = len(items) // 2
        triples.append((items[c - 1][1], items[c][1], items[c + 1][1]))
    if not triples:
        return []
    n = len(triples)
    counts: Dict[Tuple[str, str, str], int] = {}
    for t in triples:
        counts[t] = counts.get(t, 0) + 1
    marg: Dict[str, float] = {}
    for t in triples:
        for g in t:
            marg[g] = marg.get(g, 0) + 1
    tot_pos = 3 * n
    p_g = {g: c / tot_pos for g, c in marg.items()}
    rows: List[Sequence] = []
    pvals: List[float] = []
    for t in sorted(counts):
        obs = counts[t]
        exp = n * p_g[t[0]] * p_g[t[1]] * p_g[t[2]]
        table = [[obs, n - obs], [int(round(exp)), n - int(round(exp))]]
        if int(round(exp)) <= 0:
            from scipy.stats import binomtest
            p = float(binomtest(obs, n, exp / n if n else 0,
                                alternative="greater").pvalue)
        else:
            try:
                _orv, p = fisher_exact(table, alternative="greater")
            except ValueError:
                p = 1.0
        log2oe = np.log2((obs / n) / exp) if exp > 0 else float("inf")
        rows.append([t[0], t[1], t[2], obs, round(float(exp), 4),
                     round(float(log2oe), 4) if np.isfinite(log2oe) else "inf",
                     float(p)])
        pvals.append(float(p))
    from _fiberlib import bh_fdr
    qs = bh_fdr(pvals)
    for row, q in zip(rows, qs):
        row.append(round(float(q), 8))
    return rows


def run(args: argparse.Namespace, logger) -> int:
    anchors = load_anchors(str(args.anchors))
    logger.info(f"anchors={len(anchors)} "
                f"classes={sorted(set(a[2] for a in anchors))[:8]}")
    rows, X, gap_lengths = collect_anchor_data(args, anchors, logger)
    if X.shape[0] < args.min_footprints:
        logger.error(f"only {X.shape[0]} footprints collected "
                     f"(min_footprints={args.min_footprints}); "
                     "check anchors/element files or lower the gate")
        return 1
    logger.info(f"footprints={X.shape[0]} features={X.shape[1]}")

    mdr = compute_mdr(gap_lengths, logger)
    qc_rows = [["mdr", round(mdr, 4)], ["footprints", X.shape[0]],
               ["fibers", len(set(r[1] for r in rows))],
               ["anchors_hit", len(set(r[0] for r in rows))]]
    if args.mdr_min > 0 and mdr < args.mdr_min:
        logger.error(
            f"MDR={mdr:.3f} below the inclusion gate {args.mdr_min} "
            "(Yang et al. keep MDR > 10; lower --mdr-min to override)")
        return 1

    labels, umap = leiden_footprint_types(
        X, args.resolution, args.seed, args.n_neighbors, args.n_pcs)
    idx, kept = filter_small_clusters(labels, args.max_removed_frac)
    logger.info(f"clusters={sorted(set(labels))} kept after filter={kept}")
    if not kept:
        logger.error("all clusters removed by the low-abundance filter")
        return 1

    fp_rows = [[rows[i][1], rows[i][2], rows[i][3], rows[i][4],
                rows[i][4] - rows[i][3],
                anchors[rows[i][0]][2],
                anchors[rows[i][0]][1] - (rows[i][3] + rows[i][4]) // 2,
                labels[i], round(float(umap[i][0]), 4),
                round(float(umap[i][1]), 4)]
               for i in idx]
    type_rows = _type_summary(args.sample, idx, labels, rows)
    horizon = horizon_rows(idx, labels, rows, anchors, 20, 200,
                           args.size_bin, 70, args.pos_bin)
    enr = enrichment_rows(idx, labels, rows, anchors, logger)
    trips = triplet_rows(idx, labels, rows)

    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(str(args.outdir / f"{args.sample}.idli_footprints.tsv"),
              ["fiber", "chrom", "start", "end", "size", "anchor_class",
               "pos_vs_anchor_mid", "footprint_type", "umap1", "umap2"],
              fp_rows)
    write_tsv(str(args.outdir / f"{args.sample}.idli_type_summary.tsv"),
              ["sample", "footprint_type", "n", "fraction", "mean_size"],
              type_rows)
    write_tsv(str(args.outdir / f"{args.sample}.idli_horizon.tsv"),
              ["footprint_type", "size_bin", "pos_bin", "count", "p_type",
               "p_background", "z"], horizon)
    write_tsv(str(args.outdir / f"{args.sample}.idli_enrichment.tsv"),
              ["footprint_type", "anchor_class", "both", "type_only",
               "class_only", "neither", "odds_ratio", "p_value", "q_storey"],
              enr)
    write_tsv(str(args.outdir / f"{args.sample}.idli_triplets.tsv"),
              ["type_up", "type_mid", "type_down", "observed", "expected",
               "log2_oe", "p_value", "q_bh"], trips)
    write_tsv(str(args.outdir / f"{args.sample}.idli_qc.tsv"),
              ["metric", "value"], qc_rows)
    logger.info(f"wrote IDLI tables for {args.sample} "
                f"(types={kept}, triplets={len(trips)})")
    return 0


def _type_summary(sample: str, idx: Sequence[int], labels: Sequence[str],
                  footprints: Sequence[Footprint]) -> List[Sequence]:
    labs = np.array([labels[i] for i in idx])
    sizes = np.array([footprints[i][4] - footprints[i][3] for i in idx])
    out = []
    for lab in sorted(set(labs.tolist())):
        m = labs == lab
        out.append([sample, lab, int(m.sum()),
                    round(float(m.sum()) / len(idx), 6),
                    round(float(sizes[m].mean()), 2)])
    return out


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="idli_run.py",
        description="IDLI-style nucleosome distortion typing "
                    "(Yang et al. Nature 2026, adapted to fibertools).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-s", "--msp", type=Path, required=True,
                   help="MSP BED12 channel (accessible segments)")
    p.add_argument("-m", "--m6a", type=Path, required=True,
                   help="m6A BED12 channel (accessibility marks)")
    p.add_argument("-a", "--anchors", type=Path, required=True,
                   help="anchor BED (col4 class, col6 strand)")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("--sample", type=str, default="sample")
    p.add_argument("-f", "--flank", type=int, default=500,
                   help="footprint midpoint within +/- this of anchor mid")
    p.add_argument("-W", "--window", type=int, default=140,
                   help="feature window around footprint midpoint (bp)")
    p.add_argument("--feature-bin", type=int, default=5,
                   help="feature bin size (bp) before scale smoothing")
    p.add_argument("--scales", type=str, default="1,5,15",
                   help="comma-separated Gaussian smoothing sigmas (bp), "
                        "the resolution ladder replacing NN-HMM t values")
    p.add_argument("--max-footprint", type=int, default=200,
                   help="footprint length cap for clustering")
    p.add_argument("--min-footprint", type=int, default=20,
                   help="footprint length floor for clustering")
    p.add_argument("--mdr-min", type=float, default=10.0,
                   help="MDR inclusion gate (0 disables; paper: >10)")
    p.add_argument("-r", "--resolution", type=float, default=0.5,
                   help="Leiden resolution (paper: 0.5-0.6)")
    p.add_argument("--n-neighbors", type=int, default=15)
    p.add_argument("--n-pcs", type=int, default=20)
    p.add_argument("--max-removed-frac", type=float, default=0.10)
    p.add_argument("--min-footprints", type=int, default=500,
                   help="minimum footprints to cluster")
    p.add_argument("--size-bin", type=int, default=10,
                   help="horizon size bin (bp)")
    p.add_argument("--pos-bin", type=int, default=5,
                   help="horizon position bin (bp)")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("IDLI",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    for f in (args.msp, args.m6a, args.anchors):
        if not Path(f).exists():
            logger.error(f"input not found: {f}")
            return 1
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
