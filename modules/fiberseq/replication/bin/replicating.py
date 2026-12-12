#!/usr/bin/env python3
"""Accessibility maturation of newly replicated chromatin (RASAM layer).

Computational layer of Ostrowski et al., Cell 2025 (10.1016/
j.cell.2024.10.039) applied to fibertools element channels. The BrdU(+)
classification itself (the paper's 500-bp-tile CNN with the 0.85 tile
score / >30% nucleotide dual cutoff) runs OUTSIDE this module; here a
per-sample list of labelled read names is consumed and compared against
the sample's unlabelled molecules:

- accessibility fold change: mean per-fibre accessibility (MSP bp / fibre
  span) of labelled molecules over equal-size random draws of unlabelled
  molecules (n draws, paper: n = 100);
- footprint size distributions (protected intervals, 20-400 bp) with
  median +/- MAD and a one-sided Mann-Whitney U;
- fibre-type enrichment: autocorrelogram + Leiden typing (family
  fiber_typing engine) on labelled molecules plus an equal number of
  random unlabelled molecules, per-type Fisher + Storey q (5% FDR);
- TF motif windows: reads with >= 750 bp flanking each side of a motif,
  central 150-bp mean accessibility, labelled/unlabelled ratio with a
  one-sided permutation test (n = 1000) and per-base mean profiles.

Usage:
    python replicating.py --msp 10min=s1.msp.bed.gz --nuc 10min=s1.nuc.bed.gz \
        --labeled 10min=s1.brdU_plus.txt --motifs ctcf.bed --outdir out/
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
    iter_bed12_blocks,
    read_bed,
    setup_logger,
    storey_q,
    write_tsv,
)
from fiber_typing import (  # noqa: E402
    collect_acfs,
    filter_small_clusters,
    leiden_types,
)

Fiber = Tuple[str, str, int, int, List[Tuple[int, int]]]  # name, chrom, start, end, blocks


def parse_kv_args(items: Sequence[str], what: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for it in items or []:
        if "=" not in it:
            raise ValueError(f"--{what} expects KEY=VALUE, got {it!r}")
        k, v = it.split("=", 1)
        out[k] = v
    return out


def load_fibers(path: str) -> List[Fiber]:
    """MSP channel fibres: (name, chrom, start, end, interior blocks)."""
    return [(r.name, r.chrom, r.start, r.end, r.blocks)
            for r in iter_bed12_blocks(path)]


def load_labels(path: str) -> set:
    with open(path) as fh:
        return {line.strip() for line in fh if line.strip()}


def accessibility(fibers: Sequence[Fiber]) -> np.ndarray:
    """Per-fibre accessibility = MSP-covered bp / fibre span."""
    out = []
    for _name, _chrom, s, e, blocks in fibers:
        span = max(e - s, 1)
        cov = sum(min(be, e) - max(bs, s) for bs, be in blocks if be > bs)
        out.append(cov / span)
    return np.array(out, dtype=float)


def protected_lengths(fibers: Sequence[Fiber]) -> np.ndarray:
    """Protected-interval lengths (fibre span minus MSP blocks), 20-400 bp."""
    out: List[int] = []
    for _name, _chrom, s, e, blocks in fibers:
        cur = s
        for bs, be in sorted(blocks):
            if be <= cur:
                continue
            if bs > cur:
                d = bs - cur
                if 20 <= d <= 400:
                    out.append(d)
            cur = max(cur, be)
        if e > cur and 20 <= e - cur <= 400:
            out.append(e - cur)
    return np.array(out, dtype=np.int64)


def fold_change(acc: np.ndarray, labeled_mask: np.ndarray,
                n_draws: int, rng: np.random.RandomState
                ) -> Tuple[float, float, int, int]:
    """Mean accessibility fold change (labelled / unlabelled draws)."""
    lab = acc[labeled_mask]
    unlab_idx = np.where(~labeled_mask)[0]
    n = min(len(lab), len(unlab_idx))
    if n == 0 or lab.size == 0:
        return float("nan"), float("nan"), int(lab.size), int(unlab_idx.size)
    folds = []
    for _ in range(n_draws):
        take = rng.choice(unlab_idx, size=n, replace=False)
        folds.append(lab.mean() / max(acc[take].mean(), 1e-9))
    return float(np.mean(folds)), float(np.std(folds)), int(lab.size), n


def motif_windows(fibers: Sequence[Fiber],
                  motifs: Sequence[Tuple[str, int, int, str]],
                  flank: int, half_window: int
                  ) -> Dict[Tuple[str, str], float]:
    """Central-window accessibility per fibre covering a motif."""
    out: Dict[Tuple[str, str], float] = {}
    for name, chrom, s, e, blocks in fibers:
        for mchrom, ms, me, mcls in motifs:
            if mchrom != chrom:
                continue
            mid = (ms + me) // 2
            if s <= mid - flank and e >= mid + flank:
                w0, w1 = mid - half_window, mid + half_window
                cov = sum(min(be, w1) - max(bs, w0)
                          for bs, be in blocks if be > w0 and bs < w1)
                out[(name, mcls)] = cov / (w1 - w0)
    return out


def motif_profile(fibers: Sequence[Fiber],
                  motifs: Sequence[Tuple[str, int, int, str]], flank: int,
                  step: int) -> List[Sequence]:
    """Per-base mean accessibility around motif midpoints for a fibre group."""
    offsets = list(range(-flank, flank + 1, step))
    sums = {off: [0.0, 0] for off in offsets}
    for _name, chrom, s, e, blocks in fibers:
        mid = _covering_motif_mid(chrom, s, e, motifs, flank)
        if mid is None:
            continue
        for off in offsets:
            p0, p1 = mid + off, mid + off + step
            cov = sum(min(be, p1) - max(bs, p0)
                      for bs, be in blocks if be > p0 and bs < p1)
            sums[off][0] += cov / step
            sums[off][1] += 1
    return [[off, round(v / n, 6) if n else 0.0, n]
            for off, (v, n) in sorted(sums.items())]


def _covering_motif_mid(chrom: str, s: int, e: int,
                        motifs: Sequence[Tuple[str, int, int, str]],
                        flank: int) -> Optional[int]:
    for mchrom, ms, me, _cls in motifs:
        if mchrom == chrom:
            mid = (ms + me) // 2
            if s <= mid - flank and e >= mid + flank:
                return mid
    return None


def run(args: argparse.Namespace, logger) -> int:
    msp = parse_kv_args(args.msp, "msp")
    nuc = parse_kv_args(args.nuc, "nuc")
    labeled = parse_kv_args(args.labeled, "labeled")
    display: Dict[str, str] = {}
    for group, slist in parse_kv_args(args.groups, "groups").items():
        members = [s for s in slist.split(",") if s]
        for s in members:
            display[s] = group if len(members) == 1 else f"{group}:{s}"
    if display:
        logger.info(f"figure display names: {display}")
    missing_nuc = [s for s in msp if s not in nuc]
    if missing_nuc:
        logger.error(f"samples without --nuc channel: {missing_nuc}")
        return 1
    motifs = [(r.chrom, r.start, r.end, r.name)
              for r in read_bed(str(args.motifs))
              ] if args.motifs else []
    logger.info(f"samples={list(msp)} labeled_lists={list(labeled)} "
                f"motifs={len(motifs)}")

    fc_rows, fp_rows, te_rows, tw_rows, prof_rows = [], [], [], [], []
    for sample in msp:
        fibers = load_fibers(msp[sample])
        if not fibers:
            logger.error(f"no fibres in {msp[sample]}")
            return 1
        lab_set = load_labels(labeled[sample]) if sample in labeled else set()
        mask = np.array([f[0] in lab_set for f in fibers])
        rng = np.random.RandomState(args.seed)
        acc = accessibility(fibers)
        fc, sd, n_lab, n_un = fold_change(acc, mask, args.n_draws, rng)
        fc_rows.append([sample, n_lab, n_un,
                        round(float(acc[mask].mean()), 6),
                        round(float(acc[~mask].mean()), 6),
                        round(fc, 4), round(sd, 4)])
        logger.info(f"{sample}: labeled={n_lab} unlabeled={n_un} "
                    f"fold={fc:.3f}+/-{sd:.3f}")

        ls = protected_lengths([f for f, m in zip(fibers, mask) if m])
        us = protected_lengths([f for f, m in zip(fibers, mask) if not m])
        if ls.size and us.size:
            from scipy.stats import mannwhitneyu
            p = float(mannwhitneyu(ls, us, alternative="less").pvalue)
            fp_rows.append([sample, "labeled", int(ls.size),
                            float(np.median(ls)),
                            round(float(np.median(np.abs(ls - np.median(ls)))), 2),
                            p])
            fp_rows.append([sample, "unlabeled", int(us.size),
                            float(np.median(us)),
                            round(float(np.median(np.abs(us - np.median(us)))), 2),
                            ""])

        te = _type_enrichment(sample, nuc[sample], lab_set, fibers,
                              args, logger)
        te_rows.extend(te)

        if motifs:
            windows = motif_windows(fibers, motifs, args.motif_flank,
                                    args.tf_window // 2)
            _motif_stats(sample, windows, mask_map(fibers, lab_set),
                         args, rng, tw_rows, logger)
            for group, sel in (("labeled", True), ("unlabeled", False)):
                sub = [f for f, m in zip(fibers, mask) if m == sel]
                prof_rows.extend(
                    [[sample, group] + r
                     for r in motif_profile(sub, motifs, args.motif_flank,
                                            args.profile_step)])

    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(str(args.outdir / "accessibility_foldchange.tsv"),
              ["sample", "n_labeled", "n_unlabeled_drawn", "mean_acc_labeled",
               "mean_acc_unlabeled", "fold_change", "fold_sd"], fc_rows)
    write_tsv(str(args.outdir / "footprint_sizes.tsv"),
              ["sample", "group", "n", "median_size", "mad", "mwu_p_less"],
              fp_rows)
    write_tsv(str(args.outdir / "type_enrichment.tsv"),
              ["sample", "fiber_type", "n_labeled", "n_unlabeled",
               "odds_ratio", "p_value", "q_storey"], te_rows)
    write_tsv(str(args.outdir / "tf_windows.tsv"),
              ["sample", "motif_class", "n_labeled", "n_unlabeled",
               "acc_labeled", "acc_unlabeled", "ratio", "perm_p"], tw_rows)
    write_tsv(str(args.outdir / "tf_profile.tsv"),
              ["sample", "group", "offset", "mean_accessibility", "n"],
              prof_rows)
    _plot(args, fc_rows, prof_rows, display, logger)
    logger.info("wrote RASAM maturation tables")
    return 0


def mask_map(fibers: Sequence[Fiber], lab_set: set) -> Dict[str, bool]:
    return {f[0]: f[0] in lab_set for f in fibers}


def _type_enrichment(sample: str, nuc_path: str, lab_set: set,
                     fibers: Sequence[Fiber], args: argparse.Namespace,
                     logger) -> List[Sequence]:
    """Fibre typing on labelled + equal random unlabelled molecules;
    per-type Fisher + Storey q (paper resolution 0.4, 5% FDR)."""
    from scipy.stats import fisher_exact
    rng = np.random.RandomState(args.seed)
    lab_names = [f[0] for f in fibers if f[0] in lab_set]
    unlab_names = [f[0] for f in fibers if f[0] not in lab_set]
    n = min(len(lab_names), len(unlab_names), args.max_unlabeled)
    if n < args.min_typed or not lab_names:
        logger.info(f"{sample}: {len(lab_names)} labelled molecules, "
                    f"typing skipped (min_typed={args.min_typed})")
        return []
    take_unlab = list(rng.choice(len(unlab_names), size=min(n, len(unlab_names)),
                                 replace=False))
    keep = set(lab_names) | {unlab_names[i] for i in take_unlab}
    X, names, _nucs = collect_acfs(nuc_path, args.typing_window,
                                   args.typing_max_lag, args.typing_min_nuc)
    sel = [i for i, nm in enumerate(names) if nm in keep]
    if len(sel) < args.min_typed:
        logger.info(f"{sample}: only {len(sel)} typed molecules in the pool")
        return []
    Xs = X[sel]
    labels = leiden_types(Xs, args.typing_resolution, args.seed,
                          15, 20)
    labels, kept = filter_small_clusters(labels, 0.10)
    if not kept:
        return []
    lab_sel = np.array([names[sel[i]] in lab_set
                        for i in range(len(labels))])
    rows: List[Sequence] = []
    pvals: List[float] = []
    lab_arr = np.array(labels)
    for lab in kept:
        m = lab_arr == lab
        a = int((m & lab_sel).sum())
        b = int((m & ~lab_sel).sum())
        c = int((~m & lab_sel).sum())
        d = int((~m & ~lab_sel).sum())
        try:
            orv, p = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        except ValueError:
            orv, p = 1.0, 1.0
        rows.append([sample, lab, a, b,
                     round(float(orv), 4) if np.isfinite(orv) else "inf",
                     float(p)])
        pvals.append(float(p))
    qs = storey_q(pvals)
    for row, q in zip(rows, qs):
        row.append(round(q, 8))
    return rows


def _motif_stats(sample: str, windows: Dict[Tuple[str, str], float],
                 labeled: Dict[str, bool], args: argparse.Namespace,
                 rng: np.random.RandomState, tw_rows: List[Sequence],
                 logger) -> None:
    """Central-150bp accessibility ratio labelled/unlabelled + permutation."""
    by_cls: Dict[str, Tuple[List[float], List[float]]] = {}
    for (fiber, mcls), val in windows.items():
        lab = labeled.get(fiber)
        if lab is None:
            continue
        pair = by_cls.setdefault(mcls, ([], []))
        pair[0 if lab else 1].append(val)
    for mcls, (labs, unlabs) in by_cls.items():
        if len(labs) < args.motif_min_reads or len(unlabs) < args.motif_min_reads:
            continue
        n = min(len(labs), len(unlabs))
        ratio = float(np.mean(labs)) / max(float(np.mean(unlabs)), 1e-9)
        pool = np.array(labs + unlabs)
        n_lab = len(labs)
        count = 0
        for _ in range(args.n_perm):
            perm = rng.permutation(len(pool))
            pl = pool[perm[:n_lab]].mean()
            pu = pool[perm[n_lab:]].mean() if len(pool) > n_lab else 1.0
            if pl / max(pu, 1e-9) >= ratio:
                count += 1
        p = (count + 1) / (args.n_perm + 1)
        tw_rows.append([sample, mcls, len(labs), len(unlabs),
                        round(float(np.mean(labs)), 6),
                        round(float(np.mean(unlabs)), 6),
                        round(ratio, 4), p])


def _plot(args: argparse.Namespace, fc_rows: Sequence[Sequence],
          prof_rows: Sequence[Sequence], display: Dict[str, str],
          logger) -> None:
    if not args.format or not fc_rows:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    samples = [r[0] for r in fc_rows]
    folds = [r[5] for r in fc_rows]
    sds = [r[6] for r in fc_rows]
    axes[0].bar(range(len(samples)), folds,
                yerr=sds, capsize=3, color="tab:blue")
    axes[0].axhline(1.0, color="grey", lw=0.7)
    axes[0].set_xticks(range(len(samples)))
    axes[0].set_xticklabels([display.get(s, s) for s in samples],
                            rotation=45, ha="right", fontsize=8)
    axes[0].set_ylabel("accessibility fold change (BrdU+ / unlabelled)")
    if prof_rows:
        import pandas as pd
        df = pd.DataFrame(prof_rows, columns=["sample", "group", "offset",
                                              "mean_accessibility", "n"])
        for (sample, group), sub in df.groupby(["sample", "group"]):
            axes[1].plot(sub["offset"], sub["mean_accessibility"],
                         label=f"{display.get(sample, sample)} {group}", lw=1.0)
        axes[1].set_xlabel("offset from motif mid (bp)")
        axes[1].set_ylabel("mean accessibility")
        axes[1].legend(fontsize=6, frameon=False)
    fig.tight_layout()
    for fmt in args.format:
        out = args.outdir / f"replicating.{fmt}"
        fig.savefig(out, dpi=args.dpi)
        logger.info(f"wrote {out}")
    plt.close(fig)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="replicating.py",
        description="Newly-replicated chromatin accessibility maturation "
                    "(Ostrowski et al. Cell 2025, statistical layer).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-s", "--msp", action="append", required=True,
                   help="SAMPLE=PATH MSP BED12 channel (repeatable)")
    p.add_argument("-n", "--nuc", action="append", required=True,
                   help="SAMPLE=PATH nucleosome BED12 channel (repeatable)")
    p.add_argument("-b", "--labeled", action="append", default=[],
                   help="SAMPLE=PATH read-name list of BrdU(+) molecules "
                        "(repeatable; samples without an entry are fully "
                        "unlabelled reference samples)")
    p.add_argument("--groups", action="append", default=[],
                   help="GROUP=SAMPLE[,SAMPLE...] display grouping for figure "
                        "labels (repeatable)")
    p.add_argument("-M", "--motifs", type=Path, default=None,
                   help="TF motif BED (col4 = motif class)")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("--n-draws", type=int, default=100,
                   help="unlabelled subsample draws for the fold change")
    p.add_argument("--motif-flank", type=int, default=750,
                   help="required flanking coverage each side of a motif")
    p.add_argument("--tf-window", type=int, default=150,
                   help="central accessibility window around motif mid")
    p.add_argument("--n-perm", type=int, default=1000,
                   help="permutation test resamples (paper: 1000)")
    p.add_argument("--motif-min-reads", type=int, default=10)
    p.add_argument("--typing-window", type=int, default=1000,
                   help="fibre typing leading window (bp)")
    p.add_argument("--typing-max-lag", type=int, default=300)
    p.add_argument("--typing-min-nuc", type=int, default=6)
    p.add_argument("--typing-resolution", type=float, default=0.4,
                   help="Leiden resolution (paper: 0.4)")
    p.add_argument("--max-unlabeled", type=int, default=10000,
                   help="cap on unlabelled molecules pooled for typing")
    p.add_argument("--min-typed", type=int, default=200,
                   help="minimum typed molecules to run typing")
    p.add_argument("--profile-step", type=int, default=10,
                   help="per-base profile bin (bp)")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("-f", "--format", action="append", default=None,
                   help="figure format, repeatable (png/pdf/svg/...)")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("Replicating",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    for kv in list(args.msp) + list(args.nuc):
        if "=" not in kv:
            logger.error(f"--msp/--nuc expect SAMPLE=PATH, got {kv!r}")
            return 1
        path = kv.split("=", 1)[1]
        if not Path(path).exists():
            logger.error(f"input not found: {path}")
            return 1
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
