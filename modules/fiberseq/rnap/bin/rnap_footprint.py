#!/usr/bin/env python3
"""RNA-polymerase footprint classification on single chromatin fibres.

Computational layer of Tullius et al., Mol Cell 2024 (10.1016/
j.molcel.2024.08.013): footprints (protected intervals = fibre span minus
MSP blocks) are classified by size and position rules relative to TSS /
peaks:

- nucleosome: length > 90 bp;
- PPP (promoter-proximal paused Pol II): 40-60 bp, a PRO-seq peak
  overlapping the middle 70% of the footprint, peak midpoint within
  TSS +0..+100 (strand-oriented);
- PIC (preinitiation complex): 60-80 bp, a CAGE-seq peak overlapping the
  middle 70% of the footprint, peak midpoint within TSS +/- 50;
- TF: 20-60 bp overlapping a ChIP-seq summit (labelled per TF);
- elongating Pol II: 40-60 bp inside the gene body, > 300 bp from any TSS;
- Pol III (tRNA): 30-140 bp starting 45-55 bp upstream of the tRNA TSS
  (5S capped at 160 bp);
- promoter accessibility: no nucleosome footprint within TSS +/- 10;
- shifted +1 nucleosome: nucleosome starting 70-150 bp downstream of TSS.

Per gene, +/-1 nucleosome positions of accessible-promoter reads are
segmented with a Gaussian mixture (95% intervals), separately for
PPP+ and PPP- read groups (balanced per-gene subsampling).

Usage:
    python rnap_footprint.py --msp s1.msp.bed.gz --genes genes.bed \
        --pro-peaks pro.bed --cage-peaks cage.bed --outdir out/ --sample s1
"""
from __future__ import annotations

import argparse
import sys
from bisect import bisect_left
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

_FAMILY_BIN = Path(__file__).resolve().parent.parent.parent / "bin"
if str(_FAMILY_BIN) not in sys.path:
    sys.path.insert(0, str(_FAMILY_BIN))
from _fiberlib import (  # noqa: E402
    ChromSweep,
    open_maybe_gzip,
    read_bed,
    setup_logger,
    write_tsv,
)

Gene = Tuple[str, int, Optional[int], str, str]
Peak = Tuple[str, int, int]


def parse_gene_bed(path: str) -> List[Gene]:
    """Gene BED: chrom, tss_start, tss_end, gene, score, strand[,
    tes_start, tes_end]. TSS = interval midpoint; TES optional (enables
    the elongating-Pol-II rule)."""
    genes: List[Gene] = []
    with open_maybe_gzip(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            try:
                tss = (int(f[1]) + int(f[2])) // 2
                tes = (int(f[6]) + int(f[7])) // 2 if len(f) >= 8 else None
            except (ValueError, IndexError):
                continue
            strand = f[5] if len(f) > 5 and f[5] else "+"
            genes.append((f[0], tss, tes, f[3], strand))
    if not genes:
        raise ValueError(f"no genes parsed from {path}")
    return genes


def parse_peaks_flat(path: Optional[str]) -> List[Peak]:
    """Peak BED -> flat list (chrom, start, end), col4 ignored."""
    out: List[Peak] = []
    if not path:
        return out
    for r in read_bed(path):
        out.append((r.chrom, r.start, r.end))
    return out


def parse_peaks_by_label(path: Optional[str]) -> Dict[str, List[Peak]]:
    """Peak BED grouped by col4 label (TF ChIP summits)."""
    out: Dict[str, List[Peak]] = {}
    if not path:
        return out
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
            label = f[3] if len(f) > 3 and f[3] else "."
            out.setdefault(label, []).append((f[0], s, e))
    return out


def middle_frac_overlap(fs: int, fe: int, ps: int, pe: int,
                        frac: float) -> bool:
    """True when [ps, pe) overlaps the middle fraction of [fs, fe)."""
    cut = (fe - fs) * (1.0 - frac) / 2.0
    return fs + cut < pe and ps < fe - cut


def in_body(fs: int, fe: int, gene: Gene, tss_excl: float) -> bool:
    """Footprint inside the gene body, beyond tss_excl from the TSS."""
    chrom, tss, tes, _name, strand = gene
    if tes is None:
        return False
    if strand == "+":
        return chrom == gene[0] and fs >= tss + tss_excl and fe <= tes
    return fs >= tes and fe <= tss - tss_excl


def near_any_tss(tss_idx: Dict[str, List[int]], chrom: str, pos: int,
                 radius: float) -> bool:
    positions = tss_idx.get(chrom)
    if not positions:
        return False
    i = bisect_left(positions, pos - radius)
    return i < len(positions) and positions[i] - pos <= radius


def classify_footprint(fs: int, fe: int, gene: Gene,
                       pro: Sequence[Peak], cage: Sequence[Peak],
                       tf: Dict[str, List[Peak]], tss_idx: Dict[str, List[int]],
                       p: Dict[str, float]) -> str:
    """Size+position rule cascade (Tullius et al. STAR Methods order)."""
    length = fe - fs
    chrom, tss, _tes, _name, strand = gene
    if length > p["nuc_min_len"]:
        return "nucleosome"
    if p["ppp_lo"] <= length <= p["ppp_hi"]:
        lo, hi = (tss, tss + p["ppp_pos"]) if strand == "+" else \
            (tss - p["ppp_pos"], tss)
        for pc, ps, pe in pro:
            if pc == chrom and lo <= (ps + pe) // 2 <= hi \
                    and middle_frac_overlap(fs, fe, ps, pe, p["peak_mid_frac"]):
                return "PPP"
    if p["pic_lo"] <= length <= p["pic_hi"]:
        for pc, ps, pe in cage:
            if pc == chrom and abs((ps + pe) // 2 - tss) <= p["cage_pos"] \
                    and middle_frac_overlap(fs, fe, ps, pe, p["peak_mid_frac"]):
                return "PIC"
    if p["tf_lo"] <= length <= p["tf_hi"]:
        for label, hits in tf.items():
            for pc, ps, pe in hits:
                if pc == chrom and fs < pe and ps < fe:
                    return f"TF_{label}"
    if p["elong_lo"] <= length <= p["elong_hi"] \
            and in_body(fs, fe, gene, p["elong_tss_excl"]) \
            and not near_any_tss(tss_idx, chrom, (fs + fe) // 2,
                                 p["elong_tss_excl"]):
        return "pol2_elongating"
    return "unknown"


def pol3_classify(fs: int, fe: int, chrom: str,
                  trna: Sequence[Tuple[str, int, str]],
                  p: Dict[str, float]) -> Optional[str]:
    """tRNA/5S Pol III rule: footprint start 45-55 bp upstream of the
    tRNA TSS, length 30-140 (5S capped at 160)."""
    length = fe - fs
    for tchrom, tss, name in trna:
        if tchrom != chrom:
            continue
        cap = p["fiveS_max"] if str(name).upper().startswith("5S") \
            else p["pol3_max"]
        if p["pol3_lo"] <= length <= cap \
                and tss - p["pol3_up_hi"] <= fs <= tss - p["pol3_up_lo"]:
            return f"pol3_{name}"
    return None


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


def run(args: argparse.Namespace, logger) -> int:
    genes = parse_gene_bed(str(args.genes))
    pro = parse_peaks_flat(str(args.pro_peaks) if args.pro_peaks else None)
    cage = parse_peaks_flat(str(args.cage_peaks) if args.cage_peaks else None)
    tf = parse_peaks_by_label(str(args.tf_peaks) if args.tf_peaks else None)
    trna = [(r.chrom, (r.start + r.end) // 2, r.name)
            for r in read_bed(str(args.trna))
            ] if args.trna else []
    logger.info(f"genes={len(genes)} pro_peaks={len(pro)} "
                f"cage_peaks={len(cage)} tf_peaks="
                f"{sum(len(v) for v in tf.values())} trna={len(trna)}")
    tss_idx = _sorted_tss(genes)

    p: Dict[str, float] = {
        "nuc_min_len": args.nuc_min_len,
        "ppp_lo": args.ppp_lo, "ppp_hi": args.ppp_hi, "ppp_pos": args.ppp_pos,
        "pic_lo": args.pic_lo, "pic_hi": args.pic_hi,
        "cage_pos": args.cage_pos,
        "tf_lo": args.tf_lo, "tf_hi": args.tf_hi,
        "elong_lo": args.elong_lo, "elong_hi": args.elong_hi,
        "elong_tss_excl": args.elong_tss_excl,
        "peak_mid_frac": args.peak_mid_frac,
        "pol3_lo": args.pol3_lo, "pol3_max": args.pol3_max,
        "pol3_up_lo": args.pol3_up_lo, "pol3_up_hi": args.pol3_up_hi,
        "fiveS_max": args.fiveS_max,
    }

    windows = [(g[0], g[1] - args.flank_tss, g[1] + args.flank_tss)
               for g in genes]
    sweep = ChromSweep([str(args.msp)], windows)
    fp_rows: List[Sequence] = []
    gene_rows: List[Sequence] = []
    per_gene_nucs: Dict[str, List[Tuple[int, str, List, bool]]] = {}
    for k, (_chrom, _s, _e), (msp_ov,) in sweep.advance():
        gene = genes[k]
        tss, strand = gene[1], gene[4]
        for r in msp_ov:
            gaps = [g for g in protected_gaps((r.start, r.end), r.blocks)
                    if args.min_fp <= g[1] - g[0] <= args.max_fp]
            if not gaps:
                continue
            classes: List[str] = []
            has_nuc_tss = False
            shifted = False
            nuc_positions: List[Tuple[int, int]] = []
            for fs, fe in gaps:
                label = classify_footprint(fs, fe, gene, pro, cage, tf,
                                           tss_idx, p)
                if trna:
                    p3 = pol3_classify(fs, fe, gene[0], trna, p)
                    if p3 is not None:
                        label = p3
                if label == "nucleosome":
                    mid = (fs + fe) // 2
                    if abs(mid - tss) <= args.promoter_acc:
                        has_nuc_tss = True
                    dn = (fs - tss) if strand == "+" else (tss - fe)
                    if args.shifted_lo <= dn <= args.shifted_hi:
                        shifted = True
                    nuc_positions.append((fs, fe))
                classes.append(label)
                fp_rows.append([r.name, gene[3], gene[0], fs, fe, fe - fs,
                                label])
            gene_rows.append([
                args.sample, gene[3], r.name,
                "no" if has_nuc_tss else "yes",
                int("PPP" in classes), int("PIC" in classes),
                sum(1 for c in classes if c.startswith("TF_")),
                sum(1 for c in classes if c == "pol2_elongating"),
                sum(1 for c in classes if c.startswith("pol3_")),
                int(shifted),
            ])
            if not has_nuc_tss:
                per_gene_nucs.setdefault(gene[3], []).append(
                    (tss, strand, nuc_positions, "PPP" in classes))
        if (k + 1) % 2000 == 0:
            logger.info(f"swept {k + 1}/{len(genes)} genes "
                        f"({len(gene_rows)} read-gene rows)")

    if not gene_rows:
        logger.error("no read x gene rows produced; check MSP/genes overlap")
        return 1
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(str(args.outdir / f"{args.sample}.rnap_footprints.tsv"),
              ["fiber", "gene", "chrom", "start", "end", "size", "class"],
              fp_rows)
    write_tsv(str(args.outdir / f"{args.sample}.rnap_gene_reads.tsv"),
              ["sample", "gene", "fiber", "promoter_accessible", "ppp",
               "pic", "n_tf", "n_pol2_elongating", "n_pol3", "shifted_plus1"],
              gene_rows)
    gmm_rows = gmm_nucleosomes(per_gene_nucs, args, logger)
    write_tsv(str(args.outdir / f"{args.sample}.rnap_nuc_gmm.tsv"),
              ["gene_group", "side", "n_reads", "mean", "ci95_lo",
               "ci95_hi", "n_components"], gmm_rows)
    summary = [
        ["read_gene_rows", len(gene_rows)],
        ["genes_with_reads", len(set(r[1] for r in gene_rows))],
        ["promoter_accessible_reads", sum(1 for r in gene_rows if r[3] == "yes")],
        ["ppp_reads", sum(r[4] for r in gene_rows)],
        ["pic_reads", sum(r[5] for r in gene_rows)],
        ["pol3_reads", sum(r[8] for r in gene_rows)],
        ["shifted_plus1_reads", sum(r[9] for r in gene_rows)],
    ]
    write_tsv(str(args.outdir / f"{args.sample}.rnap_summary.tsv"),
              ["metric", "value"], summary)
    logger.info(f"wrote RNAP footprint tables for {args.sample}")
    return 0


def _sorted_tss(genes: Sequence[Gene]) -> Dict[str, List[int]]:
    idx: Dict[str, List[int]] = {}
    for g in genes:
        idx.setdefault(g[0], []).append(g[1])
    for c in idx:
        idx[c].sort()
    return idx


def gmm_nucleosomes(per_gene: Dict[str, List[Tuple[int, str, List, bool]]],
                    args: argparse.Namespace, logger
                    ) -> List[Sequence]:
    """Gaussian-mixture segmentation of +/-1 nucleosome distances.

    Per gene, accessible-promoter reads are split by PPP status and
    balanced to the smaller group (random draw, seeded; the paper repeats
    the balanced draw >= 50 times - --gmm-seeds repeats it here and pools
    the drawn distances). Distances are signed offsets of the nearest
    up/downstream nucleosome edge from the TSS (transcription direction).
    """
    from sklearn.mixture import GaussianMixture as GMM
    rng = np.random.RandomState(args.seed)
    pools = {"PPP+": {-1: [], 1: []}, "PPP-": {-1: [], 1: []}}
    for _gene, entries in per_gene.items():
        ppp = [e for e in entries if e[3]]
        no = [e for e in entries if not e[3]]
        if not ppp or not no:
            continue
        n = min(len(ppp), len(no))
        for _seed_round in range(args.gmm_seeds):
            for group, src in (("PPP+", ppp), ("PPP-", no)):
                for i in rng.permutation(len(src))[:n]:
                    tss, strand, nucs, _ = src[i]
                    for fs, fe in nucs:
                        dist = (fs - tss) if strand == "+" else (tss - fe)
                        side = 1 if dist >= 0 else -1
                        pools[group][side].append(abs(dist))
    rows: List[Sequence] = []
    for group in ("PPP+", "PPP-"):
        for side, label in ((1, "+1"), (-1, "-1")):
            v = np.array(pools[group][side], dtype=float)
            if v.size < args.gmm_min_reads:
                continue
            k = int(min(args.gmm_components, max(1, v.size // 50)))
            try:
                m = GMM(n_components=k, random_state=args.seed,
                        covariance_type="full").fit(v.reshape(-1, 1))
            except Exception as e:
                logger.info(f"GMM failed for {group} {label}: {e}")
                continue
            for c in np.argsort(m.means_.ravel()):
                mu = float(m.means_[c, 0])
                sd = float(np.sqrt(m.covariances_[c, 0, 0]))
                if float(m.weights_[c]) < 0.05:
                    continue
                rows.append([group, label, int(v.size), round(mu, 2),
                             round(mu - 1.96 * sd, 2),
                             round(mu + 1.96 * sd, 2), k])
    return rows


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="rnap_footprint.py",
        description="RNAP/PIC/nucleosome footprint classification "
                    "(Tullius et al. Mol Cell 2024).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-s", "--msp", type=Path, required=True,
                   help="MSP BED12 channel")
    p.add_argument("-g", "--genes", type=Path, required=True,
                   help="gene BED (chrom, tss_start, tss_end, gene, score, "
                        "strand[, tes_start, tes_end])")
    p.add_argument("--pro-peaks", type=Path, default=None,
                   help="PRO-seq peak BED")
    p.add_argument("--cage-peaks", type=Path, default=None,
                   help="CAGE-seq peak BED")
    p.add_argument("--tf-peaks", type=Path, default=None,
                   help="TF ChIP-seq summit BED (col4 = TF name)")
    p.add_argument("-t", "--trna", type=Path, default=None,
                   help="tRNA/5S BED (col4 = gene name)")
    p.add_argument("-o", "--outdir", type=Path, required=True)
    p.add_argument("--sample", type=str, default="sample")
    p.add_argument("--flank-tss", type=int, default=400,
                   help="read sweep window around the TSS (bp)")
    p.add_argument("--min-fp", type=int, default=20)
    p.add_argument("--max-fp", type=int, default=400)
    p.add_argument("--nuc-min-len", type=int, default=90,
                   help="nucleosome footprint minimum length")
    p.add_argument("--ppp-lo", type=int, default=40)
    p.add_argument("--ppp-hi", type=int, default=60)
    p.add_argument("--ppp-pos", type=int, default=100,
                   help="PPP peak window TSS +0..+this (bp)")
    p.add_argument("--pic-lo", type=int, default=60)
    p.add_argument("--pic-hi", type=int, default=80)
    p.add_argument("--cage-pos", type=int, default=50,
                   help="CAGE peak window TSS +/- this (bp)")
    p.add_argument("--tf-lo", type=int, default=20)
    p.add_argument("--tf-hi", type=int, default=60)
    p.add_argument("--elong-lo", type=int, default=40)
    p.add_argument("--elong-hi", type=int, default=60)
    p.add_argument("--elong-tss-excl", type=int, default=300,
                   help="elongating Pol II minimum distance from any TSS")
    p.add_argument("--peak-mid-frac", type=float, default=0.70,
                   help="peak must overlap this middle fraction of the "
                        "footprint")
    p.add_argument("--pol3-lo", type=int, default=30)
    p.add_argument("--pol3-max", type=int, default=140)
    p.add_argument("--pol3-up-lo", type=int, default=45)
    p.add_argument("--pol3-up-hi", type=int, default=55)
    p.add_argument("--fiveS-max", type=int, default=160)
    p.add_argument("--promoter-acc", type=int, default=10,
                   help="promoter accessible = no nucleosome within "
                        "TSS +/- this (bp)")
    p.add_argument("--shifted-lo", type=int, default=70)
    p.add_argument("--shifted-hi", type=int, default=150)
    p.add_argument("--gmm-components", type=int, default=2)
    p.add_argument("--gmm-min-reads", type=int, default=100)
    p.add_argument("--gmm-seeds", type=int, default=50,
                   help="balanced-subsampling repetitions (paper: >= 50)")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("-l", "--log", type=Path, default=None)
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    logger = setup_logger("RnapFootprint",
                          log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")
    for f in (args.msp, args.genes):
        if not Path(f).exists():
            logger.error(f"input not found: {f}")
            return 1
    return run(args, logger)


if __name__ == "__main__":
    sys.exit(main())
