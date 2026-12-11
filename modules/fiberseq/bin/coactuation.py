#!/usr/bin/env python3
"""Same-fiber co-actuation of FIRE unit pairs: build, test, and MAPQ-vet.

Replaces the old pairwise Fisher scan (which capped pair enumeration in file
order and used a saturating independence null). Pipeline: merge FIRE peaks
into element units, stream per-fiber fire/msp/nuc records into fiber x unit
matrices, test every same-chromosome unit pair within --max-distance on fibers
covering both units (independence Fisher + CMH signed-z stratified by per-fiber
firing count), classify firing-set structure, scan per-unit hotspots (Simes),
and flag pairs whose spanning reads are ambiguously mapped (MAPQ vetting).

Coverage/firing semantics match the historical module exactly: a fiber COVERS
a unit if any msp or nuc record overlaps it; a fiber FIRES a unit if any fire
record overlaps it (fire records may span several units and fire each one).

Usage:
    python coactuation.py -p s.fire_peaks.bed -f s.fire.bed.gz -s s.msp.bed.gz \\
        -u s.nuc.bed.gz -b s.bam -o out/ -S s1

    # fast rerun reusing previously built matrices:
    python coactuation.py -p s.fire_peaks.bed -f s.fire.bed.gz -s s.msp.bed.gz \\
        -u s.nuc.bed.gz -b s.bam -o out/ -S s1 -m out/s1
"""
from __future__ import annotations

import argparse
import gzip
import logging
import random
import sys
import time
from array import array
from bisect import bisect_right
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.sparse as sp

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from _fiberlib import bh_fdr, setup_logger  # noqa: E402

logger = logging.getLogger("coactuation")

# Per-fiber firing-count strata for the CMH null (controls the fiber-activity
# confound: globally active fibers co-fire any pair).
FIRE_BINS = [0, 1, 3, 10, 30, 100, np.inf]


def _get_logger(log_file: Optional[str] = None) -> logging.Logger:
    if log_file is not None:
        Path(log_file).parent.mkdir(parents=True, exist_ok=True)
        lg = setup_logger("Coactuation", log_file=log_file, stream=sys.stdout)
    else:
        lg = setup_logger("Coactuation", stream=sys.stdout)
    for handler in lg.handlers:
        if type(handler) is logging.StreamHandler:
            handler.setStream(sys.stdout)
    return lg


class EdgeBuf:
    """Growable uint32 pair buffer (unit id, fiber id)."""

    def __init__(self):
        self.uid = array("I")
        self.fid = array("I")

    def add(self, u: int, f: int) -> None:
        self.uid.append(u)
        self.fid.append(f)

    def __len__(self) -> int:
        return len(self.uid)

    def to_csr(self, n_units: int, n_fibers: int) -> sp.csr_matrix:
        u = np.frombuffer(self.uid, dtype=np.uint32)
        f = np.frombuffer(self.fid, dtype=np.uint32)
        if len(u):
            order = np.lexsort((f, u))
            u, f = u[order], f[order]
            keep = np.ones(len(u), dtype=bool)
            keep[1:] = ~((u[1:] == u[:-1]) & (f[1:] == f[:-1]))
            u, f = u[keep], f[keep]
        data = np.ones(len(u), dtype=np.uint8)
        return sp.csr_matrix((data, (u, f)), shape=(n_units, n_fibers))


def read_units(peaks_path: str, merge_gap: int) -> List[Tuple[str, int, int]]:
    """Read fire_peaks.bed and merge peaks within merge_gap into units.

    Parameters
    ----------
    peaks_path : str
        FIRE peaks BED (header line + chrom/peak_start/peak_end columns).
    merge_gap : int
        Peaks with gap <= merge_gap merge into one unit; adjacent-peak pairs
        are one accessible domain split by the peak caller, not coupling.

    Returns
    -------
    list of (chrom, start, end)
        Non-overlapping merged units in file order.
    """
    units: List[Tuple[str, int, int]] = []
    peak_count = 0
    with open(peaks_path) as fh:
        fh.readline()
        for line in fh:
            p = line.split("\t", 4)
            chrom, s, e = p[0], int(p[1]), int(p[2])
            peak_count += 1
            if units and units[-1][0] == chrom and s - units[-1][2] <= merge_gap:
                if e > units[-1][2]:
                    units[-1] = (chrom, units[-1][1], e)
            else:
                units.append((chrom, s, e))
    logger.info(f"peaks={peak_count} -> units={len(units)} (merge_gap={merge_gap})")
    return units


def _unit_index(units: List[Tuple[str, int, int]]):
    idx: Dict[str, List[int]] = {}
    starts, ends = [], []
    for uid, (chrom, s, e) in enumerate(units):
        if chrom not in idx:
            idx[chrom] = [len(starts), 0]
        idx[chrom][1] += 1
        starts.append(s)
        ends.append(e)
    return idx, np.array(starts, dtype=np.int64), np.array(ends, dtype=np.int64)


def _stream_edges(path: str, idx, starts, ends, buf: EdgeBuf,
                  fiber_ids: Dict[str, int]) -> None:
    """Stream a per-fiber BED file and add (unit, fiber) edges for overlaps."""
    t0 = time.time()
    n_lines = 0
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            n_lines += 1
            p = line.split("\t", 4)
            loc = idx.get(p[0])
            if loc is None:
                continue
            s, e = int(p[1]), int(p[2])
            fid = fiber_ids.get(p[3])
            if fid is None:
                fid = len(fiber_ids)
                fiber_ids[p[3]] = fid
            first, n = loc
            j = bisect_right(starts, s, first, first + n) - 1
            if j < first:
                j = first
            while j < first + n and starts[j] < e:
                if ends[j] > s:
                    buf.add(j, fid)
                j += 1
            if n_lines % 20_000_000 == 0:
                logger.info(f"  {path.split('/')[-1]}: {n_lines:,} lines, "
                            f"{len(buf):,} edges, {time.time()-t0:.0f}s")
    logger.info(f"{path.split('/')[-1]}: {n_lines:,} lines -> {len(buf):,} edges "
                f"({time.time()-t0:.0f}s)")


def build_matrices(fire_path: str, msp_path: str, nuc_path: str,
                   units: List[Tuple[str, int, int]]
                   ) -> Tuple[sp.csr_matrix, sp.csr_matrix]:
    """Stream per-fiber records into coverage and firing CSR matrices.

    Returns
    -------
    (cov, fire) : unit x fiber binary CSR matrices.
    """
    idx, starts, ends = _unit_index(units)
    fiber_ids: Dict[str, int] = {}
    cov_buf, fire_buf = EdgeBuf(), EdgeBuf()
    _stream_edges(nuc_path, idx, starts, ends, cov_buf, fiber_ids)
    _stream_edges(msp_path, idx, starts, ends, cov_buf, fiber_ids)
    _stream_edges(fire_path, idx, starts, ends, fire_buf, fiber_ids)
    n_units, n_fibers = len(units), len(fiber_ids)
    cov = cov_buf.to_csr(n_units, n_fibers)
    fire = fire_buf.to_csr(n_units, n_fibers)
    logger.info(f"matrices: units={n_units} fibers={n_fibers} "
                f"cov_nnz={cov.nnz:,} fire_nnz={fire.nnz:,}")
    return cov, fire


def classify_firing(n1: int, n2: int, both: int) -> str:
    """Classify the 2x2 firing-set structure of one pair."""
    if both == n1 and both == n2:
        return "all_or_none"
    if both == n1 or both == n2:
        return "nested"
    return "partial"


def cmh_signed_z(a_s, r1, c1, n_s, n_bins: int) -> float:
    """One-sided CMH signed-z across firing-count strata (greater)."""
    from scipy.stats import norm
    diff_num = 0.0
    var_sum = 0.0
    for s in range(n_bins):
        ns = int(n_s[s])
        if ns == 0:
            continue
        diff_num += a_s[s] - r1[s] * c1[s] / ns
        if ns > 1:
            var_sum += (r1[s] * (ns - r1[s]) * c1[s] * (ns - c1[s])
                        / (ns * ns * (ns - 1)))
    if var_sum <= 0:
        return 1.0
    return float(norm.sf(diff_num / np.sqrt(var_sum)))


def test_pairs(units, cov: sp.csr_matrix, fire: sp.csr_matrix,
               max_distance: int, min_fibers: int):
    """Test every same-chromosome unit pair within max_distance.

    Returns
    -------
    rows : list of dict
        Per-tested-pair counts, effect size, p-values, firing-set class.
    p_mh : list of float
        CMH p-values in row order (input for the unit scan).
    """
    from scipy.stats import hypergeom
    n_units = len(units)
    fire_per_fiber = np.asarray(fire.sum(axis=0)).ravel().astype(np.int64)
    fiber_bin = np.digitize(fire_per_fiber, FIRE_BINS[1:-1], right=False
                            ).astype(np.uint8)
    n_bins = len(FIRE_BINS) - 1
    cov_rows = [cov[i].indices for i in range(n_units)]
    fire_rows = [fire[i].indices for i in range(n_units)]
    chroms = [u[0] for u in units]
    starts = [u[1] for u in units]
    ends = [u[2] for u in units]

    rows = []
    p_mh: List[float] = []
    n_within = 0
    t0 = time.time()
    for i in range(n_units):
        j = i + 1
        while (j < n_units and chroms[j] == chroms[i]
               and starts[j] - ends[i] <= max_distance):
            n_within += 1
            both = np.intersect1d(cov_rows[i], cov_rows[j])
            nb = len(both)
            if nb >= min_fibers:
                fi = np.intersect1d(fire_rows[i], both)
                fj = np.intersect1d(fire_rows[j], both)
                nf1, nf2 = len(fi), len(fj)
                b = len(np.intersect1d(fi, fj))
                p_ind = (float(hypergeom.sf(b - 1, nb, nf1, nf2))
                         if b > 0 else 1.0)
                set_fi, set_fj = set(fi.tolist()), set(fj.tolist())
                a_s = np.zeros(n_bins, dtype=np.int64)
                r1 = np.zeros(n_bins, dtype=np.int64)
                c1 = np.zeros(n_bins, dtype=np.int64)
                n_s = np.zeros(n_bins, dtype=np.int64)
                for f in both:
                    fb = fiber_bin[f]
                    u1, u2 = f in set_fi, f in set_fj
                    n_s[fb] += 1
                    if u1:
                        r1[fb] += 1
                    if u2:
                        c1[fb] += 1
                    if u1 and u2:
                        a_s[fb] += 1
                p_m = cmh_signed_z(a_s, r1, c1, n_s, n_bins)
                rows.append({
                    "chrom": chroms[i], "unit1": i, "start1": starts[i],
                    "end1": ends[i], "unit2": j, "start2": starts[j],
                    "end2": ends[j], "n_covering": nb, "n_fire_u1": nf1,
                    "n_fire_u2": nf2, "n_both": b,
                    "actual": b / nb, "expected": (nf1 / nb) * (nf2 / nb),
                    "diff": b / nb - (nf1 / nb) * (nf2 / nb),
                    "p_ind": p_ind, "p_mh": p_m,
                    "firing_pattern": classify_firing(nf1, nf2, b),
                })
                p_mh.append(p_m)
            j += 1
        if (i + 1) % 20000 == 0:
            logger.info(f"  tested units {i+1:,}/{n_units:,}, pairs kept "
                        f"{len(rows):,} ({time.time()-t0:.0f}s)")
    logger.info(f"pairs within distance: {n_within:,}; tested "
                f"(>= {min_fibers} covering fibers): {len(rows):,}")
    return rows, p_mh


def simes(pvals: Sequence[float]) -> float:
    """Simes combination p-value (valid under positive dependence)."""
    p = np.sort(np.asarray(pvals, dtype=np.float64))
    m = len(p)
    if m == 0:
        return 1.0
    return float(np.min(p * m / np.arange(1, m + 1)))


def unit_scan_and_hotspots(rows, p_mh):
    """Per-unit Simes scan; single-linkage clusters over significant pairs.

    Returns
    -------
    (scan_rows, hot_rows)
        scan_rows: (unit, n_partners, simes_p, q); hot_rows:
        (cluster_id, member units, n_sig_pairs).
    """
    unit_p: Dict[int, List[float]] = {}
    for r, p in zip(rows, p_mh):
        unit_p.setdefault(r["unit1"], []).append(p)
        unit_p.setdefault(r["unit2"], []).append(p)
    uids = sorted(unit_p)
    u_p = [simes(unit_p[u]) for u in uids]
    u_q = bh_fdr(u_p)
    scan_rows = [(u, len(unit_p[u]), u_p[t], u_q[t]) for t, u in enumerate(uids)]

    parent: Dict[int, int] = {}

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    sig = [(r["unit1"], r["unit2"]) for r in rows if r["q_mh"] < 0.05]
    for u1, u2 in sig:
        for u in (u1, u2):
            parent.setdefault(u, u)
        ra, rb = find(u1), find(u2)
        if ra != rb:
            parent[ra] = rb
    clusters: Dict[int, List[int]] = {}
    for u in parent:
        clusters.setdefault(find(u), []).append(u)
    hot_rows = []
    for cid, (_root, members) in enumerate(
            sorted(clusters.items(), key=lambda kv: (-len(kv[1]), min(kv[1])))):
        mset = set(members)
        n_pairs = sum(1 for a, b in sig if a in mset and b in mset)
        hot_rows.append((cid, sorted(members), n_pairs))
    return scan_rows, hot_rows


def mapq_vet(bam_path: str, rows, mapq_min: int, bg_windows: int):
    """MAPQ vetting of significant pairs plus a genome-background baseline.

    For each significant pair collects primary reads covering BOTH intervals
    and records their MAPQ median; pairs below mapq_min are flagged exclude
    (tandem-repeat multi-mapping artifacts).

    Returns
    -------
    (mapq_by_row_index, background_median)
    """
    import pysam
    bam = pysam.AlignmentFile(bam_path, "rb")
    mapq: Dict[int, Tuple[float, str]] = {}
    for t, r in enumerate(rows):
        if r["q_mh"] >= 0.05:
            continue
        left = {}
        for rec in bam.fetch(r["chrom"], r["start1"], r["end1"]):
            if not (rec.is_unmapped or rec.is_secondary or rec.is_supplementary):
                left[rec.query_name] = rec
        vals = []
        for rec in bam.fetch(r["chrom"], r["start2"], r["end2"]):
            if rec.query_name in left and not (
                    rec.is_unmapped or rec.is_secondary or rec.is_supplementary):
                vals.append(max(left[rec.query_name].mapping_quality,
                                rec.mapping_quality))
        med = float(np.median(vals)) if vals else -1.0
        mapq[t] = (med, "pass" if med >= mapq_min else "exclude")
    rng = random.Random(0)
    bg: List[int] = []
    per_chrom = max(1, bg_windows // max(1, bam.nreferences))
    for chrom, length in zip(bam.references, bam.lengths):
        for _ in range(per_chrom):
            s = int(rng.randint(0, max(1, length - 20000)))
            for rec in bam.fetch(chrom, s, s + 20000):
                if not (rec.is_unmapped or rec.is_secondary or rec.is_supplementary):
                    bg.append(rec.mapping_quality)
    bg_med = float(np.median(bg)) if bg else -1.0
    n_excl = sum(1 for v in mapq.values() if v[1] == "exclude")
    logger.info(f"MAPQ vetting: {len(mapq)} significant pairs, {n_excl} "
                f"excluded; genome-background MAPQ median={bg_med:.0f} "
                f"(n={len(bg):,})")
    return mapq, bg_med


def write_outputs(outdir: Path, sample: str, units, rows, p_mh, scan_rows,
                  hot_rows, mapq, bg_med, cov, fire) -> None:
    """Write result tables and the fiber x unit matrices."""
    outdir.mkdir(parents=True, exist_ok=True)
    q_ind = bh_fdr([r["p_ind"] for r in rows])
    q_mh = bh_fdr(list(p_mh))
    for r, qi, qm in zip(rows, q_ind, q_mh):
        r["q_ind"], r["q_mh"] = qi, qm

    header = ["chrom", "unit1", "start1", "end1", "unit2", "start2", "end2",
              "n_covering", "n_fire_u1", "n_fire_u2", "n_both", "actual",
              "expected", "diff", "p_ind", "p_mh", "q_ind", "q_mh",
              "firing_pattern", "mapq_median", "mapq_verdict"]
    with open(outdir / f"{sample}.coactuation_pairs.tsv", "w") as fh:
        fh.write("\t".join(header) + "\n")
        for t, r in enumerate(rows):
            med, verdict = mapq.get(t, ("", ""))
            fh.write("\t".join(str(x) for x in [
                r["chrom"], r["unit1"], r["start1"], r["end1"], r["unit2"],
                r["start2"], r["end2"], r["n_covering"], r["n_fire_u1"],
                r["n_fire_u2"], r["n_both"], f"{r['actual']:.6f}",
                f"{r['expected']:.6f}", f"{r['diff']:.6f}",
                f"{r['p_ind']:.6g}", f"{r['p_mh']:.6g}",
                f"{r['q_ind']:.6g}", f"{r['q_mh']:.6g}",
                r["firing_pattern"], med, verdict]) + "\n")

    with open(outdir / f"{sample}.coactuation_unit_scan.tsv", "w") as fh:
        fh.write("unit\tchrom\tstart\tend\tn_partners\tsimes_p\tq\n")
        for u, n, p, q in scan_rows:
            c, s, e = units[u]
            fh.write(f"{u}\t{c}\t{s}\t{e}\t{n}\t{p:.6g}\t{q:.6g}\n")

    with open(outdir / f"{sample}.coactuation_hotspots.tsv", "w") as fh:
        fh.write("cluster\tn_units\tn_sig_pairs\tchrom\tmin_start\tmax_end\tunits\n")
        for cid, members, n_pairs in hot_rows:
            c = units[members[0]][0]
            mn = min(units[u][1] for u in members)
            mx = max(units[u][2] for u in members)
            fh.write(f"{cid}\t{len(members)}\t{n_pairs}\t{c}\t{mn}\t{mx}\t"
                     f"{','.join(map(str, members))}\n")

    n_sig_ind = sum(1 for r in rows if r["q_ind"] < 0.05)
    n_sig_mh = sum(1 for r in rows if r["q_mh"] < 0.05)
    excluded = sum(1 for v in mapq.values() if v[1] == "exclude")
    pat: Dict[str, int] = {}
    for r in rows:
        if r["q_mh"] < 0.05:
            pat[r["firing_pattern"]] = pat.get(r["firing_pattern"], 0) + 1
    with open(outdir / f"{sample}.coactuation_summary.tsv", "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in [
            ("units", len(units)), ("fibers", fire.shape[1]),
            ("pairs_tested", len(rows)),
            ("sig_pairs_independence", n_sig_ind),
            ("sig_pairs_cmh", n_sig_mh),
            ("sig_pairs_cmh_mapq_pass", n_sig_mh - excluded),
            ("sig_pairs_mapq_excluded", excluded),
            ("sig_all_or_none", pat.get("all_or_none", 0)),
            ("sig_nested", pat.get("nested", 0)),
            ("sig_partial", pat.get("partial", 0)),
            ("sig_units_simes", sum(1 for *_, q in scan_rows if q < 0.05)),
            ("hotspot_clusters", len(hot_rows)),
            ("genome_background_mapq_median", f"{bg_med:.1f}"),
            ("mean_diff", f"{np.mean([r['diff'] for r in rows]):.6f}"),
        ]:
            fh.write(f"{k}\t{v}\n")

    sp.save_npz(outdir / f"{sample}.coverage.npz", cov)
    sp.save_npz(outdir / f"{sample}.fire.npz", fire)
    with open(outdir / f"{sample}.units.bed", "w") as fh:
        for uid, (chrom, s, e) in enumerate(units):
            fh.write(f"{chrom}\t{s}\t{e}\tunit{uid}\n")
    logger.info(f"wrote {outdir}/{sample}.coactuation_*.tsv "
                f"(sig: ind={n_sig_ind} cmh={n_sig_mh} "
                f"mapq_pass={n_sig_mh - excluded})")


def run(args: argparse.Namespace) -> int:
    outdir = Path(args.outdir)
    units = read_units(str(args.peaks), args.merge_gap)
    matrix_dir = Path(args.matrix_dir) if args.matrix_dir else None
    if matrix_dir and (matrix_dir / f"{args.sample}.coverage.npz").exists():
        cov = sp.load_npz(matrix_dir / f"{args.sample}.coverage.npz").tocsr()
        fire = sp.load_npz(matrix_dir / f"{args.sample}.fire.npz").tocsr()
        logger.info(f"reusing matrices from {matrix_dir} "
                    f"(cov_nnz={cov.nnz:,} fire_nnz={fire.nnz:,})")
    else:
        cov, fire = build_matrices(str(args.fire), str(args.msp), str(args.nuc),
                                   units)
    rows, p_mh = test_pairs(units, cov, fire, args.max_distance, args.min_fibers)
    if not rows:
        logger.error("no unit pair passed min_fibers; no outputs")
        return 1
    for r, q in zip(rows, bh_fdr(list(p_mh))):
        r["q_mh"] = q
    scan_rows, hot_rows = unit_scan_and_hotspots(rows, p_mh)
    mapq, bg_med = mapq_vet(str(args.bam), rows, args.mapq_min, args.bg_windows)
    write_outputs(outdir, args.sample, units, rows, p_mh, scan_rows, hot_rows,
                  mapq, bg_med, cov, fire)
    return 0


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        prog="coactuation.py",
        description="Same-fiber co-actuation analysis of unit pairs.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("-p", "--peaks", type=Path, required=True, help="FIRE peaks BED")
    p.add_argument("-f", "--fire", type=Path, required=True,
                   help="per-fiber FIRE BED (from `ft fire --extract`)")
    p.add_argument("-s", "--msp", type=Path, required=True, help="MSP BED12 (.bed.gz)")
    p.add_argument("-u", "--nuc", type=Path, required=True,
                   help="nucleosome BED12 (.bed.gz)")
    p.add_argument("-b", "--bam", type=Path, required=True,
                   help="sorted alignment BAM (MAPQ vetting)")
    p.add_argument("-o", "--outdir", type=Path, required=True, help="output directory")
    p.add_argument("-S", "--sample", type=str, required=True, help="sample name prefix")
    p.add_argument("-d", "--max-distance", type=int, default=50000,
                   help="max gap between paired units (bp)")
    p.add_argument("-i", "--min-fibers", type=int, default=10,
                   help="min fibers covering both units")
    p.add_argument("-a", "--alpha", type=float, default=0.05, help="FDR threshold")
    p.add_argument("-g", "--merge-gap", type=int, default=1000,
                   help="peaks within this gap merge into one unit (bp)")
    p.add_argument("-q", "--mapq-min", type=int, default=20,
                   help="exclude pairs whose spanning-read MAPQ median is below this")
    p.add_argument("-w", "--bg-windows", type=int, default=200,
                   help="random 20kb windows for the background MAPQ baseline")
    p.add_argument("-m", "--matrix-dir", default=None,
                   help="reuse previously built matrices from this directory")
    p.add_argument("-l", "--log", type=Path, default=None, help="log file")
    p.add_argument("-n", "--dry-run", action="store_true", help="only log the plan")
    return p.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    global logger
    args = parse_args(argv)
    logger = _get_logger(str(args.log) if args.log else None)
    logger.info(f"Command: {' '.join(sys.argv)}")
    for f in (args.peaks, args.fire, args.msp, args.nuc, args.bam):
        if not f.exists():
            logger.error(f"input not found: {f}")
            return 1
    if args.dry_run:
        logger.info(f"[DRY-RUN] would build matrices + test co-actuation "
                    f"pairs -> {args.outdir}")
        return 0
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
