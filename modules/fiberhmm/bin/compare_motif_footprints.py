#!/usr/bin/env python3
"""Compare motif-centered footprint occupancy between a control and a case group.

Inputs are fiberhmm-footprint tables (one per sample; same row order as the
motif site BED they were run on) and the combined site meta table. Per site,
footprinted and eligible molecule counts are summed over each group's samples
and compared with a two-proportion z test (BH within name x region-set).
Pooled per name x set: totals over all sites of the group.

Usage:
    python compare_motif_footprints.py --meta motif_sites_combined.meta.tsv \\
        --control-fps c1.motif_footprints.tsv --experimental-fps e1.motif_footprints.tsv \\
        -o outdir/ [--min-elig 10] [--alpha 0.05] -l compare.log
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np
from scipy.stats import norm

_BIN_DIR = Path(__file__).resolve().parent
if str(_BIN_DIR) not in sys.path:
    sys.path.insert(0, str(_BIN_DIR))
from _motiflib import setup_logger  # noqa: E402


def bh_fdr(p: Sequence[float]) -> np.ndarray:
    """Benjamini-Hochberg FDR adjusted p-values."""
    p = np.asarray(p, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0, 1)
    out = np.empty(n)
    out[order] = q
    return out


def two_prop(fp_c: int, el_c: int, fp_e: int, el_e: int):
    """Two-proportion z test; returns (frac_control, frac_experimental, z, p)."""
    if el_c == 0 or el_e == 0:
        return 0.0, 0.0, 0.0, 1.0
    pc, pe = fp_c / el_c, fp_e / el_e
    pooled = (fp_c + fp_e) / (el_c + el_e)
    se = np.sqrt(pooled * (1 - pooled) * (1 / el_c + 1 / el_e))
    z = (pc - pe) / se if se > 0 else 0.0
    p = 2 * norm.sf(abs(z))
    return pc, pe, float(z), float(p)


def read_meta(path: Path) -> List[Dict[str, str]]:
    rows = []
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows.append({k: f[i] for k, i in ix.items()})
    return rows


def read_footprints(path: Path) -> List[Dict[str, str]]:
    """Read one fiberhmm-footprint TSV (header may start with '#')."""
    out = []
    with open(path) as fh:
        hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            out.append(f)
    return out, ix


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--meta", required=True, type=Path,
                    help="motif_sites_combined.meta.tsv (site -> name/matrix/set)")
    ap.add_argument("--control-fps", nargs="+", required=True, type=Path,
                    help="control samples' fiberhmm-footprint TSVs")
    ap.add_argument("--experimental-fps", nargs="+", required=True, type=Path,
                    help="experimental samples' fiberhmm-footprint TSVs")
    ap.add_argument("-o", "--outdir", required=True, type=Path)
    ap.add_argument("--min-elig", type=int, default=10,
                    help="per-site minimum eligible molecules in BOTH groups")
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("-l", "--log", type=Path, default=None)
    args = ap.parse_args(argv)

    if args.log is not None:
        args.log.parent.mkdir(parents=True, exist_ok=True)
    logger = setup_logger("MotifFootprintCompare", log_file=str(args.log) if args.log else None,
                          stream=sys.stdout)
    logger.info(f"Command: {' '.join(sys.argv)}")

    meta = read_meta(args.meta)
    n_sites = len(meta)

    def load_group(paths: List[Path]):
        """Sum footprinted/eligible per site over the group's samples."""
        fp = [0] * n_sites
        el = [0] * n_sites
        for p in paths:
            if not p.exists():
                raise FileNotFoundError(f"footprint table not found: {p}")
            rows, ix = read_footprints(p)
            if len(rows) != n_sites:
                raise ValueError(f"{p}: {len(rows)} rows vs {n_sites} meta sites")
            for i, row in enumerate(rows):
                m = meta[i]
                key = (row[ix["chrom"]], row[ix["start"]], row[ix["end"]],
                       row[ix["strand"]], row[ix["name"]])
                want = (m["chrom"], m["start"], m["end"], m["strand"], m["name"])
                if key != want:
                    raise ValueError(f"{p}: row {i} site {key} != meta {want}")
                el[i] += int(row[ix["n_spanning_msps"]])
                fp[i] += int(row[ix["n_footprinted"]])
        return fp, el

    fp_c, el_c = load_group(args.control_fps)
    fp_e, el_e = load_group(args.experimental_fps)

    out_rows = []
    for i, m in enumerate(meta):
        if el_c[i] < args.min_elig or el_e[i] < args.min_elig:
            continue
        pc, pe, z, p = two_prop(fp_c[i], el_c[i], fp_e[i], el_e[i])
        l2 = float(np.log2((pc + 1e-9) / (pe + 1e-9)))
        out_rows.append(dict(chrom=m["chrom"], start=m["start"], end=m["end"],
                             strand=m["strand"], name=m["name"],
                             matrix=m["matrix"], set=m["set"],
                             elig_control=el_c[i], fp_control=fp_c[i], frac_control=pc,
                             elig_experimental=el_e[i], fp_experimental=fp_e[i],
                             frac_experimental=pe, diff=pc - pe, log2_ratio=l2,
                             z=z, p=p))
    groups = defaultdict(list)
    for i, r in enumerate(out_rows):
        groups[(r["name"], r["set"])].append(i)
    q = np.ones(len(out_rows))
    for idx in groups.values():
        qq = bh_fdr([out_rows[i]["p"] for i in idx])
        for i, v in zip(idx, qq):
            q[i] = v

    args.outdir.mkdir(parents=True, exist_ok=True)
    with open(args.outdir / "motif_footprint_per_site.tsv", "w") as out:
        out.write("chrom\tstart\tend\tstrand\tname\tmatrix\tset\t"
                  "eligible_control\tfootprinted_control\tfrac_control\t"
                  "eligible_experimental\tfootprinted_experimental\tfrac_experimental\t"
                  "diff_control_minus_experimental\tlog2_ratio\tz\tp\tq\tsig\tdir\n")
        for r, qq in zip(out_rows, q):
            sig = qq < args.alpha
            direction = ("ns" if not sig else
                         ("control_higher" if r["diff"] > 0 else "experimental_higher"))
            out.write("\t".join([
                r["chrom"], r["start"], r["end"], r["strand"], r["name"],
                r["matrix"], r["set"], str(r["elig_control"]), str(r["fp_control"]),
                f"{r['frac_control']:.4f}", str(r["elig_experimental"]),
                str(r["fp_experimental"]), f"{r['frac_experimental']:.4f}",
                f"{r['diff']:.4f}", f"{r['log2_ratio']:.3f}", f"{r['z']:.2f}",
                f"{r['p']:.4g}", f"{qq:.4g}", "1" if sig else "0", direction]) + "\n")

    # Pooled totals per (name x set), all sites.
    pooled = defaultdict(lambda: [0, 0, 0, 0, 0])
    for i, m in enumerate(meta):
        g = (m["name"], m["set"])
        p = pooled[g]
        p[0] += fp_c[i]
        p[1] += el_c[i]
        p[2] += fp_e[i]
        p[3] += el_e[i]
        p[4] += 1
    pooled_rows = []
    for g in sorted(pooled):
        fc, ec, fe, ee, n = pooled[g]
        pc, pe, z, pv = two_prop(fc, ec, fe, ee)
        pooled_rows.append((g[0], g[1], n, ec, fc, pc, ee, fe, pe, z, pv))
    pqs = bh_fdr([r[10] for r in pooled_rows])
    with open(args.outdir / "motif_footprint_pooled.tsv", "w") as out:
        out.write("name\tset\tn_sites\teligible_control\tfootprinted_control\tfrac_control\t"
                  "eligible_experimental\tfootprinted_experimental\tfrac_experimental\t"
                  "diff_control_minus_experimental\tz\tp\tq\tsig\tdir\n")
        for r, qq in zip(pooled_rows, pqs):
            sig = qq < args.alpha
            direction = ("ns" if not sig else
                         ("control_higher" if r[5] > r[8] else "experimental_higher"))
            out.write("\t".join([
                r[0], r[1], str(r[2]), str(r[3]), str(r[4]), f"{r[5]:.4f}",
                str(r[6]), str(r[7]), f"{r[8]:.4f}", f"{r[5] - r[8]:.4f}",
                f"{r[9]:.2f}", f"{r[10]:.4g}", f"{qq:.4g}", "1" if sig else "0",
                direction]) + "\n")
    summ = {
        "n_sites": n_sites,
        "n_sites_tested": len(out_rows),
        "per_site_sig": int((q < args.alpha).sum()),
        "per_site_sig_control_higher": int(sum(
            1 for r, qq in zip(out_rows, q) if qq < args.alpha and r["diff"] > 0)),
        "pooled": {f"{r[0]}|{r[1]}": {
            "n_sites": r[2], "eligible_control": r[3], "footprinted_control": r[4],
            "frac_control": r[5], "eligible_experimental": r[6],
            "footprinted_experimental": r[7], "frac_experimental": r[8],
            "z": r[9], "p": r[10], "q": float(qq)}
            for r, qq in zip(pooled_rows, pqs)},
    }
    with open(args.outdir / "motif_footprint_summary.json", "w") as fh:
        json.dump(summ, fh, indent=1)
    logger.info(f"sites tested: {len(out_rows)} | per-site sig: {summ['per_site_sig']}")
    logger.info(json.dumps({k: v for k, v in summ["pooled"].items()}, default=str)[:800])
    return 0


if __name__ == "__main__":
    sys.exit(main())
