#!/usr/bin/env python3
"""TSS metagene of FiberHMM footprint size classes (Tullius 2024 Fig 1b style).

For each TSS anchor (strand-aware) streams the FiberHMM BED12 tracks
(m6a read spans -> exposure; tf / nucleosome blocks -> footprint centres),
accumulating per 10-bp bin of [TSS-window_up, TSS+window_down):
  exposure_bp    read-span overlap (m6a track)
  footprint hits by size class:
      tf  track: tf_1_10, tf_11_20, tf_21_30, tf_31_50, tf_51_90, tf_gt90
      nuc track: nuc_85_250 (nucleosome-sized), long_gt250 (long protected,
                 reference only)
Genome-wide density per class is accumulated from the same passes
(total blocks / total exposure), so no external summary JSON is needed.

Outputs (--outdir):
  <sample>.fiberhmm_metagene.tsv       class, bin_start_offset, n_hits,
                                       exposure_bp, density_per_kb,
                                       fold_vs_genome
  <sample>.fiberhmm_tss_proximal.tsv  per anchor: class, n_hits_win,
                                       exposure_win, density_per_kb
"""
import argparse
import gzip
import time
from pathlib import Path

import numpy as np

CLASS_ORDER = ["tf_1_10", "tf_11_20", "tf_21_30", "tf_31_50", "tf_51_90",
               "tf_gt90", "nuc_85_250", "long_gt250"]
TF_CLASSES = [("tf_1_10", 1, 10), ("tf_11_20", 11, 20), ("tf_21_30", 21, 30),
              ("tf_31_50", 31, 50), ("tf_51_90", 51, 90),
              ("tf_gt90", 91, 10**9)]
NUC_MIN, NUC_MAX = 85, 250


def log_factory(log_path):
    fh = open(log_path, "a") if log_path else None

    def logl(msg):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} | {msg}"
        print(line, flush=True)
        if fh:
            fh.write(line + "\n")
            fh.flush()
    return logl


def open_txt(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def find_track(tracks_dir, sample, key):
    base = f"{sample}.fiberhmm_{key}.bed"
    for cand in (tracks_dir / (base + ".gz"), tracks_dir / base):
        if cand.exists():
            return cand
    raise FileNotFoundError(base)


def load_tss(path):
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            d = out.setdefault(f[0], {"c": [], "s": [], "n": []})
            d["c"].append(int(f[1]))
            d["s"].append(1 if f[5] == "+" else -1)
            d["n"].append(f[3])
    for k, d in out.items():
        order = np.argsort(np.asarray(d["c"], dtype=np.int64))
        d["c"] = np.asarray(d["c"], dtype=np.int64)[order]
        d["s"] = np.asarray(d["s"], dtype=np.int8)[order]
        d["n"] = [d["n"][i] for i in order]
    return out


def bin_span_add(arr, c, strand, s, e, up, down, bin_w):
    """Add overlap of [s,e) to the exposure row of one anchor."""
    if strand > 0:
        lo = max(s, c - up) - (c - up)
        hi = min(e, c + down) - (c - up)
    else:
        # offset u = c - coord; span [s,e) -> u in (c-e, c-s]
        lo = max(c - e, -up) + up
        hi = min(c - s, down) + up
    if hi <= lo:
        return
    b0, b1 = lo // bin_w, (hi - 1) // bin_w
    if b0 == b1:
        arr[b0] += hi - lo
    else:
        arr[b0] += bin_w - (lo - b0 * bin_w)
        if b1 > b0 + 1:
            arr[b0 + 1:b1] += bin_w
        arr[b1] += hi - b1 * bin_w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--tracks-dir", required=True, type=Path)
    ap.add_argument("--tss", required=True, type=Path)
    ap.add_argument("--outdir", required=True, type=Path)
    ap.add_argument("--window", nargs=2, type=int, default=[500, 1000],
                    metavar=("UP", "DOWN"))
    ap.add_argument("--bin", type=int, default=10)
    ap.add_argument("--proximal", type=int, default=100)
    ap.add_argument("--log", default=None)
    a = ap.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    logl = log_factory(a.log)

    up, down = a.window
    bin_w = a.bin
    nbin = (up + down) // bin_w
    prox_b0 = (up - a.proximal) // bin_w
    prox_b1 = (up + a.proximal) // bin_w
    reach = max(up, down)

    tss = load_tss(a.tss)
    logl(f"anchors total={sum(len(d['c']) for d in tss.values())}")

    # ---- pass 1: m6a read spans (per-anchor exposure + genome total)
    logl("pass m6a spans")
    track = find_track(a.tracks_dir, a.sample, "m6a")
    exposure = {}
    total_exposure = 0
    cur = None
    cur_ex = None
    for line in open_txt(track):
        f = line.split("\t", 5)
        c = f[0]
        if c != cur:
            cur = c
            cur_ex = None
            if c in tss:
                cur_ex = np.zeros((len(tss[c]["c"]), nbin), dtype=np.int32)
                exposure[c] = cur_ex
        s, e = int(f[1]), int(f[2])
        total_exposure += e - s
        if cur_ex is None:
            continue
        d = tss[c]
        centers = d["c"]
        j0 = np.searchsorted(centers, s - reach, side="left")
        j1 = np.searchsorted(centers, e + reach, side="right")
        for i in range(j0, j1):
            bin_span_add(cur_ex[i], int(centers[i]), int(d["s"][i]), s, e,
                         up, down, bin_w)
    logl(f"total exposure_bp={total_exposure}")

    # ---- pass 2: block tracks (tf, nuc)
    counts = {}  # class -> chrom -> (n_anchor, nbin) int32
    genome_blocks = {k: 0 for k in CLASS_ORDER}
    for tname in ("tf", "nuc"):
        logl(f"pass {tname}")
        track = find_track(a.tracks_dir, a.sample,
                           "nucleosome" if tname == "nuc" else tname)
        cur = None
        cur_arrays = None
        for line in open_txt(track):
            f = line.rstrip("\n").split("\t")
            c = f[0]
            if c != cur:
                cur = c
                cur_arrays = None
                if c in tss:
                    na = len(tss[c]["c"])
                    if tname == "tf":
                        cur_arrays = {name: np.zeros((na, nbin), dtype=np.int32)
                                      for name, _, _ in TF_CLASSES}
                    else:
                        cur_arrays = {
                            "nuc_85_250": np.zeros((na, nbin), dtype=np.int32),
                            "long_gt250": np.zeros((na, nbin), dtype=np.int32)}
                    for name, arr in cur_arrays.items():
                        counts.setdefault(name, {})[c] = arr
            s = int(f[1])
            sizes = np.fromstring(f[10], dtype=np.int64, sep=",")
            starts = np.fromstring(f[11], dtype=np.int64, sep=",") + s
            if tname == "tf":
                for name, lo, hi in TF_CLASSES:
                    genome_blocks[name] += int(((sizes >= lo) &
                                                (sizes <= hi)).sum())
            else:
                genome_blocks["nuc_85_250"] += int(
                    ((sizes >= NUC_MIN) & (sizes <= NUC_MAX)).sum())
                genome_blocks["long_gt250"] += int((sizes > NUC_MAX).sum())
            if cur_arrays is None:
                continue
            centers_fp = starts + sizes // 2
            d = tss[c]
            tc = d["c"]
            j0 = np.searchsorted(tc, s - reach, side="left")
            j1 = np.searchsorted(tc, int(f[2]) + reach, side="right")
            if j1 <= j0:
                continue
            for i in range(j0, j1):
                ctr = int(tc[i])
                strand = int(d["s"][i])
                if strand > 0:
                    pos = centers_fp - ctr + up
                else:
                    pos = ctr - centers_fp + up
                ok = (pos >= 0) & (pos < nbin * bin_w)
                if not ok.any():
                    continue
                bids = (pos[ok] // bin_w).astype(np.int64)
                sz = sizes[ok]
                if tname == "tf":
                    for name, lo, hi in TF_CLASSES:
                        m = (sz >= lo) & (sz <= hi)
                        if m.any():
                            cur_arrays[name][i] += np.bincount(
                                bids[m], minlength=nbin)
                else:
                    m = (sz >= NUC_MIN) & (sz <= NUC_MAX)
                    if m.any():
                        cur_arrays["nuc_85_250"][i] += np.bincount(
                            bids[m], minlength=nbin)
                    m2 = sz > NUC_MAX
                    if m2.any():
                        cur_arrays["long_gt250"][i] += np.bincount(
                            bids[m2], minlength=nbin)

    genome_density = {k: (v / (total_exposure / 1000)
                          if total_exposure else 0.0)
                      for k, v in genome_blocks.items()}
    logl("genome densities: " + str({k: round(v, 4)
                                     for k, v in genome_density.items()}))

    # ---- write outputs
    out_path = a.outdir / f"{a.sample}.fiberhmm_metagene.tsv"
    with open(out_path, "w") as out:
        out.write("sample\tclass\tbin_start_offset\tn_hits\texposure_bp\t"
                  "density_per_kb\tfold_vs_genome\n")
        for cls in CLASS_ORDER:
            ch_src = counts.get(cls, {})
            gd = genome_density.get(cls, 0.0)
            ex_tot = np.zeros(nbin, dtype=np.float64)
            h_tot = np.zeros(nbin, dtype=np.float64)
            for chrom in tss:
                if chrom not in exposure:
                    continue
                ex_tot += exposure[chrom].astype(np.float64).sum(axis=0)
                if chrom in ch_src:
                    h_tot += ch_src[chrom].astype(np.float64).sum(axis=0)
            for b in range(nbin):
                dens = h_tot[b] / (ex_tot[b] / 1000) if ex_tot[b] > 0 else 0.0
                fold = dens / gd if gd > 0 else 0.0
                out.write("\t".join([
                    a.sample, cls, str(-up + b * bin_w), str(int(h_tot[b])),
                    str(int(ex_tot[b])), f"{dens:.6g}",
                    f"{fold:.4g}"]) + "\n")
    prox_path = a.outdir / f"{a.sample}.fiberhmm_tss_proximal.tsv"
    with open(prox_path, "w") as out:
        out.write("sample\tchrom\ttss\tname\tstrand\tclass\tn_hits_win\t"
                  "exposure_win\tdensity_per_kb\n")
        for chrom, d in tss.items():
            if chrom not in exposure:
                continue
            ex = exposure[chrom][:, prox_b0:prox_b1].astype(
                np.float64).sum(axis=1)
            na = len(d["c"])
            for cls in CLASS_ORDER:
                src = counts.get(cls, {})
                h = (src[chrom][:, prox_b0:prox_b1].astype(float).sum(axis=1)
                     if chrom in src else np.zeros(na))
                for i in range(na):
                    dens = h[i] / (ex[i] / 1000) if ex[i] > 0 else np.nan
                    out.write("\t".join([
                        a.sample, chrom, str(int(d["c"][i])), d["n"][i],
                        "+" if d["s"][i] > 0 else "-", cls, str(int(h[i])),
                        str(int(ex[i])),
                        f"{dens:.6g}" if np.isfinite(dens) else "NA"]) + "\n")
    logl("done")


if __name__ == "__main__":
    main()
