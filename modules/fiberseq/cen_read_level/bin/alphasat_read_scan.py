#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""alphaSat 单分子筛查(无比对,单遍流式读 fiberseq BAM)。

每条 read:17-mer 哈希面板命中密度(筛查指标),命中 ≥ floor 的写逐 read 行,
含 6mA(修饰码 a,= Hia5 可及性标记)与 mCpG(修饰码 m)计数。
known-names 文件里的 read 名打 known_aligned 标签(比对到 alphaSat 阵列窗的
读段,用作筛查灵敏度对照)。

输出:
  <outdir>/<sample>_alphasat_reads.tsv   逐 read 表(density ≥ floor)
  <outdir>/<sample>_scan_summary.json    全库统计(总量、密度直方图、灵敏度)

计算缓存:全库流式扫描较慢(~1h/样本),指纹(BAM/面板/known-names 的
path/size/mtime + floor + k)命中时从 <outdir>/.<sample>.alphasat_reads.tsv.gz
重放两张输出;--force-rerun 强制重算。
"""
import argparse
import gzip
import hashlib
import json
import os
import shutil
import sys
import time

import numpy as np
import pysam

_FAMILY_BIN = os.path.abspath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin"))
sys.path.append(_FAMILY_BIN)
from _fiberlib import setup_logger  # noqa: E402

_CODE = np.full(256, -1, dtype=np.int8)
for _b, _v in zip(b"ACGT", range(4)):
    _CODE[_b] = _v


def make_hasher(k):
    w = (4 ** np.arange(k - 1, -1, -1)).astype(np.int64)
    w_r = w[::-1]
    rc_const = 3 * int(w.sum())

    def canon_hashes(seq_bytes):
        a = _CODE[np.frombuffer(seq_bytes, np.uint8)]
        if len(a) < k:
            return np.empty(0, dtype=np.int64)
        vw = np.lib.stride_tricks.sliding_window_view(a, k)
        bad = (vw < 0).any(axis=1)
        # 低复杂度过滤(与 build_alphasat_panel.make_hasher 严格一致):
        # AT ≥ 75% 或同聚物 ≥6(相邻相等对 ≥5)
        at_lim = k - k // 4
        bad |= (((vw == 0) | (vw == 3)).sum(axis=1) >= at_lim)
        bad |= ((vw[:, :-1] == vw[:, 1:]).sum(axis=1) >= 5)
        v = vw.astype(np.int64)
        h = np.minimum(v @ w, rc_const - (v @ w_r))
        return h[~bad]

    return canon_hashes


def fingerprint(args, k):
    def fp(path):
        st = os.stat(path)
        return f"{os.path.abspath(path)}|{st.st_size}|{int(st.st_mtime)}"
    parts = [fp(args.bam), fp(args.panel),
             fp(args.known_names) if args.known_names else "none",
             f"floor={args.floor}", f"k={k}", f"sample={args.sample}"]
    return hashlib.sha256("|".join(parts).encode()).hexdigest()


def load_cache(cache_stamp, cache_tsv):
    if not (os.path.exists(cache_stamp) and os.path.exists(cache_tsv)):
        return None
    with open(cache_stamp) as fh:
        return json.load(fh)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--known-names", default=None)
    ap.add_argument("--floor", type=float, default=0.002)
    ap.add_argument("-l", "--log", default=None)
    ap.add_argument("-F", "--force-rerun", action="store_true",
                    help="强制重算(忽略指纹命中)")
    args = ap.parse_args()

    logger = setup_logger("cen_read_level_scan", log_file=args.log)
    logger.info("Command: " + " ".join(sys.argv))
    npz = np.load(args.panel)
    panel = npz["panel"]
    k = int(npz["k"])
    hasher = make_hasher(k)
    known = set()
    if args.known_names:
        known = {l.strip() for l in open(args.known_names) if l.strip()}
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    tsv_path = os.path.join(outdir, f"{args.sample}_alphasat_reads.tsv")
    summary_path = os.path.join(outdir, f"{args.sample}_scan_summary.json")
    cache_stamp = os.path.join(outdir, f".{args.sample}.scan_stamp.json")
    cache_tsv = os.path.join(outdir, f".{args.sample}.alphasat_reads.tsv.gz")

    fp = fingerprint(args, k)
    if not args.force_rerun:
        stamp = load_cache(cache_stamp, cache_tsv)
        if stamp and stamp.get("fingerprint") == fp:
            with gzip.open(cache_tsv, "rb") as src, open(tsv_path, "wb") as dst:
                shutil.copyfileobj(src, dst)
            with open(summary_path, "w") as fh:
                json.dump(stamp["summary"], fh, indent=1)
            logger.info(f"cache hit ({stamp['fingerprint'][:8]}), replaying "
                        f"{stamp['summary']['rows_written']} rows")
            return
    logger.info(f"scanning {args.bam} (panel k={k}, floor={args.floor})")

    t0 = time.time()
    n_reads = n_bases = n_rows = 0
    n_known_seen = n_known_hit = 0
    densities = []
    with open(tsv_path, "w") as fh:
        fh.write("read_name\tlength\talphasat_density\tn_m6a\tm6a_per_kb"
                 "\tn_mC\tn_CG\tmcpg_frac\tknown_aligned\n")
        bam = pysam.AlignmentFile(args.bam, "rb", check_sq=False)
        for r in bam:
            seq = r.query_sequence
            if not seq:
                continue
            L = len(seq)
            n_reads += 1
            n_bases += L
            h = hasher(seq.upper().encode())
            if len(h):
                idx = np.searchsorted(panel, h)   # panel 已排序;勿用 isin(每调用重排)
                idx[idx == len(panel)] = 0
                dens = float((panel[idx] == h).mean())
            else:
                dens = 0.0
            densities.append(dens)
            is_known = r.query_name in known
            if is_known:
                n_known_seen += 1
                if dens >= args.floor:
                    n_known_hit += 1
            if dens >= args.floor:
                n_m6a = n_mc = 0
                try:
                    mb = r.modified_bases or {}
                    for kk, v in mb.items():
                        if kk[2] == "a":
                            n_m6a += len(v)
                        elif kk[2] == "m":
                            n_mc += len(v)
                except Exception:
                    pass
                n_cg = seq.upper().count("CG")
                fh.write(f"{r.query_name}\t{L}\t{dens:.5f}\t{n_m6a}\t"
                         f"{n_m6a / L * 1000:.2f}\t{n_mc}\t{n_cg}\t"
                         f"{(n_mc / n_cg if n_cg else 0):.3f}\t"
                         f"{1 if is_known else 0}\n")
                n_rows += 1
            if n_reads % 500000 == 0:
                el = time.time() - t0
                logger.info(f"[{args.sample}] {n_reads} reads, {n_rows} rows, "
                            f"{el / 60:.1f} min")
        bam.close()

    d = np.array(densities)
    summary = {
        "sample": args.sample, "bam": args.bam, "k": k,
        "floor": args.floor,
        "total_reads": n_reads, "total_bases": n_bases,
        "rows_written": n_rows,
        "density_percentiles": {p: float(np.percentile(d, p))
                                for p in (50, 90, 99, 99.9)},
        "density_hist_0_1_21bins": np.histogram(d, bins=21,
                                                range=(0, 1))[0].tolist(),
        "known_aligned_reads": len(known), "known_seen": n_known_seen,
        "known_captured_at_floor": n_known_hit,
        "runtime_min": round((time.time() - t0) / 60, 1),
    }
    with open(summary_path, "w") as fh:
        json.dump(summary, fh, indent=1)
    tmp_gz = cache_tsv + ".tmp"
    with open(tsv_path, "rb") as src, gzip.open(tmp_gz, "wb") as dst:
        shutil.copyfileobj(src, dst)
    os.replace(tmp_gz, cache_tsv)
    tmp_stamp = cache_stamp + ".tmp"
    with open(tmp_stamp, "w") as fh:
        json.dump({"fingerprint": fp, "summary": summary}, fh)
    os.replace(tmp_stamp, cache_stamp)
    logger.info(json.dumps(summary))


if __name__ == "__main__":
    main()
