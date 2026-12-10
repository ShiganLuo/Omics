#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""构建 alphaSat k-mer 哈希面板 v2(无比对 read 级着丝粒分子筛查用)。

v1 失败教训(保留作记录):按 gap 合并的"阵列"区间切 171bp 窗会混入非 alphaSat
岛屿 → 面板被通用基因组 k-mer 污染(唯一序列密度 0.032,与真 alphaSat 倒挂);
且单体间 divergence 使 k=17 精确匹配率过低。v2 改为:
  单体来源 = RepeatMasker .out 的 ALR/Alpha 家族命中区间(逐条真单体),
  全部命中参与建面板,10% 留出做灵敏度验收;
  验收门槛:留出真单体密度中位数 ≥ 0.10,唯一序列/随机 ≤ 0.005,不达标报错退出。

输出:<outdir>/panel_alphasat_k<NN>.npz(panel sorted uint64 + 元信息)+
<outdir>/panel_validation.json(验收指标)。

基因组级参考产物,建一次、随基因组注释变更才重建(见模块 README"面板来源
与重建");验收指标即 panel_validation.json。
"""
import argparse
import json
import os
import sys

import numpy as np
import pysam

# 默认唯一序列对照窗(Mmul_T2T 五条常染色体的已验窗口);其他基因组请显式传
DEFAULT_VAL_LOCS = [["NC_133406.1", 1_000_000, 15000],
                    ["NC_133407.1", 2_000_000, 15000],
                    ["NC_133412.1", 3_000_000, 15000],
                    ["NC_133419.1", 5_000_000, 15000],
                    ["NC_133424.1", 4_000_000, 15000]]

_CODE = np.full(256, -1, dtype=np.int64)
for _b, _v in zip(b"ACGT", range(4)):
    _CODE[_b] = _v


def make_hasher(k):
    """切片滚动哈希(无大矩阵拷贝);hash 值与窗口矩阵乘法实现严格一致:
    fwd = Σ w[j]·4^(k-1-j);rc = 3Σ4^j − Σ w[j]·4^j;canonical = min(fwd, rc)。"""
    w = (4 ** np.arange(k - 1, -1, -1)).astype(np.int64)   # 高位在前
    w_r = (4 ** np.arange(k)).astype(np.int64)             # 低位在前
    rc_const = 3 * int(w.sum())

    def canon_hashes(seq: str) -> np.ndarray:
        a = _CODE[np.frombuffer(seq.upper().encode(), np.uint8)]
        n = len(a) - k + 1
        if n <= 0:
            return np.empty(0, dtype=np.int64)
        fwd = np.zeros(n, dtype=np.int64)
        rev = np.zeros(n, dtype=np.int64)
        bad = np.zeros(n, dtype=bool)
        atc = np.zeros(n, dtype=np.int64)
        pairs = np.zeros(n, dtype=np.int64)
        at_lim = k - k // 4          # AT ≥ 75% 视为低复杂度
        for j in range(k):
            sl = a[j:j + n]
            bad |= sl < 0
            sj = np.where(sl >= 0, sl, 0)
            fwd += sj * w[j]
            rev += sj * w_r[j]
            atc += ((sl == 0) | (sl == 3))
            if j + 1 < k:
                pairs += (a[j:j + n] == a[j + 1:j + 1 + n])
        # 低复杂度过滤:AT 富集或同聚物 ≥6(相邻相等对 ≥5)
        bad |= (atc >= at_lim) | (pairs >= 5)
        return np.minimum(fwd, rc_const - rev)[~bad]

    return canon_hashes


def dens_fast(hasher, panel, seq):
    h = hasher(seq)
    if not len(h):
        return 0.0
    idx = np.searchsorted(panel, h)
    idx[idx == len(panel)] = 0
    return float((panel[idx] == h).mean())


def read_rm_monomers(rm_out):
    """RM .out 的 ALR/Alpha 命中区间(query 坐标,转 0-based 半开)。"""
    spans = []
    with open(rm_out) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 11 or "ALR" not in f[9]:
                continue
            spans.append((f[4], int(f[5]) - 1, int(f[6])))
    return spans


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rm-out", required=True,
                    help="RepeatMasker .out(基因组级;ALR/Alpha 逐条真单体)")
    ap.add_argument("--ref-fa", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--k", type=int, default=17)
    ap.add_argument("--val-locs", default=None,
                    help='唯一序列对照窗 JSON,如 [["chr", pos, len], ...];'
                         "缺省为 Mmul_T2T 五条常染色体的已验窗口")
    args = ap.parse_args()
    k = args.k
    val_locs = json.loads(args.val_locs) if args.val_locs else DEFAULT_VAL_LOCS
    os.makedirs(args.outdir, exist_ok=True)
    hasher = make_hasher(k)

    spans = read_rm_monomers(args.rm_out)
    print(f"RM ALR monomers: {len(spans)}")
    fa = pysam.FastaFile(args.ref_fa)
    held = spans[::10]                       # 10% 留出
    train = [s for i, s in enumerate(spans) if i % 10]
    train_h = []
    for acc, s, e in train:
        seq = fa.fetch(acc, s, e)
        if len(seq) >= k:
            train_h.append(hasher(seq))
    panel = np.unique(np.concatenate(train_h))

    val = {}
    held_d = [dens_fast(hasher, panel, fa.fetch(a, s, e))
              for a, s, e in held[:300]]
    val["heldout_monomer_median"] = float(np.median(held_d))
    val["heldout_monomer_q25"] = float(np.percentile(held_d, 25))
    uniq_d = [dens_fast(hasher, panel, fa.fetch(acc, pos, pos + ln))
              for acc, pos, ln in val_locs]
    val["unique_genome_max"] = float(max(uniq_d))
    rng = np.random.default_rng(0)
    val["random_max"] = float(max(
        dens_fast(hasher, panel, "".join(rng.choice(list("ACGT"), 15000)))
        for _ in range(3)))
    fa.close()

    out = f"{args.outdir}/panel_alphasat_k{k}.npz"
    np.savez(out, panel=panel, k=k, n_monomers=len(train))
    val.update({"k": k, "panel_size": int(len(panel)),
                "n_train": len(train), "n_heldout": len(held)})
    with open(f"{args.outdir}/panel_validation.json", "w") as fh:
        json.dump(val, fh, indent=1)
    print(json.dumps(val, indent=1))
    if val["heldout_monomer_median"] < 0.10:
        print("FAIL: 留出真单体密度过低(单体 divergence 过大),考虑降 k",
              file=sys.stderr)
        sys.exit(1)
    if val["unique_genome_max"] > 0.005 or val["random_max"] > 0.005:
        print("FAIL: 唯一序列/随机背景过高,面板污染", file=sys.stderr)
        sys.exit(1)
    print(f"PASS -> {out}")


if __name__ == "__main__":
    main()
