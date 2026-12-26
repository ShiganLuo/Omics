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


class FastaIndex:
    """Minimal indexed FASTA reader (uses the .fai next to the FASTA)."""

    def __init__(self, path):
        self.path = path
        self.index = {}
        with open(path + ".fai") as fh:
            for line in fh:
                if not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                self.index[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
        self._fh = open(path, "rb")

    def contigs(self):
        return set(self.index)

    def fetch(self, contig, start, end):
        length, offset, lb, lw = self.index[contig]
        start = max(0, min(start, length))
        end = max(start, min(end, length))
        b0 = offset + (start // lb) * lw + start % lb
        b1 = offset + ((end - 1) // lb + 1) * lw if end > start else b0
        self._fh.seek(b0)
        raw = self._fh.read(b1 - b0)
        seq = raw.replace(b"\n", b"").replace(b"\r", b"")
        return seq[: end - start].decode("ascii", errors="replace")

    def close(self):
        self._fh.close()


def read_rm_monomers(rm_out, family_patterns=("ALR",)):
    """RM .out 中 repName 命中任一 family 子串的区间(query 坐标,0-based 半开)。

    默认 `ALR`(灵长类 alphaSat);其他物种按卫星家族名传子串,如小鼠
    minor satellite 用 `--family-pattern minor`。
    """
    pats = [p.lower() for p in family_patterns]
    spans = []
    with open(rm_out) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 11:
                continue
            name = f[9].lower()
            if not any(pat in name for pat in pats):
                continue
            spans.append((f[4], int(f[5]) - 1, int(f[6])))
    return spans


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rm-out", required=True,
                    help="RepeatMasker .out(基因组级;逐条真单体)")
    ap.add_argument("--ref-fa", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--k", type=int, default=17)
    ap.add_argument("--family-pattern", action="append", default=None,
                    help="repName 子串(大小写不敏感,可重复);默认 ALR(灵长类 "
                         "alphaSat),小鼠 minor satellite 传 minor")
    ap.add_argument("--panel-name", default="panel_alphasat",
                    help="输出文件名前缀(默认 panel_alphasat)")
    ap.add_argument("--val-locs", default=None,
                    help='唯一序列对照窗 JSON,如 [["chr", pos, len], ...];'
                         "缺省为 Mmul_T2T 五条常染色体的已验窗口(其他基因组须显式传)")
    ap.add_argument("--min-heldout-median", type=float, default=0.10,
                    help="验收下限:留出真单体面板密度中位数")
    ap.add_argument("--max-unique", type=float, default=0.005,
                    help="验收上限:唯一序列对照窗面板密度")
    ap.add_argument("--max-random", type=float, default=0.005,
                    help="验收上限:随机序列面板密度")
    args = ap.parse_args()
    k = args.k
    family_patterns = list(args.family_pattern or ["ALR"])
    val_locs = json.loads(args.val_locs) if args.val_locs else DEFAULT_VAL_LOCS
    fa_fai_contigs = set()
    with open(args.ref_fa + ".fai") as fh:
        for line in fh:
            if line.strip():
                fa_fai_contigs.add(line.split("\t")[0])
    bad_val = [v[0] for v in val_locs if v[0] not in fa_fai_contigs]
    if bad_val:
        raise SystemExit(
            f"--val-locs contigs not in reference fai: {bad_val[:5]}; pass an "
            f"explicit --val-locs for this genome (Mmul_T2T defaults only "
            f"apply to that assembly)")
    os.makedirs(args.outdir, exist_ok=True)
    hasher = make_hasher(k)

    spans = read_rm_monomers(args.rm_out, family_patterns)
    print(f"RM monomers ({family_patterns}): {len(spans)}")
    if not spans:
        raise SystemExit(
            f"no RepeatMasker rows matched --family-pattern {family_patterns} "
            f"in {args.rm_out}")
    fa = FastaIndex(args.ref_fa)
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

    out = f"{args.outdir}/{args.panel_name}_k{k}.npz"
    np.savez(out, panel=panel, k=k, n_monomers=len(train))
    val.update({"k": k, "panel_size": int(len(panel)),
                "n_train": len(train), "n_heldout": len(held),
                "family_patterns": family_patterns,
                "thresholds": {"min_heldout_median": args.min_heldout_median,
                               "max_unique": args.max_unique,
                               "max_random": args.max_random}})
    val_name = ("panel_validation.json" if args.panel_name == "panel_alphasat"
                else f"{args.panel_name}_validation.json")
    with open(f"{args.outdir}/{val_name}", "w") as fh:
        json.dump(val, fh, indent=1)
    print(json.dumps(val, indent=1))
    if val["heldout_monomer_median"] < args.min_heldout_median:
        print(f"FAIL: 留出真单体密度 {val['heldout_monomer_median']:.3f} < "
              f"{args.min_heldout_median}(单体 divergence 过大),考虑降 k",
              file=sys.stderr)
        sys.exit(1)
    if (val["unique_genome_max"] > args.max_unique
            or val["random_max"] > args.max_random):
        print(f"FAIL: 唯一序列({val['unique_genome_max']:.4f} p/ "
              f"{args.max_unique})或随机背景({val['random_max']:.4f} p/ "
              f"{args.max_random})过高,面板污染", file=sys.stderr)
        sys.exit(1)
    print(f"PASS -> {out}")


if __name__ == "__main__":
    main()
