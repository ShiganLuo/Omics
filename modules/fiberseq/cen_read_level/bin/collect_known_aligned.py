#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""收集比对到 alphaSat 阵列窗的 read 名(筛查灵敏度对照 + 流失量化)。

对齐 BAM 在 sat_arrays.bed 的 alphaSat 阵列区间上 fetch,输出 read 名清单
与计数;与无比对扫描的阳性集合对照,即可量化"多少着丝粒分子从未比对上"。
"""
import argparse
import os
import sys

import pysam

_FAMILY_BIN = os.path.abspath(os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin"))
sys.path.append(_FAMILY_BIN)
from _fiberlib import setup_logger  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sat-bed", required=True,
                    help="4 列 BED,第 4 列为 alphaSat 的阵列区间")
    ap.add_argument("-l", "--log", default=None)
    args = ap.parse_args()

    logger = setup_logger("cen_read_level_known_aligned", log_file=args.log)
    arrays = []
    with open(args.sat_bed) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4 and f[3] == "alphaSat":
                arrays.append((f[0], int(f[1]), int(f[2])))
    names = set()
    bam = pysam.AlignmentFile(args.bam, "rb")
    for acc, s, e in arrays:
        try:
            for r in bam.fetch(acc, s, e):
                if not (r.is_secondary or r.is_supplementary):
                    names.add(r.query_name)
        except ValueError:
            continue
    bam.close()
    os.makedirs(args.outdir, exist_ok=True)
    with open(os.path.join(args.outdir,
                           f"{args.sample}_known_aligned_names.txt"), "w") as fh:
        fh.write("\n".join(sorted(names)) + "\n")
    logger.info(f"[{args.sample}] {len(names)} reads overlap alphaSat arrays "
                f"(aligned BAM)")


if __name__ == "__main__":
    main()
