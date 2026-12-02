# fiberseq/replication — 新复制染色质可及性成熟动力学子模块

C 形态子模块(群组规则 `fiberseq_replication_run` +
`fiberseq_replication_result`,epi_drift 同形态)。实现 Ostrowski
et al., Cell 2025(RASAM)的统计层:BrdU(+) 分子相对未标记分子的
可及性倍数变化、足迹尺寸分布、fiber 类型富集(fiber_typing 引擎,
Leiden 0.4 + Storey q 5% FDR)、TF motif 窗口的置换检验与
motif 中心可及性剖面。

**边界声明**:论文的 BrdU 判定(500bp tile CNN,tile 分 >0.85 且
全分子 >30% 碱基超阈)在本模块之外——CNN 需 PacBio IPD 动力学训练
数据,本模块从「已判定的读名清单」开始;接入流程时应由上游产出
`SAMPLE=BrdU(+)_读名清单`。当前未接入 Fiberseq.smk。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `inputs.replication.msp` | {sample: MSP BED12 路径} 字典 |
| `inputs.replication.nuc` | {sample: 核小体 BED12 路径} 字典 |
| `inputs.replication.labeled` | {sample: BrdU(+) 读名清单路径} 字典(可缺省,缺省样本全为未标记参照) |
| `Params.fiberseq_replication.motifs_bed` | 可选,TF motif BED(col4=类) |

每样本内部做 BrdU(+) vs 未标记对照(与论文一致:脉冲样本自身
即含两群分子)。

### 1.2 输出

```
{outdir}/accessibility_foldchange.tsv  # 样本级倍数变化
{outdir}/footprint_sizes.tsv           # 标记/未标记足迹尺寸 median±MAD
{outdir}/type_enrichment.tsv           # fiber 类型 Fisher+Storey q
{outdir}/tf_windows.tsv                # motif 中心 150bp 倍数+置换 p
{outdir}/tf_profile.tsv                # motif ±750bp 每 10bp 平均可及性
{outdir}/replicating.<fmt>             # 倍数条形+motif 剖面图
logdir/replication_run.log
```

### 1.3 参数(`Params.fiberseq_replication.fiberseq_replication_run.*`)

| 参数 | CLI | 默认 | 论文值 |
|---|---|---|---|
| `n_draws` | `--n-draws` | 100 | 未标记等量抽样次数(n=100) |
| `motif_flank` | `--motif-flank` | 750 | motif 两侧要求覆盖 ≥750bp |
| `tf_window` | `--tf-window` | 150 | 中心窗口(论文 150bp) |
| `n_perm` | `--n-perm` | 1000 | 单侧置换检验次数(论文 1000/重复) |
| `motif_min_reads` | `--motif-min-reads` | 10 | 每组最少读数 |
| `typing_window`/`typing_max_lag`/`typing_min_nuc` | `--typing-*` | 1000/300/6 | 分型窗口(前 1kb) |
| `typing_resolution` | `--typing-resolution` | 0.4 | Leiden(论文 0.4) |
| `max_unlabeled` | `--max-unlabeled` | 10000 | 分型未标记抽样上限 |
| `min_typed` | `--min-typed` | 200 | 分型最少分子数 |
| `profile_step` | `--profile-step` | 10 | 剖面步长(bp) |
| `seed`/`formats`/`dpi` | `--seed/-f/--dpi` | 42/[png]/300 | |

直接调用示例:

```bash
python modules/fiberseq/replication/bin/replicating.py \
  -s 10min=common/4_elements/10min/10min.msp.bed.gz \
  -n 10min=common/4_elements/10min/10min.nuc.bed.gz \
  -b 10min=brdu_plus_10min.txt -M ctcf_motifs.bed -o out/
```

## 2. 结果解读(怎么读)

- **foldchange**:BrdU(+) 平均可及性 / 未标记(等量随机抽样均值,
  ±sd 为 n_draws 抽样波动)。10min 时点 ≫1(新复制超可及),随标记
  时点延长回落到 ≈1(成熟),即论文 Fig.2 的盒形图走势。
- **footprint_sizes**:labeled median < unlabeled = 欠缠绕/更小的
  保护段(论文 10min K562 115 vs 135bp);mwu_p_less 为单侧
  Mann–Whitney(labeled 更小)。
- **type_enrichment**:OR>1 且 q<0.05 的类型 = 标记分子中富集的
  fiber 类型(论文:10min 时 66–69% 已为规则排列 → 规则类富集)。
- **tf_windows**:ratio>1 且 perm_p 小 = 该 TF 结合位点复制后可及
  性升高(论文 CTCF 例);**tf_profile**:labeled/unlabeled 两条剖
  线的分离宽度即 motif 中心缺口深度(CTCF-AID 后应消失)。

## 3. 算法原理(怎么算)

1. **每纤维可及性** = MSP 覆盖碱基 / 纤维跨度(论文为 NN-HMM 逐
   碱基可及性均值,MSP 覆盖比为通道等价量)。
2. **倍数变化**:mean(acc|labeled) / mean(等量抽样 unlabeled),
   重复 `n_draws` 次取均值±sd(论文 n=100)。
3. **足迹尺寸**:保护区间(跨度−MSP)长度 20–400bp,median±MAD;
   单侧 MWU(labeled<unlabeled)。
4. **类型富集**:labeled + 等量随机 unlabeled 的 ACF(fiber_typing
   引擎,前 1kb)合并聚类(Leiden 0.4),≤10% 小簇剔除;类型 2×2
   Fisher → Storey q(π0=λ0.5 估计,论文 FDR 5%)。
5. **motif 窗口**:读覆盖 [mid−750, mid+750] 才纳入;中心 150bp
   可及性均值;labeled/unlabeled 比值;标签置换 n_perm 次,单侧
   p = (≥观测比值次数+1)/(n+1)。
6. **剖面**:labeled/unlabeled 分别在 [−750, +750] 按
   `profile_step` 求平均可及性。

与论文的偏差:BrdU CNN 判定前置到上游(输入为读名清单);可及性
以 MSP 覆盖比替代 HMM 逐碱基值;CAF-1/CTCF 扰动比较通过多样本
(条件=样本)组织,不在引擎内做差分。

## 4. 参考文献

1. Ostrowski MS, Yang MG, McNally CP, et al. The single-molecule
   accessibility landscape of newly replicated mammalian chromatin.
   Cell 188:237–252, 2025. DOI: 10.1016/j.cell.2024.10.039
   (代码 github.com/RamaniLab/RASAM;数据 GEO GSE245558)
2. 家族分型引擎:`modules/fiberseq/bin/fiber_typing.py`(本文
   亦为其依赖)
