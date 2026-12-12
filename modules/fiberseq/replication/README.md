# fiberseq/replication — 新复制染色质可及性成熟动力学子模块

C 形态子模块(群组规则 `replication_run` +
`replication_result`,epi_drift 同形态)。实现 Ostrowski
et al., Cell 2025(RASAM)的统计层:BrdU(+) 分子相对未标记分子的
可及性倍数变化、足迹尺寸分布、fiber 类型富集(fiber_typing 引擎,
Leiden 0.4 + Storey q 5% FDR)、TF motif 窗口的置换检验与
motif 中心可及性剖面。

**边界声明**:论文的 BrdU 判定(500bp tile CNN,tile 分 >0.85 且
全分子 >30% 碱基超阈)在本模块之外——CNN 需 PacBio IPD 动力学训练
数据,本模块从「已判定的读名清单」开始;接入流程时应由上游产出
`SAMPLE=BrdU(+)_读名清单`。已接入 Fiberseq.smk(群组规则
`Fiberseq_replication_run`):msp/nuc 由 `common/4_elements` 派生,
读名清单经 `Params.replication.labeled`(sample → 路径)配置,留空时
node.py 告警跳过本分析且不注册输出文件,Fiberseq.smk 同时不注册本
模块规则(显式点名 `Fiberseq_replication_run` 会被拒)。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `inputs.replication.msp` | {sample: MSP BED12 路径} 字典 |
| `inputs.replication.nuc` | {sample: 核小体 BED12 路径} 字典 |
| `inputs.replication.labeled` | {sample: BrdU(+) 读名清单路径} 字典(流程层必填:留空时 node.py 不注册输出、Fiberseq.smk 不注册规则) |
| `Params.fiberseq_replication.motifs_bed` | 可选,TF motif BED(col4=类) |
| `Params.fiberseq_replication.groups` | 可选 {group: [samples]} 字典,图形标注用分组名(组内单样本直接用组名,多样本为 组名:样本名);TSV 的 sample 列仍保留样本 ID |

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
logdir/replication/replication_run.log
```

### 1.3 参数(`Params.fiberseq_replication.replication_run.*`)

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
  -b 10min=brdu_plus_10min.txt -M ctcf_motifs.bed -o out/ \
  --groups youth=sA --groups aged=sB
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

### 3.1 逐量推导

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

### 3.2 生物学意义

DNA 复制把核小体与转录因子从模板上剥离,子代分子拿到的是缺少蛋白
的裸 DNA 与随机回收的亲本组蛋白——染色质组织信息在复制叉后被清空,
需要重建。论文用 RASAM 在同一条分子上非破坏性共读复制状态与蛋白-DNA
占用,发现新复制染色质几乎全基因组处于单分子"超可及"状态(部分解
包核小体与亚核小体颗粒所致),数小时才回落到稳定态;群体平均测序把
新复制与未复制分子混在一起,看不到这个过渡态,只有逐分子读出加复制
状态标注才定位得到它。

成熟不是被动等待,而是被主动过程按层次重置(Ostrowski et al., Cell
2025):组蛋白伴侣 CAF-1 向分子缺口填入核小体、生成紧邻双核小体,把
可及性压回去;活跃转录起始位点的核小体空缺区在复制后 10min 内即恢复;
已结合的 CTCF 位点方向相反——新生核小体与 CTCF 竞争同一批调控序列,
复制后 1h 内 CTCF 占据率与 motif 可及性低于稳定态,急性降解 CTCF 后
该处恢复超可及,即序列特异因子本身在指令新生纤维的结构。重置由组
蛋白伴侣、染色质重塑、转录等活动按成熟时间分层执行,某层出错对应
隐匿因子结合与异染色质侵蚀;也正因为染色质必须被主动重置,这段过
渡组织本身就是表观重编程可介入的底物。本模块的四个量沿这条线选取:
可及性倍数看超可及的幅度与消退,足迹尺寸看核小体缠绕的恢复,fiber
类型看排列由杂乱到规则的组织进程,motif 窗口看调控因子与核小体竞争
的胜负(判读见 §2);按 BrdU 标记时点排开即得成熟动力学,CAF-1/CTCF
等扰动经条件=样本的多样本比较接入(见"与论文的偏差"),即可判定
哪一环节承担哪段重置。

## 4. 参考文献

1. Ostrowski MS, Yang MG, McNally CP, et al. The single-molecule
   accessibility landscape of newly replicated mammalian chromatin.
   Cell 188:237–252, 2025. DOI: 10.1016/j.cell.2024.10.039
   (代码 github.com/RamaniLab/RASAM;数据 GEO GSE245558)
2. 家族分型引擎:`modules/fiberseq/bin/fiber_typing.py`(本文
   亦为其依赖)
