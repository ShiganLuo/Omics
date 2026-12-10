# fiberseq/coactuation — 同纤维共激活(co-actuation)分析子模块

C 形态子模块(单规则 `fiberseq_coactuation_run` + result 锚点):对 FIRE
peak 区域对做"同一 DNA 分子上共同激活"检验(Fisher 精确检验 + 实测 vs
独立期望)。共享父目录环境 `../fiberseq.yaml`,引擎脚本
`modules/fiberseq/bin/coactuation.py`(经 `ROOT_DIR` 引用)。

## 1. 模块输入输出与参数

### 1.1 输入

元素文件约定见父目录 `modules/fiberseq/README.md`(indir = `common/4_elements`):

| 输入 | 说明 |
|---|---|
| `{indir}/{sample_id}/{sample_id}.fire_peaks.bed` | 候选区域/FIRE peak BED |
| `{indir}/{sample_id}/{sample_id}.fire.bed.gz` | 逐纤维 FIRE 元件 BED(`ft fire --extract`) |
| `{indir}/{sample_id}/{sample_id}.msp.bed.gz` | 逐纤维 MSP BED12 |
| `{indir}/{sample_id}/{sample_id}.nuc.bed.gz` | 逐纤维核小体 BED12 |

### 1.2 输出

```
{outdir}/{sample_id}/{sample_id}.coactuation.tsv          # 区域对明细表
{outdir}/{sample_id}/{sample_id}.coactuation_summary.tsv  # 汇总(3 个指标)
{outdir}/{sample_id}/fiberseq_coactuation_run_{sample_id}.sh  # 回执(无时间戳,覆盖式)
logdir/{sample_id}/fiberseq_coactuation_run.log           # 运行日志
```

明细表列:`chrom site1 name1 site2 name2 n_covering_fibers n_fire_site1
n_fire_site2 n_both n_site1_only n_site2_only n_neither actual_frac
expected_frac diff p_value q_value significant`。

汇总表(`metric / value` 两列):

| 指标 | 含义 |
|---|---|
| `pairs_tested` | 通过 min_fibers 进入检验的区域对数(≠候选对总数) |
| `significant_pairs` | `q_value < alpha` 的区域对数 |
| `mean_actual_minus_expected` | 全部受检对的 diff 均值(整体偏离独立期望的方向) |

注:若无任何区域对通过 min_fibers,脚本记 error 并以退出码 1 结束,
不产生输出文件(该样本无可检验对,而非流程崩溃)。

### 1.3 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `Params.fiberseq_coactuation.max_distance` | `-d` | 50000 | 区域对最大间隔(gap,bp) |
| `Params.fiberseq_coactuation.min_fibers` | `-i` | 10 | 区域对最少共同覆盖纤维数 |
| `Params.fiberseq_coactuation.max_pairs` | `-m` | 200000 | 受检区域对上限 |
| `Params.fiberseq_coactuation.alpha` | `-a` | 0.05 | FDR 显著性阈值 |
| `samples` | — | [] | 样本列表(result 锚点 expand) |
| `indir` / `outdir` / `logdir` | — | `common/4_elements` / `fiberseq_analysis/coactuation` / `log` | 目录基路径 |
| `ROOT_DIR` | — | `.` | 仓库根(拼 bin/ 脚本路径) |

直接调用示例(引擎脚本,模块外独立可用):

```bash
python modules/fiberseq/bin/coactuation.py \
  -p sample.fire_peaks.bed -f sample.fire.bed.gz -s sample.msp.bed.gz -u sample.nuc.bed.gz \
  -o out/ --sample s1 -d 50000 -i 10 -m 200000 -a 0.05
```

## 2. 算法原理与生物学意义

### 2.1 统计口径(与 bin/coactuation.py 逐项对齐)

对同染色体、间隔 ≤ `max_distance` 的每对 peak:

1. **配对与间隔**:按 BED 文件顺序两两配对(i < j);间隔定义为
   `gap = max(site2.start − site1.end, site1.start − site2.end, 0)`,
   即两区域边缘距离(非中心距)。候选对按枚举顺序累计到 `max_pairs`
   即截断——peak 多时先枚举到的区域优先,受检集合有顺序偏倚。
2. **覆盖定义**:纤维覆盖某区域 = 其 msp 或 nuc 元件与该区域重叠
   (`msp ∪ nuc`,逐纤维按 name 去重);FIRE 元件本身不计入覆盖。
   两区域都被同一纤维覆盖的集合记 `both_cov`,`|both_cov| < min_fibers`
   的对直接跳过(不进检验、不计 p 值)。
3. **2×2 表**:在 `both_cov` 内,f1 = 区域 1 带 FIRE 的纤维集、
   f2 = 区域 2 带 FIRE 的纤维集,`b = |f1 ∩ f2|`,构造
   `[[b, a1_only], [a2_only, n]]`(a1_only/a2_only = 单侧有,
   n = 两处皆无),做单侧(scipy `fisher_exact`, `alternative="greater"`)
   Fisher 精确检验。
4. **实测 vs 独立期望**:

       actual   = |f1 ∩ f2| / |both_cov|
       expected = (|f1| / |both_cov|) · (|f2| / |both_cov|)
       diff     = actual − expected

   expected 是"两区域激活状态在覆盖纤维上相互独立"零假设下的共激活率。
5. **多重检验**:p 值经 BH-FDR(仅对通过 min_fibers 的受检对)得 q 值,
   `q < alpha` 记 significant。

### 2.2 生物学意义

Fiber-seq 用 m6A 甲基化足迹在同一条 DNA 分子上同时读出核小体、MSP
与 FIRE(无足迹的活跃调控元件区间),因此每个 FIRE peak 在哪些物理
分子上被"点亮"是直接可观察的。若两个调控元件在同一 DNA 分子上共同
激活的频率显著高于独立期望(diff > 0 且显著),提示二者可能受同一
调控机制协调——即顺式(cis)调控协同:染色质域共开放、调控元件
成簇联动(增强子-启动子、增强子-增强子等)。这是单细胞 ATAC 共可及
性分析(如 Cicero 类方法)的单分子版本,且不依赖细胞分群,可区分
同一细胞内两条等位基因/同源染色体的独立状态,指向 cis 而非 trans
效应。

### 2.3 适用条件与局限

- **距离偏倚**:能同时覆盖两区域的纤维须 ≥ 区域间隔长度,近端对
  覆盖纤维多、功效高,远端对易被 min_fibers 滤掉。显著对的间隔分布
  受 fiber 长度分布制约,跨对比较须考虑该偏倚。
- **检验间不独立**:同一纤维参与多个区域对,BH-FDR 的 FDR 控制偏
  乐观。结论措辞用"候选协同对 / 协调共激活的证据",不作确证性表述。
- **共现 ≠ 因果**:显著对只说明两元件状态在单分子上联动,不能指认
  调控方向(谁调控谁),也不能区分直接互作与共同上游因子。
- **max_pairs 截断**:候选对超上限时受检集合依赖 BED 枚举顺序,
  复现比较须固定输入顺序与 max_pairs。
- **功效下限**:min_fibers=10 时 2×2 表格小,Fisher 精确但功效低,
  仅大效应(diff 大)可检出;不显著 ≠ 相互独立。

## 3. 参考文献

1. fiberseq 家族方法来源(含 co-actuation 独立性期望比较的方法出处):
   见 `modules/fiberseq/README.md` Sources —
   https://doi.org/10.1016/j.crmeth.2024.100911 、
   https://doi.org/10.1101/gr.279095.124 、
   https://doi.org/10.1038/s41588-025-02324-w
2. FIRE analysis pipeline — https://github.com/fiberseq/FIRE
