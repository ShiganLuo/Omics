# fiberseq/coactuation — 同纤维共激活(co-actuation)分析子模块

C 形态子模块(单规则 `fiberseq_coactuation_run` + result 锚点):对 FIRE
元件单元对做"同一 DNA 分子上共同激活"检验。流水线:peak 合并为单元 →
逐纤维 fire/msp/nuc 流式构建 纤维×单元 矩阵 → 全量配对检验(独立性
Fisher + 纤维活性分层 CMH 双零模型)→ 点火集合结构分类 → unit 级热点
扫描(Simes)→ 显著对 MAPQ 核查(串联重复多重比对剔除)。共享父目录
环境 `../fiberseq.yaml`(numpy/pandas/scipy/pysam),引擎脚本
`modules/fiberseq/bin/coactuation.py`(经 `ROOT_DIR` 引用)。

## 1. 模块输入输出与参数

### 1.1 输入

元素文件约定见父目录 `modules/fiberseq/README.md`(indir = `common/4_elements`);
BAM 来自 pbmm2 比对(`bam_dir` + `bam_suffix` 拼接):

| 输入 | 说明 |
|---|---|
| `{indir}/{sample_id}/{sample_id}.fire_peaks.bed` | FIRE peak BED(表头 + chrom/peak_start/peak_end) |
| `{indir}/{sample_id}/{sample_id}.fire.bed.gz` | 逐纤维 FIRE 元件 BED(`ft fire --extract`) |
| `{indir}/{sample_id}/{sample_id}.msp.bed.gz` | 逐纤维 MSP BED12 |
| `{indir}/{sample_id}/{sample_id}.nuc.bed.gz` | 逐纤维核小体 BED12 |
| `{bam_dir}/{sample_id}/{sample_id}{bam_suffix}` | 排序比对 BAM(显著对 MAPQ 核查) |

### 1.2 输出

```
{outdir}/{sample_id}/{sample_id}.coactuation_pairs.tsv       # 受检对明细(双零模型 + 结构分类 + MAPQ)
{outdir}/{sample_id}/{sample_id}.coactuation_unit_scan.tsv   # unit 级 Simes 热点扫描
{outdir}/{sample_id}/{sample_id}.coactuation_hotspots.tsv    # 显著对单连接聚类(热点簇)
{outdir}/{sample_id}/{sample_id}.coactuation_summary.tsv     # 汇总指标
{outdir}/{sample_id}/{sample_id}.coverage.npz                # 纤维×单元覆盖矩阵(CSR,下游复用)
{outdir}/{sample_id}/{sample_id}.fire.npz                    # 纤维×单元点火矩阵(CSR)
{outdir}/{sample_id}/{sample_id}.units.bed                   # 合并单元坐标(unit<id> 命名)
{outdir}/{sample_id}/fiberseq_coactuation_run_{sample_id}.sh # 回执(无时间戳,覆盖式)
logdir/{sample_id}/fiberseq_coactuation_run.log              # 运行日志
```

跨组比较图(`fiberseq_coactuation_fig`,见 §2.4;依赖
`Params.fiberseq_coactuation.fiberseq_coactuation_fig.groups` 两组配置,
为空时由 meta 设计单对比自动派生、无法派生则跳过该图):

```
{outdir}/figures/fig1_coactuation_structure.{fmt}  # 组内共点火散点 + 显著对点火集合结构
{outdir}/figures/fig2_coactuation_map.{fmt}        # 全基因组共激活图(-log10 q_CMH)
{outdir}/figures/fig1c_nesting_counts.tsv          # 结构分类计数表(图上数字来源)
{outdir}/figures/README.md                         # 图件口径文档(随图自动生成)
{outdir}/figures/fiberseq_coactuation_fig.sh       # 回执(无时间戳,覆盖式)
logdir_combine/fiberseq_coactuation/fiberseq_coactuation_fig.log  # 运行日志
```

明细表列:`chrom unit1 start1 end1 unit2 start2 end2 n_covering n_fire_u1
n_fire_u2 n_both actual expected diff p_ind p_mh q_ind q_mh firing_pattern
mapq_median mapq_verdict`。`mapq_median`/`mapq_verdict` 仅对显著对填写
(非显著对为空)。

汇总表(`metric / value` 两列):

| 指标 | 含义 |
|---|---|
| `units` / `fibers` | 合并后单元数 / 参与矩阵的纤维数 |
| `pairs_tested` | 通过 min_fibers 进入检验的对数 |
| `sig_pairs_independence` | 独立性 Fisher 零模型下 q < alpha 的对数 |
| `sig_pairs_cmh` | CMH 零模型下 q < alpha 的对数(主口径) |
| `sig_pairs_cmh_mapq_pass` | 剔除 MAPQ 核查不过后可用的显著对数 |
| `sig_pairs_mapq_excluded` | MAPQ 核查剔除数(多重比对假象) |
| `sig_all_or_none` / `sig_nested` / `sig_partial` | 显著对点火集合结构分类计数 |
| `sig_units_simes` | unit 级 Simes q < alpha 的单元数 |
| `hotspot_clusters` | 显著对单连接聚类簇数 |
| `genome_background_mapq_median` | 全基因组随机窗口 MAPQ 中位数(核查基线,预期 ~60) |
| `mean_diff` | 全部受检对的 diff 均值 |

注:若无任何单元对通过 min_fibers,脚本记 error 并以退出码 1 结束,
不产生输出文件(该样本无可检验对,而非流程崩溃)。

### 1.3 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `Params.fiberseq_coactuation.fiberseq_coactuation_run.max_distance` | `-d` | 50000 | 单元对最大间隔(gap,bp) |
| `Params.fiberseq_coactuation.fiberseq_coactuation_run.min_fibers` | `-i` | 10 | 单元对最少共同覆盖纤维数 |
| `Params.fiberseq_coactuation.fiberseq_coactuation_run.alpha` | `-a` | 0.05 | FDR 显著性阈值 |
| `Params.fiberseq_coactuation.fiberseq_coactuation_run.merge_gap` | `-g` | 1000 | peak 间距 ≤ 此值合并为一个单元(bp) |
| `Params.fiberseq_coactuation.fiberseq_coactuation_run.mapq_min` | `-q` | 20 | 显著对跨单元 reads MAPQ 中位数低于此值剔除 |
| `Params.fiberseq_coactuation.fiberseq_coactuation_fig.groups` | `-g` | {} | 两组 `{label: [samples]}`(对照组在前);为空时 node.py 从 meta 单对比派生 |
| `Params.fiberseq_coactuation.fiberseq_coactuation_fig.formats` | `-f` | ["png"] | 图格式列表,可多值(png/pdf) |
| `Params.fiberseq_coactuation.fiberseq_coactuation_fig.alpha` | `-a` | 0.05 | 图上显著阈值(对 q_CMH) |
| `Params.fiberseq_coactuation.fiberseq_coactuation_fig.dpi` | `-d` | 300 | 图分辨率 |
| `Params.fiberseq_coactuation.fiberseq_coactuation_fig.max_scatter` | `-m` | 40000 | 散点背景抽样上限 |
| `Params.fiberseq_coactuation.fiberseq_coactuation_fig.seed` | `-s` | 0 | 背景抽样随机种子 |
| `Params.fiberseq_coactuation.fiberseq_coactuation_fig.gene_labels` | `-e` | null | 手动基因标注表 TSV(chrom/pos/label);设置后覆盖自动标注 |
| `Params.fiberseq_coactuation.fiberseq_coactuation_fig.label_flank` | `-F` | 10000 | 标注基因到热点簇 / 标注锚点到显著对的最大距离(bp) |
| `Params.fiberseq_coactuation.fiberseq_coactuation_fig.chrom_alias` | `-c` | null | 可选 contig 别名表 TSV(如 NC_133406.1→chr1) |
| `Params.fiberseq_coactuation.fiberseq_coactuation_fig.genome_label` | `-G` | "" | 图 2 x 轴括号内组装名(如 Mmul_T2T) |
| `samples` | — | [] | 样本列表(result 锚点 expand) |
| `indir` / `outdir` / `logdir` / `logdir_combine` | — | `common/4_elements` / `fiberseq_analysis/coactuation` / `log` / 同 logdir | 目录基路径(跨组图日志走 logdir_combine) |
| `bam_dir` / `bam_suffix` | — | pbmm2 输出目录 / `.fiberseq.fire.sorted.bam` | MAPQ 核查 BAM 路径 |
| `genome.fai_index` | — | — | 参考 fai(图 2 拼接坐标用;必填,仅图规则消费) |
| `genome.gtf` | `-t` | — | 参考 GTF(自动标注源;存在即启用自动标注,缺失则图上无标注) |
| `ROOT_DIR` | — | `.` | 仓库根(拼 bin/ 脚本路径) |

引擎自有开关(不进 config,直接调用时可调):`-w/--bg-windows`(背景
MAPQ 基线随机窗口数,默认 200)、`-m/--matrix-dir`(复用已建矩阵跳过流式
构建,重跑提速)、`-n/--dry-run`、`-l/--log`。

直接调用示例(引擎脚本,模块外独立可用):

```bash
python modules/fiberseq/bin/coactuation.py \
  -p s.fire_peaks.bed -f s.fire.bed.gz -s s.msp.bed.gz -u s.nuc.bed.gz \
  -b s.fiberseq.fire.sorted.bam -o out/ -S s1 -d 50000 -i 10 -a 0.05 -g 1000 -q 20

# 比较图(读取 coactuation 输出表,不重算统计):
python modules/fiberseq/bin/coactuation_fig.py \
  -b out/ -g '{"youth": ["s1"], "aged": ["s2"]}' \
  -r ref.fa.fai -o out/figures -f png -c chrom_alias.tsv -G Mmul_T2T
```

## 2. 算法原理与生物学意义

### 2.1 统计口径(与 bin/coactuation.py 逐项对齐)

1. **单元(unit)合并**:FIRE peak 按间距 ≤ `merge_gap` 合并为单元后再
   配对。相邻 peak 对是同一开放域被 peak caller 拆分,不是元件耦合——
   不合并时显著对列表被 <1 kb 相邻对淹没(实测旧口径 11 对显著里 8 对
   属此类)。
2. **覆盖/点火定义**:纤维覆盖某单元 = 其 msp 或 nuc 元件与单元区间重
   叠;纤维点火某单元 = 其 FIRE记录与单元区间重叠(FIRE 记录可长达数百
   bp、跨多单元时每个重叠单元都计点火)。`both_cov` = 同时覆盖两单元的
   纤维集,`|both_cov| < min_fibers` 的对跳过。
3. **配对枚举**:同染色体全部单元对、间隔 ≤ `max_distance` 全量枚举
   (窗口扫描),无数量上限。
4. **双零模型**:
   - `p_ind`(对照口径):`both_cov` 内 f1/f2 点火集合的 2×2 表单侧
     Fisher 精确检验(独立性零假设)。开放染色质中共点火率饱和
     (均值 ~0.93),该零模型几乎无功效。
   - `p_mh`(主口径):按"每纤维全局点火数"分 6 档
     (0 / 1–2 / 3–9 / 10–29 / 30–99 / ≥100)做 Cochran-Mantel-Haenszel
     有符号 z(单侧 greater),校正纤维活性混杂(活跃纤维对任意两单元
     都更常共点火)。假设分层内纤维可交换;检验离散、整体保守。
5. **效应量**:diff = 实测共点火比例 − 独立预期,与 q 并列报告——
   真实信号的典型形态是小 diff + 完美嵌套的点火模式。
6. **点火集合结构分类**(`firing_pattern`):all_or_none(两单元点火
   纤维集完全相同)/ nested(一个完全包含于另一个)/ partial(各有
   独占)。all_or_none + nested = 域级开关;partial = 各自开关仅统计
   相关。
7. **多重检验**:BH-FDR 分别作用于两零模型(`q_ind`/`q_mh`);unit 级
   热点 = 对该单元全部配对 p_mh 做 Simes 合并后 BH(正依赖下有效);
   热点簇 = 显著对(主口径)单连接聚类。
8. **MAPQ 核查**(显著对强制):取同时跨两单元区间的 reads(跳过
   unmapped/secondary/supplementary),MAPQ 中位数 < `mapq_min` 的对判
   exclude——串联重复(如 5S rDNA 阵列)与片段重复区的"共激活"信号可
   完全由 MAPQ≈1 的多重比对 reads 构成,比对落点在重复内部任意。被剔
   对保留 `mapq_verdict=exclude` 供审计,不入图不入结论。基线:
   `genome_background_mapq_median`(随机 20 kb 窗口,预期 ~60)。

### 2.2 生物学意义

Fiber-seq 用 m6A 甲基化足迹在同一条 DNA 分子上同时读出核小体、MSP
与 FIRE(无足迹的活跃调控元件区间),每个 FIRE 单元在哪些物理分子上
被"点亮"直接可观察。两单元在同分子上共同激活显著超出期望,提示顺式
(cis)调控协同。实测的可信显著对全部呈 all_or_none/nested 结构、间隔
1–10 kb——共激活的实质是 1–10 kb 开放域在单分子上的整体开关,而非
元件对偶联;这是单细胞 ATAC 共可及性(Cicero 类)分析的单分子版本,
不依赖细胞分群,可指向 cis 而非 trans 效应。

### 2.3 适用条件与局限

- **物理边界**:只有同时跨越两单元的分子可观察,> 纤维长度
  (~20–50 kb)的配对零功效;不得把单分子共激活当作长程调控证据。
- **距离偏倚**:近端对覆盖纤维多、功效高,远端对易被 min_fibers 滤掉;
  跨对比较须考虑该偏倚。
- **CMH 可交换性假设**:分层(全局点火数 6 档)内纤维可交换;层内残余
  异质性会残留混杂。检验离散(小样本 p 值格子化),整体保守;
  显著对须 diff 与 q 并列解读,小 diff + 嵌套模式是主信号形态。
- **检验间不独立**:同一纤维/单元参与多对,BH 的 FDR 控制偏乐观;
  结论措辞用"候选协同对 / 协调共激活的证据",不作确证性表述。
- **重复区**:MAPQ 核查剔除多重比对假象,但核查依赖 BAM 的 MAPQ 注释
  质量;新组装/新比对参数下建议复核 `mapq_verdict=exclude` 的对。
- **共现 ≠ 因果**:显著对只说明两单元状态在单分子上联动,不能指认
  调控方向或区分直接互作与共同上游因子。
- **功效下限**:min_fibers=10 时 2×2 表小,仅明显偏离可检出;
  不显著 ≠ 相互独立。

## 2.4 比较图口径(fig1/fig2)

图只呈现 MAPQ 核查通过的显著对(`q_mh < alpha` 且 `mapq_verdict != exclude`);
不显著与被剔对不入图不入结论,仅作背景对照展示(空心灰圈)。图旁自动生成
`README.md` 口径文档(含实际组别/计数/参数回显)。

- **fig1_coactuation_structure**:(a)(b) 每组散点,x = 独立性预期共点火
  比例(n_fire_u1 × n_fire_u2 / n_covering²),y = 实际共点火比例
  (n_both / n_covering),灰点 = 全部被测配对(按 `max_scatter` 抽样显示),
  红点 = 显著对,空心 = 被剔对;对角虚线 = 独立。(c) 显著对的点火集合
  结构计数(all_or_none / nested / partial,取明细表 `firing_pattern` 列),
  数字来源 `fig1c_nesting_counts.tsv`。
- **fig2_coactuation_map**:全基因组共激活图,x = 按 fai 顺序拼接的基因组
  坐标(相邻 contig 间隔 5 Mb;刻度显示 contig 名或 `chrom_alias` 表别名),
  y = −log10(q_CMH);虚线 = alpha。显著对按组着色,被剔对空心灰圈。
- **基因标注(自动)**:配置了 `genome.gtf` 即自动标注——每个热点簇取
  `label_flank`(±10 kb)内最近的蛋白编码基因,标注画在簇内最显著的
  MAPQ 通过显著对位置;按显著性(q 升序)优先放置,拥挤放不下的不标注
  (弃者数量写进图旁 README)。`gene_labels` 手动表(chrom/pos/label)存在
  时覆盖自动结果,用于钉死个别标注。两源皆无则图上无标注。
- **图面自检**:绘图引擎内置逐元素墨迹重叠断言(两文本元素共享像素或触
  画布边即失败),规则失败即产物不落盘,避免交付版面事故。

## 3. 参考文献

1. fiberseq 家族方法来源(含共激活独立性期望比较的方法出处):
   见 `modules/fiberseq/README.md` Sources —
   https://doi.org/10.1016/j.crmeth.2024.100911 、
   https://doi.org/10.1101/gr.279095.124 、
   https://doi.org/10.1038/s41588-025-02324-w
2. FIRE analysis pipeline — https://github.com/fiberseq/FIRE
3. CMH 检验:Cochran W.G. (1959) Some Methods for Strengthening the
   Common χ² Tests. Biometrics 15(4):417–441.
4. Simes 合并:Simes R.J. (1986) An Improved Bonferroni-Type Procedure
   for a Problem of Probabilistic Assertion. Biometrika 73(3):751–754.
