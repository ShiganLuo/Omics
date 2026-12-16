# mods_relationship — 5mC/5hmC 关系与两组差异

对 Fiber-seq 比对 BAM 中 jasmine 调用的胞嘧啶修饰(MM/ML)按 CpG 二联体聚合,
产出 **5mC 与 5hmC 的关系指标**(全局组成、窗口层关系、单分子共现、上下文分布)
以及两组样本(如 youth vs aged)的差异;图件全部通过墨迹级排版门后落盘。

**数据边界**:jasmine(PacBio)只提供 5mC(CpG dyad 级)与 5hmC(链特异)两个模型,
交付 BAM 的 MM/ML 中没有 5fC(C+f)/5caC(C+g)调用(两样本各 3 万条 reads 普查为 0),
因此本模块不分析 5fC/5caC;6mA(A+a/T-a,开放性标记)也不在本模块口径内。

## 1. 怎么跑

### 输入

| 输入 | 来源(config 键) | 说明 |
|---|---|---|
| 比对 BAM(带 jasmine MM/ML) | `inputs.mods_relationship.bam`(sample→路径) | 由 subworkflow 传入 `common/3_align_bam/<s>/<s>.fiberseq.fire.sorted.bam`;MAPQ<`min_mapq` 与 secondary 比对跳过,supplementary 保留 |
| 参考基因组 | `genome.fasta` + `genome.fai_index` | 提取阶段需按染色体读取序列判 CpG 上下文 |
| 基因 TSS 表(可选) | `genome.tss_bed` | 8 列 `genes_tss.bed`;缺失则跳过 genic 上下文分析 |
| TE 注释(可选) | `genome.repeat_bed` | rmsk BED,第 8 列为 class;缺失则跳过 TE 上下文分析 |

### 输出(`{outdir}/fiberseq_analysis/mods_relationship/`)

| 文件 | 内容 |
|---|---|
| `summary/global_stats.tsv` | 全局计数:own-strand 观察数、5mC/5hmC 调用数、概率加权负荷、partner 链 5hmC |
| `summary/window_rates.tsv` | 每 10 kb 窗口 × 每样本:计数、加权、单分子纤维统计 |
| `summary/context_stats_long.tsv` | 每染色体 × 每样本 × 上下文类(genic/TE)聚合(无注释时仅表头) |
| `summary/stats_summary.tsv` | 全部统计检验行(与图中星号一一对应) |
| `data_manifest.tsv` + `data/<sample>/<sample>.<chrom>.{dyad,window}.npz` | 逐二联体计数与逐窗口单分子统计(可复用、可重画) |
| `conclusion_figures/fig1-fig6.<fmt>` | 六张结论图(过墨迹门) |

### 运行

单模块(run_module):
```bash
cd /data/16T/luosg/workflow/Omics
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
  ~/miniforge3/envs/smk/bin/python run_module.py \
  --snakefile modules/fiberseq/mods_relationship/mods_relationship.smk \
  --config module_test/fiberseq_mods_relationship_mods_relationship/config.json \
  -o <outdir> --sdm apptainer
```
子流程(Fiberseq 工作流)里由 `run.py -w Fiberseq` 驱动;`Params.mods_relationship.groups`
为空时 node.py 从 meta 的单一 contrast 派生(对照组在前、实验组在后,该顺序定义差异方向),
派生不到则警告并跳过该分析。

本项目(猕猴卵巢,luanchao-21310 youth / luanchao-11236 aged)实际使用的 config:
```json
"mods_relationship": {
  "enabled": true, "groups": {"youth": ["luanchao-21310"], "aged": ["luanchao-11236"]},
  "threads": 8, "tau": 0.5, "min_mapq": 20, "win": 10000,
  "min_obs": 50, "min_fibers": 20, "formats": ["png", "pdf"], "dpi": 200,
  "force_rerun": false
}
```

### 参数表(config 旋钮 ↔ 引擎 CLI)

| config 键(Params.mods_relationship.*) | CLI | 默认 | 含义 |
|---|---|---|---|
| enabled | —(node.py 门) | true | 关闭则跳过该分析 |
| groups | `-g/--groups` | 派生 | 两组设计 `{label:[samples]}`,对照组在前 |
| threads | `-j/--threads` | 4 | 提取阶段 (样本,染色体) 并行 worker 数 |
| tau | `-a/--tau` | 0.5 | ML 概率的单通道调用阈值(独立作用于 m/h) |
| min_mapq | `-m/--min-mapq` | 20 | 比对 MAPQ 下限 |
| win | `-w/--win` | 10000 | 单分子统计窗口(bp) |
| min_obs | `-n/--min-obs` | 50 | 窗口进入窗口层分析的 own-strand 观察数下限 |
| min_fibers | run `-F` / fig `-b` | 20 | 单分子统计的窗口纤维数下限 |
| formats | fig `-F/--format`(可重复) | [png] | 图件格式 |
| dpi | fig `-D/--dpi` | 200 | 图件 dpi |
| force_rerun | run `-x/--force-rerun` | false | 已有 npz 也重提 |

## 2. 怎么读

- `global_stats.tsv`:`n_obs` = own-strand 观察(该胞嘧啶所在链的分子在该位点的调用条目);
  `n_m/n_h` = 通过 tau 的 5mC/5hmC 调用;`sum_pm/sum_ph` = 概率加权负荷(不受阈值影响,
  组间比较首选);`n_h_part/sum_ph_part` = partner 链 5hmC(参考量,不进分母)。
- fig1:全局 5mC rate / 5hmC rate / **氧化分数** `sum p(5hmC)/(sum p(5mC)+sum p(5hmC))`。
- fig2:窗口 5mC rate 与 5hmC rate 的分箱关系(两组同轴),看 5hmC 是否富集于部分甲基化窗口。
- fig3:窗口级 Δ(实验组−对照组)与基线分箱的 5hmC 位移;象限计数给出方向构成。
- fig4/fig5:5mC/5hmC 在 genic(promoter/gene_body/intergenic)与 TE(SINE/LINE/LTR/DNA/nonTE)的分布与组间差异。
- fig6:单分子共现 `P(5hmC≥1|5mC≥1)`、`P(5hmC≥1|5mC=0)`、每纤维 5hmC 负荷。
- 星号 = **染色体层面一致性**(paired Wilcoxon signed-rank,n=22 条染色体,效应量=配对差中位数),
  只说明方向在染色体间一致;每组 n=1 个体时不能外推为群体/物种层面结论。
  不显著(p≥0.05)的比较不画括号、不入结论,数值仍在 stats_summary.tsv。

## 3. 算法原理

### 3.1 调用解析与坐标映射

jasmine 以 MM/ML 写出逐碱基调用:`C+m`=5mC(CpG dyad 级模型)、`C+h`=5hmC(链特异,
分子自身链)、`G-h`=5hmC(互补链,聚合物酶动力学对 partner 胞嘧啶的读出)。每个调用经
CIGAR 块映射(`cigar_q2r_blocks`:M/=/X 块内 `ref = r_start + (q - q_start) + reference_start`,
插入/软剪切块只推进查询坐标)回参考坐标;I/D/N 块内的调用丢弃。

### 3.2 CpG 二联体归属与链判定

参考序列上 `ref[p]=='C' 且 ref[p+1]=='G'` 定义二联体 p:正链胞嘧啶在 p、负链胞嘧啶在 p+1。
调用落点在 C 且构成 CG → 归正链胞嘧啶;落在 G 且前一位是 C → 归 p 的负链胞嘧啶。
MM 条目首字母 'C' 表示分子自身胞嘧啶(own-strand),'G' 表示互补链胞嘧啶(partner-strand);
每个二联体胞嘧啶的 own-strand 分子同时提供 5mC 与 5hmC 两个通道,partner 只提供 5hmC 通道。
非 CpG 上下文的调用只做噪声审计计数(不入任何分析)。

### 3.3 状态判定与聚合

同一胞嘧啶上 `p(5mC)=ML/255` 与 `p(5hmC)=ML/255` 是**独立通道**(可同时≥0.5,双调用率≈0.1%),
按 modkit 惯例独立过阈:`n_m = #p_m≥tau`、`n_h = #p_h≥tau`(同一观察可各计一次);
加权负荷 `sum_pm/sum_ph` 为通道概率之和。分母 n_obs = own-strand 条目数(约 96% 的链上
CpG 胞嘧啶会被列出,未列出者无法与"未修饰"区分,不计入分母)。逐二联体计数落
`<chrom>.dyad.npz`;每窗口(默认 10 kb)按 (读段,窗口) 聚合单分子统计——同窗口内
有无 ≥1 个 m/h 调用、调用计数及其平方和(供方差计算),落 `<chrom>.window.npz`。
拆分比对(supplementary)不去重,call 计数按记录累计(约 1.4% 的分子会被重复计数,
两组同等影响)。

### 3.4 上下文注释

promoter = TSS±2 kb(genes_tss.bed;负链取 tss_end);gene body = min(tss,tes)..max(tss,tes)
去掉 promoter(promoter 优先);其余为 intergenic。TE 类别取 rmsk BED 第 8 列('?'
后缀剥离,Unknown/Unspecified/Retroposon 归并 otherTE),类间优先级为
SINE>LTR>LINE>DNA>Satellite>RC>otherTE,先占先得,未被任何 TE 覆盖的二联体记 nonTE;
genic 与 TE 两套注释相互独立。区间先合并再做覆盖判定(`covered_mask`:排序起点 +
searchsorted,任意嵌套下正确)。

### 3.5 统计

- 组间差异:每染色体一个配对值(多样本组取组内均值),paired Wilcoxon signed-rank,
  效应量=配对差中位数;窗口层关系:Spearman。差异方向一律 实验组−对照组。
- fig2 分箱:窗口按 5mC rate 20 箱,箱内均值±sem(箱内窗口数≥30 才出点)。
- 数值标签接近时纵向错位(≥0.07×top),显著括号只画 p<0.05 的对比,pad 与坐标范围成比例。

### 3.6 图面墨迹门(强制)

`assert_no_text_overlaps(fig)`:对每个文本元素(标题/轴标签/刻度/图例/标注)做
**开/关差分渲染**——全图布局不动,仅切换该文本自身可见性,两次渲染相减得该字形墨迹掩码;
两元素掩码相交=真重叠,掩码触画布边=越界,直接 raise 让规则失败,不出图。
不能用"隔离渲染"(隐藏其他元素后单独渲染):matplotlib 每次 draw 都按刻度标签实际宽度
重新定位轴标签,隐藏刻度后标签会挪进刻度区,制造出真实图中不存在的假重叠(本模块开发中
实测)。差分掩码还天然抵消抗锯齿尾巴与静态背景墨迹。

### 3.7 适用条件与局限

- 每组 n=1 个体时,所有星号只是染色体层面一致性,个体差异、年龄、测序批次不可分离,
  结论措辞用"样本间差异/特征位移",不写"通路激活",不外推群体效应。
- 5hmC 绝对水平依赖 jasmine 模型校准;跨项目比较需同版本调用。
- unlisted 胞嘧啶(~4%)的分母口径见 3.3;5mC/5hmC 的绝对率以 own-strand 观察为分母。

### 3.8 生物学意义

5hmC 是 TET(Ten-eleven translocation)家族逐步氧化 5mC 的第一个中间体
(Tahiliani et al., Science 2009;Kriaucionis & Heintz, Science 2009),
在发育与神经组织富集,被视为活跃去甲基化中间态的标志。5mC 与 5hmC 在窗口层的
弱反向关系、以及 5hmC 在中等甲基化窗口的富集,符合"部分甲基化区域是氧化中间体
主要栖息地"的图景;单分子上 5hmC 与 5mC 的共现(而非在无 5mC 分子上增加)对应
TET 作用于甲基化底物的生化顺序。本模块把上述关系操作化为可复算的表格与图件,
用于两组样本(如衰老 vs 年轻)的描述性比较;生物学结论须结合独立生物学重复与
外部证据链论证。

## 4. 参考文献

- PacificBiosciences/jasmine(Call select base modifications in HiFi reads;5mC CpG-dyad
  模型、5hmC 链特异两阶段模型): https://github.com/PacificBiosciences/jasmine
- SAM tags 规范 MM/ML(Base modification): https://samtools.github.io/hts-specs/SAMtags.pdf
- modkit(逐修饰独立阈值/独立分母惯例): https://github.com/nanoporetech/modkit
- Tahiliani et al. Science 2009(5mC 氧化为 5hmC);Kriaucionis & Heintz, Science 2009
  (5hmC 在脑内丰度)。
