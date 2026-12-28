# terra — TERRA 转录子模块

端粒重复转录本(TERRA,telomeric repeat-containing RNA)的读段定量。用 Hsieh 等
(T2T-CHM13 上由 TERRA-capture 长读长 + CAGE 注释的 TERRA 转录区)对**比对到
T2T-CHM13v2.0 的 RNA-seq BAM** 计数：总 TERRA(Type I + II 末端区，含 subtelomeric
与纯端粒重复段)、逐染色体末端 TERRA(只用 subtelomeric 段，按论文 MAPQ 口径)以及
ITS(Type III)区读数。

引擎：`bin/terra_quant.py`(自包含)。

## 模块输入输出与参数

### 输入

- **BAM**(`inputs.terra.bam[sample]`，字典模式：每个样本一条)：必须比对到
  **T2T-CHM13v2.0**，且带索引(`.bai`/`.csi`)。引擎开头会核验注释染色体与区间
  是否落在 BAM contig 长度内，比对到 GRCh38/GRCm39 等其它组装时会明确报错。
  **BAM 索引**可选 `inputs.terra.bai[sample]`：在 Snakemake 接线里声明后，上游比对
  规则的 `.bam.bai` 不会被当临时输出清理；未提供时引擎直接要求 BAM 旁有 `.bai`/`.csi`。
- **TERRA 区域注释**(`Params.telomere.terra.annotation`)：由论文发表的
  `CHM13_v2.0_add_TERRA_ITS_AS_v5.gtf.gz` 转出的 TSV，默认
  `/data/16T/Database/Reference/human/CHM13/TERRA/CHM13_terra_regions.tsv`
  (构建与出处见同目录 README)。列：`region_id, chrom, start, end, strand, length,
  bioclass, part, end_id`；`bioclass` ∈ `Type_I`/`Type_II`/`Type_III`，`part` ∈
  `subtelo`/`repeat`/`its`，`end_id` 为染色体臂(如 `chr1p`；`Type_III` 等于 region_id)。
- **样本分组/顺序**(`comparisons`，subworkflow 传入的扁平 comparisons 配置)：仅用于
  出图的样本排序与配色，不参与计数。

### 输出

| 输出(相对模块 `outdir`) | 内容 |
|---|---|
| `terra_region_counts.tsv` | 每样本 × 每区域长表：`sample, region_id, chrom, start, end, strand, length, bioclass, part, end_id, count, cpm, count_per_end, cpm_per_end` |
| `terra_by_end.tsv` | 每样本 × 每条染色体末端：`sample, end_id, bioclass, subtelo_count, subtelo_cpm, subtelo_count_per_end, subtelo_cpm_per_end, repeat_count, repeat_cpm` |
| `terra_summary.tsv` | 每样本汇总：`sample, mapped_reads, counted_reads, paired, per_end_mapq, stranded, total_terra_count, total_terra_cpm, terminal_subtelo_count, terminal_subtelo_cpm, terminal_repeat_count, terminal_repeat_cpm, its_count, its_cpm` |
| `terra_summary.{fmt}` | 全样本合并图(多格式，见「结果解读」) |
| `terra_run.sh` | 无时间戳命令回执(带时间戳备份在 `<OUTDIR_ROOT>/log/cmd/`) |

模块日志：`<logdir>/telomere/terra_run.log`。

### 参数与引擎 CLI

| config 键(`Params.telomere.` 或顶层) | 引擎 CLI | 默认 | 说明 |
|---|---|---|---|
| `terra.annotation` | `-a/--annotation` | 无(必填) | TERRA 区域 TSV 路径 |
| `terra.stranded` | `--stranded {no,yes,reverse}` | `no` | 文库链特异性(htseq `-s` 语义：`yes` 读段与区域同链，`reverse` 异链) |
| `terra.min_mapq` | `--min-mapq` | `1` | 总 TERRA 计数的 MAPQ 下限 |
| `terra.per_end_mapq` | `--per-end-mapq` | `-1`(auto) | 逐末端 subtelomeric 计数 MAPQ 下限；`-1` = 自动，双端 30、单端 255(论文口径) |
| `formats` | `-f/--format`(可重复) | `["png"]` | 图片格式列表 |
| `dpi` | `--dpi` | `300` | 位图分辨率 |
| 顶层 `comparisons` | `-D/--design` | `{}` | 扁平 comparisons JSON(样本顺序/分组配色) |

引擎其它参数：`-s LABEL=BAM`(每样本一次)、`-o/--outdir`、`-t/--threads`(pysam 线程，
默认 1)、`-l/--log`。

直接调用引擎示例：

```
python modules/telomere/terra/bin/terra_quant.py \
  -s S1=/path/S1.chm13.bam -s S2=/path/S2.chm13.bam \
  -a /data/16T/Database/Reference/human/CHM13/TERRA/CHM13_terra_regions.tsv \
  -o out_terra/ --stranded reverse --min-mapq 1 --per-end-mapq -1 \
  -f png -f pdf --dpi 300
```

## 核心口径

记号：$n_r$ 为区域 $r$ 的读段计数，$N_{\mathrm{mapped}}$ 为 BAM 中 primary 比对到
参考的 alignments 总数(不分 MAPQ；引擎输出列 `mapped_reads`)，$N_{\mathrm{counted}}$
为通过 `--min-mapq` 的 primary alignments 数(列 `counted_reads`)。

**计数单元**：每条 primary alignment 计 1(跳过 unmapped、secondary(0x100)、
supplementary(0x800))；只要与区域有任意碱基重叠即计入(htseq `-m
intersection-nonempty`)；一条读段同时与多个区域重叠时在每个区域各计 1(htseq
`--nonunique all`)。`count` 为 `--min-mapq` 过滤后的计数；`count_per_end` 为同时
满足逐末端 MAPQ 阈值(`per_end_mapq`，默认双端 30 / 单端 255)的计数。

**CPM**：

$$\mathrm{CPM}_r = \frac{n_r}{N_{\mathrm{mapped}}} \times 10^{6}$$

**总 TERRA**(论文定义：Type I + II 全部区域，含 `subtelo` 与 `repeat`)：

$$S_{\mathrm{total}} = \sum_{r \in \mathrm{Type\ I \cup II}} n_r, \qquad
\mathrm{total\_terra\_cpm} = \frac{S_{\mathrm{total}}}{N_{\mathrm{mapped}}} \times 10^{6}$$

**逐染色体末端 TERRA**(论文定义：只用 Type I/II 的 `subtelo` 段，排除纯端粒重复
段读段)：

$$P_{e} = \sum_{r \in \mathrm{subtelo}(e)} n_r^{(\mathrm{MAPQ} \ge q)}, \qquad
\mathrm{subtelo\_cpm\_per\_end}_{e} = \frac{P_{e}}{N_{\mathrm{mapped}}} \times 10^{6}$$

$q$ 由 `per_end_mapq` 决定(默认双端 30 / 单端 255)。`terra_by_end.tsv` 同时保留
不带该阈值的 `subtelo_count`/`subtelo_cpm` 与 `repeat_count`/`repeat_cpm` 供对照。

**ITS(Type III)**：$S_{\mathrm{its}} = \sum_{r \in \mathrm{Type\ III}} n_r$，
`its_cpm` 同式归一化；不计入总 TERRA(与论文一致)。

**数值示例**：设某样本 $N_{\mathrm{mapped}} = 20{,}000{,}000$；`TERRA-chr1p-subtelo`
计数 $n_r = 8$，则该区域 $\mathrm{CPM} = 8 / 20{,}000{,}000 \times 10^{6} = 0.4$；
若 chr1p 的 subtelo 段(含 chr1p-2 等第二 TSS 区域，若存在)合计 $P_{chr1p}=12$，则
`subtelo_cpm_per_end = 0.6`；Type I+II 全部区域合计 $S_{\mathrm{total}}=150$ 时
`total_terra_cpm = 7.5`。

## 结果解读

### 输出表列

- `terra_region_counts.tsv`：列含义见「模块输入输出与参数」；`count`/`cpm` 用
  `min_mapq` 口径，`count_per_end`/`cpm_per_end` 用逐末端 MAPQ 口径。
- `terra_by_end.tsv`：每行 = 样本 × 染色体末端(末端来自论文注释的 39 个有 TERRA
  转录的染色体末端；chr5p/chr18p/chr20p 的第二 TSS 区域并入该臂汇总)。`bioclass`
  为 `Type_I` 或 `Type_II`(论文中仅 chr10p、chr17p 为 Type II)。
- `terra_summary.tsv`：每样本一行；`paired` 由 BAM 标志位自动判定(只用于说明
  逐末端默认 MAPQ 取 30 还是 255)；`terminal_subtelo_cpm + terminal_repeat_cpm`
  即 `total_terra_cpm`；`its_cpm` 是 ITS 读数。

### 图像结构与元件含义

全样本合并图 `terra_summary.{fmt}` 三个子图：

- 左上柱图：每样本 `total_terra_cpm`(Type I+II 全部区域，CPM)；样本按
  `comparisons` 设计排序(对照组在左，按组配色；无设计时按样本名字典序、同色)。
- 右上堆叠柱图：每样本 `total_terra_cpm` 的组成——深蓝 = 末端 subtelomeric
  (`terminal_subtelo_cpm`)，橙 = 末端纯重复段(`terminal_repeat_cpm`)，绿 = ITS
  (`its_cpm`)。
- 下方热图：行 = 论文注释的全部染色体末端(数据驱动行数：39 个末端，图高随行数
  变化，非固定行数)，列 = 样本(同排序)，颜色 = log1p(`subtelo_cpm_per_end`，
  magma 色标，右侧 colorbar)；空白行为该端在注释中存在但读数为 0。

### 看图要点

- 逐末端读数(热图)通常很稀疏、单端计数低；论文也指出组织样本中逐末端水平不易
  做统计，主读数是 `total_terra_cpm` 及其组成。
- 比较只在同一批数据/同一链特异性设置内部做；不同数据集的跨样本归一化论文用
  YARN 完成，本模块未实现(见「算法原理与统计设计」)。
- 图上无显著性检验/星号：本模块只出读数，不做组间检验。

## 算法原理与统计设计

**要解决的问题**：TERRA 是 RNA Pol II 从亚端粒启动子向端粒方向转录的 lncRNA，
由端粒重复序列(UUAGGG)与各染色体末端特异的亚端粒序列组成。短读长 RNA-seq 里
TERRA 读段少，且纯端粒重复段多重比对不可靠，因此论文没有用重复序列本身做全
基因组计数，而是：①用 TERRA-capture 长读长(Nanopore direct RNA)+ CAGE 在
T2T-CHM13 上注释出每条染色体末端(及 ITS)的 TERRA 转录区；②RNA-seq 读段只要
比对到这些注释区域就算 TERRA 转录；③总 TERRA 取末端 Type I+II 区域(含 subtelo 与
repeat 两段)，逐末端只取 subtelo 段并用高 MAPQ 过滤掉纯重复段的多重比对读段。

**与交付物的对应**：

| 步骤 | 手段(引擎函数) | 交付物 |
|---|---|---|
| 装载论文注释并校验区域与 BAM 同组装 | `load_regions` + `check_assembly` | `terra_region_counts.tsv` 的 `region_id/bioclass/part/end_id`；组装不匹配时 fail-fast 报错 |
| 逐 read 计数：primary、MAPQ、链方向、区域重叠 | `scan_bam` + `_strand_ok` | `terra_region_counts.tsv` 的 `count`/`count_per_end` |
| 汇总到末端 / 分类 / 样本 | `main` 聚合 | `terra_by_end.tsv`、`terra_summary.tsv` |
| 合并图 | `plot_summary` | `terra_summary.{fmt}` |

**引擎内部规则**：

- 组装核验：注释任一染色体不在 BAM header、或区域 end 超过该 contig 长度，即抛
  ValueError(防止把 CHM13 坐标套在 GRCh38/GRCm39 BAM 上静默出错)。
- `paired` 判定：读取 BAM 前至多 2000 条读段的 0x1 标志位；用于 `per_end_mapq=-1`
  时取 30(双端)或 255(单端)。
- 链方向：`_strand_ok` 按 htseq `-s` 语义——`no` 不过滤；`yes` 要求读段链与区域
  链一致；`reverse` 要求相反。
- 计数与分母：`mapped_reads` 为全部 primary mapped alignments(不受 MAPQ 限制)，
  `counted_reads` 为其中 MAPQ ≥ `min_mapq` 者；CPM 分母固定用 `mapped_reads`。
- 区域重叠：读段 `[reference_start, reference_end)` 与区域 0-based 半开区间有交
  即可；跨 subtelo/repeat 边界或跨多个区域的读段在各自区域都计数。

**与论文的差异(明确不做的)**：

- 不实现 YARN 跨数据集归一化(需要同一表达矩阵内全基因计数 + R 包 `yarn`)；本模块
  只做批内 CPM，论文图 4 的 CPM 口径与本模块一致，跨数据集比较需在外部完成。
- 不自动派生 TERRA 区域(论文可靠性来自 CHM13 上基于长读长/捕获注释的区域，不用
  基因组末端窗口或重复扫描替代)。
- 不做组间显著性检验，不输出 p 值。

**生物学意义**：TERRA 由亚端粒启动子(人多携带 61-29-37 bp 重复基序)转录，多数
非 polyA 化；端粒缩短、端粒损伤(TRF2 缺失、HGPS、衰老)时 TERRA 升高，在 ALT 肿瘤
中亦升高。本模块给出的是样本级静态 TERRA 转录水平(及其末端/ITS 构成)，属转录
维持层的描述性读数，不直接构成每代变异率/稳定性判据；可比较不同培养条件或
处理组的 TERRA 水平，需结合链特异性、深度与文库类型解释。

## 参考文献

- Hsieh Y-H, Tai C-H, Yeh M-T, et al. Telomeric repeat-containing RNA increases
  in aged human cells. *Nucleic Acids Research*. 2025;53(13):gkaf597.
  DOI: 10.1093/nar/gkaf597; PMID: 40637232; PMCID: PMC12242772.
- TERRA-QUANT 代码与 CHM13 注释：<https://github.com/ls807terra/TERRA-QUANT>
  (Zenodo DOI: 10.5281/zenodo.15598540)。
- Nurk S, et al. The complete sequence of a human genome. *Science*.
  2022;376(6588):44-53 (T2T-CHM13v2.0)。
- 依赖：pysam、numpy、matplotlib(见 `../telomere.yaml`)。
