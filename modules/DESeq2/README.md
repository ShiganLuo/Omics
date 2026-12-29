# DESeq2 模块

转座元件（TE）与基因的差异表达分析（DESeq2），以及 TElocal 位点级结果的可视化
（全基因组 Manhattan 散点、亚家族位点分布、亚家族定量柱状）。对照组和实验组
各至少需要两个重复。

模块有两种接线形态：

- `polygenomes/DESeq2.smk`：多基因组 + 多对比（`{genome}/{contrast}` 通配），
  RNAseq / DR 流程实际接线的是这一份；
- `DESeq2.smk`（模块根）：单基因组形态，`{contrast}` 通配。

两者的配置键形式一致，都读 `Params.DESeq2.<规则名>`、`comparisons`、
`genome` 与 `Procedure`。

## 规则

`polygenomes/DESeq2.smk`：

| 规则 | 输出 | 说明 |
| --- | --- | --- |
| `DESeq2_TEcount` | `{outdir}/{genome}/{contrast}/TEcount/` | TEcount（亚家族级）差异表达 |
| `DESeq2_TElocal` | `{outdir}/{genome}/{contrast}/TElocal/` | TElocal（位点级）差异表达 |
| `DESeq2_TElocal_manhattan` | `.../TElocal/manhattan/{contrast}.manhattan.{fmt}` | 全基因组 TE 位点 Manhattan 散点（爆发全局性） |
| `DESeq2_TElocal_locus_boxplot` | `.../TElocal/locus_box/{contrast}.locus_box.{fmt}` | 家族位点表达分布的箱线/小提琴（分布上移） |
| `DESeq2_TElocal_subfamily_bar` | `.../TElocal/subfamily_bar/{contrast}.subfamily_bar.{fmt}` | 亚家族定量分组柱状（表达幅度） |
| `DESeq2_result` | `.../{genome}/{contrast}/{TEcount,TElocal}/DESeq2.done` | 收尾聚合规则（仅 `input:`），供 subworkflow 引用 |

模块根 `DESeq2.smk` 只有 `DESeq2_TEcount` 与 `DESeq2_result` 两条规则。

`{fmt}` 由各自规则的 `formats` 参数展开（默认 `png`，每种格式一个文件）。

`DESeq2_TEcount` / `DESeq2_TElocal` 的 run 块只发一条命令：

```bash
python bin/run_deseq2.py --mode TEcount --matrix <counts.tsv> --outdir <dir> \
    --prefix <contrast> --control-group <ctrl> --experimental-group <exp> \
    --control-samples <s1,s2> --experimental-samples <s3,s4> \
    --gene-annotation <geneIDAnno> --gtf <gtf> --gene-map <gene_map.pkl> \
    --dpi 300 --format png
```

`bin/run_deseq2.py` 是单入口引擎，按序编排三步（都用 `subprocess`，任一步非零即
报错退出）：`bin/write_group_tsv.py` 写 `group.tsv` → `Rscript bin/DESeq2.r` 跑
差异分析与 R 侧作图 → `bin/gene_id2name.py` 用 GTF 把结果表 ID 译成基因名。
回执 `.sh` 里只有这一条引擎命令加 5 条线程限流 `export`。

日志：`logdir + "/DESeq2/{genome}/{contrast}.{TEcount,TElocal,manhattan,locus_box,subfamily_bar}.log"`，
benchmark 同路径换 `.benchmark.tsv`；单基因组版为
`logdir + "/DESeq2/{contrast}.TEcount.log"`。规则在输出目录下还会留一份无时间戳
的可复现脚本（如 `DESeq2_TEcount_GRCm39_<contrast>.sh`），备份池在
`<OUTDIR_ROOT>/log/cmd/`。

## 模块输入输出与参数

### 输入

| 来源 | 键 | 形态与含义 |
| --- | --- | --- |
| config | `indir` | 计数矩阵目录。TEcount 读 `{indir}/{genome}/{genome}_TEcount.tsv`，TElocal 读 `{indir}/{genome}/{genome}_TElocal.tsv`；单基因组版读 `{indir}/TEcount/all_TEcount.tsv`。TSV 首列为 feature ID，其余列为样本原始计数 |
| config | `genome.references.{genome}.geneIDAnno` | 基因注释表（`gene_id`、`gene_type`、`gene_name` 三列 TSV），供 R 侧火山/MA 标注基因名 |
| config | `genome.references.{genome}.gtf` | GTF，`gene_id → gene_name` 映射来源 |
| config | `genome.references.{genome}.gene_map` | 上述映射的 pickle 缓存路径（缓存按 GTF 的 path/size/mtime 签名失效） |
| config | `genome.references.{genome}.TEind` | TElocal 位点索引（`<ref>_GENCODE_rmsk_TE.gtf.locInd`），Manhattan/分布/柱状图取位点坐标与长度；首次读入后在旁写 `<locInd>.parquet` 缓存 |
| config | `comparisons` | `{genome: {contrast: {control_group_name, experimental_group_name, control_samples, experimental_samples}}}`（单基因组版去掉 genome 一层），由 subworkflow 从 design 派生 |
| config | `Params.DESeq2.<规则名>.*` | 各规则的出图参数，见下表；`Params.DESeq2.enabled` 控制 module 是否进 outfiles |
| config | `Procedure.python` / `Procedure.Rscript` | 可选，覆盖解释器名（缺省 `python` / `Rscript`） |
| config | `env.DESeq2` / `env.tefig` | 两个容器：`DESeq2.sif`（R + DESeq2 + edgeR + pheatmap）与 `tefig.sif`（python + matplotlib + pandas + pyarrow + TElocal Toolkit） |

输入文件全部由 input 函数声明（`genome.references.<genome>` 缺键或路径不存在时在
DAG 构建期 `raise`，报错信息指明缺失的 config 键）。`comparisons` 中缺少
contrast、分组名或样本列表时在 run 块 fail fast，指明
`comparisons.<genome>.<contrast>`。

计数矩阵的 feature ID 约定：TEcount 行为 `subfamily:family:class`（三段），
TElocal 行为 `subfamily:family:class:locus`（四段），其余行视为基因
（`ENSMUSG...` / `ENSG...`）。

`group.tsv`（规则生成，无需手填）：两列 `sample`、`group`，控制组样本在前、
实验组样本在后。`--annotation` 类参数（分布/柱状图）也直接用这份 `group.tsv`。

### 输出

`DESeq2_TEcount` / `DESeq2_TElocal` 在 `{outdir}/{genome}/{contrast}/{TEcount,TElocal}/`
下写：

| 文件 | 内容 |
| --- | --- |
| `group.tsv` | 样本 → 分组标签（`sample`、`group`） |
| `{contrast}.{mode}_Gene_TE.tsv` / `_TE.tsv` / `_Gene.tsv` | DESeq2 结果表（列定义见下表），分别对应全部 feature / TE 行 / 基因行 |
| `{contrast}.{mode}_Gene_TE.name.tsv` / `_TE.name.tsv` / `_Gene.name.tsv` | 同上去掉 `Geneid`、首列改为 `gene_name`（GTF 映射，查不到保留原 ID） |
| `upDown/{contrast}.{mode}_{dataType}_{up,down,updown}.tsv` | 显著上调 / 显著下调 / 两者合并表；多一列 `sig`（`up` / `down` / `none`），按 `padj` 升序 |
| `PCA/{contrast}.cpmPCA.{fmt}` | PCA 散点图 |
| `volcano/{contrast}.{mode}_{dataType}_volcano.{fmt}` | 火山图（`dataType` = `Gene` / `TE` / `Gene_TE`） |
| `volcano/{contrast}.{mode}_{dataType}_MA.{fmt}` | MA 图 |
| `heatmap/{contrast}.{mode}_{dataType}_{up,down,updown}.{fmt}` | 显著 feature 的 Z-score 热图；某方向 feature 少于 2 个时不写该文件 |
| `DESeq2.done` | 完成标记（规则声明的输出之一） |

差异结果表的列（`write.table(combined, col.names = NA)`，首列为 ID）：

| 列 | 含义 |
| --- | --- |
| 行名 | feature ID（TE 的 `subfamily:family:class[:locus]` 或基因 ID） |
| `baseMean` | 该 feature 在入组样本上的归一化计数均值 |
| `log2FoldChange` | 实验组相对对照组的 $\log_2$ 倍数变化（`contrast = c("condition", "experiment", "control")`） |
| `lfcSE` | `log2FoldChange` 的标准误 |
| `stat` | Wald 检验统计量 |
| `pvalue` | 双侧 Wald 检验原始 p 值 |
| `padj` | BH 校正 p 值（`results()` 独立过滤后的结果） |
| `<sample>` 列 | DESeq2 归一化计数（`counts(dds, normalized = TRUE)`） |

三张位点图规则（`manhattan` / `locus_box` / `subfamily_bar`）只写
`<out_prefix>.<fmt>` 图片，不写表。

### 参数表

`Params.DESeq2.<规则名>.<key>`（缺失取默认值）：

| 规则 | 键 | 引擎 CLI | 默认 | 说明 |
| --- | --- | --- | --- | --- |
| `DESeq2_TEcount` / `DESeq2_TElocal` | `formats` | `DESeq2.r --format`（可重复） | `["png"]` | R 侧图（PCA/火山/MA/热图）格式；合法值仅 ggsave 设备集 png pdf svg ps eps tif tiff jpg jpeg，pgf/raw/rgba 传入即报错 |
| `DESeq2_TEcount` / `DESeq2_TElocal` | `dpi` | `--dpi` | `300` | 位图分辨率（矢量格式忽略） |
| `DESeq2_TElocal_manhattan` | `formats` / `dpi` | `te_manhattan.py --format` / `--dpi` | `["png"]` / `300` | 出图格式（matplotlib 全集 png pdf svg ps eps tif tiff jpg jpeg pgf raw rgba） |
| `DESeq2_TElocal_manhattan` | `label_top` | `--label-top` | `10` | 标注的标记位点数（按 \|$\Delta$TPM\| 取前 N） |
| `DESeq2_TElocal_manhattan` | `ylabel` | `--ylabel` | `log2(1+\|delta TPM\|)` | y 轴标题 |
| `DESeq2_TElocal_manhattan` | `highlight_families` | `--highlight-family`（可重复） | `{}` | 高亮家族，`{genome: {contrast: [family, ...]}}` |
| `DESeq2_TElocal_locus_boxplot` | `families` | `--family`（可重复） | 必填 | 作图家族模式，`{genome: {contrast: [pattern, ...]}}`（为空时规则 fail fast） |
| `DESeq2_TElocal_locus_boxplot` | `match_field` | `--match-field` | `subfamily` | 匹配字段 name/subfamily/family/class/any（TElocal 四段 ID 第 2 段 = 亚家族） |
| `DESeq2_TElocal_locus_boxplot` | `match_mode` | `--match-mode` | `exact` | substring/regex/exact |
| `DESeq2_TElocal_locus_boxplot` | `normalize` | `--normalize` | `log2tpm` | log2tpm/tpm/log2cpm/cpm/none |
| `DESeq2_TElocal_locus_boxplot` | `kind` | `--kind` | `box` | box/violin |
| `DESeq2_TElocal_locus_boxplot` | `formats` / `dpi` | `--format` / `--dpi` | `["png"]` / `300` | 同上 |
| `DESeq2_TElocal_subfamily_bar` | `families` | `--family`（可重复） | 必填 | 作图亚家族模式，同上（为空时规则 fail fast） |
| `DESeq2_TElocal_subfamily_bar` | `match_field` / `match_mode` | `--match-field` / `--match-mode` | `subfamily` / `exact` | 同上 |
| `DESeq2_TElocal_subfamily_bar` | `value` | `--value` | `total` | total（成员位点求和）/ mean（成员位点均值） |
| `DESeq2_TElocal_subfamily_bar` | `normalize` | `--normalize` | `tpm` | cpm/tpm/none（`tpm` 需要 `--loci-tsv`，规则总是传入） |
| `DESeq2_TElocal_subfamily_bar` | `yscale` | `--yscale` | `linear` | linear/log |
| `DESeq2_TElocal_subfamily_bar` | `ylabel` | `--ylabel` | `TPM` | y 轴标题 |
| `DESeq2_TElocal_subfamily_bar` | `formats` / `dpi` | `--format` / `--dpi` | `["png"]` / `300` | 同上 |

规则未开放、直接调 CLI 时可用的开关：`DESeq2.r` 的 `-Tcm/--TEcountMode`（规则固定
`all`，即 Gene_TE / TE / Gene 三套都跑）与 `-f/--figure`（规则固定
`heatmap volcano pca`）；`te_manhattan.py` 的 `--values` 数值表模式、`--burst-sign`
（up/down/both）、`--y-transform`（log2/log10/none）、`--y-break` /
`--y-break-auto`、`--ylim`、`--size-col` / `--size-smin` / `--size-smax`、
`--chrom-order`、`--max-points`、`--seed`、`--only-significant`、`--figsize`、
`--point-size` / `--point-alpha` / `--highlight-size`、`--gap-frac`、`--title`；
`te_locus_boxplot.py` 的 `--value-scope`、`--test`（none/mannwhitney）/
`--test-ref-group`、`--ncols`、`--figsize-unit`、`--no-points`、`--point-jitter` /
`--point-size` / `--point-alpha`、`--seed`、`--x-rotation`、`--box-width`、
`--violin-bw`、`--row-spacing`、`--stat-headroom`、`--exclude-col`、`--id-col`；
`te_subfamily_bar.py` 的 `--test`（smk 未开，故默认图上无显著性括号）、
`--test-ref-group`、`--test-alpha`、`--figsize`。

非法图像格式在引擎入口即报错并列出合法值（R 侧 `check_formats`，python 侧
`VALID_FORMATS` 检查）。

### 直接调用引擎

```bash
# R 侧差异分析 + 图（规则实际命令的等价形式）
Rscript modules/DESeq2/bin/DESeq2.r -m TElocal -i GRCm39_TElocal.tsv \
    -g group.tsv -p mESC TLSC -f heatmap volcano pca \
    -o outdir -a geneIDAnno.tsv -Tcm all -px mESC_vs_TLSC \
    --format png --format pdf --dpi 300

# 位点级 Manhattan
python modules/DESeq2/bin/te_manhattan.py --deseq mESC_vs_TLSC.TElocal_TE.tsv \
    --group group.tsv --control mESC --experiment TLSC \
    --loci-tsv GRCm39_GENCODE_rmsk_TE.gtf.locInd \
    --signif-col padj --signif-thresh 0.05 --value-thresh 0 --burst-sign up \
    --y-transform log2 --y-break-auto --label-top 10 --ylabel 'log2(1+|delta TPM|)' \
    --hline 0 -o outdir --out-prefix mESC_vs_TLSC.manhattan --dpi 300 --format png

# 家族位点分布（箱线/小提琴）
python modules/DESeq2/bin/te_locus_boxplot.py --matrix GRCm39_TElocal.tsv \
    --annotation group.tsv --group-order mESC,TLSC --family MT2_Mm --family MERVL-int \
    --match-field subfamily --match-mode exact --normalize log2tpm --kind box \
    --loci-tsv GRCm39_GENCODE_rmsk_TE.gtf.locInd -o outdir \
    --out-prefix mESC_vs_TLSC.locus_box --dpi 300 --format png

# 亚家族定量柱状
python modules/DESeq2/bin/te_subfamily_bar.py --matrix GRCm39_TElocal.tsv \
    --annotation group.tsv --group-order mESC,TLSC --family MT2_Mm \
    --match-field subfamily --match-mode exact --value total --normalize tpm \
    --yscale linear --ylabel TPM --loci-tsv GRCm39_GENCODE_rmsk_TE.gtf.locInd \
    -o outdir --out-prefix mESC_vs_TLSC.subfamily_bar --dpi 300 --format png
```

## 核心口径

**入组样本与低表达过滤**：只取 `comparisons.<genome>.<contrast>` 里的 control /
experimental 两组样本（control 在前），其余样本忽略。feature 行均值（在这两组
样本上的原始计数均值）$\le 5$ 被过滤（`min_mean = 5`，未暴露为参数）；TE 与
基因分别过滤。

**TE 与基因的划分**：按 feature ID 的冒号段数正则区分——TEcount 模式为三段
`^[^:]+:[^:]+:[^:]+$`，TElocal 模式为四段 `^[^:]+:[^:]+:[^:]+:[^:]+$`；不匹配
的行（如 Ensembl 基因 ID）归入基因。三套数据分别是 `Gene_TE`（全部 feature）、
`TE`（TE 行）、`Gene`（基因行）。

**归一化与差异检验**：`DESeq(dds, fitType = "mean", minReplicatesForReplace = 7)`，
design 为 `~ condition`（control / experiment 两组）；size factor 用 DESeq2 默认
median-of-ratios；检验取 `results(dds, contrast = c("condition", "experiment", "control"))`
——$H_0$：该 feature 两组真实 $\log_2$ 倍数变化为 $0$，双侧 Wald 检验，
`padj` 为 BH 校正（DESeq2 默认独立过滤之后）。不做 LFC 收缩（未调用
`lfcShrink`），`log2FoldChange` 即 MLE。结果表追加的样本列为 DESeq2 归一化
计数。

**PCA 的 CPM**：PCA 不用 DESeq2 归一化计数，而用 `Gene` 子集经 edgeR TMM 归一化
后的 CPM（`prior.count = 2`）：

$$
\mathrm{CPM}_{ij} = \frac{c_{ij}}{\sum_i c_{ij}} \cdot N_j \cdot 10^{6},
$$

其中 $c_{ij}$ 为原始计数，$N_j$ 为 edgeR TMM 归一化后的等效库容
（`calcNormFactors(method = "TMM")` 后 `cpm(..., normalized.lib.sizes = TRUE)`）。
PCA 对 $\log$ 前矩阵做 `prcomp(t(CPM))`（已中心化、未标准化），画 PC1/PC2 两维，
轴标签给出方差解释百分比。

**显著判定（up / down）**：$|\log_2\mathrm{FC}| \ge 0.58$（约 1.5 倍）且
$\mathrm{padj} < 0.05$；正侧为 `up`，负侧为 `down`，其余 `none`
（`ScreenFeature` 的 `lfc_cut = 0.58`、`padj_cut = 0.05`，未暴露为参数）。
`upDown/*.tsv` 的 `sig` 列即此判定，文件按 `padj` 升序排列。

**位点级 TPM（Manhattan y 轴与点大小）**：由 TElocal 结果表各样本归一化计数与
位点长度 $L_i$ 算 RPK，再样本内归一化：

$$
\mathrm{RPK}_{ij} = \frac{c_{ij}}{L_i}, \qquad
\mathrm{TPM}_{ij} = \frac{\mathrm{RPK}_{ij}}{\sum_k \mathrm{RPK}_{kj}} \times 10^{6}.
$$

组内取样本均值得 $\overline{\mathrm{TPM}}^{\text{ctrl}}_i$ 与
$\overline{\mathrm{TPM}}^{\text{exp}}_i$，则

$$
\Delta \mathrm{TPM}_i = \overline{\mathrm{TPM}}^{\text{exp}}_i - \overline{\mathrm{TPM}}^{\text{ctrl}}_i,
\qquad
\bar{\mathrm{TPM}}_i = \frac{\overline{\mathrm{TPM}}^{\text{exp}}_i + \overline{\mathrm{TPM}}^{\text{ctrl}}_i}{2}.
$$

Manhattan 的 y 值画 $\Delta$TPM 经 `--y-transform log2` 的有符号变换
$\operatorname{sign}(x)\log_2(1 + |x|)$（保证负差可画，刻度标签回读原始值），
点大小按 $\bar{\mathrm{TPM}}_i$ 线性缩放。

**位点分布（locus_boxplot）**：默认 `--value-scope group_mean_per_entry`：对匹配到
该家族模式的每个位点（entry），先取其在每组内样本的均值作为一个观测，再对"组
× entry"的分布画箱线/小提琴。`normalize = log2tpm` 时 entry 值为
$\log_2(\mathrm{TPM}+1)$，TPM 按上式由位点长度与样本归一化计数算得；
`tpm` 不带 $\log_2$；`log2cpm` / `cpm` 用样本库容代替 RPK 归一化；`none` 用矩阵原值。

**亚家族定量（subfamily_bar）**：`normalize = tpm` + `--loci-tsv`：逐样本算每位点
TPM（上式），再按匹配到该亚家族的位点聚合：`value = total` 取
$\sum_{i \in s}\mathrm{TPM}_{ij}$，`value = mean` 取 $\frac{1}{|s|}\sum_{i \in s}\mathrm{TPM}_{ij}$；
柱高为组内样本均值，误差棒为组内样本标准差（ddof = 1）。

**单记录走查**：某 TElocal 位点 $i$ 长度 4 kb，control 两样本归一化计数 100 / 140，
experiment 两样本 300 / 260，各样本 $\sum_k \mathrm{RPK}_{kj} = 2.0\times10^{5}$。
则 control 的 $\overline{\mathrm{TPM}} = \frac{1}{2}\bigl(\frac{100/4}{2\times10^5}\times10^6 +
\frac{140/4}{2\times10^5}\times10^6\bigr) = \frac{1}{2}(125+175) = 150$，
experiment 为 $\frac{1}{2}(375+325) = 350$；$\Delta\mathrm{TPM} = 200$，
$\bar{\mathrm{TPM}} = 250$，图上 y 值画 $\log_2(201) \approx 7.65$。若该位点
$\mathrm{padj} = 0.01$，则满足 $\Delta\mathrm{TPM} \ge 0$ 且 $\mathrm{padj} \le 0.05$，
在 Manhattan 图上标为 burst 位点。

## 结果解读

### 表

`upDown/*_updown.tsv` 是全表按 `padj` 升序（同 `padj` 按 `log2FoldChange` 降序）
截出的显著子集，`sig` 列取 `up`/`down`；`*_up.tsv`、`*_down.tsv` 分别是两个方向。
`*.name.tsv` 把首列换成基因名（TE 表的 ID 走 GTF 映射查不到时保留原 ID），便于
直接配表。位点/家族图直接读 DESeq2 结果表与计数矩阵，不做额外中间表。

### 图像结构与元件含义

**PCA**（`PCA/{contrast}.cpmPCA.<fmt>`）

- 单画布散点图，x = PC1、y = PC2，轴标签 `PC1: XX.XX%` / `PC2: XX.XX%` 为该主成分
  的方差解释比例，标题 `PCA Plot of CPM Values`。
- 点按分组着色（control / experiment 两色），点上叠加样本名文本；输入只含 `Gene`
  子集（TE 行不参与），数值为 TMM-CPM。

**火山图**（`volcano/{contrast}.{mode}_{dataType}_volcano.<fmt>`）

- x = $\log_2$ FoldChange，y = $-\log_{10}(\mathrm{padj})$；`padj` 为 NA 的行不画。
- 三种颜色：红 = Upregulated genes，蓝 = Downregulated genes，灰 = Other genes；
  图例文字带各档点数 `(n = ...)`；虚线阈值 $x = \pm 0.58$、$y = -\log_{10}(0.05)$。
- 标注：按 `padj` 升序取显著上调、下调各 10 个（`nlabel = 10`），上调用浅红、下调
  用浅蓝，`ggrepel` 避让；基因侧标注 `gene_name`（`geneIDAnno`），TE 侧用 TE ID。
- 每个 `dataType`（Gene / TE / Gene_TE）各一张火山图与一张 MA 图。

**MA 图**（`volcano/{contrast}.{mode}_{dataType}_MA.<fmt>`）

- x = $\log_2(\mathrm{baseMean}+1)$，y = $\log_2$ FoldChange；着色、阈值线
  （$y = \pm 0.58$）与标注规则同火山图。用于看倍数变化是否随表达量系统偏移。

**热图**（`heatmap/{contrast}.{mode}_{dataType}_{up,down,updown}.<fmt>`）

- 行 = 显著 feature（`up` / `down` / `updown` 各一张），列 = 样本（control 在前、
  experiment 在后），列顶有分组注释条（`group`）。
- 数值为 DESeq2 归一化计数按行 Z-score（pheatmap `scale = "row"`），配色 `RdBu`
  反向色带（低蓝高红）；`cluster_rows = FALSE`、`cluster_cols = FALSE`，不重排。
- 行名只在 feature 数 $\le 50$ 时显示（字号随行数缩放）；某方向 feature 少于 2 个
  时不生成该文件（日志记录 skip 原因）。

**Manhattan 散点**（`TElocal/manhattan/{contrast}.manhattan.<fmt>`）

- 单画布横向散点：x 轴把各染色体上的全部 TE 位点按坐标首尾相接（染色体默认自然序
  chr1..chrN、chrX、chrY、chrM，可用 `--chrom-order` 改），刻度为染色体名（放不下
  时稀疏显示标签但保留 minor tick）；y 轴为位点 $\Delta$TPM
  （`sign(x)·log2(1+|x|)` 变换，刻度回读原始值；`--y-break-auto` 在存在大空隙时画
  断轴标记，`--hline 0` 画零基准虚线）。
- 背景点：不显著位点灰 `#B0B0B0`（alpha 0.35）；显著位点按 $\Delta$TPM 正负分色
  ——正点用所在染色体的奇/偶底色（`#4C72B0` / `#8DA0CB`），负点深蓝 `#1A4E8A`；
  图例给出 `up (significant)` / `down (significant)` / `not significant` 三项。
  点大小按 $\bar{\mathrm{TPM}}$ 缩放（图例给出 size 参考）。
- burst 位点（满足 `--value-thresh` 方向与 `--signif-thresh`，规则传
  $\Delta\mathrm{TPM} \ge 0$、$\mathrm{padj} \le 0.05$、`--burst-sign up`）：深红
  `#C44E52` 大点（下行 `#2166AC`），zorder 最高。
- 高亮家族（`highlight_families`）位点：按家族着色，取 `HIGHLIGHT_PALETTE`
  顺序（橙 `#DD8452`、绿 `#55A868`、黄褐 `#CCB974`、浅蓝 `#64B5CD`、紫
  `#8172B3`、棕 `#937860`、粉 `#DA8BC3`、灰 `#8C8C8C`）；显著者不透明、白描边，
  不显著者淡化（alpha 0.25），图例条目写作 `<family> (opaque = significant, pale = not)`。
- 文字标注：在标记位点（burst + 高亮）中按 $|\Delta\mathrm{TPM}|$ 取前
  `label_top`（规则 10）个，标注亚家族名（ID 的首字段），带引线避让；
  `--ylabel` 为配置的 y 轴标题。
- 位点极多时背景点按 `--seed`（规则 0）下采样到 `--max-points`（默认 300000），
  被标记位点全部保留。
- 判读：整条染色体带整体抬高（大量位点 $\Delta$TPM > 0）表示该 TE 类型在全基因组
  范围被激活（"爆发"），而不只是个别插入位点。

**家族位点分布**（`TElocal/locus_box/{contrast}.locus_box.<fmt>`）

- 面板数由配置的 `families` 列表决定（数据驱动）：每个 family 模式一个面板，默认
  3 列（`ncols = 3`），行数随面板数增长；匹配到 0 个位点的模式仍占一个面板，画成
  带说明文字的占位面板，不会静默丢面板。
- 每面板：x = 分组（顺序 `--group-order`，规则传 control,experiment），y =
  entry 值（`normalize = log2tpm` 时 $\log_2(\mathrm{TPM}+1)$）；每组一个箱线图
  （`kind = box`，可换 `violin`），叠加抖动散点（每个点 = 一个 entry 的该组均值，
  `--point-jitter 0.12`、点大小 2.5、alpha 0.5）；分组配色按 `GROUP_PALETTE` 循环
  （`#4C72B0`、`#DD8452`、`#55A868`、`#C44E52`、`#8172B3`、`#937860`、`#64B5CD`、
  `#CCB974`）；x 刻度标签旋转 30°。
- 规则未传 `--test`，图上无显著性括号（引擎支持 `--test mannwhitney`，直接调 CLI
  时可用）。
- 判读：整箱整体上移（而非少数离群点）表示该亚家族位点在实验组普遍升高。

**亚家族柱状**（`TElocal/subfamily_bar/{contrast}.subfamily_bar.<fmt>`）

- 单画布分组柱状图，x = 各 family 模式，每个模式一组柱（顺序 control,experiment，
  配色同上）；柱高 = 组内样本均值，误差棒 = 组内样本标准差（ddof = 1），图例在右侧；
  y 轴标题来自配置（默认 `TPM`），`--yscale linear|log`。
- 规则未传 `--test`，默认无显著性括号；引擎开 `--test` 时调
  `bin/statistical_test.py::compare_groups` 自动选检验（t / Welch / Mann-Whitney，
  基于正态与方差检查），并调用 `statistical_plot` 的
  `draw_significance_bracket` / `p_to_star` 在每个柱簇上方按显示点偏移画带 `*`
  的括号（`--test-alpha 0.05`）。
- 判读：柱高代表亚家族总表达量（成员位点 TPM 之和），量化"幅度"；与
  locus_boxplot 的"分布"、manhattan 的"全局性"互补。

## 算法原理与统计设计

### 差异表达（DESeq2）

模块要回答的问题：给定对比的两组样本之间，哪些 TE 亚家族（TEcount）、哪些 TE
位点（TElocal）、哪些基因发生了显著表达变化？差异交付两个量——$\log_2$ 倍数变化
（效应量，进 `upDown` 表与全部图坐标）与校正 p 值（显著性，决定 `up`/`down`）。

1. 读矩阵，取两组样本列，按行均值 $> 5$ 过滤；
2. 按 ID 冒号段数拆出 `TE` 与 `Gene`，`Gene_TE` 保留全部；
3. `DESeq()`：median-of-ratios size factor → 离散度估计（mean 拟合，
   `fitType = "mean"`）→ GLM 拟合（`~ condition`）→ Wald 检验；
4. `results()` 取 `contrast = c("condition", "experiment", "control")` 输出
   `baseMean` / `log2FoldChange` / `lfcSE` / `stat` / `pvalue` / `padj`，并追加
   归一化计数列；
5. `ScreenFeature`：$|\log_2\mathrm{FC}| \ge 0.58$ 且 $\mathrm{padj} < 0.05$ 判显著，
   写 `upDown` 三张表；
6. `gene_id2name.py`：解析 GTF `gene` 行得 `gene_id → gene_name`（pickle 缓存按
   GTF path/size/mtime 验签），输出 `*.name.tsv`；
7. 图：PCA（Gene 子集 TMM-CPM）、火山/MA（阈值线 + top10 标注）、热图（显著行、
   行 Z-score、不聚类）。

统计假设与边界：

- 检验单元 = feature（一行）；DESeq2 负二项模型假设同组样本独立、离散度按均值拟合；
  每组至少 2 个样本才有组内离散度可估计。
- 显著性用 `padj < 0.05` 与效应量门槛 0.58 两个数并报；未做 LFC 收缩，低计数
  feature 的 $\log_2$FC 方差大（见 `lfcSE`）。
- 多重性：全表按 feature 做 BH（`padj`），属一个 family；未按类别单独校正。图上
  虚线是单 feature 的判定线，不是整体错误率控制。
- 低表达过滤（均值 5）是固定阈值、不随样本数缩放；样本量变化会改变过滤后的
  feature 集，跨对比比较 feature 数时需留意。
- `min_mean`、`lfc_cut`、`padj_cut`、`nlabel` 为引擎常量，未暴露为配置项。

### 位点图的计算链

- `.locInd` 是 TElocal Toolkit 的 pickled 位点索引：每染色体一棵 AVL 树，节点
  `__namelist` 存 `start → [(name_idx, end)]`，经 `getEleName` 还原为
  `name:family:class` 无链向 ID，与 DESeq2 结果表首列对齐；首次读入后写
  `<locInd>.parquet` 缓存；位点长度 $L_i = end - start$。
- Manhattan：每样本按位点长度算 RPK 再归一化为 TPM（见「核心口径」），组内均值得
  $\overline{\mathrm{TPM}}$，组间差为 $\Delta$TPM、组间均值为点大小；burst 判定
  = 方向阈值（规则 $\ge 0$）且 `padj` $\le 0.05$；高亮家族按位点 ID 的 `family`
  段匹配。
- 分布与柱状：家族匹配只按 ID 段（默认 `subfamily` 段，`exact` 匹配）；TPM 分母是
  该样本**所有**位点的 RPK 之和（含其他家族），所以同一 family 的 TPM 在
  manhattan / locus_box / subfamily_bar 之间口径一致；柱状误差棒按组内样本标准差
  （ddof = 1）。
- 规则层未开 `--test`，图上不含显著性检验；结论只描述分布位移与定量差异，不把图
  读成检验结论。

### 生物学意义

转座元件在发育、重编程与衰老等过程常成簇去抑制。亚家族或位点的表达变化有三层
信息：哪些变了（差异表、火山/MA、热图），是否成簇/全基因组一起抬头（Manhattan
上整条染色体带整体抬高 vs 个别尖峰），是分布整体位移还是少数极值（locus_boxplot
的分布）。三者共用同一份 DESeq2 结果与同一套位点 TPM 口径，保证表与图一致；
与基因差异表并置可区分"普遍转录激活"与"针对特定家族/位点的去抑制"，后者才适合
做机制推断。图与表只反映表达量层面的差异，不等同染色质状态或调控成因，也不把
显著性等同于效应大小（两者分列报告）。

## 参考文献

- Love MI, Huber W, Anders S. Moderated estimation of fold change and
  dispersion for RNA-seq data with DESeq2. *Genome Biology* (2014) 15:550.
  doi:10.1186/s13059-014-0550-8
- Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for
  differential expression analysis of digital gene expression data.
  *Bioinformatics* (2010) 26:139–140. doi:10.1093/bioinformatics/btp616
- Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical
  and powerful approach to multiple testing. *JRSS-B* (1995) 57:289–300.
- Jin S, et al. TEtranscripts: a package for including transposable elements in
  differential expression analysis of RNA-seq datasets. *Bioinformatics*
  (2015) 31:3593–3595. doi:10.1093/bioinformatics/btv422
- TElocal（TEtranscripts 套件的位点级计数与 `.locInd` 索引）：
  https://github.com/mhammell-laboratory/TEtranscripts
- Kolde R. pheatmap: Pretty Heatmaps (CRAN)：
  https://cran.r-project.org/package=pheatmap
