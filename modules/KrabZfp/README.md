# KrabZfp — KRAB-ZFP 基因集跨细胞类型定量模块

对上游 scRNA-seq pseudobulk 产出计算 KRAB-ZFP 基因集在每个
(tissue, cell_type) 的 CPM 丰度、control/experimental 两组均值与比值，抽取上游
DESeq2 表的逐基因统计并做基因集层面的秩检验，另出焦点基因（如 KRAB-ZFP
辅因子）计数与统计表；输出四张 TSV 与两版图（双面板、单面板）。
两个规则：`krabzfp_run`（引擎一次调用产出全部表与图）与收尾 `krabzfp_result`
（只声明 input，供 subworkflow `use rule` 引用）。引擎
`bin/krab_zfp_quant.py` 与基因集构建脚本 `bin/build_krab_zfp_geneset.py` 均自包含。

运行环境为 python + numpy + pandas + scipy + matplotlib，复用镜像
`function.sif`（探针：四依赖 import 全覆盖；引擎 `--help` 与样例实跑在容器内
通过），经模块 config 的 `env.KrabZfp` 显式映射。

现状：模块已通过 `--list-rules`、`--test dag`、`--test shell` 与真实数据实跑
（见 §1.5），但**尚未接入 `subworkflow/scRNAseq.smk` / `node.py` /
`config/scRNAseq.json`**，目前以 `run_module.py` 独立运行；接线时需要上游
`pseudobulk_dir`、细胞类型名册 `cell_types_file` 与 `sample_groups` 三个来源
的字段定义，待确认后再接线。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入(config 键) | 形态与要求 |
|---|---|
| `pseudobulk_dir`(顶层键) | 上游 pseudobulk 根目录；引擎按 `<pseudobulk_dir>/<tissue>/[<counter>/]pseudobulk_counts_gene/<tissue>_<cell_type 空格换下划线>_counts.csv` 读计数表、按 `<pseudobulk_dir>/<tissue>/[<counter>/]deg_pseudobulk_gene/all_pseudobulk_DEG.csv` 读 DEG 表 |
| `counter`(顶层键) | 组织目录与 `pseudobulk_*` 之间的中间目录名（如 `scTE`）；空串 = 无中间目录 |
| `cell_types_file`(顶层键) | 细胞类型名册 TSV，必须含 `tissue`、`cell_type` 两列（其余列忽略；重复行合并；表中不在 `Params.KrabZfp.tissues` 里的行忽略） |
| `sample_groups`(顶层键) | `group -> [样本名]` 字典；可列出整个队列的样本（各组织样本名常带组织前缀），某细胞类型计数表中不存在的名字自动忽略，但对比的两个组在该表各须至少命中 1 个样本 |
| `Params.KrabZfp.geneset` | 基因集 GMT（取首行第 3 列起的符号；与计数表基因列取交集） |
| `Params.KrabZfp.tissues` | 组织标签列表（顺序 = 表行与图上组织分组顺序） |
| `Params.KrabZfp.design` / `contrast` | DEG 对比键前缀与 `[control, experimental]` 两个组名；对比键拼法 `"{design}.{tissue 小写}_{control}_vs_{tissue 小写}_{experimental}"`（例：`WT_CKO_TRA.intestine_WT_vs_intestine_CKO`） |
| `Params.KrabZfp.focal_genes` | 单独报告原始计数与统计的焦点基因符号列表（每个焦点基因必须在每个细胞类型的 DEG 表中可查，否则报错） |

**数据要求（必须）**：计数表列含 `sample, cell_type, n_cells, n_counts` 与基因列；
DEG 表列含 `gene, cell_type, comparison, baseMean, log2FC, lfcSE, pval, pval_adj,
significant`；文件名中的 `cell_type` 空格统一替换为下划线。规则 `input:`
经 `krabzfp_inputs` 逐行读 `cell_types_file` 声明全部计数表、DEG 表与 GMT，
缺文件在建 DAG 期即 `MissingInputException`。

### 1.2 输出

```
{outdir}/krab_zfp_summary_by_celltype.tsv   # 逐 (tissue, cell_type) 汇总量
{outdir}/krab_zfp_stats.tsv                 # 基因集基因 × 细胞类型的 DESeq2 统计（4,896 行/本数据）
{outdir}/krab_zfp_deg_significant.tsv       # pval_adj < padj_cutoff 的行
{outdir}/krab_zfp_focal_genes.tsv           # 焦点基因计数与统计
{outdir}/{basename}.{fmt}                   # 双面板图（左 CPM 配对、右 log2 比值）
{outdir}/{basename}_panel.{fmt}             # 单面板图（仅左面板，论文 C 面板用）
{outdir}/krabzfp_run.sh                     # 无时间戳回执，每次覆盖
```

- 日志 `{logdir}/KrabZfp/krabzfp_run.log`、benchmark
  `{logdir}/KrabZfp/krabzfp_run.benchmark.tsv`（纯多样本模块，subworkflow 把
  `logdir` 指到 group 分段）；时间戳回执按「命令回执双写」落到
  `{OUTDIR_ROOT}/log/cmd/`。跨样本固定名回执，含五个线程环境变量 + 一条引擎命令。
- 其余 config 键（`indir` / `ROOT_DIR` / `tmp_dir` / `outfiles` / `samples` /
  `genome`）是流程基础设施按仓库契约填写，不参与引擎传参。

### 1.3 参数

config 位于 `Params.KrabZfp`，与引擎 CLI 对应：

| config 键 | 引擎 CLI | 模板默认 | 说明 |
|---|---|---|---|
| `pseudobulk_dir`(顶层) | `-c` | `path/to/pseudobulk` | 必填，path=dir |
| `counter`(顶层) | `-k` | `scTE` | 中间 counter 目录名，空串 = 无 |
| `cell_types_file`(顶层) | `-C` | `path/to/cell_types.tsv` | 必填，path=file |
| `sample_groups`(顶层) | `-G`(JSON) | `{}` | group→[samples]，JSON 直传 |
| `geneset` | `-g` | `path/to/geneset/KRAB_ZFP_mouse.gmt` | 必填，path=file |
| `tissues` | `-t`(多值) | `["Intestine","Lung","Muscle"]` | 组织顺序 |
| `design` | `-D` | `WT_CKO_TRA` | 对比键设计前缀 |
| `contrast` | `-V`(两个值) | `["WT","CKO"]` | `[control, experimental]`，决定比值方向与轴/图例标签 |
| `focal_genes` | `-F`(多值) | `["Trim28","Setdb1","Atf7ip","Zfp809"]` | 焦点基因 |
| `basemean_min` | `-B` | `10.0` | 进入秩检验与显著计数的 baseMean 下限 |
| `padj_cutoff` | `-P` | `0.05` | 显著基因 pval_adj 阈值 |
| `basename` | `-b` | `krab_zfp_expression` | 图前缀；单面板图后缀 `_panel` |
| `formats` | `-f`(多值) | `["png"]` | 支持 `png pdf svg ps eps tif tiff jpg jpeg pgf raw rgba` |
| `dpi` | `-d` | `300` | 位图分辨率 |
| `tissue_colors` | `-K`(JSON) | `{}` | 组织→颜色覆盖；空 = 内置配色 + 回退色板 |

### 1.4 直接调用引擎

```bash
python bin/krab_zfp_quant.py -c <pseudobulk_dir> -k scTE -C <cell_types.tsv> \
    -g <geneset.gmt> -G '{"WT":["..."],"CKO":["..."]}' -t Intestine Lung Muscle \
    -D WT_CKO_TRA -V WT CKO -F Trim28 Setdb1 Atf7ip Zfp809 -B 10.0 -P 0.05 \
    -o <outdir> -b krab_zfp_expression -f png -d 300
```

基因集构建脚本：

```bash
python bin/build_krab_zfp_geneset.py -c <counts.csv> --taxon 10090 \
    -o KRAB_ZFP_mouse.gmt -t krab_zfp_gene_set.tsv
# 离线复建加 -u <uniprot_export.tsv>（字段 gene_primary,gene_names,protein_name）
```

### 1.5 本项目实际运行（luancao_mouse scRNAseq diff）

- 输入：`pseudobulk_dir = /data/16T/luosg/output/luancao_mouse/scRNAseq/diff/pseudobulk`，
  `counter = scTE`，
  `cell_types_file = /data/16T/luosg/output/luancao_mouse/scRNAseq/diff/overlap/CKO_3tissue/te_shared_expression_source.tsv`（18 个 (tissue, cell_type)，取自图 20B 的细胞类型名册），
  `geneset = /data/16T/Database/Reference/geneset/KRAB_ZFP_mouse.gmt`
- config：`/data/16T/luosg/output/luancao_mouse/scRNAseq/diff/overlap/CKO_3tissue/krab_zfp_module_config.json`
  （有效配置副本落在 `{outdir}/KrabZfp.config.json`）
- 命令：

```bash
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
  ~/miniforge3/envs/smk/bin/python run_module.py -m KrabZfp \
  --config /data/16T/luosg/output/luancao_mouse/scRNAseq/diff/overlap/CKO_3tissue/krab_zfp_module_config.json \
  -o /data/16T/luosg/output/luancao_mouse/scRNAseq/diff/overlap/CKO_3tissue/krab_zfp_module \
  --sdm --target krabzfp_result -t 2
```

- 产出：`/data/16T/luosg/output/luancao_mouse/scRNAseq/diff/overlap/CKO_3tissue/krab_zfp_module/`
  下四张表与两版图；数值与先前的独立脚本产出逐项相等（`cpm_control` /
  `cpm_experimental` / `log2ratio_experimental_vs_control` / `shift_median_log2FC` /
  `mwu_p` / `n_sig_geneset` 最大差 0；`krab_zfp_stats.tsv` 4,896 行 log2FC 最大差 0；
  显著行 43；焦点表 72 行计数与 log2FC 最大差 0）。
- 测试样例：`module_test/KrabZfp_KrabZfp/config.json` + 夹具
  `assests/test/data/krabzfp/`（1 组织 2 细胞类型，对比组名 `Ctrl`/`Exp`，
  用非 `WT`/`CKO` 组名验证参数化）；`run_module.py --test dag`、`--test shell`
  通过，夹具上容器内实跑产出全部四表与两图。

## 2. 核心口径

### 2.1 KRAB-ZFP 基因集的筛选（`bin/build_krab_zfp_geneset.py`）

**不使用基因符号前缀筛选**。按 `Zfp*`/`Zkscan*`/`Zik*` 之类前缀取小鼠基因在本计数
矩阵中得到 434 个符号，但其中包含大量非 KRAB 的 C2H2 基因且恰是表达量最高的一批
（Zfp706、Zfp207、Zfp91、Zfp148 等均无 KRAB 域）；该口径下的"家族 CPM"由这些非
KRAB 基因主导，家族层面的秩检验也随之失真。因此基因集按**蛋白结构域注释**筛选：

1. 查询 UniProtKB：`organism_id:10090` 同时带 Pfam `PF01352`（KRAB 域）与
   `PF00096`（zf-C2H2 域）的条目，走 REST 流式端点
   `https://rest.uniprot.org/uniprotkb/stream`，字段
   `gene_primary,gene_names,protein_name`（小鼠当前返回 731 个条目）。
2. 对每个条目取 `gene_names` 全部同义名（含 `gene_primary`）按空白切词，与计数
   矩阵的基因列（本数据 77,969 个符号，含 GENCODE 符号与 lncRNA/Gm 等）求交集；
   UniProt 部分条目用 `Znf568` 一类人类化写法而 GENCODE 用 `Zfp568`，交点匹配
   依赖同义名列才能落全（仅用 `gene_primary` 会漏 10+ 个常见符号）。
3. 交集去重得到 **340 个 GENCODE 符号**，写成单行 GMT
   `/data/16T/Database/Reference/geneset/KRAB_ZFP_mouse.gmt`（首行：名称、来源
   描述、340 个符号）与逐符号来源表（`symbol / uniprot_primary / gene_names /
   protein`）。
4. 复建验证：脚本在 `-u` 本地导出与在线查询两种模式下均复现同一 340 个符号。

**边界与限制**：只纳入 UniProt 有 Pfam 域注释的蛋白（未注释域的同源基因会漏）；
同义名交集可能带入极少数别名称呼（以 UniProt 官方同义名表为约束，逐符号可查
来源表）；KRAB 域+锌指域是结构域证据，不等价于该蛋白结合了本研究所关注的 TE。

**焦点基因**（`focal_genes`）不属于该 340 个 KRAB-ZFP：Trim28、Setdb1、Atf7ip
是 KAP1/TRIM28–SETDB1 辅因子复合体（无 KRAB 域，不在 PF01352 命中集里）；Zfp809
是家族成员（在 340 内），因文献直接相关单独报告。是否单独报告以及报告谁由 config
的 `focal_genes` 决定，代码不含名单。

### 2.2 基因集 CPM 与组均值

单个 pseudobulk 样本 $s$ 的基因集计数比例为以全部基因计数为分母的 CPM
（counts per million）：

$$\mathrm{CPM}_{s} = \frac{\sum_{g \in G \cap U} c_{gs}}{\sum_{g \in U} c_{gs}} \times 10^{6}$$

$G$ 为 GMT 基因集，$U$ 为该细胞类型计数表的基因列（分母为全部基因计数），
$c_{gs}$ 为样本 $s$ 中基因 $g$ 的计数。control 与 experimental 的组 CPM 取各自
样本的算术平均（表 `cpm_control` / `cpm_experimental`，`_sd` 为样本标准差），
`log2ratio_experimental_vs_control` = $\log_2(\mathrm{CPM}_{\mathrm{exp}} /
\mathrm{CPM}_{\mathrm{ctrl}})$。该值为不加权求和，高表达的少数成员决定其大小。

**单观察示例（Intestine / Paneth cell）**：control 组 3 个 pseudo-replicate 的
$\mathrm{CPM}$ 均值 322.46，experimental 组 1,475.75，比值为 4.577，取
$\log_2$ 得 +2.194（表内该行 `cpm_control = 322.46`、`cpm_experimental = 1475.75`、
`log2ratio_experimental_vs_control = 2.194`）。

### 2.3 逐基因统计与基因集秩检验

- `krab_zfp_stats.tsv`：从上游 DEG 表取该 tissue 的对比行、该 `cell_type`，保留
  `gene ∈ G ∩ U` 的行，列为 `baseMean / log2FC / lfcSE / pval / pval_adj /
  significant`（不改写上游数值）；`krab_zfp_deg_significant.tsv` 为其中
  `pval_adj < padj_cutoff` 的行。
- 秩检验：对 `baseMean ≥ basemean_min` 的基因，取 $A$ = 基因集基因的 `log2FC`、
  $B$ = 其余基因的 `log2FC`，做双侧 Mann-Whitney U 检验（表 `mwu_p`），效应量
  `shift_median_log2FC` $= \operatorname{median}(A) - \operatorname{median}(B)$
  （$A$ 或 $B$ 少于 3 个基因时为 NA）。`n_geneset_tested` 为 $|A|$；
  `n_sig_geneset` 及其 up/down、`n_strict_geneset`（$|log2FC| \ge 1$）只统计
  `baseMean ≥ basemean_min` 且 `pval_adj < padj_cutoff` 的基因集基因。
- 检出计数：`n_geneset_genes` = $|G \cap U|$；
  `n_geneset_detected_{control,experimental}` = 对应组样本中原始计数之和 $> 0$
  的基因集基因数。
- 焦点基因表：`baseMean / log2FC / pval_adj` 取自同一 DEG 行，`counts_control` /
  `counts_experimental` 为对应组样本中该基因原始计数之和。

## 3. 结果解读（图像结构与元件含义）

两版图使用同一套视觉语言，均不标显著性星号：

- 行（纵轴）：每个 (tissue, cell_type) 一行，组织顺序 = `tissues`，组织内按
  `log2ratio_experimental_vs_control` 从高到低自上而下；行标签为 `cell_type`，
  组织名竖排在左侧留白处、以同一组织色加粗显示并用浅灰横线分隔组织块。
- 颜色：按组织区分（`tissue_colors` 覆盖 > 内置 `Intestine/Lung/Muscle` 配色 >
  回退色板）；同一行内 control 与 experimental 共享组织色。
- 左面板（`*_panel.*` 只有此面板；双面板图的左子图同为该面板）：横轴为
  `KRAB-ZFP family counts (CPM, log scale)`（对数刻度），空心圆 = control、实心
  圆 = experimental，同行两点以细线相连；图例在右下空白处。两点的水平距离即
  CPM 比值大小。
- 右面板（仅双面板图）：横轴 `log2(CKO / WT), CPM`（组名取自 `contrast`），每行
  一条自 0 出发的短棒 + 圆点。

**看图要点**：左面板读 CPM 的绝对水平与配对差异方向；右面板读比值。CPM 为求和
后的净变化，可以被高丰度成员的反向变化抵消，因此"CPM 比值接近 0"不等价于"家族
基因整体无变化"——后者看表 `krab_zfp_summary_by_celltype.tsv` 的
`shift_median_log2FC` 与 `mwu_p`（§2.3、§4）。图上不画显著性标记，显著性读表。

## 4. 算法原理与统计设计

**实现（`bin/krab_zfp_quant.py`，自包含）**：`parse_args` → `validate_formats` →
`load_gmt` / `load_cell_types` → 逐 tissue `load_deg_table`（`comparison_key`
拼键）→ 逐 (tissue, cell_type) `compute_cell_type`（读计数表，`group_samples`
解析对比样本，计算 CPM 与检出、调 `rank_test`，`build_focal_rows` 取焦点行）→
`write_tables` → `order_rows` 定行序 → `resolve_colors` → `draw_paired` /
`draw_ratio` 绘面板 → `add_tissue_labels` 注组织块 → `save_figure` 按 formats
逐格式落盘（`_panel` 版只调 `draw_paired` 与注记）。读取/规范化各只写一次，
向量化 pandas 运算，无逐行循环；`main()` 仅编排。

**统计设计**：

- 原假设（秩检验）：$H_0$：该细胞类型中基因集基因（`baseMean ≥ basemean_min`）
  的 `log2FC` 分布与其余同阈值基因的 `log2FC` 分布相同（双侧 Mann-Whitney U）；
  独立单元是**基因**而非样本。
- 选择理由：scRNA 3′ 计数对低表达 KRAB-ZFP 检出有限（本数据 18 个细胞类型中可检验
  数 0–192），单基因检验功效低而逐个解读易噪声主导；秩检验问的是"家族成员方向是否
  整体偏离其余基因"，对绝对丰度不敏感；效应量与 p 分开报（`shift_median_log2FC`
  对 `mwu_p`）。
- 多重性与边界：每个细胞类型各做 1 次检验、共 18 次，不做跨细胞类型校正，
  `mwu_p` 为原始 p；上游 DESeq2 的 `pval_adj` 沿用其 BH 校正。每组仅 1 个生物学
  样本，3 个 pseudo-replicate 只反映亚抽样离散度，全部 p 值为名义显著，不能外推到
  个体差异；秩检验不说明单个基因显著，也不说明因果机制。
- 确定性与复杂度：行序、配色、输出列序均由 config 与数据决定；单次运行 O(细胞类型数
  × 表规模)，线性扫描全部输入表，无随机数。

**生物学意义**：KRAB-ZFP 是 KAP1(TRIM28)–SETDB1 依赖的逆转座子/ERV 抑制因子，
如 ZFP809 对 VL30/MMVL30 的沉默。该模块把家族丰度与逐基因统计放在同一视图里，
用于检验"某类 ERV 的去抑制是否伴随 KRAB-ZFP 或其辅因子表达下降"：若家族 CPM 与
逐基因分布均无下降、辅因子计数不变，则去抑制更可能来自活性/占位、靶位点表观状态
或组织转录程序等转录后层面，而非控制因子本身的表达量减少；模块只给转录层证据，
不作机制或因果结论（机制讨论见项目输出目录的 README_krab_zfp.md）。

## 5. 参考文献

- Wolf G, Yang P, Füchtbauer A C, et al. The KRAB zinc finger protein ZFP809 is required to initiate epigenetic silencing of endogenous retroviruses. Genes & Development, 2015, 29(5): 538-554. DOI: 10.1101/gad.252767.114.
- Ecco G, Cassano M, Kauzlaric A, et al. Transposable elements and their KRAB-ZFP controllers regulate gene expression in adult tissues. Developmental Cell, 2016, 36(6): 611-623. DOI: 10.1016/j.devcel.2016.02.024.
- UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023. Nucleic Acids Research, 2023, 51(D1): D523-D531. DOI: 10.1093/nar/gkac1052.
- Mistry J, Chuguransky S, Williams L, et al. Pfam: The protein families database in 2021. Nucleic Acids Research, 2021, 49(D1): D412-D419. DOI: 10.1093/nar/gkaa913.
- Frankish A, Diekhans M, Jungreis I, et al. GENCODE 2021. Nucleic Acids Research, 2021, 49(D1): D916-D923. DOI: 10.1093/nar/gkaa1087.
- Love M I, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology, 2014, 15: 550. DOI: 10.1186/s13059-014-0550-8.
