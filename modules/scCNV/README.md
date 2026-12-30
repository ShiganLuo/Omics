# scCNV — 单细胞 RNA-seq 拷贝数变异推断模块

从 scRNAseq 流程的注释 h5ad 出发，按基因组的基因顺序对表达矩阵做窗口平滑、
相对参考细胞推断拷贝数变化（inferCNV / CopyKAT 原理），输出逐细胞 CNV 嵌入与
burden、逐细胞类型/簇/染色体汇总表，以及染色体热图与 CNV 空间 UMAP。模块消费
scanpy 产物（auto h5ad 的注释与全基因 `raw` 表达，copykat 引擎另需 merged h5ad
的原始计数），不修改上游文件。

与 scanpy 模块 `advanced -C` 雏形的区别：那条路径吃的是 `_auto.h5ad`（只有
3000 个 HVG，窗口分辨率不足）、依赖环境里未安装的 `gtfparse`，且未在流程中
注册任何产物。本模块是独立模块：读 `raw` 全基因矩阵（实测 79195 基因）、
自带 GTF 解析（基因坐标 + 染色体名归一化）、有完整输出表/图/h5ad 与 node.py
注册。

## 模块输入输出与参数

### 输入

| 输入 | 来源 / config 键 | 形态与要求 |
|---|---|---|
| auto h5ad | `indir/<tissue>/<tissue>_<counter>_<h5ad_auto_suffix>.h5ad`（subworkflow 传 `indir` = combine h5ad 根目录，默认后缀 `auto`） | `obs` 含细胞类型注释列（默认 `cell_type`）、聚类列（默认 `leiden`）、`sample_id`；`obsm["X_umap"]` 必须存在；`raw` 槽为全基因 log1p(CP10K) 归一化矩阵（scanpy_auto 产物），缺 `raw` 时回退 `X` 并警告（仅限独立复用时有意义，HVG 子集分辨率太粗） |
| merged h5ad | `indir/<tissue>/<tissue>_<counter>_<h5ad_counts_suffix>.h5ad`（默认后缀 `merged`，仅 `method=copykat` 进 DAG） | `layers["counts"]`（或 `X`）为全基因原始整数计数矩阵；细胞按 obs 名与 auto h5ad 对齐 |
| GTF | `genome.gtf`（subworkflow 从 `genome.references.<genome>.gtf` 传入） | 基因级 GTF（GENCODE/Ensembl 风格，支持 `.gtf.gz`）；解析 `feature=="gene"` 行的 `gene_name`/`gene_id`/染色体/起止坐标 |
| 性染色体清单 | `genome.sex_chroms` | 与 `exclude_chromosomes` 一起构成排除集；未配置 `exclude_chromosomes` 时默认排除性染色体与线粒体（`chrM`） |
| 物种 | `genome.organism`（subworkflow 由 genome 键派生：GRCm39→mouse、GRCh38→human） | copykat 引擎必填 `human`/`mouse`；infercnv 引擎不使用 |
| 组织/计数通道 | `Params.scCNV.tissues`、`Params.scCNV.counters`（subworkflow 在 `enabled=true` 时用 `tissue_samples` 组织键与流程 counters 补齐） | 每个 `(tissue, counter)` 组合是一个独立运行单元 |
| 参考细胞类型 | `Params.scCNV.reference_categories` | 正常参考细胞的标签列表，须在 `reference_key` 列中存在；空列表 = 以全部细胞均值为参考（infercnvpy 会告警） |

缺失的输入文件在 Snakemake 建 DAG 期即报错（`_require` 点名 config 键），不会
跑到一半失败。染色体名统一归一化为 `chr1..chr22/chrX/chrY/chrM` 形式，scaffold
/patch 序列不参与 CNV 窗口。

### 输出

每个 `(tissue, counter)` 单元落到 `{outdir}/{tissue}/{counter}/`，文件以
`{tissue}_{counter}` 为前缀；`outdir` 由 subworkflow 设为
`{流程outdir}/stability/scCNV`，哨兵为 `{outdir}/scCNV.done`（node.py 注册点）。

| 文件 | 内容 |
|---|---|
| `{tissue}_{counter}_cnv_scores.tsv` | 逐细胞表：`cell`、`sample_id`、`<cluster_key>`、`<annotation_key>`、`cnv_leiden`、`cnv_score`、`cnv_burden`（copykat 引擎另有 `copykat_prediction`） |
| `{tissue}_{counter}_cnv_celltype_summary.tsv` | 逐细胞类型（`<annotation_key>`）：`n_cells`、`mean_cnv_burden`、`median_cnv_burden`、`sd_cnv_burden`；可选 `frac_burden_geq_threshold`（配置了 `burden_threshold` 时）、`frac_aneuploid`（copykat 引擎） |
| `{tissue}_{counter}_cnv_cluster_summary.tsv` | 逐 CNV 簇（`cnv_leiden`）：`n_cells`、`cnv_score`、`mean_cnv_burden`、`median_cnv_burden`、`top_cell_types`（簇内前 3 大细胞类型，`type: 数` 以 `; ` 连接） |
| `{tissue}_{counter}_cnv_celltype_chrom.tsv` | 逐细胞类型 × 染色体：`n_bins`、`mean_cnv`（有符号均值，增益正/缺失负）、`mean_abs_cnv`（绝对值均值）；仅 infercnv 引擎 |
| `{tissue}_{counter}_cnv_sample_summary.tsv` | 逐 `sample_id`：`n_cells`、`mean_cnv_burden`、`median_cnv_burden`、`sd_cnv_burden`（obs 无 `sample_id` 时写表头空表） |
| `{tissue}_{counter}_scCNV.h5ad` | slim CNV 对象：`obs`（含上游注释 + CNV 列）、`obsm`（`X_cnv`、`cnv_pca`、`cnv_umap`、`X_umap`）、`uns["scCNV"]`（参数与基因匹配统计）、`uns["cnv"]["chr_pos"]`；不重复存表达矩阵 |
| `{tissue}_{counter}_cnv_heatmap_celltype.<fmt>` | 细胞类型 × 染色体 bin 的组均值 CNV 热图（仅 infercnv） |
| `{tissue}_{counter}_cnv_heatmap_cnv_leiden.<fmt>` | CNV Leiden 簇 × 染色体 bin 的组均值 CNV 热图（仅 infercnv） |
| `{tissue}_{counter}_cnv_umap_celltype.<fmt>` | CNV 空间 UMAP，按细胞类型注释着色 |
| `{tissue}_{counter}_cnv_umap_cnv_leiden.<fmt>` | CNV 空间 UMAP，按 `cnv_leiden` 着色 |
| `{tissue}_{counter}_cnv_umap_burden.<fmt>` | CNV 空间 UMAP，按 `cnv_burden` 连续色标着色 |
| `{tissue}_{counter}_cnv_umap_expression_burden.<fmt>` | 转录组 UMAP（`X_umap`），按 `cnv_burden` 连续色标着色 |
| `{tissue}_{counter}_cnv_burden_by_celltype.<fmt>` | 各细胞类型 `cnv_burden` 水平箱线图（按中位数降序） |
| `{tissue}_{counter}_cnv_umap_copykat_prediction.<fmt>` | copykat 引擎：CNV 空间 UMAP 按二倍体/非整倍体判定着色 |
| `README.md` | 本次运行的口径记录（输入路径、参数、匹配基因数、细胞类型 burden 汇总、注意事项） |
| `{tissue}_{counter}_scCNV_run.sh` | 命令回执（无时间戳副本；时间戳副本落 `{OUTDIR_ROOT}/log/cmd/`） |

日志：`{logdir}/scCNV/{tissue}/{counter}/scCNV_run.log`；哨兵与结束日志在
`{logdir}/scCNV/`。

### 参数

模块 config 顶层键：`indir`、`outdir`、`logdir`、`ROOT_DIR`、`tissue_samples`
（组织→样本列表字典，`tissues` 缺省时取其键）、`genome`（`gtf` / `sex_chroms`
/ `organism`）、`env`、`Procedure.python`。分析参数位于 `Params.scCNV`，与引擎
CLI 一一对应：

| config 键（`Params.scCNV.*` 除注明外） | 引擎 CLI | 默认 | 说明 |
|---|---|---|---|
| `enabled` | — | `false` | true 时 node.py 注册 `scCNV.done`，规则进入 DAG |
| `method` | `-m/--method` | `infercnv` | 推断引擎：`infercnv`（表达窗口平滑 vs 参考，infercnvpy）\| `copykat`（贝叶斯非整倍体/亚克隆，infercnvpy R 桥） |
| `tissues` | — | `[]` | 组织列表；空则取 `tissue_samples` 的键 |
| `counters` | — | `[]` | 计数通道列表（如 `["scTE","cellranger"]`） |
| `h5ad_auto_suffix` | （拼输入路径） | `auto` | auto h5ad 文件名后缀 |
| `h5ad_counts_suffix` | （拼输入路径，copykat） | `merged` | 原始计数 h5ad 文件名后缀 |
| `gtf_gene_field`（`-I`） | `-I/--gtf-gene-field` | `auto` | GTF 与 var_names 的匹配字段：`auto`（按重叠多者选 `gene_name`/`gene_id`）\| `gene_name` \| `gene_id` |
| `annotation_key` | `-a/--annotation-key` | `cell_type` | obs 细胞类型注释列；缺失时依次回退 `cell_type`→`cluster_key`，均无则在聚类后回退 `cnv_leiden` |
| `cluster_key` | `-c/--cluster-key` | `leiden` | obs 表达聚类列（只进输出表；缺失则不出该列） |
| `reference_key` | `-r/--reference-key` | `cell_type` | 参考细胞类型所在 obs 列（缺失时用解析后的注释列） |
| `reference_categories` | `-R/--reference-categories`（多值） | `[]` | 正常参考标签列表（空格或逗号分隔均可）；空 = 全部细胞均值为参考 |
| `window_size` | `-w/--window-size` | `100` | inferCNV 滑动窗口基因数 |
| `step` | `-s/--step` | `10` | 窗口步长（基因数） |
| `lfc_clip` | `-l/--lfc-clip` | `3.0` | 相对参考 log 表达差的截断值 |
| `dynamic_threshold` | `-d/--dynamic-threshold` | `1.5` | 噪声阈值（平滑矩阵标准差的倍数）；`<=0` 或 `null` 关闭 |
| `chunksize` | `-z/--chunksize` | `1000` | inferCNV 每块处理细胞数（内存/速度权衡） |
| `exclude_chromosomes` | `-e/--exclude-chromosomes`（多值） | `[]` | 排除染色体列表；空 = 用 `genome.sex_chroms`（再缺省 `chrX`,`chrY`）+ `chrM` |
| `genome.sex_chroms`（顶层） | `-X/--sex-chromosomes`（多值） | `[]` | 性染色体名清单，与 `exclude_chromosomes` 合并排除 |
| `genome.organism` / `organism` | `-O/--organism` | 空 | copykat 物种（`human` \| `mouse`）；infercnv 不使用，copykat 缺失时报错 |
| `copykat_segmentation_cut` | `-q/--copykat-segmentation-cut` | `0.1` | CopyKAT 分段阈值（0–1，越大越宽松） |
| `copykat_distance` | `--copykat-distance` | `euclidean` | CopyKAT 距离度量 |
| `copykat_min_genes_chr` | `--copykat-min-genes-chr` | `5` | CopyKAT 每染色体最少基因数 |
| `copykat_cell_line` | `--copykat-cell-line` | `no` | CopyKAT 纯细胞系合成基线开关：`yes` \| `no` |
| `copykat_window_size` | `--copykat-window-size` | `25` | CopyKAT 最小窗口 |
| `cnv_pca_components` | `-p/--cnv-pca-components` | `50` | CNV 矩阵 PCA 维数（自动截到 min(细胞数, bin 数)-1） |
| `cnv_n_neighbors` | `-n/--cnv-n-neighbors` | `15` | CNV PCA 邻居数 |
| `cnv_leiden_resolution` | `-k/--cnv-leiden-resolution` | `1.0` | CNV 空间 Leiden 分辨率 |
| `burden_threshold` | `-t/--burden-threshold` | `null` | 可选 CNV burden 阈值；给定则细胞类型汇总多出 `frac_burden_geq_threshold` |
| `heatmap_vmax` | `-V/--heatmap-vmax` | `0.0` | 热图颜色上限；0 = 自动（组均值矩阵绝对值的 99 分位） |
| `formats` | `-f/--format`（可重复） | `["png"]` | 图件格式（png/pdf/svg/ps/eps/tif/tiff/jpg/jpeg/pgf/raw/rgba） |
| `dpi` | `-D/--dpi` | `300` | 位图分辨率 |
| `seed` | `-S/--seed` | `0` | PCA/邻居/Leiden/UMAP 随机种子 |
| （规则 threads） | `-T/--threads` | `4`（规则默认 8） | inferCNV 并行块数 / CopyKAT 线程 / 邻居计算线程 |
| （独立调用可选） | `-L/--log` | — | 日志文件路径；规则调用时传规则日志，由 run 块统一收集 |
| （顶层 `outdir`） | `-o/--out-dir` | `output` | 输出根目录（规则传入单元目录） |
| （派生） | `-x/--out-prefix` | — | 输出文件名前缀（规则传 `{tissue}_{counter}`） |
| （顶层 `indir` + 后缀） | `-i/--h5ad-auto` | — | auto h5ad 路径（规则拼好传入） |
| （顶层 `indir` + 后缀） | `-C/--h5ad-counts` | — | merged h5ad 路径（仅 copykat 规则传入） |
| （顶层 `genome.gtf`） | `-g/--gtf` | — | GTF 路径（规则拼好传入） |

工程细节：run 块导出 `OMP/OPENBLAS/MKL/NUMBA/VECLIB` 线程上限 = 规则线程预算；
环境 `conda: "scCNV.yaml"`，流程中 env 映射到 `scanpy.sif`（infercnvpy 0.6.1、
scanpy 1.11.5 已装；copykat 引擎另需 rpy2 + R copykat，当前 SIF 未装，
选 copykat 会得到明确的 ImportError 提示）。资源键 `resources.scCNV_run`
（默认 threads=8、mem_mb=32000）。

### 运行方式

经模块（推荐，回执/日志/资源按规范落盘）：

```bash
cd /data/16T/luosg/workflow/Omics
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
  ~/miniforge3/envs/smk/bin/python run_module.py -m scCNV \
  --snakefile modules/scCNV/scCNV.smk --config <cfg>.json --sdm apptainer
```

直接调用引擎（已有 auto/merged h5ad，只算一次 CNV）：

```bash
env -u PYTHONPATH apptainer exec --cleanenv --bind /data/16T \
  /data/16T/Database/env/scanpy/scanpy.sif \
  python modules/scCNV/bin/scCNV.py \
  --h5ad-auto .../Muscle/Muscle_scTE_auto.h5ad \
  --gtf /data/16T/Database/Reference/mouse/GENCODE/GRCm39/gencode.vM38.primary_assembly.basic.annotation.gtf \
  --out-dir out/Muscle/scTE --out-prefix Muscle_scTE \
  --reference-categories "Endothelial cell" "Fibroblast" \
  --annotation-key cell_type --cluster-key leiden \
  --format png --format pdf --dpi 300 --threads 8
```

## 核心口径

**基因位置**：GTF `gene` 行提供每个基因的 `chromosome`/`start`/`end`；同一
标识符在 GTF 中出现多次时整组丢弃（infercnvpy 同规则，日志报跳过数）；与表达
矩阵 var_names 的交集进入分析（实测小鼠 GTF 79195 个基因可匹配约 4–5 万个；
具体数见每单元 `README.md`）。

**推断 CNV 值**（infercnv 引擎）：对每个细胞 $c$ 与每个基因 $g$，取其表达值
$x_{cg}$（log1p(CP10K)），减参考细胞表达基线 $r_g$（单个参考为均值，多个参考
取上下界截断），截断到 $\pm \text{lfc\_clip}$，再在每条染色体内部按基因基因
组位置做滑动窗口均值（窗口 $W=100$ 基因、步长 $s=10$），随后按细胞减去该细胞
平滑值的中位数，并把绝对值小于 $\tau \cdot \sigma$（$\sigma$ 为全矩阵标准差，
默认 $\tau=1.5$）的噪声置 0。结果存为 `obsm["X_cnv"]`（细胞 × bin 稀疏矩阵）。

**CNV burden**（逐细胞，`cnv_burden`）：

$$\text{cnv\_burden}_c = \frac{1}{B}\sum_{b=1}^{B} \left| \text{CNV}_{c,b} \right|$$

其中 $B$ 为 bin 总数（各染色体窗口数之和），$\text{CNV}_{c,b}$ 为 `X_cnv` 元素。
单细胞示例：某细胞 $B=7065$ 个 bin，`X_cnv` 绝对值之和 248，则
$\text{cnv\_burden}=248/7065=0.0351$。

**CNV 簇分数**（`cnv_score`）：infercnvpy `tl.cnv_score` 定义，`cnv_leiden`
簇内全部细胞 CNV 矩阵元素的绝对值均值；同簇细胞取值相同。簇 0 有 300 个细胞、
$B=7065$，若簇内绝对值均值为 $0.040$，则 `cnv_score` 为 $0.040$。

**染色体均值**（`cnv_celltype_chrom.tsv`）：对某细胞类型 $G$ 的细胞集合与染色体
$k$ 的 bin 区间 $[a_k, b_k)$：

$$\text{mean\_cnv}_{G,k} = \frac{1}{n_G \cdot (b_k-a_k)} \sum_{c \in G} \sum_{b=a_k}^{b_k-1} \text{CNV}_{c,b}, \qquad
\text{mean\_abs\_cnv}_{G,k} = \frac{1}{n_G \cdot (b_k-a_k)} \sum_{c \in G} \sum_{b=a_k}^{b_k-1} \left|\text{CNV}_{c,b}\right|$$

$n_G$ 为该细胞类型细胞数。有符号均值区分增益（正）与缺失（负），绝对值均值
衡量幅度。

**copykat 引擎**：`obsm["X_cnv"]` 为 CopyKAT 的 5 Mb 窗口相对拷贝数矩阵；
`copykat_prediction` 为每细胞判定（`aneuploid` / `diploid` / `not.defined`）；
`cnv_burden` 与 `cnv_score` 的口径同上，只是 $\text{CNV}_{c,b}$ 来自 CopyKAT
矩阵。

单细胞走完全链（synth 测试数据，infercnv 引擎）：一个 aneuploid 细胞在 chr2
（400 基因、31 个窗口）有 3 倍增益表达 → 相对 `normal_ref` 参考的窗口平滑有
符号均值 `mean_cnv` 为 $+0.608$，chr3（0.4 倍）为 $-0.397$；全基因组
`cnv_burden` 为 $0.265$，而 `normal_ref` 细胞为 $0.000$。

## 结果解读

先看 `<annotation_key>_summary` 与 `cnv_cluster_summary`：`cnv_burden` 高、
且 CNV 簇内细胞类型富集明显的群体，才是候选的非整倍体/拷贝数变异群体；再看
染色体热图与 `cnv_celltype_chrom.tsv`，确认变异落在哪条染色体（红=相对参考
升高，蓝=降低）。

### 图像结构与元件含义

**染色体热图**（`cnv_heatmap_celltype` / `cnv_heatmap_cnv_leiden`）：纵轴为
分组（细胞类型按 `cnv_burden` 中位数降序；CNV 簇按簇号升序），标签带组内细胞
数 `n`；横轴按染色体自然顺序排列各窗口 bin（被 `exclude_chromosomes` 排除的染色体
不出现，默认排除性染色体与线粒体，故小鼠为 chr1–chr19），黑色细竖线分隔染色体，
刻度标染色体名（>12 条时自动旋转 45°）；颜色为组均值推断 CNV（`RdBu_r` 发散色标，
0 为白，正=红，负=蓝，范围对称 $\pm v_{\max}$，$v_{\max}$ 默认取组均值矩阵
绝对值的 99 分位，可用 `heatmap_vmax` 固定）；右侧 colorbar 标 `inferred CNV`
及单位说明。看图要点：整条染色体成块着红/蓝表示该组细胞相对参考存在整条
染色体级别的增益/缺失；零散弱信号多为细胞类型表达程序差异而非拷贝数事件。

**CNV 空间 UMAP**（`cnv_umap_*`）：坐标为 `X_cnv` 经 PCA→邻居图→UMAP
（`obsm["cnv_umap"]`），轴标 `UMAP1`/`UMAP2`，保留刻度、无网格。四张图只换
着色：`celltype` 按注释类别（`tab20` 调色板，图例标 `类别 (n=细胞数)`）、
`cnv_leiden` 按 CNV 簇、`burden` 按 `cnv_burden` 连续色标（`viridis`）、
`expression_burden` 用转录组 `X_umap` 坐标按 `cnv_burden` 着色。看要点：CNV
簇把细胞按 CNV 谱分开，若某注释类别集中在高 burden 的 CNV 簇内，提示该类别
存在拷贝数变异；与表达 UMAP 对照可区分"表达分支"与"拷贝数分支"。

**burden 箱线图**（`cnv_burden_by_celltype`）：纵轴为细胞类型（按中位数降序，
标签带 `n`），横轴为 `cnv_burden`；箱体为四分位距、中位线加粗、须为 1.5 倍
IQR 范围，不画离群点（细胞数大）。看要点：箱体整体右移的细胞类型 burden
更高；细胞数少的组解释需谨慎。

**copykat 预测 UMAP**（仅 copykat）：`cnv_umap_copykat_prediction` 按
`copykat_prediction` 着色，图例三类判定及其细胞数。

## 算法原理与生物学意义

要解决的问题：单细胞转录组没有直接测序拷贝数，但细胞基因组的拷贝数改变会
按基因位置成段地抬高/压低表达；把表达按基因组坐标做窗口平滑并与正常参考比较，
就能把这种成段的表达偏移读成相对的拷贝数改变，用于识别非整倍体细胞、拷贝数
变异细胞群及其染色体分布（如干细胞培养中的核型异常、肿瘤样本中的恶性细胞）。

步骤与交付物对应：

| 步骤 | 做法 | 交付物 / 表列 |
|---|---|---|
| 基因定位 | 解析 GTF `gene` 行，染色体名归一化到 `chr*`，丢弃 scaffold 与重名符号 | `uns["scCNV"]["match_stats"]`、每单元 README 输入段 |
| 参考与平滑 | inferCNV 原理：$x_{cg} - r_g$ → 截断 → 每染色体窗口均值（$W$ 基因、步长 $s$）→ 按细胞减中位数 → 噪声置 0 | `obsm["X_cnv"]`、热图、`cnv_celltype_chrom.tsv` |
| 逐细胞 burden | 对全部 bin 取绝对值均值 | `cnv_scores.tsv` 的 `cnv_burden`、箱线图、两个 UMAP |
| CNV 空间聚类 | `X_cnv` → PCA（`cnv_pca_components`，自动截断）→ 邻居（`cnv_n_neighbors`）→ Leiden（`cnv_leiden_resolution`）→ UMAP；簇内绝对值均值作 `cnv_score` | `cnv_leiden`、`cnv_score`、`cnv_cluster_summary.tsv`、CNV UMAP、CNV 簇热图 |
| 汇总 | 按细胞类型 / 样本 / CNV 簇 / 染色体分组聚合 | `cnv_celltype_summary.tsv`、`cnv_sample_summary.tsv`、`cnv_cluster_summary.tsv`、`cnv_celltype_chrom.tsv` |
| 可选 copykat 引擎 | CopyKAT 贝叶斯模型（5 Mb 基因组窗口，二倍体/非整倍体判定与亚克隆） | `copykat_prediction`、`frac_aneuploid`、预测 UMAP |

设计选择与边界：
- **输入必须是全基因表达**：窗口按基因顺序滑动，HVG 子集（3000 基因）会把
  基因组打成稀疏且非均匀的窗口，因此引擎优先用 `raw` 槽并记录匹配基因数；
  auto h5ad 缺 `raw` 时回退 `X` 并告警。
- **参考细胞的选择决定数值方向**：`reference_categories` 指定正常细胞类型时
  相对该基线计算；留空则相对全部细胞均值，高/低表达在组织内互相抵消，只适合
  无明显正常参照的探索。`reference_categories` 有标签在 obs 中不存在时报错并
  列出可选集合。
- **排除性染色体与线粒体**：性染色体剂量与线粒体表达不反映常染色体拷贝数
  变异，默认与 `genome.sex_chroms` 一起排除（可用 `exclude_chromosomes` 覆盖）。
- **无假设检验**：本模块只产出描述性读数（均值/中位数/比例），不做组间检验；
  `burden_threshold` 只是可选的比例切点，不附显著性。
- **推断而非测量**：inferCNV/CopyKAT 的数值是相对参考的窗口平滑表达差，不是
  绝对拷贝数；受细胞类型特异表达程序（免疫球蛋白、HLA、性染色体基因簇）、
  细胞周期与批次差异混杂，方向性结论应结合 DNA 层 CNV/SV 检出或核型验证。
- **copykat 引擎的依赖边界**：需 rpy2 + R copykat/stringr 与 `organism`；
  当前流程 SIF 只装 infercnvpy，选 copykat 会在引擎启动阶段得到明确
  ImportError。

生物学意义：cnv_burden 与染色体均值刻画的是细胞群体中"基因组失衡的存量
读数"——非整倍体或成段拷贝数改变会整条染色体/染色体臂地抬高或降低对应基因
的表达窗口。跨样本、跨细胞类型比较 burden 分布与 CNV 簇组成，可以观察不同
培养条件/疾病状态下非整倍体细胞比例与拷贝数变异负荷的差异，以及变异发生的
染色体偏好（与 DNA 层 CNV 分段、FGA 等指标互为跨组学参照）。

## 参考文献

- inferCNV 方法与原理：Patel AP et al. *Single-cell RNA-seq highlights
  intratumoral heterogeneity in primary glioblastoma*. Science, 2014.
  DOI: 10.1126/science.1254257；inferCNV 软件仓库
  <https://github.com/broadinstitute/inferCNV>。
- infercnvpy（本模块默认引擎实现，0.6.1）：<https://github.com/icbi-lab/infercnvpy>，
  文档 <https://infercnvpy.readthedocs.io/>。
- CopyKAT 方法与判定：Gao R et al. *Delineating copy number and clonal
  substructure at single-cell resolution using CopyKAT*. Nature Biotechnology,
  2021. DOI: 10.1038/s41587-020-00747-1；rpy2 桥接见 infercnvpy
  `tl.copykat`。
- scanpy 单细胞分析（0.6.1 环境内 1.11.5）：Wolf FA et al. *SCANPY:
  large-scale single-cell gene expression data analysis*. Genome Biology, 2018.
  DOI: 10.1186/s13059-017-1382-0。
