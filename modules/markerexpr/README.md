# markerexpr — marker 表达查看模块

按 marker panel 查看任意细胞选择（特定组织的整个 h5ad、某个 Leiden cluster、
或指定 barcode 列表）的表达情况：输出一张 marker x 选择的 dotplot 和一张逐基因
统计表。marker 面板由参数提供，不绑定任何固定基因集。

## 1. 模块输入输出与参数（怎么跑）

### 1.1 输入

每个查询（query）指向一个 scanpy h5ad（scRNAseq 流程 `common/5_combine_h5ad/
{tissue}/{tissue}_scTE_auto.h5ad` 形态，或任何带 obs 注释的 h5ad）。表达量读
h5ad 的 `raw` 槽（全基因 log-normalized 矩阵）；`raw` 缺失时回退 `X` 并在日志
与随图 README 中声明。细胞选择在 `obs` 上完成：`cluster` 用 `cluster_col` 列
（默认 `leiden`），`cells`/`cells_file` 用 `obs_names` barcode。

配置入口 `Params.markerexpr.queries` 是查询表（query 名 = 输出子目录名，需
文件名安全、不含 `/`）：

```json
"Params": {
  "markerexpr": {
    "enabled": true,
    "formats": ["png", "pdf"],
    "queries": {
      "q6_leiden12": {
        "h5ad": "/data/16T/luosg/output/luanchao_mulatta/scRNAseq/common/5_combine_h5ad/ovaries/ovaries_scTE_auto.h5ad",
        "cluster": "12",
        "cluster_col": "leiden",
        "marker_file": "/abs/path/q6_marker_panel.tsv",
        "label": "ovaries Leiden 12",
        "vmin": 0.0,
        "vmax": 1.8
      }
    }
  }
}
```

`marker_file` 为 TSV：每行 `category<TAB>gene`，行序即图上自上而下的行序，
category 交界画分隔线；`#` 开头行与字面表头 `category<TAB>gene` 跳过。
`markers`（基因列表）与 `marker_file` 至少给一个，两者同给时列表基因排在
panel 之后、归入 `marker_category`（默认 `markers`）。

填写清单（每个 query 的键）：

| 键 | 必填 | 取值 |
|---|---|---|
| `h5ad` | 是 | scanpy h5ad 绝对路径 |
| `cluster` | 否 | cluster id（与 `cells`/`cells_file` 二选一；均缺省 = 整个 h5ad） |
| `cluster_col` | 否 | cluster id 所在 obs 列，默认 `leiden` |
| `cells` | 否 | barcode 列表（与 `cluster` 互斥） |
| `cells_file` | 否 | barcode 文件，每行一个 |
| `markers` | 否 | 基因列表 |
| `marker_file` | 否 | category/gene TSV 路径 |
| `marker_category` | 否 | `markers` 列表基因的类别名，默认 `markers` |
| `label` | 否 | x 轴组名；缺省由选择自动派生（`leiden 12` / `cells (n=N)` / `all cells`） |
| `vmin` / `vmax` | 否 | 颜色尺度；`vmax` 缺省按数据取 0.2 网格上取整 |

### 1.2 输出

每个 query 写入 `{outdir}/{query}/`：

| 文件 | 内容 |
|---|---|
| `{query}_dotplot.<fmt>` | dotplot，每种 `formats` 一份 |
| `{query}_expression.tsv` | 逐基因 category/gene/n_cells/pct_expressing/mean_expression |
| `README.md` | 本次运行的方法口径记录（参数、统计口径、基因匹配结果） |
| `markerexpr_run_{query}.sh` | 本次运行的命令回执（无时间戳副本） |

### 1.3 参数表

| config 键 | 引擎 CLI | 默认值 | 说明 |
|---|---|---|---|
| （各 query）`h5ad` | `--h5ad` | 必填 | 表达与注释来源 |
| （各 query）`cluster` | `--cluster` | 无 | 选择 cluster id |
| （各 query）`cluster_col` | `--cluster-col` | `leiden` | cluster id 列 |
| （各 query）`cells` | `--cells ...` | 无 | 显式 barcode（空格/逗号分隔） |
| （各 query）`cells_file` | `--cells-file` | 无 | barcode 文件 |
| （各 query）`markers` | `--markers ...` | 无 | 基因列表（空格/逗号分隔） |
| （各 query）`marker_file` | `--marker-file` | 无 | category/gene TSV |
| （各 query）`marker_category` | `--marker-category` | `markers` | 列表基因类别名 |
| （各 query）`label` | `--label` | 由选择派生 | x 轴组名 |
| （各 query）`vmin` | `--vmin` | `0` | 颜色下限 |
| （各 query）`vmax` | `--vmax` | 按数据 | 颜色上限 |
| `Params.markerexpr.formats` | `--format`（可重复） | `["png"]` | 出图格式；全部 query 共用 |
| `Params.markerexpr.enabled` | — | `false` | node.py 是否注册该模块产物 |
| `Procedure.python` | 引擎解释器 | `python` | 一般经容器执行，不需要改 |

### 1.4 运行方式

经模块（推荐，回执/日志/资源按规范落盘）：

```bash
cd /data/16T/luosg/workflow/Omics
env -u PYTHONPATH PATH="$HOME/miniforge3/envs/smk/bin:$PATH" \
  ~/miniforge3/envs/smk/bin/python run_module.py -m markerexpr \
  --snakefile modules/markerexpr/markerexpr.smk --config <cfg>.json \
  --sdm apptainer
```

直接调用引擎（输入已存在、只补图表时的既有数据入口）：

```bash
apptainer exec --cleanenv --bind /data/16T \
  /data/16T/Database/env/scanpy/scanpy.sif \
  python modules/markerexpr/bin/markerexpr.py \
  --h5ad .../ovaries_scTE_auto.h5ad --out-dir out/q6_leiden12 \
  --out-prefix q6_leiden12 --cluster 12 --marker-file panel.tsv \
  --label "ovaries Leiden 12" --vmax 1.8 --format png --format pdf
```

### 1.5 能力边界（写前调研）

调研 `modules/*/bin` 与 `src/` 的既有 dotplot 实现：`modules/scanpy/bin/plot.py`
（流程内部固定 marker 图）、`modules/tedominant/bin/te_dominant.py`（内置固定
marker 面板）、`src/scRNAseq/scripts/python/scRNA-seq/reproduce_q6_dotplot.py`
（q6 专用面板）。三者都把基因面板烧在代码里，不接受外部 marker 参数，也不能对
任意 cluster/badge 选择出图——本模块补的就是这个缺口（marker 面板 + 细胞选择
全部参数化），不重复任何既有模块的固定面板功能。

## 2. 结果解读（怎么读）

### 2.1 图像结构与元件含义

dotplot 一行一个基因（y 轴标签 `基因 (类别)`），自上而下按 marker_file 行序排
列，类别交界处一条浅灰横线分隔。单列点阵 x 轴为组名（默认由选择派生）。

| 元件 | 编码 |
|---|---|
| 点大小 | 表达细胞占比（% expressing），几何映射 `pct x 2.5 + 5` |
| 点颜色 | 平均表达量（mean expression，log-normalized），RdYlBu_r 色带，蓝低红高 |
| 右侧灰点图例 | 点大小参照：100% / 75% / 50% / 25% 表达占比 |
| 右侧色条 | 颜色参照：mean expression 数值 |

`{query}_expression.tsv` 是图的数值原表：`pct_expressing` = 图上点大小，
`mean_expression` = 图上点颜色，`n_cells` = 选择的细胞数。

### 2.2 看图要点

- 点大 = 该基因在多数细胞里检出；点小 = 只在少数细胞检出或不表达。
- 同一基因在不同组之间比较时以颜色（均值）为主、大小（占比）为辅；本模块一次
  只画一个选择组，跨组比较需同参数跑多次查询、共用 `vmin`/`vmax` 后对照。
- 图是描述性统计：点的大小与颜色差异没有检验 p 值，不承载显著性结论；需要
  组间检验时走 pseudobulk/DESeq2 类模块。
- 未命中基因不会出现在图上，清单见随图 README 的「基因匹配」节。

## 3. 算法原理（怎么算）

### 3.1 细胞选择

`resolve_selection` 在 `obs` 上构造布尔掩码：`cluster` 模式比较
`obs[cluster_col].astype(str)` 与给定 id；`cells` 模式比较 `obs_names` 与
barcode 并集（`np.isin`），同时报告请求但缺失的 barcode；无选择 = 全细胞。
cluster 与 cells 同时给出直接报错（两种语义互斥），选择结果为 0 细胞直接报错
并给出排查指引。

### 3.2 基因匹配

表达矩阵取 `adata.raw.X`（全基因 log-normalized），列名解析顺序：
精确名 → 点号前缀名（`G.1` 形名的前缀回退）→ 忽略大小写名。命中的改名结果逐个
记录进随图 README（可审计），未命中基因跳过并在日志与 README 列出。全部未
命中时报错（大概率是物种/符号体系不符）。

### 3.3 统计量

对选中细胞的子矩阵（n_cells x n_genes，稀疏转稠密后一次性向量化）：

    pct_expressing_g  = 100 * mean(X[:, g] > 0)
    mean_expression_g = mean(X[:, g])

两者都是选中细胞内的描述统计，无先验、无检验。`mean_expression` 是
log-normalized 尺度的均值，不是转录本绝对数；跨样本深度比较需上游标准化口径
一致。

### 3.4 图形几何

    点大小 s = pct_expressing * 2.5 + 5        （pt^2，matplotlib scatter）
    点颜色   = mean_expression 线性映射到 [vmin, vmax] 的 RdYlBu_r

`vmax` 缺省 = 观测均值最大值按 0.2 网格上取整（下限 1.0），保证色带覆盖全部点；
显式 `vmax`（如复刻 q6_dotplot 的 1.8）优先。图形高度随基因数线性扩展
（0.26 in/基因 + 2.4 in 边距），底部边距按标签高度下限取值。

### 3.5 版面验收（墨迹门）

保存前对全部文本（x/y 轴标签、色条标题与刻度、图例文字）做逐元素开/关差分
渲染：同一元素两次渲染（自身 alpha 0/1）相减得到该元素的墨迹掩码，背景与抗锯齿
尾巴自动抵消、版面不重排；任意两元素掩码相交、或墨迹触画布边（2 px 内）直接
报错不出图。该门取代目测版面验收，规则失败即版面不合格。

### 3.6 统计口径与适用条件局限

- 统计名词：`pct_expressing`（表达检出率）、`mean_expression`（平均表达量）
  均为选中细胞集合上的描述统计；`module score`、AUC 等本模块不出。
- 适用：看一个细胞群在给定 panel 上的表达谱、核对 marker 阴性/阳性、给假设
  排查提供直观证据。
- 局限：单组描述，无组间检验、无多重检验校正；% expressing 受测序深度与
  基因检出数影响，低深度样本的检出率系统性偏低；log 均值不能换算回转录本数；
  raw 槽缺失时回退 X，此时数值口径以随图 README 声明为准。

**生物学意义**：marker 面板上的点阵读数刻画一个细胞群体的状态——细胞周期/
增殖基因（MKI67、TOP2A）的检出率与均值反映增殖活性，SASP/炎症与 CDK 抑制
（CDKN1A、SERPINE1）类基因反映应激与衰老相关状态，谱系基因反映分化身份
保留程度。把「TE 异常亚群」「衰老级联阶段」这类生物学问题落到该读数上时，
本模块只提供上述描述性证据方向；状态命名（静息、衰老前奏等）需要跨面板、
跨方法（pseudobulk、TE 家族组成）的证据链支撑，单张 dotplot 不足以定性因果
或先后关系。

## 4. 参考文献

- Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene
  expression data analysis. Genome Biology 19:15 (2018).
  DOI: 10.1186/s13059-017-1382-0
- Virshup P, et al. anndata: AnnData - annotated data matrices.
  https://github.com/scverse/anndata
- Hunter JD. Matplotlib: A 2D graphics environment. Computing in Science &
  Engineering 9(3):90-95 (2007). DOI: 10.1109/MCSE.2007.55
- 点大小/颜色双编码与类别分隔版式沿用本仓库 q6 TE 主导簇 marker dotplot
  （src/scRNAseq/scripts/python/scRNA-seq/reproduce_q6_dotplot.py）的既定口径，
  保证同一 panel 的图间可比。
