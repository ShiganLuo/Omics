# hUSI — 衰老 OCLR 特征指数(当前工作流 hUSI)模块

以 SenOCLR 的 OCLR 学习特征权重为签名，对 bulk RNA-seq 的 featureCounts 计数矩阵
换算 TPM 后逐样本计算 hUSI(特征权重与样本表达谱的 Spearman 相关)，并按 SSE 阈值
或高斯混合(GMM)给出二分类 `senclass`；输出每样本得分表与得分柱状图。两个规则：
`husi_run`(按基因组出表出图)与收尾 `husi_result`(只声明 input 的依赖聚合，供
subworkflow `use rule` 引用)。引擎 `bin/husi.R` 自包含(无跨目录 source)。

运行环境为 R 4.3 + data.table / dplyr / mclust / argparse，镜像
`/data/16T/Database/env/hUSI/hUSI.sif`(经模块 config 的 `env.hUSI` 显式映射)。

## 1. 模块输入输出与参数(怎么跑)

### 1.1 输入

| 输入(config 键) | 形态与要求 | 路径由谁给 |
|---|---|---|
| `counts_dir`(顶层键) | featureCounts 计数目录，引擎读 `<counts_dir>/<genome>/<genome>_featureCounts.tsv`；首行 `#` 注释跳过，须含 `Geneid`(带版本 Ensembl ID)、`Length`(bp) 与样本列(BAM 路径) | subworkflow 传上游 `featureCounts_config["outdir"]` |
| `gene_maps.<genome>`(顶层键) | `gene_id → gene_name` 映射表 TSV(如 GENCODE `geneIDAnnotation.csv`，含 `gene_id`/`gene_name` 列，或前两列依次为 id/name)；小鼠 / 人类注释均可 | subworkflow 由 `genome.references.<genome>.geneIDAnno` 派生字典传入 |
| `Params.hUSI.features_rdata` | SenOCLR 特征 RData；`load()` 后须有对象 `SenOCLR`，其 `$w` 为命名数值向量(13,346 个基因符号的 OCLR 权重) | 配置 JSON 直给绝对路径 |
| `genomes`(顶层键) | 参与聚合的基因组标签列表(= `counts_dir` 子目录名)，`husi_result` 的展开轴 | subworkflow 传 `sorted(genomes)` |
| `resources.husi_run` | `threads` / `mem_mb` | subworkflow 传上游 `resources` |
| `Procedure.Rscript` | R 可执行文件，缺省 `Rscript` | 可选 |

参考资源：`/data/16T/Database/Reference/geneset/hUSI/SenOCLR_features.rdata`
(同 Contents 的 `.csv` 与 `README.md`；原始文件来自
`workflow/genome-stability/index/hUSI/`，对应 hUSI 补充表 4 "OCLR-features")。
两个基因组的 `geneIDAnno` 路径见上游 `genome.references`(GRCm39:
`/data/16T/Database/Reference/mouse/GENCODE/GRCm39/geneIDAnnotation.csv`；
GRCh38: `/data/16T/Database/Reference/human/GENCODE/GRCh38/geneIDAnnotation.csv`)。

**数据要求**：基因映射表必须把 featureCounts 的 Ensembl `Geneid` 映射到与
`SenOCLR$w` 同名的基因符号空间(引擎按大小写不敏感匹配，见 §4.2)。流程接线：已接入
`subworkflow/RNAseq.smk`(`function/husi/{genome}/`)，`counts_dir` 取 featureCounts
outdir，`gene_maps` 由 `genome.references.<genome>.geneIDAnno` 派生，`node.py` 在
`Params.hUSI.enabled`、`features_rdata` 与 `geneIDAnno` 都存在时注册
`{outdir}/function/husi/{genome}/hUSI_scores.tsv` 与各格式图。

### 1.2 输出(均在模块 `outdir` 下)

```
{genome}/hUSI_scores.tsv               # 每样本一行: SampleID, hUSI, senclass
{genome}/hUSI_scores_barplot.<fmt>     # 每样本柱状图, formats 每项一个文件
{genome}/husi_run.sh                   # 无时间戳回执(每次覆盖);带时间戳备份在 {OUTDIR_ROOT}/log/cmd/
```

- 日志 `{logdir}/hUSI/husi_{genome}.log`；benchmark 在
  `{logdir}/hUSI/husi_{genome}.benchmark.tsv`。
- 输出 TSV 用临时文件 + `file.rename` 原子落盘。

### 1.3 参数表

| config 键 | 引擎 CLI | 默认值 | 说明 |
|---|---|---|---|
| `counts_dir`(拼 `{counts_dir}/{genome}/{genome}_featureCounts.tsv`) | `-c/--counts` | 必填 | featureCounts 计数矩阵 TSV |
| `gene_maps.<genome>` | `-g/--gene-map` | 必填(缺该 genome 建 DAG 期报 `_require` 错，键名 `genome.references.<genome>.geneIDAnno`) | gene_id→gene_name 映射 TSV |
| `Params.hUSI.features_rdata` | `-r/--features-rdata` | 必填(缺报 `_require` 错，键名 `Params.hUSI.features_rdata`) | SenOCLR 特征 RData |
| `outdir`(规则拼 `{outdir}/{genome}`) | `-o/--outdir` | 必填 | 输出目录(规则传 `{outdir}/{genome}`) |
| `resources.husi_run.threads` | — | 1 | 引擎单线程(规则传给 `OMP_NUM_THREADS`) |
| `resources.husi_run.mem_mb` | — | 8000 | 规则内存预算(按输入大小缩放) |
| `Procedure.Rscript` | — | `Rscript` | 容器/conda 内 Rscript 路径 |
| `Params.hUSI.method` | `-m/--method` | `SSE` | 分类方法，选择集 `SSE` \| `GMM` |
| `Params.hUSI.formats` | `-f/--format`(可重复) | `["png"]`(流程配置为 `["png","pdf"]`) | 输出图格式，合法值 `png pdf svg ps eps tif tiff jpg jpeg`；不合法立即报错并列合法值 |
| `Params.hUSI.dpi` | `--dpi` | 300 | 位图分辨率(矢量格式忽略) |

### 1.4 直接调用引擎示例

```bash
apptainer exec --bind /data/16T /data/16T/Database/env/hUSI/hUSI.sif \
  Rscript /data/16T/luosg/workflow/Omics/modules/hUSI/bin/husi.R \
    -c /data/16T/luosg/output/PlaB_P6/RNAseq/counts/featureCounts/GRCm39/GRCm39_featureCounts.tsv \
    -g /data/16T/Database/Reference/mouse/GENCODE/GRCm39/geneIDAnnotation.csv \
    -r /data/16T/Database/Reference/geneset/hUSI/SenOCLR_features.rdata \
    -o /tmp/husi_out -m SSE -f png -f pdf --dpi 300
```

实测(PlaB_P6 GRCm39 4 样本)：78,334 行全部映射到基因符号，聚合后 78,028 个符号
× 4 样本，匹配 11,911 个 SenOCLR 特征基因，全程约 4 s(1 线程)。

## 2. 核心口径(量怎么算出来的)

记号：基因 $i$ 计数 $C_i$，featureCounts 长度(bp) $L_i$，表达 $E_i$，样本 $s$ 的
SenOCLR 权重 $w_g$(特征基因 $g \in G$)。

1. **TPM**：
   $$\mathrm{TPM}_i = \frac{C_i / L_i}{\sum_j C_j / L_j} \times 10^6$$
   分母为该样本全部 feature 的 $(C_j/L_j)$ 之和。

2. **基因符号映射**：`Geneid` 先按带版本原样查映射表，查不到再按去版本
   (`\.\d+$`) 查；仍查不到的 feature 行丢弃；映射到同一符号的多行按符号**求和**
   (`rowsum`)，得到符号 × 样本 TPM 矩阵(求和后不再重新归一化到 $10^6$)。

3. **hUSI 得分**：权重符号与表达符号统一转大写后取交集 $G$，对每个样本计算
   Spearman 秩相关：
   $$\mathrm{hUSI}_s = \rho_S\big((w_g)_{g\in G},\ (E_{gs})_{g\in G}\big)$$
   引擎不改变量纲、不做 min-max 缩放到 $[0,1]$(与 genome-stability 当前工作树
   版本一致；`minmax` 辅助函数在源脚本中已不被调用)。$\mathrm{hUSI}_s \in [-1,1]$。

4. **`SSE` 二分类**：阈值 $\theta$ 遍历所有观测得分，取
   $$\mathrm{SSE}(\theta) = \sum_{s:\,h_s \le \theta}(h_s-\bar h_{\text{low}})^2
   + \sum_{s:\,h_s > \theta}(h_s-\bar h_{\text{high}})^2$$
   最小的 $\theta$；`senclass` $= 0$ 若 $h_s \le \theta$，否则 $1$。得分相等导致
   SSE 并列时保留遍历顺序中最先遇到者(遍历顺序 = 计数表样本列序)。

5. **`GMM` 分类**：对得分向量拟合 `mclust::Mclust()`(默认 BIC 模型选择，种子
   `set.seed(123)`)；按各成分均值升序排号，将得分归到"小于第 $i$ 个均值 → $i$，
   否则 $i+1$"规则下的对应类；类号 $1$ 对应最低均值成分。

**单样本/整队列走完全链的实测示例**(PlaB_P6 GRCm39，4 样本)：
featureCounts 78,334 行 → 全部映射符号并求和为 78,028 符号 × 4 样本 TPM →
与 SenOCLR 特征交集 11,911 基因 → 4 个样本的 $\mathrm{hUSI}$ 分别为
`-0.0669766948`(DMSO_P6_1)、`-0.0683325528`(DMSO_P6_2)、
`-0.0541848362`(PlaB_P6_1)、`-0.0549490671`(PlaB_P6_2)；
`SSE` 阈值 $\theta = -0.0669766948$，两类各 2 个样本(`senclass` `0,0,1,1`)。
`GMM` 在同一 4 样本上会退化(4 个点被分成 4 个单点成分)，见 §4.4。

## 3. 结果解读(怎么读)

### 3.1 表格列含义

| 列 | 含义 |
|---|---|
| `SampleID` | 样本名(BAM 列头 basename 去扩展名，见 §4.1)，行序 = 计数表列序 |
| `hUSI` | 该样本与 SenOCLR 权重的 Spearman 相关，$\in[-1,1]$，定义见 §2.3；值越高表示样本表达谱的秩次结构与 SenOCLR 权重方向越同向 |
| `senclass` | 分类标签，定义见 §2.4/§2.5：`SSE` 下 `0` = 低于或等于阈值(低 hUSI 类)、`1` = 高于阈值(高 hUSI 类)；`GMM` 下类号按成分均值从低($1$)到高排列 |

### 3.2 图像结构与元件含义(单面板柱状图)

整体布局：单面板柱状图，无图例、无显著性标注，每个样本一根柱。

| 元件 | 呈现 | 含义 |
|---|---|---|
| 横轴 | 样本 `SampleID`，顺序 = 计数表样本列序；刻度文字由 `barplot` 默认绘制，字符较长时字号按 `min(0.9, 10/max_label_len)` 缩小 | 与 `hUSI_scores.tsv` 逐行对应，不按得分排序 |
| 纵轴 | 标题 `hUSI`，线性刻度，刻度文字水平(`las=1`) | 列 `hUSI` 的数值(见 §2.3) |
| 柱 | 每根柱取 `rainbow(max(3, n))` 的第 $i$ 色，无图例 | 颜色仅区分柱、不编码含义；柱高 = hUSI，可正可负(负值柱向下) |
| 横轴标题 | `sample` 置于第 3 行(`mtext`) | 图内不写分组/阈值；`senclass` 见表格 |
| 画布 | 宽 = $\max(150,\,20n)$ mm，高 = $\max(120,\,80+4\max|label|)$ mm；下边距随最长样本名增大；位图按 `dpi` 栅格化，矢量转英寸 | 由 `formats` 各写一份 `hUSI_scores_barplot.<fmt>` |

看图要点：跨样本比较柱高(即 hUSI 数值)；负值柱表示样本表达谱与 SenOCLR 权重
的秩相关为负(反向)。阈值/分类标签不画在图上，需与 `hUSI_scores.tsv` 对照。

## 4. 算法原理与统计设计(怎么算)

### 4.1 输入解析

- **样本名**取自计数表列头(BAM 路径)：basename 含 `.Aligned` 取前段，否则去最后
  一级扩展名；顺序与计数表列序一致。
- **计数矩阵**：`fread` 跳过 `#` 首行；`Length`(bp) 转 kb 后算 TPM；`NA` 计为 0。
- **基因映射表**：优先识别 `gene_id`/`gene_name` 列名，否则取前两列；缺失/空名
  条目丢弃。映射失败的 featureCounts 行丢弃，覆盖数写入日志。
- **SenOCLR 特征**：在空环境 `load()`，要求存在对象 `SenOCLR` 且 `$w` 为命名数值
  向量，否则报错。

### 4.2 符号匹配与跨物种处理

SenOCLR 权重为人类大写基因符号(如 `MORN1`)，小鼠 GENCODE 符号为 Title-case
(如 `Cldn16`)。引擎把权重名与表达符号都转大写后匹配(重复大写名保留首次出现)，
使人类与小鼠表达矩阵都能映射到同一套符号；GRCm39 上 13,346 个特征基因中命中
11,911 个。人类基因组直接命中(均为大写符号)。同源但符号拼写不同的基因(如
`Trp53` vs `TP53`)不计入交集；命中数写入日志(低于 3 个报错)。

### 4.3 得分与分类实现

- 交集基因内矩阵与权重的 Spearman 相关由 `stats::cor(method="spearman")` 逐样本计算
  (秩相关，对单调变换与表达量量纲不敏感)。
- `SSE_hUSI`：对每个观测得分作为候选阈值计算两类各自离差平方和，选择最小值；
  并列保留首次出现(先遇到者)，为此遍历顺序固定为计数表样本列序；输出类 0/1。
- `GMM_hUSI`：`Mclust()` 自动选模型与成分数(种子 123 固定)；把得分与成分均值
  分别升序排序后，按"小于第 $i$ 个均值记 $i$，否则记 $i+1$"逐成分剥离；最终类
  标签按均值升序编号；返回时按原样本顺序还原(`senclass[names(scores)]`)。源脚本
  的 `return(senclass)` 返回的是类内按排序顺序拼接的向量，模块恢复了样本列序，
  其余逻辑一致。

### 4.4 绘图实现与已知限制

- 绘图：base R 设备，位图(`png/jpg/tiff`)按毫米 × `dpi`，矢量(`pdf/svg/ps/eps`)
  按毫米换算英寸；每格式独立开关设备，柱色 `rainbow`，`border=NA`。
- 限制：hUSI 只是签名相似度指标(非表达程序激活/因果推断)；`SSE` 二分类在队列极小
  或得分有并列时阈值不稳；`GMM` 需要样本数足够(Mclust 成分数 $\ge 2$，4 个样本时
  可能退化为每点一成分，实测 4 样本输出 4 个不同类号)，小队列建议用 `SSE` 或人工
  核对；小鼠按大小写不敏感匹配，跨物种不完全等价于直系同源匹配；求和聚合重复符号
  后 TPM 不再归一化(相对 Spearman 相关影响极小，但口径按此记录)。
- 模块不做组间检验、不输出 p 值。

**生物学意义**：SenOCLR 的 `w` 是 OCLR(one-class logistic regression)在衰老
训练集上学到的特征权重(正值基因随衰老状态上调方向、负值方向相反)。hUSI 衡量一个
样本表达谱在排序结构上与这套衰老特征权重的同向程度：值越高表示该样本的高表达
基因越集中在权重的正向特征上，与训练集的衰老表达特征越相近；跨样本比较可观察
不同处理/状态的相对衰老特征位移。它是签名相似度而非衰老的直接测量，不能据此
断定细胞衰老类型或机制因果。

## 5. 参考文献

- hUSI 补充表：`/data/16T/luosg/data/genome_stability/references/hUSI.xlsx`
  — 工作表 `Table 4 OCLR-features`(Supplementary Table 4 "Details of the
  OCLR-learned features");特征权重原样取自
  `workflow/genome-stability/index/hUSI/SenOCLR_features.{rdata,csv}`。
- OCLR 方法：Malta TM, Sokolov A, Gentles AJ, Burzykowski T, Poisson L,
  Weinstein JN, et al. "Machine Learning Identifies Stemness Features
  Associated with Oncogenic Dedifferentiation." *Cell* 2018;173(2):338-354.e15.
  DOI: 10.1016/j.cell.2018.03.034(one-class logistic regression 特征学习框架)
- 高斯混合聚类：Scrucca L, Fop M, Murphy TB, Raftery AE. "mclust 5:
  Clustering, Classification and Density Estimation Using Gaussian Finite
  Mixture Models." *The R Journal* 2016;8(1):289-317.
  DOI: 10.32614/RJ-2016-021
- GENCODE GRCm39 vM38 / GRCh38 v49 注释(基因符号映射表来源)：Frankish A, et al.
  *Nucleic Acids Res* 2023;51(D1):D942-D951. DOI: 10.1093/nar/gkac1071
- R 包：data.table、dplyr、mclust、argparse(版本见 `hUSI.yaml`)
