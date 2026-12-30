# normalization — featureCounts 表达矩阵归一化模块

把 featureCounts 产生的 raw counts 矩阵转换为 TPM/CPM/RPKM/FPKM 表达矩阵，
供 GSVA 及其它下游模块按文件接口消费。模块只做归一化与可选的 gene_id →
gene_name 转换，不做差异检验或可视化。

## 怎么跑

### 输入

| 输入 | 说明 |
|---|---|
| `counts_dir`（config） | featureCounts 计数目录（上游 `featureCounts_config["outdir"]`）：读取 `{counts_dir}/{genome}/{genome}_featureCounts.tsv`，矩阵需含 `Geneid`、`Length`（bp）与样本列 |
| `genomes`（config） | 基因组标签列表（= `counts_dir` 子目录名），`normalization_result` 的聚合轴 |
| `genome.references.<genome>.gtf`（config） | 注释 GTF；`convert_gene_name=true` 时必需，用于 Geneid → gene_name |
| `Params.normalization.method` | 归一化方法，合法值 `tpm` / `cpm` / `rpkm` / `fpkm` / `count`，默认 `tpm`；输出独立命名文件 |
| `Params.normalization.convert_gene_name` | 是否输出 gene_name 作为首列（默认 true） |

### 输出

```
{outdir}/{genome}/{genome}_{method}.tsv    # 归一化表达矩阵(列: gene_name, gene_id, 样本)
{outdir}/{genome}/normalization_{genome}_{method}.sh   # 回执(实际命令)
{logdir}/normalization/normalization_{genome}_{method}.log
```

`convert_gene_name=true` 时矩阵含 `gene_name` 与 `gene_id` 两列；为 false 时
只含 `gene_id` 列。下游按需取用：GSVA 用 `gene_name`，STRING 信号熵用 `gene_id`，
hUSI 用两列判断未映射并聚合符号。

`normalization_result` 聚合已配置的 `genomes` 输出。TPM 文件的标准消费方是
`function` 模块的 `function_gsva`（读 `{outdir}/{genome}/{genome}_tpm.tsv`）。

### 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `Params.normalization.method` | `--method` | `tpm` | 归一化方法 |
| `Params.normalization.convert_gene_name` | `--convert-gene-name` | `true` | 是否用 GTF 转 gene_name |
| `Procedure.python` | — | `python` | 容器/conda 内的 Python 可执行文件 |
| `ROOT_DIR` / `OUTDIR_ROOT` / `outdir` / `logdir` | — | — | 目录配置 |

直接调用引擎（与规则生成回执一致）：

```bash
python modules/normalization/bin/normalization.py \
    -i out/counts/featureCounts/GRCm39/GRCm39_featureCounts.tsv \
    -o out/normalization/GRCm39/GRCm39_tpm.tsv \
    --method tpm --gtf genome.gtf --convert-gene-name
```

模块单独运行：

```bash
OMICS_SCRIPT_ONLY=1 snakemake -s modules/normalization/normalization.smk \
    --configfile cfg.json -c 1 normalization_result
```

## 核心口径

- **表达单位**：`tpm`/`cpm`/`rpkm`/`fpkm` 为线性尺度（非 log）；`count` 直接
  输出去掉 `Length` 列的原始计数。
- **长度来源**：TPM/RPKM/FPKM 的分母使用 featureCounts 的 `Length` 列（bp），
  代码内部换算为 kb（`Length / 1000`）；输入缺少 `Length` 列时直接报错。
- **样本名**：列名在读取时按 `([^/]+?)\.Aligned` 或文件名（去扩展名）规则
  提取；无匹配则保留原列名。
- **gene_name 转换**：`convert_gene_name=true` 时用 GTF 建 `Geneid → gene_name`
  映射，输出 `gene_name` 与 `gene_id` 两列（同一 symbol 的多行保留，不自动求平均）；
  `convert_gene_name=false` 时只输出 `gene_id`（去版本号后缀）。
- **覆盖口径**：不做零长度或低表达过滤；下游分析自行决定过滤阈值。

## 怎么读

- 每列之和：TPM/CPM 每列总和为 1e6（以通过长度换算后的 RPK 归一化）；
  RPKM/FPKM 不是列和为 1e6 的分布，而是 RPK 除以列总 RPK/1e6。
- 行顺序与 featureCounts 输入一致；转换为 gene_name 后 `gene_name` 列允许重复，
  `gene_id` 列保留原始 Ensembl ID。
- TPM 反映样本内相对丰度，不适合直接做样本间绝对丰度比较；跨样本比较
  需考虑组成效应，差异检验请回到原始 counts 与 DESeq2。

## 怎么算

设基因 `i` 在样本 `j` 的计数为 `C_ij`，特征长度为 `L_i`（bp），
`L_i^kb = L_i / 1000`：

$$
RPK_{ij} = \frac{C_{ij}}{L_i^{kb}} = \frac{C_{ij}}{L_i/1000}
$$

$$
TPM_{ij} = \frac{RPK_{ij}}{\sum_k RPK_{kj}} \times 10^6
$$

$$
CPM_{ij} = \frac{C_{ij}}{\sum_k C_{kj}} \times 10^6
$$

$$
RPKM_{ij} = FPKM_{ij} = \frac{C_{ij}}{L_i^{kb}} \cdot \frac{10^6}{\sum_k C_{kj}}
$$

TPM 的归一化在长度校正之后进行，因此每个样本的 TPM 总和固定为 1e6，
消除了测序深度和基因长度的共同影响；CPM 只做深度归一化，仍受基因长度影响。
`convert_gene_name` 只改变基因标识列，不改变数值计算。

### 生物学意义

同一样本内，TPM 让不同基因的转录本摩尔丰度可比；跨样本比较时保留原始
counts 才是差异表达分析的正确输入，TPM 适用于样本内的基因集打分、热图
展示与 GSVA 一类单样本富集分析。

## 参考文献

- Robinson MD, Oshlack A. A scaling normalization method for differential
  expression analysis of RNA-seq data. Genome Biology, 2010, 11: R25.
- Conesa A, Madrigal P, Tarazona S, et al. A survey of best practices for
  RNA-seq data analysis. Genome Biology, 2016, 17: 13.
- Hänzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for
  microarray and RNA-Seq data. BMC Bioinformatics, 2013, 14: 7.
