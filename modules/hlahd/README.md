# hlahd — HLA 分型子模块(HLA-HD 1.7.1,仅人类)

单样本 HLA-I/II 分型:HLA-HD 把 PE reads 比对到 HLA 基因字典,逐基因估计
等位基因对,输出 `{sample}_final.result.txt`(`GENE<TAB>allele1<TAB>allele2`)。
仅适用于人类(数据库是人类 HLA 基因)。规则 `hlahd_call`(单样本)+
`hlahd_result`(收尾)。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `indir` | 每样本 PE fastq 目录(形态二:`{indir}/{sample_id}/{sample_id}{fq1_suffix}` + `{fq2_suffix}` 拼接) |
| `samples` | 样本 ID 列表 |
| `genome.hla_gene_split` | `HLA_gene.split.txt` 路径;缺省 `/opt/conda/envs/hlahd/HLA_gene.split.txt`(SIF 内自带,3.32.0/3.50.0 两版并存,`HLA_gene.split.txt` 为当前版) |
| `genome.hla_div_fasta` | HLA_Div_fasta 字典目录;缺省 `/opt/conda/envs/hlahd/dictionary`(SIF 内自带) |

自建字典(可选,替代 SIF 内置):下载 IPD-IMGT/HLA 的 `hla_gen.fasta`
(ftp://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla_gen.fasta 或
github.com/ANHIG/IMGTHLA Latest/fasta),按 HLA-HD README 建索引后把
`hla_gene_split`/`hla_div_fasta` 指向自建产物。

### 1.2 输出

```
{outdir}/{sample_id}/result/{sample_id}_final.result.txt   # 终表:GENE/allele1/allele2
{outdir}/{sample_id}/result/{sample_id}_{GENE}.est.txt     # 每基因候选估计
{outdir}/{sample_id}/result/{sample_id}_{GENE}.read.txt    # 每基因读段支持
logdir/{sample_id}/hlahd_call.log
```

收尾规则 `hlahd_result` 只聚合 `final.result.txt`(per-gene 表按基因数
浮动,不进依赖聚合点)。产物树另有 `exon/`、`intron/`、`mapfile/`、
`maplist/`、`log/` 中间物与工具生成的 `estimation.sh`/`pickup.sh`,是
HLA-HD 的自然输出,不进 `output:` 声明。

### 1.3 参数(`Params.hlahd.hlahd_call.*`)

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `cutting_rate` | `-c` | (不传) | 读段裁剪率 |
| `min_tag` | `-m` | (不传) | 最短标签长度 |
| `mismatch` | `-n` | (不传) | 允许错配数 |
| `ambiguous_size` | `-N` | (不传) | 模糊字符处理长度 |
| `fq1_suffix` / `fq2_suffix` | — | `_1.fq.gz` / `_2.fq.gz` | 布局参数(形态二拼接,不进引擎 CLI) |

其余键:`Procedure.hlahd`(缺省 `hlahd.sh`)。`-t` 取规则 `threads:`
(缺省 8);`-f`(freq_dir)未设旋钮——实测缺省路径即为 SIF 内
`freq_data`,不传即用工具默认。四个旋钮均为可选,传空即省略对应旗标。

直接调用引擎(经容器):

```bash
python modules/hlahd/bin/hlahd_run.py \
  --fastq1 s1_1.fq.gz --fastq2 s1_2.fq.gz \
  --gene-split /opt/conda/envs/hlahd/HLA_gene.split.txt \
  --div-fasta /opt/conda/envs/hlahd/dictionary \
  --sample-id s1 --outdir out/ --threads 8 -l hlahd.log
```

## 2. 算法原理与生物学意义

`bin/hlahd_run.py` 一条命令调用 `hlahd.sh`(重跑前清理旧的
`{outdir}/{sample_id}` 树——hlahd.sh 用裸 `mkdir` 建样本目录,残留树会让
重跑卡住;运行后校验 `final.result.txt` 落盘,缺失即报错)。HLA-HD 内部
流程:reads 比对到 HLA 基因字典(按外显子/内含子拆分),逐基因做候选
等位基因估计,`pickup.sh` 汇总写出终表。

生物学意义:HLA 是人类最高度多态的基因群,等位基因型决定抗原呈递谱,
是免疫应答差异、移植配型、疾病关联(如 HLA 与自身免疫病)分析的基础
变量;样本级 HLA 分型表可直接并入下游关联/分层分析。

## 3. 参考文献

1. Shiina T, et al. *HLA-HD: An accurate HLA typing algorithm for
   next-generation sequencing data*. Human Mutation, 2019.
2. HLA-HD 1.7.1(SIF 内 `hlahd.sh -h` 实测用法与输出树)。
3. IPD-IMGT/HLA 数据库 —— hla_gen.fasta 来源
   (ftp://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/)。
