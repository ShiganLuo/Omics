# tssenrich — ATAC-seq TSS 富集评分模块(ENCODE 定义)

用 deeptools `computeMatrix reference-point` 计算每样本 TSS 上下游
信号矩阵,自研脚本按 ENCODE 定义做 Greenleaf 归一化并取最大值
作为 TSSe(TSS enrichment score),输出跨样本汇总表、逐 bin
profile 表与多格式折线图。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `indir` (config) | BAM 目录(上游 config 的 `outdir`),形态 A 布局:`{indir}/{sample_id}/{sample_id}{bam_suffix}.bam` |
| `Params.tssenrich.bam_suffix` | BAM 文件名后缀段;缺省空 |
| `samples` (config) | 样本 ID 列表 |
| `genome.tss_bed` (config) | TSS 区域 BED 文件路径 |
| `ROOT_DIR` (config) | 项目根目录,定位 `modules/tssenrich/bin/` 脚本 |
| `outdir` / `logdir` / `logdir_combine` (config) | 输出/日志(组合级日志走 `logdir_combine`) |

### 1.2 输出

```
{outdir}/{sample_id}/{sample_id}.matrix.gz   # 每样本 computeMatrix 矩阵
{outdir}/TSSenrichment.tsv                   # 跨样本 TSSe 汇总表
{outdir}/TSSenrichment_profile.tsv           # 逐 bin 归一化 profile 表
{outdir}/TSSenrichment.<fmt>                 # 折线图(<fmt> 取自 formats)
```

`TSSenrichment.tsv` 列:`sample_id`、`TSSe`。
`TSSenrichment_profile.tsv` 列:`bin`(1-based 序号)、`position_bp`
(相对 TSS 的 bin 中心坐标)、每样本一列归一化信号。

回执:`{outdir}/{sample_id}/tss_matrix_{sample_id}.sh`、
`{outdir}/tss_score.sh`。
`tssenrich_result` 为聚合规则。

### 1.3 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `Params.tssenrich.bam_suffix` | — | "" | 见输入 |
| `Procedure.bamCoverage` | `bamCoverage` | `bamCoverage` | bamCoverage 可执行路径 |
| `Procedure.computeMatrix` | `computeMatrix` | `computeMatrix` | computeMatrix 可执行路径 |
| `Params.tssenrich.upstream` | `-b` / `--upstream` | 2000 | TSS 上游窗口(bp) |
| `Params.tssenrich.downstream` | `-a` / `--downstream` | 2000 | TSS 下游窗口(bp) |
| `Params.tssenrich.binSize` | `--binSize` / `--bin-size` | 10 | 分箱大小(bp) |
| `Params.tssenrich.formats` | `--format`(可重复) | `["png", "svg"]` | 图片格式(多种同时输出);合法值: png pdf svg ps eps tif tiff jpg jpeg pgf raw rgba(matplotlib 全集) |
| `Params.tssenrich.dpi` | `--dpi` | 300 | 位图输出分辨率 |
| (threads) | `--numberOfProcessors` / `--threads` | 4(tss_matrix)/ 1(tss_score) | 线程数 |
| (mem_mb) | — | 8000(tss_matrix)/ 4000(tss_score) | `rule_res` 可覆盖 |

自研脚本参数(`tss_matrix.py` / `tss_enrich.py`):

| 参数 | 默认 | 说明 |
|---|---|---|
| `--bam`(matrix) | 必填 | 输入 BAM 路径 |
| `--tss-bed`(matrix) | 必填 | TSS BED 文件 |
| `--out`(matrix) | 必填 | 输出 matrix.gz 路径 |
| `--upstream` / `--downstream`(matrix) | 2000 / 2000 | 窗口长度(bp) |
| `--bin-size`(matrix) | 10 | 分箱大小(bp) |
| `--threads`(matrix) | 1 | 处理器数 |
| `--bam-coverage`(matrix) | `bamCoverage` | bamCoverage 可执行路径 |
| `--compute-matrix`(matrix) | `computeMatrix` | computeMatrix 可执行路径 |
| `--matrices`(score,可多个) | 必填 | 每样本 matrix.gz 文件列表 |
| `--out-tsv`(score) | 必填 | TSSe 汇总表路径 |
| `--out-profile`(score) | 必填 | 逐 bin profile 表路径 |
| `--out-plot-base`(score) | 必填 | 图片输出 base 路径(不带扩展名) |
| `--format`(score,可重复) | png | 输出格式 |
| `--dpi`(score) | 300 | 位图分辨率 |
| `--edge-bp`(score) | 100 | Greenleaf 归一化边缘窗口(bp,ENCODE 定义) |
| `--log` | 无 | 日志文件路径 |

直接调用示例(引擎命令,与规则生成的回执一致):

```bash
python modules/tssenrich/bin/tss_matrix.py \
    --bam input/s1/s1.filtered.bam --tss-bed genome/tss.bed \
    --out output/s1/s1.matrix.gz \
    --upstream 2000 --downstream 2000 --bin-size 10 --threads 4

python modules/tssenrich/bin/tss_enrich.py \
    --matrices output/s1/s1.matrix.gz output/s2/s2.matrix.gz \
    --out-tsv output/TSSenrichment.tsv \
    --out-profile output/TSSenrichment_profile.tsv \
    --out-plot-base output/TSSenrichment \
    --format png --format svg --dpi 300
```

## 2. 图像结构与元件含义

`TSSenrichment.<fmt>` 为单面板折线图:

- **横轴**:相对 TSS 的距离(bp),范围 `-upstream` 到 `+downstream`
  (默认 -2000 到 +2000),0 处为 TSS 参考点;
- **纵轴**:Greenleaf 归一化后的信号(无量纲,边缘 bin 均值 = 1);
- **每条折线**:一个样本的归一化 TSS profile,图例标注样本 ID;
- **灰色虚线**:x = 0 处的 TSS 参考线。

看图要点:高质量 ATAC-seq 文库在 TSS 处呈尖锐单峰(TSSe 高),
峰越尖、两侧越平,富集越好;峰形扁平或无峰提示文库质量差或
转座酶效率低下。

## 3. 算法原理与生物学意义

- `tss_matrix.py` 先以 `bamCoverage --binSize 1` 将 BAM 转为碱基
  分辨率 bigWig(已安装 deeptools 3.5.6 的 computeMatrix 仅接受
  bigWig 信号,不直接接受 BAM),再以 `computeMatrix reference-point
  -R <tss_bed> -S <bigWig> -b <upstream> -a <downstream> --binSize
  <binSize>` 生成每样本矩阵,最后删除临时 bigWig;
- `tss_enrich.py` 读取全部 matrix.gz(跳过 `@` 参数行与 `#` 行,
  前 6 列为 BED 注释,第 7 列起为逐 bin 信号),对每样本按 bin 取
  跨 TSS 均值得到 profile;
- Greenleaf 归一化:profile 除以两端各 `--edge-bp`(默认 100 bp,
  即 10 个 bin)边缘 bin 的均值;
- TSSe = 归一化 profile 的最大值(ENCODE 定义)。

生物学意义:TSS 富集评分(TSSe)是 ATAC-seq 文库质量的核心指标
之一——转座酶在开放染色质区域切割,活跃基因 TSS 处核小体缺失、
染色质高度可及,因此高质量文库的读段在 TSS 附近显著富集。TSSe
越高表示文库的信噪比越好、开放染色质信号越清晰;ENCODE 标准
要求 ATAC-seq 文库 TSSe ≥ 7(理想值 ≥ 10)。跨样本 TSSe 对比可
直接评估批次间文库质量差异,低 TSSe 样本提示细胞活性差、转座酶
效率不足或测序深度不够,需在下游分析前剔除或重做。

## 4. 参考文献

1. ENCODE ATAC-seq Pipeline(TSS enrichment 定义与 Greenleaf
   归一化)—— https://github.com/ENCODE-DCC/atac-seq-pipeline
2. Greenleaf WJ et al. *Assessing the quality of ATAC-seq data using
   alignment-free metrics*. Nature Methods 15:68-70, 2018.
   DOI: 10.1038/nmeth.4532
3. deeptools —— https://github.com/deeptools/deepTools
   (Ramirez F et al. *deepTools2: a next generation web server for
   deep-sequencing data analysis*. Nucleic Acids Research 44(W1):
   W160-W165, 2016. DOI: 10.1093/nar/gkw257.)
4. tss_matrix.py / tss_enrich.py 为本仓库自研脚本。
