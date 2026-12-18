# bam_filter — 通用 samtools BAM 过滤模块

用 `samtools view` 按 MAPQ、旗标与 contig 保留列表过滤 BAM,经
`samtools sort` 重排并 `samtools index` 建索引,同时把过滤前后
mapped reads 计数追加到共享统计表。适用于 ATAC-seq 等需要剔除
线粒体读段(chrM/MT)与低质量比对的场景。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `indir` (config) | BAM 目录(上游 config 的 `outdir`),形态 A 布局:`{indir}/{sample_id}/{sample_id}{bam_suffix}.bam` |
| `bam_suffix` (config,顶层) | BAM 文件名后缀段;缺省空 |
| `samples` (config) | 样本 ID 列表 |
| `ROOT_DIR` (config) | 项目根目录,定位 `modules/bam_filter/bin/` 脚本 |
| `outdir` / `logdir` (config) | 输出/日志目录 |

输入 BAM 的 `.bai` 索引存在时一并声明为 input(DAG 跟踪);缺失时
由引擎在命令内 `samtools index` 现场补建。

### 1.2 输出

```
{outdir}/{sample_id}/{sample_id}{out_suffix}.bam      # 过滤后 BAM(坐标排序)
{outdir}/{sample_id}/{sample_id}{out_suffix}.bam.bai  # 过滤后 BAM 索引
{outdir}/filter_stats.tsv                             # 共享统计表(追加写)
```

`filter_stats.tsv` 列:`sample_id`、`mapped_before`(输入 BAM 的
mapped reads)、`mapped_after`(过滤后 BAM 的 mapped reads)。

回执:`{outdir}/{sample_id}/bam_filter_{sample_id}.sh`。
`bam_filter_result` 为聚合规则,把 `filter_stats.tsv` 注册为 DAG 产出
(所有样本 bam 就绪后执行;文件为空时补表头)。

### 1.3 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `bam_suffix` | — | "" | 见输入 |
| `Procedure.samtools` | `samtools` | `samtools` | 过滤引擎 |
| `Params.bam_filter.bam_filter.filters` | `--filters` | `"-F 1804 -f 2"` | samtools view 过滤旗标串 |
| `Params.bam_filter.bam_filter.mapq` | `--mapq` | 30 | 最小 MAPQ(`-q`) |
| `Params.bam_filter.bam_filter.remove_chrs` | `--remove-chrs` | `["chrM", "MT"]` | 从保留 contig 列表剔除的染色体名 |
| `Params.bam_filter.bam_filter.out_suffix` | — | `.filtered` | 输出 BAM 文件名后缀段 |
| (threads) | `--threads` | 4 | samtools sort 线程数 |
| (mem_mb) | — | 8000 | `rule_res` 可覆盖 |

自研脚本参数(`bam_filter.py`):

| 参数 | 默认 | 说明 |
|---|---|---|
| `--bam` | 必填 | 输入 BAM 路径 |
| `--out` | 必填 | 输出过滤 BAM 路径 |
| `--stats` | 必填 | 共享统计表路径(追加写) |
| `--sample-id` | 必填 | 统计表中的样本标识 |
| `--filters` | 必填 | samtools view 过滤旗标串 |
| `--mapq` | 必填 | 最小 MAPQ |
| `--remove-chrs` | 无 | 要剔除的 contig 名(可多个) |
| `--samtools` | `samtools` | samtools 可执行路径 |
| `--threads` | 1 | samtools sort 线程数 |
| `--log` | 无 | 日志文件路径 |

直接调用示例(引擎命令,与规则生成的回执一致):

```bash
python modules/bam_filter/bin/bam_filter.py \
    --bam input/s1/s1.markdup.bam \
    --out output/s1/s1.filtered.bam \
    --stats output/filter_stats.tsv \
    --sample-id s1 \
    --filters "-F 1804 -f 2" --mapq 30 \
    --remove-chrs chrM MT \
    --samtools samtools --threads 4
```

## 2. 算法原理与生物学意义

- `samtools idxstats` 读取 BAM 索引,列出全部 contig 名(第 1 列);
- 保留列表 = 全部 contig 减去 `remove_chrs`(默认剔除 chrM/MT);
- `samtools view -h -q <mapq> <filters> <bam> <keep contigs...>` 按
  MAPQ 阈值与旗标过滤(`-F 1804` 剔除未比对/次级/质控失败/重复读段,
  `-f 2` 仅保留 proper pair),并仅输出保留 contig 上的读段;
- 过滤结果经管道送入 `samtools sort` 坐标排序,再 `samtools index`
  建索引;
- 过滤前后各跑一次 `samtools view -c -F 4` 统计 mapped reads,追加
  一行到 `filter_stats.tsv`。

生物学意义:ATAC-seq 等染色质可及性实验中,线粒体 DNA 无核小体
包裹、转座酶可及性极高,常占总读段的很大比例,会稀释核基因组信号
并抬高测序成本;剔除 chrM/MT 读段是 ATAC-seq 数据预处理的标准步骤。
MAPQ 与 proper-pair 过滤去除低质量比对与嵌合读段,保证下游
peak calling 与 TSS 富集分析基于可靠的核基因组比对。过滤前后
mapped reads 计数差可直接评估线粒体读段占比与过滤强度。

## 3. 参考文献

1. 过滤引擎 samtools —— https://github.com/samtools/samtools
   (Li H et al. *The Sequence Alignment/Map format and SAMtools*.
   Bioinformatics 25(16):2078-2079, 2009. DOI: 10.1093/bioinformatics/btp352.)
2. ATAC-seq 线粒体读段剔除与 TSS 富集标准 —— ENCODE ATAC-seq
   Pipeline (https://github.com/ENCODE-DCC/atac-seq-pipeline)。
