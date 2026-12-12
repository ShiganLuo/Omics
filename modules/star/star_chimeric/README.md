# star_chimeric — KARRseq 嵌合 STAR 比对子模块(star 族 C 形态)

单端 STAR 比对,为 KARRseq(Kethoxal-assisted RNA–RNA interaction)文库的
嵌合/连接读段恢复调参。与 `star_align`(modules/star/star.smk)的区别:
输出契约保留 STAR 原始文件名——下游 karrseq 模块直接消费
`<sid>_Chimeric.out.sam`——并强制 `--chimOutType SeparateSAMold`,否则
STAR 默认 Junctions 模式只写 `Chimeric.out.junctions`、不出 SAM。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `sample_fastqs` | {sample_id: fastq.gz 路径} 字典(形态三:subworkflow 直传完整路径,布局差异不进模块;seqprep 合并 PE 或原始 SE) |
| `genome.star_index_dir` | 预建 STAR 索引目录;在 input 函数内 `_require`,DAG 构建期校验、模块解析期不拦 |

### 1.2 输出

```
{outdir}/{sample_id}/{sample_id}_Aligned.sortedByCoord.out.bam   # 坐标排序比对
{outdir}/{sample_id}/{sample_id}_Chimeric.out.sam                # 嵌合读段(SeparateSAMold)
{outdir}/{sample_id}/{sample_id}_Aligned.sortedByCoord.out.bai   # samtools index
logdir/{sample_id}/STAR.log
```

收尾规则 `star_chimeric_result` 聚合 aligned + chimeric(bai 为伴随产物)。
三个产物都受 `Params.star.keep_intermediates` 控制(`maybe_temp`:默认可作
temp 中间物回收)。

### 1.3 参数(`Params.star.star_chimeric_align.*`)

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `outFilterMultimapNmax` | `--outFilterMultimapNmax` | 100 | 多重比对位点上限 |
| `outSAMattributes` | `--outSAMattributes` | All | SAM 属性字段 |
| `alignIntronMin` | `--alignIntronMin` | 1 | 最短内含子长度 |
| `scoreGapNoncan` | `--scoreGapNoncan` | -4 | 非经典剪接 gap 罚分 |
| `scoreGapATAC` | `--scoreGapATAC` | -4 | ATAC 型剪接 gap 罚分 |
| `chimSegmentMin` | `--chimSegmentMin` | 15 | 嵌合片段最短长度 |
| `chimJunctionOverhangMin` | `--chimJunctionOverhangMin` | 15 | 嵌合连接子最小悬垂 |
| `limitOutSJcollapsed` | `--limitOutSJcollapsed` | 10000000 | 折叠剪接位点记录上限 |
| `limitIObufferSize` | `--limitIObufferSize` | 1500000000 | STAR IO 缓冲 |

其余键:`Params.star.keep_intermediates`(bool,true=保留 temp 中间物)、
`Procedure.STAR`(缺省 `STAR`)、`Procedure.samtools`(缺省 `samtools`)。
固定旗标(不设旋钮):`--runMode alignReads`、`--readFilesCommand zcat`、
`--outSAMtype BAM SortedByCoordinate`、`--chimOutType SeparateSAMold`、
`--outReadsUnmapped Fastq`、`--outFileNamePrefix {outdir}/{sample_id}/{sample_id}_`。
线程取 `resources.star_chimeric_align.threads`(缺省 15),STAR 自身
`--runThreadN` 同步该值。

## 2. 算法原理与生物学意义

单条命令完成比对:STAR 按上表旗标产出坐标排序 BAM 与嵌合 SAM
(`SeparateSAMold` 把跨两条模板的嵌合读段单独写成 SAM),回执第二条命令
`samtools index` 生成 bai;无多阶段编排。

生物学意义:KARRseq 用 Kethoxal 修饰加连接捕获空间邻近的 RNA–RNA 相互
作用,连接产物把两条 RNA 拼进同一条 cDNA,嵌合读段是 RNA 互作位点的直
接序列证据。嵌合比对把这类读段拆回两个基因组坐标,是互作位点判定的第一
环;`chimSegmentMin`/`chimJunctionOverhangMin` 直接权衡互作证据的灵敏度
与噪声,`outFilterMultimapNmax` 放宽则容忍重复区来源的互作读段。

## 3. 参考文献

1. Dobin A, et al. STAR: ultrafast universal RNA-seq aligner.
   Bioinformatics 29(1):15–21, 2013. DOI: 10.1093/bioinformatics/bts635
2. STAR 手册(github.com/alexdobin/STAR/doc/STARmanual.pdf)——
   `--chim*` 与 `--chimOutType SeparateSamold` 语义。
