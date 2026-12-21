# bwameth_dedup 子模块说明

对 bwa-meth 比对 BAM 做 PCR 重复标记（`samtools markdup`）。逐样本规则 `bwameth_dedup` + 聚合规则 `bwameth_dedup_result`。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 来源 | 形态 |
|---|---|---|
| 比对 BAM | `bam_dir` + `bam_suffix` | `{bam_dir}/{sample_id}/{sample_id}{bam_suffix}.bam`；`bam_dir` 缺省回落 `indir`，`bam_suffix` 缺省为空。须为坐标排序且带 fixmate `ms`/`mc` 标签（`bwameth_align` 产物满足此契约） |

### 1.2 输出

| 输出 | 说明 |
|---|---|
| `{outdir}/{sample_id}/{sample_id}.dedup.bam` | 重复标记后 BAM（重复读段置 1024 flag，不删除） |
| `{outdir}/{sample_id}/{sample_id}.dedup.bam.bai` | BAM 索引 |
| `{outdir}/{sample_id}/{sample_id}.dedup.markdup_stats.txt` | `samtools markdup -f` 统计表（评估/去重读段数、重复率） |

路径契约（供 subworkflow 接线）：dedup 输出 = `common/5_dedup_bam` outdir，逐样本 `sample_id.dedup.bam`。

### 1.3 参数

| config 字段 | CLI 旗标 | 默认值 | 说明 |
|---|---|---|---|
| `Procedure.samtools` | `samtools` | `samtools` | 可执行路径 |
| `bam_dir` | — | `indir` | 上游 BAM 目录 |
| `bam_suffix` | — | `""` | BAM 名中缀（如 `.dedup`） |

固定参数：`markdup -@ <threads> -f <stats> <in.bam> <out.bam>`，随后 `samtools index`。

直接调用示例：

```bash
samtools markdup -@ 4 -f outdir/sample1/sample1.dedup.markdup_stats.txt \
    aligned/sample1/sample1.bam outdir/sample1/sample1.dedup.bam
samtools index outdir/sample1/sample1.dedup.bam
```

## 2. 结果解读

- `{sample_id}.dedup.bam`：重复读段被置 `0x400` 标志（不物理删除）。供 `bwameth_extract` 消费——MethylDackel 默认忽略 duplicate flag 的读段，因此 WGBS 的甲基化计数自动只取非重复读段。
- `{sample_id}.dedup.markdup_stats.txt`：`EXAMINED`/`PAIRED`/`DUPLICATE` 等计数字段，重复率 `DUPLICATE / EXAMINED` 反映文库复杂度。

## 3. 算法原理与生物学意义

`samtools markdup` 依据 fixmate 记录的分子坐标（`ms` = 模板上 mate 的坐标、`mc` = CIGAR 的角色）识别同一原始片段的重复拷贝：5' 端坐标（考虑软/硬截断差异）、链方向与配对关系一致的读段对判定为 PCR 重复，只保留质量最高的一个，其余置 duplicate flag。该方法与 Picard MarkDuplicates 的坐标口径一致，但对双端重叠与截断处理的透明度可通过 `-f` 统计表核对。

**生物学意义**：WGBS 文库经 PCR 扩增后，同一原始片段会产生多条重复读段，若不去重会按扩增倍数放大其甲基化证据（人为抬高覆盖度并扭曲甲基化比例）。标记重复后在提取层面忽略它们，使甲基化定量代表独立分子层面的信号。RRBS/扩增子文库的重复来自 MspI 位点富集，属真实信号，故 subworkflow 仅在 WGBS 分支运行本模块。

## 4. 参考文献

- Li H, Handsaker B, Wysoker A, et al. The Sequence Alignment/Map format and SAMtools. *Bioinformatics* 2009;25(16):2078–2079. DOI: 10.1093/bioinformatics/btp352
- samtools markdup 文档：https://www.htslib.org/doc/samtools-markdup.html
- bwa-meth 文档：https://github.com/brentp/bwa-meth
