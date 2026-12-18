# bismark_dedup 子模块说明

对 Bismark 比对 BAM 去重（`bismark deduplicate`），去除 PCR 重复。逐样本规则 `bismark_dedup` + 聚合规则 `bismark_dedup_result`。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 来源 | 形态 |
|---|---|---|
| 比对 BAM | `bam_dir` + `bam_suffix` | `{bam_dir}/{sample_id}/{sample_id}{bam_suffix}.bam`；`bam_dir` 缺省回落 `indir`，`bam_suffix` 缺省为空 |

### 1.2 输出

| 输出 | 说明 |
|---|---|
| `{outdir}/{sample_id}/{sample_id}.dedup.bam` | 去重后 BAM（bismark 原生名 `<basename>.deduplicated.bam`，run 块内改名为此规范名） |
| `{outdir}/{sample_id}/{sample_id}_deduplication_report.txt` | 去重报告（保留/移除读段数） |

路径契约（供 subworkflow 接线）：dedup 输出 = `common/5_dedup_bam` outdir，逐样本 `sample_id.dedup.bam`。

### 1.3 参数

| config 字段 | CLI 旗标 | 默认值 | 说明 |
|---|---|---|---|
| `Procedure.bismark` | `bismark` | `bismark` | 可执行路径 |
| `bam_dir` | — | `indir` | 上游 BAM 目录 |
| `bam_suffix` | — | `""` | BAM 名中缀（如 `.dedup`） |

直接调用示例：

```bash
bismark deduplicate --bam outdir/sample1/sample1.bam --output_dir outdir/sample1
```

## 2. 结果解读

- `{sample_id}.dedup.bam`：去重后的比对 BAM，供 `bismark_extract` 消费。
- `{sample_id}_deduplication_report.txt`：去重前后读段数与重复率，用于评估文库复杂度。

## 3. 算法原理与生物学意义

去重按染色体、起始坐标与链方向（双端还含第二读段起始坐标）判定重复，同一位置只保留一条比对。WGBS 文库经 PCR 扩增后，同一原始片段会产生多条重复读段，去重可消除 PCR 扩增偏好对甲基化计数的扭曲。

**生物学意义**：去重后的 BAM 代表独立分子层面的甲基化信号，是 WGBS 甲基化定量与差异甲基化分析的标准输入；RRBS/扩增子文库不适用去重（酶切位点导致真实重复）。

## 4. 参考文献

- Krueger F, Andrews SR. Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. *Bioinformatics* 2011;27(11):1571–1572. DOI: 10.1093/bioinformatics/btr167
- Bismark 文档：https://felixkrueger.github.io/Bismark/
