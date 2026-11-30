# overlap — 跨比较集合交集分析(Venn / UpSet)

对同一基因组内 **≥2 个比较** 的差异结果做集合交集:每个面板(gene/TE × up/down)画一张
Venn 图(2-6 个集合)或 UpSet 风格两两交集柱状图(≥7 个集合),并输出所有比较共有的
特征清单(`*_shared.tsv`)。上游为 DESeq2 的 `*.name.tsv`,下游为 RNAseq_report
(仅汇总:嵌入图片 + 把 shared 清单写进 Excel)。

## 怎么跑

    # 真实命令(项目 51,GRCm39,两个比较)
    python /data/16T/luosg/workflow/Omics/modules/overlap/bin/venn_intersects.py \
        --gene-set "Young_2M_vs_Old_12M=/data/16T/luosg/results/51/RNAseq/diff_expression/GRCm39/Young_2M_vs_Old_12M/TEcount/Young_2M_vs_Old_12M.TEcount_Gene.name.tsv" \
        --gene-set "Young_2M_vs_MiddleAged_8M=/data/16T/luosg/results/51/RNAseq/diff_expression/GRCm39/Young_2M_vs_MiddleAged_8M/TEcount/Young_2M_vs_MiddleAged_8M.TEcount_Gene.name.tsv" \
        --te-set "Young_2M_vs_Old_12M=/data/16T/luosg/results/51/RNAseq/diff_expression/GRCm39/Young_2M_vs_Old_12M/TEcount/Young_2M_vs_Old_12M.TEcount_TE.name.tsv" \
        --te-set "Young_2M_vs_MiddleAged_8M=/data/16T/luosg/results/51/RNAseq/diff_expression/GRCm39/Young_2M_vs_MiddleAged_8M/TEcount/Young_2M_vs_MiddleAged_8M.TEcount_TE.name.tsv" \
        -o /tmp/overlap/GRCm39 -f png -d 300 -l /tmp/overlap/GRCm39.log

    # 流程内一命令运行(polygenomes 形态;平铺形态把 --genome 去掉)
    snakemake -s modules/overlap/polygenomes/overlap.smk \
        --configfile config.json --use-apptainer overlap_result

输入文件(`*.name.tsv`)= DESeq2 每个比较的结果表,列要求:
`gene_name`(首列,即 Feature_Name)、`log2FoldChange`、`padj`。

## 怎么读

输出目录(--outdir):

| 文件 | 含义 |
|---|---|
| `venn_gene_up.<fmt>` | gene 面板上调集合的 Venn/UpSet 图(≤6 集合为 Venn,≥7 为两两交集柱状图) |
| `venn_gene_down.<fmt>` | gene 面板下调集合 |
| `venn_te_up.<fmt>` | TE 面板上调集合 |
| `venn_te_down.<fmt>` | TE 面板下调集合 |
| `venn_*_shared.tsv` | 该面板所有比较共有的特征(列 `Feature_Name`,升序),即 Venn 中心区/全交集 |

图只在提供对应输入族(`--gene-set` / `--te-set`)时生成;`*_shared.tsv` 的行数即全交集大小。
报告侧 Excel 的 `Venn_gene_up` 等 sheet 即这些 shared 清单的汇总,不另行计算。

### 图像结构与元件含义

- **Venn 图(2-6 集合)**:每个椭圆 = 一个比较的显著特征集合;圈内数字 = 落入该区域的
  特征数(仅本集合 / 与其他集合交叠);区域互斥,数字之和 = 并集大小;标题为面板名
  (Gene Up / Gene Down / TE Up / TE Down)。集合标签 = 比较名(`_vs_` 显示为空格)。
- **UpSet 风格柱状图(≥7 集合)**:x 轴为两两比较组合,柱高 = 两集合交集大小,柱上数字为计数。
- `*_shared.tsv`:所有集合的全交集,对应 Venn 最中心区域。

## 怎么算

1. **定阈值集合**:对每个比较的 `*.name.tsv`,按 DESeq2 ScreenFeature 同款阈值
   `padj < 0.05` 且 `|log2FoldChange| >= 0.58` 取显著行;
   `log2FoldChange > 0` 入 up 集合,`< 0` 入 down 集合(方向即实验组/对照组,与
   DESeq2 对比定义一致)。特征名取首列(gene_name)。
2. **面板**:gene 面板聚合各比较的 `TEcount_Gene.name.tsv`,te 面板聚合 `TEcount_TE.name.tsv`;
   up/down 两个方向各出一图,共 4 个面板。
3. **画图**:集合数 2-6 → venn.py(自带副本)绘制对称椭圆 Venn,区域标注互斥计数;
   ≥7 或 venn 库不可用 → 两两交集柱状图(`|A∩B|` 逐对枚举)。
4. **全交集清单**:`∩` 所有集合,排序后写 `*_shared.tsv`(表头 `Feature_Name`)。

阈值参数化:`--padj-cut`(默认 0.05)、`--lfc-cut`(默认 0.58);图像 `--format`
(可重复,默认 png,支持 matplotlib 全格式)与 `--dpi`(默认 300)。

## 参数表

| 短 | 长 | 默认 | 说明 |
|---|---|---|---|
| -g | --gene-set | (可重复) | gene 级 `LABEL=PATH`,LABEL=比较名,PATH=TEcount_Gene.name.tsv |
| -t | --te-set | (可重复) | TE 级 `LABEL=PATH`,PATH=TEcount_TE.name.tsv |
| -a | --padj-cut | 0.05 | 显著性 padj 阈值 |
| -c | --lfc-cut | 0.58 | 显著性 \|log2FC\| 阈值 |
| -o | --outdir | 必填 | 输出目录 |
| -n | --prefix | venn | 输出文件名前缀 |
| -f | --format | png | 图像格式,可重复 |
| -d | --dpi | 300 | 光栅分辨率 |
| -l | --log | (无) | 日志文件;缺省仅 stdout |

每族输入至少 2 个比较(`<2` 直接报错),gene/te 两族可只给其一。

## 参考文献

- Venn 绘图库:venn.py(bundled,源自 src/common/statistics_plot/Python/venn.py)。
- 集合阈值口径:DESeq2.r ScreenFeature(padj < 0.05, |log2FC| >= 0.58)。
- UpSet 图概念:Lex A, et al. (2014) UpSet: Visualization of Intersecting Sets. IEEE VAST.
