# teposition — TE 亚家族基因位置注释与读段支持(scRNA 侧)

对配置的 TE 亚家族 units 做 RepeatMasker 拷贝的基因组位置注释(类别 + 链向关系),
对选定 unit 的拷贝从 scRNA BAM 计唯一比对读段支持,并把可归属读段拆到细胞类型;
输出逐拷贝/汇总表、QC 探针表与三张图(位置分布、读段支持、细胞类型组成)。

模块只消费 subworkflow 传入的 config;所有逻辑在 `bin/*.py` 引擎中。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `rmsk_gtf` | RepeatMasker TE GTF(注释拷贝;contig 命名须与 gene GTF/BAM 一致) |
| `gene_gtf` | 基因模型 GTF/GTF.gz(bgzip+tabix 优先) |
| `sample_bams` | sample_id → scRNA BAM(形态 B:值由上游 raw-bam config 的 outdir f-string 拼出;键为纯 sample_id) |
| `Params.teposition.units` | 要注释的 TE 亚家族名列表(分析口径,必须显式) |
| `Params.teposition.count_unit` | 计数的 TE unit(如 HERVK-int) |
| `Params.teposition.cell_map_tsv`(可选) | 条码 → 细胞类型映射 TSV;设置时注册细胞类型规则与图,否则该组规则不入 DAG(输出决定流程) |

### 1.2 输出

```
{outdir}/
  te_position_per_copy.tsv             # 逐拷贝:类别/链向/read_through_compatible
  te_position_summary.tsv              # unit × 类别 汇总
  te_bam_read_support_per_copy.tsv     # 逐拷贝 × 样本 唯一读段数
  te_bam_read_support_summary.tsv      # 类别 × 样本 汇总
  te_mapq_distribution.tsv             # QC:MAPQ 分布
  te_overlap_sensitivity.tsv           # QC:重叠长度阈值敏感性
  te_overlap_histogram.tsv             # QC:重叠长度直方图
  te_gene_position.{fmt}               # 图 1:位置类别分布(单 unit)
  te_bam_read_support.{fmt}            # 图 2:类别 × 样本 读段支持
  te_reads_by_celltype.tsv             # 细胞类型读段归属(需 cell_map_tsv)
  te_reads_top_loci_by_celltype.tsv    # 每细胞类型 top loci
  te_reads_by_celltype_checkpoint.tsv  # 归属核对
  te_reads_by_celltype_per100.tsv      # 每 100 细胞归一表
  te_reads_celltype.{fmt}              # 图 3:细胞类型组成 + top loci
  teposition_*.sh                      # 各规则无时间戳回执
```

### 1.3 参数

| config 键 | 引擎 CLI | 默认 | 说明 |
|---|---|---|---|
| `enabled` | — | false | 节点门(node.py 注册) |
| `units` | `--units` | —(必填) | 注释的 TE 亚家族列表 |
| `count_unit` | `--unit` | —(必填) | 计数 unit |
| `mapq_unique` | `--mapq-unique` | 250 | 唯一比对 MAPQ 阈值(scTE 口径) |
| `cats` | `--cats` | promoter_proximal,upstream_5kb,downstream_5kb,intergenic | 计数兼容类别(read-through 不兼容集) |
| `cell_map_tsv` | `--cell-map-tsv` | — | 细胞类型映射表;缺省细胞类型组规则不入 DAG |
| `top_n` | `--top-n` | 引擎默认 | top loci 行数 |
| `fig_unit` | `--unit` | 汇总表首个 unit | 位置图显示的 unit |
| `sample_label` | `--sample-label` | — | JSON:sample_id → 图 3 显示名 |
| `formats` | `--format`(可重复) | png, svg | 图格式 |
| `dpi` | `--dpi` | 300 | 位图分辨率 |

直接调用示例:

```bash
apptainer exec --bind /data/16T <sif> \
  python modules/teposition/bin/count_bam_reads.py \
  --per-copy-tsv te_position_per_copy.tsv \
  --sample-bams '{"s1": "/path/s1.bam"}' \
  --unit HERVK-int --out-tsv te_bam_read_support_per_copy.tsv
```

### 1.4 规则

`teposition_annotate` → `teposition_count` → {`teposition_mapq`,
`teposition_sensitivity`, `teposition_fig_support`};`teposition_annotate`
→ `teposition_fig_position`;`teposition_count` → `teposition_celltype`
→ `teposition_fig_celltype`(细胞类型组仅在 cell_map_tsv 配置时被注册);
`teposition_result` 聚合。

运行模式:回执为裸引擎命令(`python bin/<engine>.py ...`),容器化由规则
`container:` 指令承担——`--sdm apptainer` 时 snakemake 把 shell 执行包进
fiberseq.sif;`--conda-prefix` 模式走本模块 yaml 的 conda 环境。回执内
不得再包一层 `apptainer exec`(镜像内无 apptainer 二进制,嵌套必死 127)。

## 2. 结果解读(三张图)

- **图 1 `te_gene_position`**:选定 unit 的逐拷贝位置类别分布(类别 × 链向),
  展示该亚家族插入位点相对基因模型的整体构成。
- **图 2 `te_bam_read_support`**(上下两面板):**A** 非读穿兼容类别
  (promoter/上下游/基因间区)拷贝的唯一读段支持计数堆叠条(按
  unique/多比对/零读段/BAM 缺 contig 四档);**B** 散点条带图,y =
  log10(唯一读段+1),每类别一列、按样本着色(样本图例在面板下方)。
  B 中**恒标注两个点**:全部"≥1 唯一读段"的(类别,样本,拷贝)点按
  唯一读段数降序排列,去重后取前 2 个拷贝放大标注——即该 unit 唯一
  读段支持最强的两个拷贝,用于给读者的眼睛锚定最强候选;标注按点位
  自动选左右偏移避让轴标签。只有这些类别的读段才可能来自 TE 自身。
- **图 3 `te_reads_celltype`**(两面板,行 = top-loci 拷贝,按总分子数降序,
  A/B 行对齐):**A** 每拷贝 × 样本的分子数色块——定长格、蓝色深浅按
  log10 计数编码(≥1,000 饱和),数值写在格内,底部横色条给刻度;
  **B** 每拷贝按细胞类型堆叠的每 100 细胞分子数横条(top-5 细胞类型 +
  other,分母 = 该样本该类型 QC 细胞数,两样本合并),条末端标总数,
  图例横排 3 列置于 B 面板轴标题下方。unassigned 不进 top-5 图例但计入
  other;归一口径与 `te_reads_by_celltype_per100.tsv` 一致。定位
  "哪些细胞在哪些位点读 TE"。

## 3. 算法原理

1. **位置类别**(annotate_gene_position):对每个 rmsk 段按优先级取第一个命中
   类别:promoter_proximal([TSS-2000, TSS+500] 链向感知窗,含 5 kb 侧翼基因;
   本体基因类别优先)→ five_prime_utr → CDS → three_prime_utr → exon_other →
   intron → upstream_5kb → downstream_5kb → intergenic;多基因命中取最高优先
   级、平局取中点到最近 TSS 最小;基因内类别按该基因全部转录本合并。
2. **读段支持**(count_bam_reads):primary 比对与拷贝区间重叠 ≥1 bp、
   MAPQ ≥ mapq_unique 的比对按 distinct CB-UB 计分子;类别限定为读穿不兼容集。
3. **QC 探针**(probe_mapq / probe_overlap_sensitivity):MAPQ 分布与重叠长度
   阈值(1/10/25/50/100 bp)敏感性,证明计数对阈值不敏感。
4. **细胞类型归属**(assign_reads_celltype):读段条码经映射表归到细胞类型,
   汇总类型 × 样本计数与每类型 top loci;checkpoint 与逐拷贝计数交叉核对。
5. **归一**(plot_reads_celltype):每类型按该类型细胞数归一到每 100 细胞。

生物学意义:该模块回答"注释到的 TE 拷贝相对基因在哪、scRNA 里哪些非读穿
读段落在这类拷贝上、来自什么细胞"。位置类别 + read_through_compatible 标记
把"宿主基因读穿"与"潜在自主转录候选"分开;读段支持与细胞类型归属给出
候选的样本/细胞层证据。DNA 结构层的真伪验证属 Fiberseq 侧 provirus 模块,
两层互补不互替。

## 4. 参考文献

- RepeatMasker: Smit AFA, Hubley R, Green P. Open-4.0. repeatmasker.org
- scTE: An O et al., Nat Commun 2021, PMID 33674594
- 位置类别体系参照 ChIPseeker:Yu G et al., Bioinformatics 2015, PMID 25765347
