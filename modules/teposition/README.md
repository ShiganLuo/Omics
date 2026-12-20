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

## 2. 结果解读

### 2.1 三张图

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

### 2.2 基因间区读段支持的普遍本底与判读

**现象**:几乎所有 unit 的 `te_bam_read_support_*` 表里,intergenic 类别都
占据最大份额的"≥1 唯一读段"拷贝,且绝大多数 intergenic 拷贝都有读段。
这**不是**该家族被激活的证据——用惰性对照即可证伪:机制上早已死透的
家族呈同样的图景。实测锚点(rheMac10 恒河猴卵巢 scRNA,2 样本,2026-12):

| 家族 | 性质 | 拷贝数 | intergenic 拷贝 | 带 ≥1 unique 读段 | intergenic UMI/拷贝中位 | intergenic reads MAPQ255 占比 |
|---|---|---|---|---|---|---|
| Charlie17 | hAT-Charlie DNA 转座子(死) | 540 | 209 (38.7%) | 92.8% | 7 | 83% |
| L1M6B | 古老 LINE(死,5' 截断片段) | 572 | 289 (50.5%) | 93.8% | 7 | 82% |
| L1MDb | 古老 LINE(死) | 853 | 556 | 94.4% | 6 | 79% |
| HERVK-int | 候选(ERV) | 581 | 306 (52.7%) | 85.9% | 55 | 77% |

两个机制无关的死元件类(DNA 转座子与古老 LINE)convergent 到同一
地板值(中位 7 UMI/拷贝),说明"intergenic 广泛唯一读段"是**基因组级
渗透转录本底**——全基因组低水平转录的实证见 ENCODE Project
Consortium(2012),机会性/副产品转录的综述见 Jensen TH et al.(2013)。
同家族多比对也不构成来源:MAPQ≥250 的读段按定义在
含全部家族拷贝的参考里唯一命中,死候选两类的 MAPQ255 占比相当
(77–83%),QC 表 `te_mapq_distribution.tsv` 可逐类核对(unique 与
多比对的分层是位点级 TE 定量的核心方法学问题,Yang WR et al. 2019
对同族多比对的处理可参照)。

**本底的来源是外部起始**:intergenic 位点上的唯一读段证明"有转录经过
该位点"(locus-true),但起始点在元件之外——邻近基因的渗透转录
(Jensen TH et al. 2013)、增强子 RNA(eRNA 的原始证据见 Ørom UA
et al. 2010)、未注释 TSS、超出 5 kb 窗口的 read-through;TE-LTR 被
征用为邻近基因增强子、从而成为外部起始源的实证见 Chuong EB et al.
(2016),系统综述见同作者(2017)。诊断
特征是**距离-TSS 衰减**:有读段的 intergenic 拷贝比无读段拷贝显著更
靠近 TSS(HERVK-int:中位 |dist| 17 kb vs 209 kb,62% vs 0% 在 20 kb
内;死家族同样呈衰减:Charlie17 43 kb vs 224 kb)。衰减是普遍几何,
不挑家族死活,故"远离基因的 intergenic 读段"也不等于自主转录——死
片段没有自己的启动子(多数 intergenic 拷贝中位长度仅 0.1–0.6 kb)。

**判读规则**:

1. intergenic 行不得按"有无读段"读作 TE 自主转录——本底覆盖 ~93% 拷贝。
2. 可报告信号 = **超出惰性对照地板的富余**,两个口径都要:per-copy
   intergenic UMI 中位数之比,与逐细胞类型 per-100 分子中位数之比(后者
   须各细胞类型方向一致)。贴地板的家族(如 L1MDb,中位 6 ≈ 地板 7)
   属纯背景,应从自主转录候选中剔除。实测富余锚点:HERVK-int 对
   L1M6B per-copy 8×、per-100 中位 4×;对 Charlie17 per-100 中位 9.3×。
   地板本身有家族浮动(死家族之间也有 2–3× 尾差),报告时点名分母。
3. 自主转录主张仍需位点级证据链(拷贝两侧 LTR/L1 5'UTR 完整 + 5' 端
   起始特征:5' 富集、链方向与 TE 启动子一致);本模块输出是存在性
   证据,不构成该主张。

**死对照校准协议**(自建方法,无直接文献同款;三家族实测为锚,最接近
的文献支撑为上述方法学与渗透转录警示):同一 config 仅换 `units`/`count_unit`/`fig_unit`
跑一个拷贝数与候选相差 ±10% 内的惰性家族(rheMac10 可选 hAT-Charlie
或古老 L1M* 系;家族清单用 Python 正则解析 rmsk GTF 的
gene_id/family_id/class_id 属性枚举,勿用 awk,可静默空输出),按上表
口径对读。

## 3. 算法原理

1. **位置类别**(annotate_gene_position):对每个 rmsk 段按优先级取第一个命中
   类别:promoter_proximal([TSS-2000, TSS+500] 链向感知窗,含 5 kb 侧翼基因;
   本体基因类别优先)→ five_prime_utr → CDS → three_prime_utr → exon_other →
   intron → upstream_5kb → downstream_5kb → intergenic;多基因命中取最高优先
   级、平局取中点到最近 TSS 最小;基因内类别按该基因全部转录本合并
   (拷贝注释来自 RepeatMasker;类别优先级体系参照 ChIPseeker,
   Yu G et al. 2015)。
2. **读段支持**(count_bam_reads):primary 比对与拷贝区间重叠 ≥1 bp、
   MAPQ ≥ mapq_unique 的比对按 distinct CB-UB 计分子;类别限定为读穿不兼容集
   (唯一比对阈值口径沿用 scTE,He J et al. 2021)。
3. **QC 探针**(probe_mapq / probe_overlap_sensitivity):MAPQ 分布与重叠长度
   阈值(1/10/25/50/100 bp)敏感性,证明计数对阈值不敏感。
4. **细胞类型归属**(assign_reads_celltype):读段条码经映射表归到细胞类型,
   汇总类型 × 样本计数与每类型 top loci;checkpoint 与逐拷贝计数交叉核对。
5. **归一**(plot_reads_celltype):每类型按该类型细胞数归一到每 100 细胞。

生物学意义:该模块回答"注释到的 TE 拷贝相对基因在哪、scRNA 里哪些非读穿
读段落在这类拷贝上、来自什么细胞"。位置类别 + read_through_compatible 标记
把"宿主基因读穿"与"潜在自主转录候选"分开;读段支持与细胞类型归属给出
候选的样本/细胞层证据。基因间区读段大多是基因组级渗透转录本底,自主
转录候选的判读以惰性对照地板为参照,只报告超出地板的富余(见 §2.2)。
DNA 结构层的真伪验证属 Fiberseq 侧 provirus 模块,
两层互补不互替。

## 4. 参考文献

- Smit AFA, Hubley R, Green P. RepeatMasker Open-4.0. 2013-2015. http://www.repeatmasker.org
- Yu G, Wang LG, He QY. ChIPseeker: an R/Bioconductor package for ChIP peak annotation, comparison and visualization. Bioinformatics, 2015, 31(14): 2382-2383. doi:10.1093/bioinformatics/btv145. PMID: 25765347
- He J, Babarinde IA, Sun L, et al. Identifying transposable element expression dynamics and heterogeneity during development at the single-cell level with a processing pipeline scTE. Nat Commun, 2021, 12(1): 1456. doi:10.1038/s41467-021-21808-x. PMID: 33674594
- ENCODE Project Consortium. An integrated encyclopedia of DNA elements in the human genome. Nature, 2012, 489(7414): 57-74. doi:10.1038/nature11247. PMID: 22955616
- Jensen TH, Jacquier A, Libri D. Dealing with pervasive transcription. Mol Cell, 2013, 52(4): 473-484. doi:10.1016/j.molcel.2013.10.032. PMID: 24267449
- Ørom UA, Derrien T, Beringer M, et al. Long noncoding RNAs with enhancer-like function in human cells. Cell, 2010, 143(1): 46-58. doi:10.1016/j.cell.2010.09.001. PMID: 20887892
- Chuong EB, Elde NC, Feschotte C. Regulatory evolution of innate immunity through co-option of endogenous retroviruses. Science, 2016, 351(6277): 1083-1087. doi:10.1126/science.aad5497. PMID: 26941318
- Chuong EB, Elde NC, Feschotte C. Regulatory activities of transposable elements: from conflicts to benefits. Nat Rev Genet, 2017, 18(2): 71-86. doi:10.1038/nrg.2016.139. PMID: 27867194
- Yang WR, Ardeljan D, Pacyna CN, et al. SQuIRE reveals locus-specific regulation of interspersed repeat expression. Nucleic Acids Res, 2019, 47(5): e27. doi:10.1093/nar/gky1301. PMID: 30624635

(条目字段经 NCBI esummary 批量核验:作者/标题/期刊/年卷期页/DOI;PMID 可直接回查。条目按正文首次引用顺序排列。)
