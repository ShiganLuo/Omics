# tescreen — TE 位点级自主转录 / 调控元件候选分层筛选(scRNA 侧)

对 teposition 各家族 run 的逐拷贝表做位点级判别:惰性对照面板实测渗透
转录本底,再依次检验拷贝层归因、链方向、元件坐标读段剖面、终止形状与
双样本稳定性,输出分级候选位点表、交接 BED 与两张证据图。

模块定位是**候选提名器,不是终点验证器**——三层证据链的第一层:

1. **tescreen(本模块)**:scRNA 层证据链判别 → 分级候选 loci;
2. **provirus 模块**(modules/provirus):对提名位点做 DNA 结构层验证
   (两侧 LTR 完整性;`solo_copies`/`per_copy_tsv` 可聚焦本模块提名拷贝,
   `A_final_verdicts.tsv` 可直接作其 `per_copy_tsv` 传入);
3. **fiberbrowser 模块**(modules/fiberbrowser):位点级逐纤维目检
   (直接消费本模块的 `tescreen_candidates.bed`)。

模块只消费 subworkflow/直接调用传入的 config;所有逻辑在 `bin/*.py`
引擎中(四引擎:screen_tables / screen_reads / verdicts / figures)。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `Params.tescreen.teposition_root` | teposition 各家族 run 的父目录;模块按 `<root>/<family>/te_position_per_copy.tsv`、`te_bam_read_support_per_copy.tsv`、`te_reads_top_loci_by_celltype.tsv` 拼接(families + control_families 全部) |
| `Params.tescreen.families` | 候选 TE 亚家族列表 |
| `Params.tescreen.control_families` | 惰性对照面板家族列表(机制死透;见 §3.1 选对照原则) |
| `sample_bams` | sample_id → scRNA BAM(形态 B);读段层引擎用 |
| `gene_gtf`(可选) | 基因模型 GTF;仅 `anchor_genes` 配置时必填(链锚定取基因坐标) |
| `Params.tescreen.anchor_genes`(可选) | 链锚定基因(已知单链高表达);**缺省 → 链层整体不入 DAG,判定自动降 4 层**(README 记录) |
| `Params.tescreen.exemplar_loci`(可选) | 剖面图示教位点 {family, chrom, start, end, strand};缺省自动取最强候选 + 最 host-driven 位点 |

### 1.2 输出

```
{outdir}/
  A_locus_candidates.tsv          # 候选家族全部 intergenic 位点(合并+过滤标记)
  panel_loci_floor.tsv            # 对照面板 intergenic 位点 + 地板汇总行
  A4_stability_celltype.tsv       # 分样本 UMI/TSS 残差/双样本/细胞集中
  B_regulatory_candidates.tsv     # promoter_proximal/±5kb 位点(调控线初筛)
  B_panel_floor.tsv               # 对照面板同类别位点 + 地板
  A2_strand_anchor.tsv            # 链约定锚定(仅 anchor_genes 配置时产出)
  A2b_strand_test.tsv             # 元件同向链检验 + 5'/3' 侧翼拆分(同上)
  A3_profile_enrichment.tsv       # 元件坐标无链剖面(候选+对照)
  A3_control_thresholds.tsv       # 对照集指标分位(判读阈值)
  exemplar_locus_profiles.tsv     # 示教位点链分辨剖面(原始读段计数)
  A_final_verdicts.tsv            # 终判表(各层 join + 判定矩阵)
  tescreen_candidates.bed         # 交接 BED(0-based;fiberbrowser 直接收)
  tescreen_summary.tsv            # 每家族 × verdict 计数 + 阈值数字
  te_autonomous_screen_evidence.{fmt}  # 图 1:地板/判别平面/示教剖面
  te_promoter_sense_skew.{fmt}         # 图 2:promoter sense:antisense 偏斜
  figure_screens_summary.json     # 图源数字
  tescreen_*.sh                   # 各规则无时间戳回执
```

### 1.3 参数

| config 键 | 引擎 CLI | 默认 | 说明 |
|---|---|---|---|
| `enabled` | — | false | 节点门 |
| `teposition_root` | `--teposition-root` | —(必填) | 家族 run 父目录 |
| `families` | `--families` | —(必填) | 候选亚家族(逗号) |
| `control_families` | `--control-families` | —(必填) | 惰性对照面板 |
| `anchor_genes` | `--anchor-genes` | — | 链锚定基因;缺省链层不入 DAG |
| `exemplar_loci` | `--exemplar-loci` | 自动 | 示教位点 JSON 列表 |
| `merge_gap` | `--merge-gap` | 100 | 同链相邻段合并间距(bp) |
| `mapq_dominance` | `--mapq-dominance` | 0.6 | 位点 unique/reads 下限 |
| `panel_quantile` | `--panel-quantile` | 0.95 | 面板富余阈值分位 |
| `near_full_quantile` | `--near-full-quantile` | 0.9 | 家族内近全长 span 分位 |
| `mapq_unique` | `--mapq-unique` | 250 | 唯一比对 MAPQ 阈 |
| `flank_kb` | `--flank-kb` | 2 | 侧翼窗宽(kb) |
| `min_body_reads` | `--min-body-reads` | 50 | 读段层功效下限(low_power 标记) |
| `frac_sense_min` | `--frac-sense-min` | 0.9 | 链层元件同向下限 |
| `strand_p` | `--strand-p` | 0.05 | 链层 binomial p 阈 |
| `front_quantile` | `--front-quantile` | 0.05 | 3' 富集阈值(对照分位) |
| `host_driven_p05` | `--host-driven-p05` | 0.06 | host-driven 反向极端阈(对照 P05) |
| `bed_levels` | `--bed-levels` | strong,element_sense | BED 收录层级 |
| `formats` | `--formats` | png, svg | 图格式 |
| `dpi` | `--dpi` | 300 | 位图分辨率 |

verdicts 的判定阈值是方法学口径(§3.6),调阈值须同步 README 与交付
文档(自建方法,无文献同款,变更留痕)。

直接调用示例:

```bash
apptainer exec --bind /data/16T <sif> \
  python modules/tescreen/bin/screen_tables.py \
  --teposition-root /path/te/auto_trans \
  --families HERVK-int,L1MDb --control-families Charlie17,L1M6B \
  --out-locus-candidates A_locus_candidates.tsv \
  --out-panel-loci panel_loci_floor.tsv \
  --out-stability A4_stability_celltype.tsv \
  --out-promoter-candidates B_regulatory_candidates.tsv \
  --out-panel-promoter B_panel_floor.tsv
```

### 1.4 规则

`tescreen_tables` → `tescreen_reads` → `tescreen_verdict` →
`tescreen_figures`;`tescreen_result` 聚合。链层输出
(A2_strand_anchor / A2b_strand_test)仅在 `anchor_genes` 配置时注册
入 DAG(输出决定流程);链层缺席时 verdicts 以 4 层口径判定并在
summary 记录。运行模式与 teposition 相同:回执为裸引擎命令,容器化由
规则 `container:` 承担(--sdm apptainer 时走 fiberseq.sif)。

## 2. 结果解读

### 2.1 三类信号源(判读的总纲)

intergenic TE 位点上的读段按转录起始/终止位置只有三类来源:

- **元件自主转录**:起点在元件自身启动子(ERV 5' LTR / L1 5'UTR),
  终点在元件 3' polyA——方向、分布、边界全由元件结构决定;
- **宿主读穿**:宿主 Pol II 转录延伸穿过元件,起点与 polyA 都在元件
  外;方向由宿主链决定(对元件随机);
- **渗透/eRNA 背景**:全基因组低水平机会性转录与增强子 RNA,弱、
  平、方向不定,即对照面板实测的地板。

| 信号源 | 读段方向(相对元件) | 沿元件分布 | 3' 侧翼(元件 polyA 端外) | 稳定性 |
|---|---|---|---|---|
| 元件自主转录 | 与元件链一致 | 3' 端富集(§3.4) | 低(终止于元件内) | 可细胞特异、双样本复现 |
| 宿主读穿 | 与宿主链一致 | 近均匀 | 5' 侧翼更高 | 随宿主 |
| 渗透/eRNA | 不定、低量 | 均匀 | 两侧近似 | 弱、平 |

**判定的证据边界(措辞口径)**:本筛选的四维证据(链方向、沿元件分布、
3' 侧翼终止、稳定性)以 3' 端标签(10x 3' 化学)测得,能确定的是
"转录方向由元件方向决定、终止落在元件内(含 polyA 位点)";**不能区分
TSS 位于元件内部还是紧邻的外来残段**(如异家族 LTR/Alu 碎片贴在元件
边界外侧数十 bp 内,读段形状与 int 内部起始不可分)。因此对无两侧
LTR 的退化元件,"自主转录候选"的严格表述为:**元件方向驱动、与元件
局部起始兼容的转录;其启动子来源(int 内部隐蔽启动子 vs 紧邻残段)
需 TSS 层证据(5' 端文库 / CAGE)区分**。元件结构完整性(ORF/LTR)
与本判定正交:可转录只需 cis 调控位点(启动子 + polyA 信号,百 bp
级)+ 可及染色质,不要求复制完整结构。

### 2.2 两张图

- **图 1 `te_autonomous_screen_evidence`**:A 面板 = 各家族 intergenic
  位点 UMI 箱线(候选/死对照分色)+ 面板 P95 虚线(量);B 面板 =
  判别平面(x 链同向比例,y 元件 5' 半区比例,阈值线入图例;方向 ×
  形状);C 面板 = 示教位点链分辨剖面(实心 = 元件同向,斜线纹 =
  反向;5' 侧翼/前半/后半/3' 侧翼四区,原始计数 symlog)。
- **图 2 `te_promoter_sense_skew`**:promoter_proximal 位点
  sense:antisense 配对条形 + 双侧 binomial p(候选实色/死对照斜线纹);
  LTR 家族强同向偏斜 = TE 启动子接管宿主 TSS 窗的信号。

### 2.3 表怎么读

- `A_final_verdicts.tsv` 的 verdict 分级:五层全过 = "自主转录候选
  (强)";链同向但形状/稳定性缺 = "元件同向候选";链反向极端 =
  "host_driven(读穿)";其余背景。**候选 ≠ 证明**——最终主张需
  provirus 结构层闭合。
- `tescreen_candidates.bed`:fiberbrowser 直接收(chrom/start/end/
  name,0-based);provirus 侧用判定表 copy_id 喂 `solo_copies`、
  `A_final_verdicts.tsv` 喂 `per_copy_tsv`。

## 3. 算法原理

1. **惰性对照面板(地板)**:对照须与候选在拷贝数/位置分布/拷贝
   长度/类内分歧(mappability)/机制死透五轴上周密匹配;单对照不可
   能全轴匹配,取跨类(DNA 转座子)+ 同类(老 ERV/LINE)多对照铺开。
   地板 = 面板 intergenic 位点 UMI 分布的分位(默认 P95,取背景长尾
   上限)。mappability 偏差方向固定:对照更老分歧 → 地板高估 → 富余
   判读偏保守。筛选换数据集须换对照集(选对照原则见 teposition
   README §2.2 死对照校准协议)。
2. **位点合并与拷贝层**:rmsk 段同 chrom 同链相邻 <merge_gap 合并,
   合并后 UMI/unique 总和对账 = 逐段总和。判据:intergenic(基因内
   与 ±5kb 类别读穿兼容,唯 intergenic 读段可归因于元件);UMI >
   面板分位;unique/reads ≥ mapq_dominance(MAPQ≥250 的唯一命中定义
   排除同族多比错置);near_full_length = span ≥ 家族分位(家族内
   分位跨家族可比)。逐段求和口径下跨相邻段读段重复计入——对候选
   与面板对称,相对比较不受影响。
3. **链约定锚定与链层**:10x 3' 文库链信息是定向捕获的副产物——
   珠子引物 5'-[R1][CB][UMI]-poly-dT 与 mRNA 反平行杂交,逆转录使
   第一链 5' 端挂条码 = 转录本 3' 侧;模板切换在 5' 侧加 TSO;PCR
   两引物分别识别两端,P5/P7 对应唯一,反向取向分子造不出来——
   read 序列是 mRNA 链的确定性函数,比对器只读出建库预定的方向。
   极性必须实测锚定(锚定基因体 flag 一致率 + 近/远背景窗方向随
   基因链翻转排除比对器偏好);链噪声底 2-4%(内部引物/反义本/嵌合),
   故链层阈值取 frac≥0.9 + binomial p<0.05。读穿方向由宿主 TSS 决
   定对元件随机;元件启动子产物必与元件链一致。
4. **元件坐标剖面(无链)**:以 te_strand 定义元件 5'/3' 端;
   front_half_ratio(前/后半区)、尾五分位、侧翼 containment。已知
   功效边界:尾五分位在短元件上饱和(区分度耗尽)、3' 覆盖偏好使尾
   部富集不特异——3' 富集以 front_half 低于对照分位为准,形状证据
   与链层、侧翼拆分组合。
5. **稳定性**:双样本 UMI 均超面板分位;细胞类型集中度以
   teposition top-loci 表评估(覆盖率受限,NA 不计缺);TSS 独立残差
   在过筛位点集上构造性为正,无区分度,仅记录。
6. **判定矩阵(五层口径,阈值全部 CLI 化)**:拷贝过滤(归因前提)/
   链方向(方向签名)/3' 富集(polyA 转录本的 3' 覆盖偏好签名)/
   终止形状(3' 侧翼读段 < 5' 侧翼)/稳定性(复现)。链层缺席自动
   4 层。分级见 §2.3。
7. **调控线 sense 偏斜**:promoter_proximal 位点(合并主导段)
   sense:antisense 双侧 exact binomial;LTR 提供同向启动子被表达选择
   固定是既有机制(Chuong 2016/2017),死 LINE 家族读穿方向随机应无
   偏斜。分母 = 对照面板同类别位点分位。

统计口径:全部 p 为名义值(样本量见交付 README);binomial 用于比例
型指标,非参分位作分布阈值;富余表述为"超出惰性对照地板的富余",
分母必须点名。

适用条件与局限:detection scope——10x 3' polyA 文库对 Pol III 游离
RNA 与非 polyA eRNA 部分盲;侧翼读段未做拷贝级消歧(簇内相邻家族
拷贝可落入侧翼窗);每年龄组单动物时位点级统计为名义值;"强候选"
是 RNA 层证据链结论,自主启动子的最终主张需 DNA 结构层(两侧 LTR
完整性)或加帽转录本证据。

生物学意义:该模块回答"哪些 intergenic TE 拷贝的读段超出惰性对照
本底,且方向/形状/稳定性与元件自身启动子驱动一致;哪些 TE 位点在
宿主 TSS 窗内呈同向接管偏斜"。它把"基因间区 TE 有读段"从定性观察
转化为可对照校准、可分方向、可分形状的证据链判别,并为 provirus
结构验证与 fiberbrowser 目检提供分级提名——样本间对比可观察
(youth vs middle age)候选层级与细胞类型分布的变化,但机制/因果
结论超出读数口径。

## 4. 参考文献

- Smit AFA, Hubley R, Green P. RepeatMasker Open-4.0. 2013-2015.
  http://www.repeatmasker.org
- He J, Babarinde IA, Sun L, et al. Identifying transposable element
  expression dynamics and heterogeneity during development at the
  single-cell level with a processing pipeline scTE. Nat Commun, 2021,
  12(1): 1456. doi:10.1038/s41467-021-21808-x. PMID: 33674594
- ENCODE Project Consortium. An integrated encyclopedia of DNA elements
  in the human genome. Nature, 2012, 489(7414): 57-74.
  doi:10.1038/nature11247. PMID: 22955616
- Jensen TH, Jacquier A, Libri D. Dealing with pervasive transcription.
  Mol Cell, 2013, 52(4): 473-484. doi:10.1016/j.molcel.2013.10.032.
  PMID: 24267449
- Ørom UA, Derrien T, Beringer M, et al. Long noncoding RNAs with
  enhancer-like function in human cells. Cell, 2010, 143(1): 46-58.
  doi:10.1016/j.cell.2010.09.001. PMID: 20887892
- Chuong EB, Elde NC, Feschotte C. Regulatory evolution of innate
  immunity through co-option of endogenous retroviruses. Science, 2016,
  351(6277): 1083-1087. doi:10.1126/science.aad5497. PMID: 26941318
- Chuong EB, Elde NC, Feschotte C. Regulatory activities of transposable
  elements: from conflicts to benefits. Nat Rev Genet, 2017, 18(2):
  71-86. doi:10.1038/nrg.2016.139. PMID: 27867194
- Yang WR, Ardeljan D, Pacyna CN, et al. SQuIRE reveals locus-specific
  regulation of interspersed repeat expression. Nucleic Acids Res, 2019,
  47(5): e27. doi:10.1093/nar/gky1301. PMID: 30624635
- Yu G, Wang LG, He QY. ChIPseeker: an R/Bioconductor package for ChIP
  peak annotation, comparison and visualization. Bioinformatics, 2015,
  31(14): 2382-2383. doi:10.1093/bioinformatics/btv145. PMID: 25765347

(条目字段经 NCBI esummary 核验;对照面板地板、判定矩阵与剖面指标
为自建方法,无直接文献同款,依据见 §3 与 teposition README §2.2。)
