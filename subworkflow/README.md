# RNA-SNP/subworkflow 目录说明

本目录包含多个 Snakemake 子工作流（subworkflow），用于不同类型的转录组/表观组数据分析。每个 .smk 文件为一个分析流程主入口，集成了多个标准化模块。

---

## 各工作流简介

### 1. CLIP.smk

- **用途**：iCLIP/CLIP-seq 数据分析全流程。
- **主要模块**：
  - fastqc_raw：原始数据质控
  - cutadapt：去接头/质控
  - fastqc_trimmed：修剪后质控
  - star/hisat2：比对
  - 后续分析（如 PureCLIP、UmiTools 等可扩展）
- **输入**：原始fastq，配置json
- **输出**：标准bam、质控报告等

igv模块准备:

```json
  "igv": {
        "js": "/data/pub/zhousha/Reference/igv.min.js",
        "id": "mm39",
        "name": "Mouse (GRCm39/mm39)",
        "publicPathMap": {
            "/data/pub/zhousha/": "/data/",
            "/data/pub/zhousha/Reference/": "/ref/"
        },
        "fastaURL": "/data/pub/zhousha/Reference/mouse/GENCODE/GRCm39/GRCm39.primary_assembly.genome.fa",
        "indexURL": "/data/pub/zhousha/Reference/mouse/GENCODE/GRCm39/GRCm39.primary_assembly.genome.fa.fai",
        "cytobandURL": "/data/pub/zhousha/Reference/mouse/GENCODE/GRCm39/mm39.cytoBand.txt",
        "tracks": [
            {
                "name": "Gencode vM38 genes",
                "format": "gtf",
                "url": "/data/pub/zhousha/Reference/mouse/GENCODE/GRCm39/gencode.vM38.basic.gene_exon.sorted.gtf.gz",
                "indexUrl": "/data/pub/zhousha/Reference/mouse/GENCODE/GRCm39/gencode.vM38.basic.gene_exon.sorted.gtf.gz.tbi"
            },
            {
                "name": "Gencode rmsk repeats",
                "format": "gtf",
                "url": "/data/pub/zhousha/Reference/mouse/GENCODE/GRCm39/GRCm39_GENCODE_rmsk_TE.sorted.gtf.gz",
                "indexUrl": "/data/pub/zhousha/Reference/mouse/GENCODE/GRCm39/GRCm39_GENCODE_rmsk_TE.sorted.gtf.gz.tbi"
            }
        ]
    }
```

1. 注释轨道

- 注释轨道需要自己建立索引，以防止浏览器全量加载注释卡死（F12观察返回码是否为200,200则是没有配置索引）
```sh
tabix -g gff [gft.gz]
```
- nginx需要确保sendfile是开启状态(on)

2. publicPathMap

为了让nginx能够获取流程生成html内的内容，特意配置了这个map，以生成相对路径让nginx能够读取

**publicPathMap 的键必须按部署手动配置,仓库不预设**:键是生成 HTML 内资源绝对路径的前缀,值是 nginx 对外的 URL 前缀,两者都取决于部署机器的文件系统布局与 nginx 的 location/alias 配置,无法从仓库推断。仓库内 `/data/pub/zhousha/…` 键是旧服务器(math_zhou)的示例;换机器部署时把键改成当前资源路径的公共前缀(如 `/data/16T/Database/Reference/`、`/data/16T/Database/`),值与 nginx 配置的 URL 对应(`/ref/`、`/data/`)。键与实际路径前缀不匹配时,生成端(`track.py` 的 `_rewrite_resource_url`)会退化为相对路径,浏览器取不到参考文件、IGV 轨道加载失败。

待做：
- [] 增加UMI提取方式字段

#### UMI-tools工作原理

Read: TAGCCGGCTTTGCCCAATTGCCAAATTTTGGGGCCCCTATGAGCTAG Barcode: NNNXXXXNN

Barcode: TAGCCGGCT
UMI: TAGCT
library barcode: CCGG
Processed data: CCGGTTGCCCAATTGCCAAATTTTGGGGCCCCTATGAGCTAG



#### UMI提取和trim顺序

UMI提取依赖序列不被破坏，建议先提取UMI，再做trim比较安全

#### 常见UMI模式

1. NNNXXXXNN

常见iCLIP实验

2. NNNNNXXXXXXNNNN

[iCLIP2 protocol](https://doi.org/10.1016/j.ymeth.2019.10.003)

解释：

- N为随机序列，即UMI
- XXXX为barcode，用于区分样本，后续demultiplex拆分样本(如果有多个样本的话)

注意：

如果是单个样本，X需要被替换为N，即全是UMI


### 2. CoCulture.smk
- **用途**：共培养体系转录组分析。
- **主要模块**：
  - SOAPnuke：原始数据过滤
  - hisat2：多物种比对
  - ngs_disambiguate：去除混合比对
  - TEtranscripts（TEcount + TElocal）：基因和转座子表达定量
- **输入**：fastq，物种基因组信息
- **输出**：区分物种的 BAM、TE 表达量矩阵

### 3. MERIP.smk
- **用途**：MeRIP-seq/m6A-seq 数据分析。
- **主要模块**：
  - cutadapt：去接头
  - hisat2：比对
  - igv：可视化
  - exomePeak：甲基化位点检测
- **输入**：fastq，设计信息
- **输出**：dedup bam、peak表等

### 4. RNAseq.smk

- **用途**：常规转录组综合分析（表达定量、差异分析、融合基因、变异检测）。

#### 管道流程

```
FASTQ
  ├─ cutadapt / trimmomatic / trim_galore ── trimmed FASTQ
  │    ├─ star / hisat2 ── BAM ── TEtranscripts (TEcount + TElocal) ── TE 矩阵
  │    │    └─ DESeq2 ── 差异表达
  │    │         └─ function ── GO/KEGG/GSEA
  │    ├─ hisat2 (dta) ── StringTie ── 转录本组装 + TE chimeric
  │    ├─ RmrRNA + bowtie2 ── rRNA去除 ── STAR (chimeric) ── gatk_prepare ── arriba
  │    ├─ STAR (SNP) ── XenofilteR ── gatk_prepare_SNP ── gatk_RNAseq ── RNA SNP VCF
  │    └─ RNAseq_report ── 汇总报告
  └─
```

#### 模块控制 (enabled)

每个模块通过 `Params.<module>.enabled` 控制是否产出最终文件。默认 `true`，向后兼容。

下游模块拥有最高权限——Snakemake DAG 自动解析依赖，下游 enabled 会自动拉起上游产出。

| Params key | 产出文件 | 说明 |
| --- | --- | --- |
| `Params.TEtranscripts.enabled` | `counts/{genome}/TEcount/all_TEcount.tsv`<br>`counts/{genome}/TElocal/all_TElocal.tsv` | TE 表达定量矩阵 |
| `Params.DESeq2.enabled` | `diff_expression/{genome}/{ctr}_vs_{exp}/TEcount/DESeq2.done`<br>`diff_expression/{genome}/{ctr}_vs_{exp}/TElocal/DESeq2.done` | 差异表达分析；需要 TEcount/TElocal 矩阵作为输入 |
| `Params.DESeq2.manhattan/locus_boxplot/subfamily_bar` | `diff_expression/{genome}/{contrast}/TElocal/manhattan/{contrast}.manhattan.png`<br>`diff_expression/{genome}/{contrast}/TElocal/locus_box/{contrast}.locus_box.png`<br>`diff_expression/{genome}/{contrast}/TElocal/subfamily_bar/{contrast}.subfamily_bar.png` | TElocal 位点图（Manhattan 全景 / 家族分布 / 亚家族定量）；manhattan 随 DESeq2+TElocal 自动产出，后两者需配置 `Params.DESeq2.<rule>.families` 按对比启用，详见 [modules/DESeq2/README.md](../modules/DESeq2/README.md) |
| `Params.function.<organism>.enabled` | `function/{genome}/{pair}/go_*.png`<br>`function/{genome}/{pair}/kegg_*.png`<br>`function/{genome}/{pair}/GSEA/*.jpeg`<br>`function/{genome}/{pair}/*.csv` | GO/KEGG/GSEA，per-organism 控制 |
| `Params.StringTie.enabled` | `transcripts/{genome}/stringtie_merged.gtf`<br>`transcripts/{genome}/TE_chimeric/*.png`<br>`transcripts/{genome}/TE_chimeric/*.tsv` | 转录本组装 + TE chimeric 分析 |
| `Params.arriba.enabled` | `fusion/{genome}/arriba_report/arriba_fusion_report.html`<br>`fusion/{genome}/{sample}/{sample}_passed_fusions.tsv` | 融合基因检测 |
| `Params.gatk_RNAseq.enabled` | `variation/germline_snv_indel_RNAseq/{genome}/{sample}/{sample}.filtered.vcf.gz` | RNA 编辑 / 胚系 SNV/INDEL |
| `Params.report.enabled` | `results/{genome}/RNAseq_report.pptx` | 汇总报告 |

#### 配置示例

```json
{
    "Params": {
        "TEtranscripts": {"enabled": true},
        "DESeq2": {"enabled": true},
        "StringTie": {"enabled": true},
        "arriba": {"enabled": true},
        "gatk_RNAseq": {"enabled": true},
        "report": {"enabled": true},
        "function": {
            "GRCm39": {"enabled": true, "species": "mouse"},
            "GRCh38": {"enabled": true, "species": "human"}
        }
    }
}
```

**输入**：fastq，meta_input.tsv（sample_id / organism / group / data_id / layout / fastq_1 / fastq_2 / contaminated_organism）

**输出**：TE 表达矩阵、差异分析、融合基因、RNA SNP、功能富集、汇总报告


### 5. ncRNAseq.smk
- **用途**：非编码 RNA 分析流程（含 tailer 和小 RNA）。
- **主要模块**：
  - fastqc：原始数据和修剪后质控
  - demultiplexer：barcode 解复用、UMI 提取、去重
  - trim_galore：去接头
  - hisat2/star：比对
  - gatk_prepare：addReadsGroup + MarkDuplicates
  - star small RNA：小 RNA 提取 + 3pass 比对
  - tailer：3' tail 分析
- **输入**：fastq
- **输出**：ncRNA 表达量、tailer 分析结果

### 6. PeakCalling.smk
- **用途**：ChIP-seq / ChIRP-seq / DIP-seq peak calling 分析。
- **主要模块**：
  - fastqc：原始数据和修剪后质控
  - trim_galore：去接头
  - bowtie2：建立索引和比对
  - gatk_prepare：addReadsGroup + MarkDuplicates
  - igv：dedup BAM → bigWig 可视化
  - track：IGV/UCSC track 生成
  - macs3：peak calling + cutoff 图
  - frip_score：FRiP 质控
  - deeptools_heatmap：bigWig ratio + 热图
  - homer：annotatepeaks 峰注释
  - peak_te_overlap：peak-TE overlap 分析 + 可视化
  - PeakCalling_report：汇总报告
- **输入**：fastq，IP 样本和 Input 对照样本设计信息
- **输出**：比对 BAM、narrowPeak peak 文件、FRiP 分数、deeptools 热图、Homer 注释、peak-TE overlap、HTML 报告
- **特点**：
  - 支持有对照（IP vs Input）和无对照模式
  - 支持多个基因组
  - 适用于转录因子结合位点（ChIP-seq）和 DNA 修饰（DIP-seq）分析

### 7. Mutation.smk
- **用途**：体细胞突变分析（tumor vs normal）及cfDNA片段分析。
- **主要模块**：
  - fastqc：质控
  - cutadapt：去接头
  - bwa-mem2：比对
  - gatk：BQSR、Mutect2 体细胞突变检测、胚系突变检测
  - spectrum：突变频谱可视化
  - fragment_size：cfDNA片段长度分析（可选）
  - manta：结构变异检测（可选）
  - cnvkit：拷贝数变异检测（可选）
  - telomere：端粒长度 TelSeq 估计（可选，`Params.telomere.enabled=true`；WGS/WES 的 markdup BAM）
- **输入**：fastq，design pairs（tumor/normal配对信息）
- **输出**：体细胞突变 VCF、突变频谱图、片段长度分布图、SV VCF、CNV结果
- **特点**：
  - 支持跳过片段长度分析（`Params.skip_fragment_size=true`）
  - 支持跳过SV检测（`Params.skip_sv=true`）
  - 支持跳过CNV检测（`Params.skip_cnv=true`）
  - CNVkit支持对照样本构建参考（`control_samples`参数）
  - 片段长度分析适用于cfDNA/ctDNA液体活检样本
  - 支持端粒 TelSeq 估计（WGS/WES）：`Params.telomere.enabled=true`，`Params.telomere.method` 仅支持 `telseq`
- **收尾模块**（见 `subworkflow.md`「QC 汇总与 report 模块规范」）：
  - qc_summary：跨样本 QC 指标汇总表（`{outdir}/QC/qc_summary/qc_summary.tsv` + `.html`），聚合 fastqc raw/trimmed、flagstat、markdup、msi 指标
  - Mutation_report：汇总报告（`{outdir}/Mutation_report.pptx` + `.xlsx`），PPT 含 QC 表、体细胞 SNV/InDel 计数、频谱图、MSI、TMB burden、cfDNA 片段长度；Excel 按模块分 sheet 收录结果（Overview / QC Summary / Somatic Variants / Somatic Counts / MSI / Burden / Spectrum / Fragment Size / File Inventory）；由 `Params.report.enabled` 门控

### 8. PacVar.smk
- **用途**：PacBio 长读长变异检测。
- **主要模块**：
  - pbmm2：PacBio 专用比对
  - deepvariant/gatk4：SNP/INDEL 检测
  - pbsv：结构变异检测
  - hiphase：单倍型 phasing
  - trgt：重复序列分析
  - telogator2：端粒长度分析（per-chromosome-arm）
  - telomere assembly scan：基于 assembly 的端粒扫描（推荐用于小鼠）
  - telomere read density：基于 read 的端粒 k-mer 密度估算
  - tidk：社区工具端粒扫描
  - telomere telseq：TelSeq 端粒长度估计（读段 motif 计数 × GC 匹配校正；WGS/WES/长读长）
  - hifiasm：HiFi 基因组组装（独立模块，供 centromere/telomere 等下游复用）
  - centromere：着丝粒分析（RepeatMasker 注释 + 卫星统计）
  - decoil：eccDNA / ecDNA 环状结构重建（可选；需 `genome.gtf`）
  - eccdna（family/repeat 子模块）：跨样本断点共享家族 + 基因注释 + 家族图；断点/环体/junction 重复序列特征 + 汇总图（依赖 decoil 产物）
  - sv：SV 比较分析（SURVIVOR 合并 + VEP 注释 exp-specific SV、GO/KEGG 富集、circos、gene model、跨比较 diff、OncoPrint）
- **输入**：PacBio BAM/fastq；如启用 eccDNA 步骤需要基因注释 GTF；SV 比较分析需 meta `design` 列（ctrl_TAG / exp_TAG 配对）或在 `sample_params.comparisons` 手工配置
- **输出**：SNP VCF、SV VCF、phasing 结果、重复序列分析结果、端粒长度、着丝粒统计、ecDNA 重建（reconstruct.bed / summary.txt）、SV 比较分析（`{outdir}/variation/germline_sv_analysis/{ctr}_vs_{exp}/`）
- **特点**：
  - 支持跳过特定步骤（skip_snp/skip_sv/skip_phase/skip_repeat/skip_eccdna）
  - SV 比较分析：`Params.sv.enabled` 开启；`sample_params.comparisons` 采用 sample_params.comparisons 式设计（比较名 → 对照/实验组名 + 样本名列表，不含 VCF 路径，规则按样本名解析 pbsv SV VCF），未配置时由 meta 设计列自动推导；可选 gene model（`Params.sv.genes`）与 OncoPrint（`Params.sv.oncoprint.cosmic_file`）
  - 支持多种 SNV caller（deepvariant/gatk4）
  - 支持端粒分析（5 种方法）和着丝粒分析
  - 端粒方法：telogator2（TL_p75）、assembly scan（推荐小鼠）、read density（全基因组平均）、tidk、TelSeq（telseq，WGS/WES/长读长）
  - eccDNA：基于 DECOIL（Giurgiu et al. 2024, Genome Research, DOI: 10.1101/gr.279123.124），兼容 PacBio HiFi / ONT 长读长；通过 `Params.skip_eccdna` 跳过
- **eccDNA 步骤说明**：
  - 工具：decoil-pipeline sv-reconstruct（pip: decoil>=2.0）
  - 内部依赖：Sniffles（SV calling）+ deeptools（coverage bigwig）+ SURVIVOR（VCF→BEDPE）
  - 输入：`{outdir}/bam/2_markdup_bam/{sample_id}/{sample_id}.sorted_markdup.bam`
  - 输出：`{outdir}/eccdna/{sample_id}/decoil/{reconstruct.bed, reconstruct.ecDNA.bed, reconstruct.ecDNA.filtered.bed, summary.txt, *.sv.vcf.gz, *.coverage.bw}`
  - 关键参数：`Params.decoil.{min_vaf, fragment_min_cov, min_cov, sv_caller, filter_score}` 等
  - 关闭：`Params.skip_eccdna=true`，或未配置 `genome.gtf`（自动跳过并写 warning 日志）
- **eccDNA 可视化（集成于 decoil 模块）**：
  - `decoil_plot`（每样本）：尺寸分布直方图（log 轴）+ topology 组成 + ecDNA 区域表 → `{outdir}/eccdna/{sample_id}/visualization/decoil_stats.png` + `*_ecdna_regions.tsv`
  - `decoil_compare`（跨样本聚合）：cycle/ecDNA 计数对比、尺寸分布叠加、topology 堆叠图 + 共有/特有 ecDNA 区域表 → `{outdir}/eccdna/compare/decoil_compare.<fmt>`(formats 可选)、`decoil_compare_ecdna_regions.tsv`、`decoil_compare_shared_unique.tsv`
  - `decoil_igv`（每样本）：复用 track 模块 igv.js 渲染交互式浏览器 HTML（coverage bigwig + ecDNA BED + GTF 基因注释），默认定位到最大 ecDNA 区域 → `{outdir}/eccdna/{sample_id}/visualization/igv_ecdna.html`
  - `decoil_ucsc`（每样本）：复用 track 模块 ucsc 模式生成 UCSC track 线文件（coverage bigwig + ecDNA BED），可加载进 UCSC Genome Browser / hub 兼容查看器 → `{outdir}/eccdna/{sample_id}/visualization/ucsc_track.txt`
  - 关键参数：`Params.visualization.{formats, igv_locus}`；IGV 参考配置（fasta/index/cytoband/GTF/publicPathMap）放在工作流 config 的 `igv` 段（见 `config/PacVar.json`）
- **eccDNA 下游分析（`modules/eccdna`，接入于 decoil 之后；跨样本聚合）**：
  - `eccdna_family` 子模块：断点共享家族聚类 → 家族基因注释 → 家族结构图；输出 `{outdir}/eccdna/family/{breakpoint_families.tsv, breakpoint_family_genes.tsv, breakpoint_family_genes_structures.tsv, breakpoint_families.<fmt>}`；参数 `Params.eccdna.family.{enabled, tolerance, min_shared, formats, dpi}`；需 `genome.gtf`
  - `eccdna_repeat` 子模块：断点重复含量（local/circle_interior/genome 三零模型）、环体重复富集、junction 微同源 + 2×2 汇总图；输出 `{outdir}/eccdna/repeat/` 下 9 个 TSV + `eccdna_repeats_summary.<fmt>`；参数 `Params.eccdna.repeat.{enabled, formats, dpi, breakpoint.*, enrichment.*, microhomology.*, figure.*}`；需 `genome.references.<g>.rmsk_gtf`（缺失时告警跳过 repeat 产物）、`fasta`、`fai_index`
  - 门控：两子模块以 `Params.decoil.enabled` 为前置条件，`Params.eccdna.{family,repeat}.enabled` 分别控制；输入 `ecdna_dir` = decoil 输出目录；环境复用 `env.eccdna`（function.sif）
- **问题**：
  - 如何从PacBio数据识别端粒长度超过hifi读长的物种或品种（比如小鼠，hifi平均reads长度大约在15kb，适合测量人类的端粒长度），流程目前所集成的几大方法都有很大缺陷。确定着丝粒长度也非常有难度。除非组装出T2T基因组

### 9. KARRseq.smk
- **用途**：Kethoxal-Assisted RNA-RNA interaction sequencing 分析。
- **主要模块**：
  - STAR：比对
  - 自定义脚本：提取 chimeric reads、去除重复、生成 ligation pairs
- **输入**：fastq
- **输出**：去重后的 ligation pairs 文件
- **特点**：
  - 用于研究 RNA-RNA 相互作用
  - 需要自定义 STAR 参数输出 chimeric reads

### 10. QuantMS.smk
- **用途**：定量蛋白质组学分析（TMT/LFQ/DIA）。
- **主要模块**：
  - DecoyDatabase：生成诱饵数据库
  - CometAdapter/MSGFPlusAdapter/SageAdapter：数据库搜索引擎
  - PercolatorAdapter：PSM 重评分
  - FalseDiscoveryRate：PSM FDR 控制
  - Epifany：蛋白质推断
  - ProteomicsLFQ/ProteinQuantifier：蛋白质定量
  - MSstatsConverter：统计分析
- **输入**：mzML 文件、蛋白质数据库（FASTA）
- **输出**：mzTab 定量结果、MSstats 统计分析结果
- **特点**：
  - 支持 TMT、LFQ、DIA 三种定量方法
  - 支持多种搜索引擎（Comet、MSGF+、Sage）
  - 支持跳过 MSstats 分析（skip_post_msstats）
  - 基于 OpenMS 工具集

一、研究对象与"bottom-up"策略

蛋白质组(proteome)指一个细胞/组织中全部蛋白质，要回答两个问题：有哪些蛋白(鉴定)、各有多少(定量)。质谱无法直接测整条蛋白，主流做法是 bottom-up:蛋白 → 胰酶(Trypsin,在 K/R 后切)酶切成肽段 → LC 液相分离 → 进入质谱。所以整个流程处理的都是“肽段”，蛋白是最后推断出来的——这就是第 6 步 protein inference 存在的原因。

二、质谱数据长什么样

- MS1(一级谱)：扫描某时刻所有肽段离子的质荷比(m/z)和强度，一个肽段表现为一个同位素峰簇(feature),其峰面积/峰高就是定量信号。
- MS2(二级谱)：选中某个母离子(precursor)打碎，碎片离子(b/y 离子系列)的差值反映氨基酸序列。搜索引擎做的事就是把每张 MS2 谱与数据库里理论酶切肽段的理论碎片匹配 → 产生 PSM。
- 修饰：固定修饰(如 C 上的 Carbamidomethyl,烷基化)参与理论质量计算；可变修饰(如 M 氧化、TMT 标签)作为搜索空间的一部分，搜索空间越大灵敏度越低。

三、两种采集模式(决定流程走哪条分支)

- DDA(数据依赖采集，你的默认分支)：每个扫描循环只选信号最强的 top N 个母离子逐一碎裂。优点是谱图“干净”、库搜索容易；缺点是选哪些离子碎裂是随机的，导致不同样品间 missing value 多。
- DIA(数据独立采集)：把整个 m/z 范围分成窗口，所有离子一起打碎。谱图复杂，需要专门软件(DIA-NN/Spectronaut)配合谱图库(library-based)或库自由(library-free)分析——对应你流程里的 3_diann 分支。

四、鉴定可信度：target-decoy 与 FDR

几十万次谱图-肽段比较必然产生大量假阳性，检验标准是：把反向(decoy)序列混进库里一起搜，decoy 命中数可以估算 target 命中里的假阳性数。FDR = 2×decoy / target。流程第 3 步构建 decoy 库、第 5 步做 PSM 级 FDR(通常 1%)就是这件事。注意 FDR 是分层的:PSM → peptide → protein 每层都要重新控制，蛋白级最困难(shared peptide 归属多个蛋白时无法区分)，所以 EpiFany 用概率模型做蛋白推断，而不是简单数 PSM。

五、三种主要定量策略(对应第 7 步的分支)

- Label-free(LFQ):直接比较各样品 MS1 feature 强度，需要保留时间对齐来匹配跨样品的同一肽段(OpenMS 的 ProteomicsLFQ 就是这么做的)。样品数不限，但缺失值多。
- TMT/iTRAQ(同量异序标记)：不同样品分别标记后混合，在同一张谱里测；报告离子(reporter ion)的强度对应各样品的量。一次最多 16/18 个样品，missing value 少，适合临床大队列——流程里 IsobaricAnalyzer 就是在提取报告离子。
- SILAC(体内代谢标记)：细胞培养时掺入重氨基酸，定量最准但只适合细胞系，你的流程没有这条。

六、下游统计(第 8 步 MSstats)

定量矩阵(蛋白 × 样品)不能直接做 t 检验：MSstats 处理肽段到蛋白的汇总方式、缺失值、批次效应，用线性混合模型估计组间差异倍数(log2FC)并做多重检验校正。输入需要实验设计表(expdesign)指明每个样品属于哪个组。

七、数据质量常用指标(看 log 和 QC 时关注)

- 鉴定数：PSM / peptide / protein 数量，及 1% FDR 下的比例；
- 酶切漏切率(missed cleavages,过高说明酶切不全)、质量误差分布(ppm,应集中在 0 附近)、母离子电荷分布；
- 定量重现性：技术重复 CV、组内 Pearson 相关；
- TMT 还要看 reporter ion 纯度/isotopic correction。

八、生态位对照

你这套 OpenMS 流程等价的同类工具：DDA 全流程有 MaxQuant、FragPipe(你流程里的 MSFragger 就是其搜索引擎);DIA 有 DIA-NN、Spectronaut、EncyclopeDIA。OpenMS 的特点是每一步都是独立工具(TOPP),可以像你这样自由组装成模块化 pipeline。

一句话把流程串起来：样品酶切 → LC-MS/MS 采集(DDA/DIA)→ 转格式(2)→ 搜库鉴定(3-5,含 FDR)→ 归属蛋白(6)→ 提取定量信号(7)→ 统计找差异蛋白(8)。

### 11. tRNAseq.smk
- **用途**：tRNA 修饰诱导错配测序分析（mim-tRNAseq）。
- **模块架构**：6 个独立子模块，通过 pickle 状态文件传递中间数据
  - `tRNAtools`：tRNA 注释、聚类、SNP 索引构建 → `state/`
  - `align`：GSNAP 比对（SNP-tolerant，支持两轮 remap）→ `samples/{sample}/*.bam`
  - `clusters`：isodecoder 去卷积（簇拆分为唯一定位转录本）
  - `mods`：错配 / 修饰定量（min_cov + misinc_thresh 过滤）
  - `coverage`：覆盖度计算 + CCA 分析 → `coverage_byaa.txt`、`coverage_bygene.txt`
  - `deseq`：DESeq2 差异表达（需指定 control_cond）
- **输入**：trimmed FASTQ（sample data sheet, TSV 格式）、物种 tRNA 参考
- **输出**：覆盖度报告、修饰表格、CCA 统计、DESeq2 结果、可视化图
- **特点**：
  - 基于 mim-tRNAseq 工具（mimseq Python 库）
  - 支持内置物种（Hsap, Mmus, Scer 等）和自定义 tRNA 参考
  - 所有样本一起处理，通过 sample data sheet 驱动
  - 子模块详细文档见 `modules/mimseq/README.md`

### 12. Fiberseq.smk
- **用途**：Fiber-seq 表观遗传分析（PacBio Fiber-seq 数据）。
- **主要模块**：
  - fibertools_m6a：ft predict m6A 甲基化检测
  - fibertools_nuc：ft add nucleosomes 核小体定位
  - fibertools_fire：ft fire 染色质 FIRE 活性区域检测
  - fibertools_extract：ft extract 数据提取
  - sv：SV 比较分析（SURVIVOR 合并 + VEP 注释 exp-specific SV、GO/KEGG 富集、circos、gene model、跨比较 diff、OncoPrint）
  - telocen_norm：端粒/着丝粒区域深度归一化两组比较 + fig2 图（默认开启，groups 留空时由 meta `design` 列（ctrl_TAG / exp_TAG）自动推导两组，手工配置 `Params.telocen_norm.groups` 可覆盖；推不出时告警跳过）
  - epi_drift：单纤维 CpG 修饰方差表观漂移检验 + fig9 图（`Params.epi_drift.mod` 列表逐条目出结果：5mC 默认 / 5hmC / 5mC+5hmC 合并；默认开启，groups 留空时由 meta `design` 列（ctrl_TAG / exp_TAG）自动推导两组，手工配置 `Params.epi_drift.groups` 可覆盖；推不出时告警跳过）
  - cen_read_level:无比对 alphaSat 单分子筛查与两组比较(known_aligned 灵敏度对照 → 全库流式扫描 → 分子层 MWU + 卡方 + fig1-3;默认开启,groups 留空时由 meta `design` 列自动推导两组,手工配置 `Params.cen_read_level.groups` 可覆盖;推不出时告警跳过)
  - replication:新复制染色质可及性成熟动力学(Ostrowski Cell 2025 统计层:BrdU(+) vs 未标记倍数变化、足迹尺寸、fiber 类型富集、TF motif 窗口;配置 `Params.replication.labeled`(sample → BrdU(+) 读名清单)后启用,留空告警跳过;BrdU 判定在流程之外)
  - spacing:单分子核小体间距分型与 fiber 同型互作(Zhang bioRxiv 2026:自相关 + Leiden 分型、类型配对 OR、距离衰减、TAD/compartment/组蛋白修饰分层 Wald;配置 `Params.spacing.pairs_tsv`(LASSI 连接分子对表,流程外产出)后启用,留空告警跳过)
  - fiberhmm:FiberHMM 3.3.2 per-read 足迹调用(Tullius Mol Cell 2024):在已比对 BAM 上做上下文感知两状态 HMM + 核小体/TF 召回,输出 called BAM(MA/AQ 标签)+ bounded QC 报告 + nucleosome/msp/tf/m6a 四类 BED12 轨道;默认关闭(`Params.fiberhmm.enabled=false`),置 true 启用;输入取自 `common/3_align_bam`;同模块另有 `fiberhmm_metagene`(单样本尺寸分群 TSS metagene)与 `fiberhmm_metagene_result`(两组比较 + `tss_metagene.{fmt}` 图,需 genome `genes_bed`),独立顶层模块位于 `modules/fiberhmm/`;输出分两个根:called BAM+QC 落 `OUTDIR_ROOT/common/7_fiberhmm_bam/{sample_id}/`,tracks/metagene/比较图落 `OUTDIR_ROOT/fiberhmm/`
- **输入**：PacBio HiFi BAM；SV 比较分析需 meta `design` 列（ctrl_TAG / exp_TAG 配对）或在 `sample_params.comparisons` 手工配置
- **输出**：m6A 甲基化 BAM、核小体 BAM、FIRE 区域、提取结果、SV 比较分析（`{outdir}/variation/germline_sv_analysis/{ctr}_vs_{exp}/`）
- **特点**：
  - SV 比较分析：`Params.sv.enabled` 开启；`sample_params.comparisons` 采用 sample_params.comparisons 式设计（比较名 → 对照/实验组名 + 样本名列表，不含 VCF 路径，规则按样本名解析 pbsv SV VCF），未配置时由 meta 设计列自动推导

### 13. Population_genomics.smk
- **用途**：群体基因组学分析。
- **主要模块**：
  - population_metadata：样本元数据生成
  - gatk_population：HaplotypeCaller 单样本变异检测 + joint genotyping
  - bcftools_population：变异过滤
  - plink2_population：群体统计分析
  - vcftools_population：VCF 统计
  - admixture：群体结构推断（可选）
  - easySFS：群体历史推断（可选）
  - PopLDdecay：LD 衰减分析（可选）
- **输入**：BAM 文件、样本元数据
- **输出**：joint-called VCF、过滤后 VCF、plink2 统计、群体结构、SFS、LD 衰减

## 14. scRNAseq.smk

- **用途**：标准化 Scanpy 单细胞 RNA-seq 分析。
- **输入**：由 `tissue_samples` 按组织分组，每个样本的 h5ad 路径由 `indir + sample_id` 拼接。
- **基础分析**：QC、线粒体比例过滤、归一化、log1p、高变基因、PCA、neighbors、UMAP、Leiden、marker 和差异表达。
- **AI 自动注释**：LLM-assisted 细胞类型自动注释（详见下方）。
- **高级分析**：可配置启用 DPT 拟时序、RNA velocity、LIANA 细胞通讯和 infercnvpy CNV。
- **架构**：规则位于 `modules/scanpy/scanpy.smk`，本 subworkflow 只负责配置和编排。

### aligner / counter 组合

| aligner | counter | 说明 |
| --- | --- | --- |
| star | scTE | STARsolo 比对 + scTE TE 定量 |
| cellranger | scTE | Cell Ranger 比对 + scTE TE 定量（推荐） |
| cellranger | cellranger | Cell Ranger 比对 + Cell Ranger 基因定量 |

不存在 `aligner: star, counter: star`，因为 Cell Ranger 本身就是对 STAR 的修改，且只接受 FASTQ 输入。
选择了 `cellranger` + `scTE` 时，虽然 Cell Ranger 自身也会做基因定量，但 scTE 的 TE 定量是独立的。

### AI 自动聚类注释

聚类后的细胞类型注释是最依赖经验的环节。CellTypist 等工具只覆盖人和小鼠，非模式物种（恒河猴、猪等）只能靠人工逐个查 marker 文献。AI 注释的目标是在聚类完成后秒级给出有据可查的初始注释，把"从聚类到初步结果"的时间从几小时压缩到几分钟。

#### 整体架构

```
聚类完成 (leiden)
      │
      ▼
┌─────────────────────────────┐
│  逐 cluster 注释循环         │
│  ┌───────────────────────┐  │
│  │ 1. 提取 cluster 统计   │  │
│  │    - top 50 DEG       │  │
│  │    - 细胞数/基因数/UMI │  │
│  │    - MT%              │  │
│  └──────────┬────────────┘  │
│             ▼               │
│  ┌───────────────────────┐  │
│  │ 2. 构建结构化 prompt   │  │
│  │    - 组织类型上下文    │  │
│  │    - 质量标记规则      │  │
│  │    - JSON 输出约束     │  │
│  └──────────┬────────────┘  │
│             ▼               │
│  ┌───────────────────────┐  │
│  │ 3. LLM 推断            │  │
│  │    - OpenAI API 兼容   │  │
│  │    - 或本地 Ollama     │  │
│  │    - temperature=0.1   │  │
│  │    - json_object 格式  │  │
│  └──────────┬────────────┘  │
│             ▼               │
│  ┌───────────────────────┐  │
│  │ 4. PubMed 文献验证     │  │
│  │    - 为 key_markers    │  │
│  │      检索 PMIDs        │  │
│  │    - 限速 0.35s/req    │  │
│  └──────────┬────────────┘  │
│             ▼               │
│  ┌───────────────────────┐  │
│  │ 5. 程序化质量校验      │  │
│  │    - 与 AI flag 交叉   │  │
│  │    - 标记待过滤 cluster │  │
│  └───────────────────────┘  │
└─────────────────────────────┘
      │
      ▼
  写入 adata.obs["cell_type"]
  写入 adata.uns["annotation"]
```

#### Prompt 注入设计

每个 cluster 的 prompt 包含两层信息：

**第一层：统计上下文**——把 cluster 的数值特征直接注入 prompt，让 LLM 判断质量：

```
## Cluster 3
- Cells: 1523
- Mean genes/cell: 2100
- Mean UMI/cell: 8500
- MT%: 3.2%
- Top 50 DEGs (ranked by Wilcoxon): COL1A1, COL3A1, DCN, LUM, ...
```

这些数字来自 `adata.obs` 的实时计算（`n_genes_by_counts`、`total_counts`、`pct_counts_mt`），不是配置里的静态值。

**第二层：质量标记规则**——硬编码在 prompt 末尾，作为 LLM 的判断依据：

| 规则 | 触发条件 | 输出 |
| --- | --- | --- |
| 未注释基因 | top DEG 以 ENSMMUG 开头 | `cell_type="Unannotated"`, `quality_flag="unannotated"` |
| MT 污染 | top DEG 以 MT-/mt- 开头 | `quality_flag="low_quality"` |
| 核糖体污染 | top DEG 为 RPS/RPL | `quality_flag="ribosomal"` |
| TE 富集 | top DEG 为 Alu/ERVK/LINE/SINE/LTR | `cell_type="ERVK_high"`, `quality_flag="te_dominated"` |
| 无法判断 | 以上都不匹配且无明确 marker | `cell_type="Unknown"`, `quality_flag="unknown"` |

这些规则写进 prompt 而不是后处理，是因为 LLM 能结合基因名称和生物学意义做更灵活的判断（比如同时有少量 MT 基因和明确的上皮 marker 时，不会误判为低质量）。

**输出格式约束**：`response_format={"type": "json_object"}` + prompt 末尾 "Output ONLY valid JSON"，强制 LLM 返回结构化结果，避免解析失败。

#### 错误兜底机制

**API 调用层**：`_call_openai()` 和 `_call_ollama()` 都包裹在 try/except 中。调用失败时返回空 dict `{}`，不会中断整个流程。后续代码通过 `annotation.get("cell_type", "Unknown")` 兜底，失败的 cluster 标记为 Unknown。

**JSON 解析层**：依赖 `response_format={"type": "json_object"}`（OpenAI）和 `"format": "json"`（Ollama）确保返回合法 JSON。如果解析仍然失败，except 捕获后返回空 dict。

**集群级兜底**：`_analyze_cluster_quality()` 在 AI 注释之后做程序化二次校验——独立计算 mean_genes、mean_counts、pct_mt，与 AI 返回的 `quality_flag` 交叉验证。即使 AI 漏标，程序化检查也能兜住。

**PubMed 检索兜底**：`_search_pubmed()` 失败时返回空列表，不影响注释结果，只丢失文献引用。

**逐 cluster 隔离**：每个 cluster 独立调用 LLM，单个 cluster 的 API 失败不会影响其他 cluster。cluster 之间有 `time.sleep(0.5)` 限速，避免触发 API 频率限制。

#### 上下文维护

注释结果写入两个位置：

- `adata.obs["cell_type"]`：每个 cell 的细胞类型标签，用于下游可视化和差异分析
- `adata.uns["annotation"]`：完整的注释详情，结构为：

```python
{
    "3": {
        "cell_type": "Stromal",
        "key_markers": ["COL1A1", "COL3A1", "DCN", "LUM"],
        "reasoning": "High expression of extracellular matrix genes...",
        "confidence": "high",
        "quality_flag": null,
        "references": {
            "COL1A1": [{"pmid": "12345678", "title": "...", "year": "2020"}],
            "DCN": [{"pmid": "87654321", "title": "...", "year": "2019"}]
        }
    }
}
```

`references` 字段将 PubMed 检索结果嵌入注释，后续人工审核时可以直接点开 PMID 查阅原文，不需要再单独查文献。

#### LLM 后端配置 (mode auto)

```json
{
    "llm_method": "anthropic",
    "llm_model": "MiniMax-M3",
    "llm_api_key": "",
    "llm_base_url": "https://api.minimax.cn/anthropic"
}
```

- `llm_method`：`"anthropic"`（anthropic 协议）/ `"openai"`（OpenAI API 兼容）/ `"ollama"`（本地部署）
- `llm_api_key` 和 `llm_base_url` 支持通过环境变量 `LLM_API_KEY` 和 `LLM_BASE_URL` 注入，config 中留空时自动读取环境变量
- 上述字段属于 `mode auto`，配置在 `Params.scanpy.{counter}.auto.*` 下；`mode annotate` 不再支持 LLM 字段（已合并到 `mode auto`）
- 官方推荐 base_url: `https://api.minimax.cn/anthropic`


示例：

```json
{
  "input_h5ad": "/path/input.h5ad",
  "Params": {
    "scanpy": {
      "advanced": {
        "trajectory": true,
        "velocity": false,
        "communication": false,
        "cnv": false
      }
    }
  }
}
```

### 15. spatial_transcriptomics.smk

- **用途**：10x Visium 和自定义 spot×gene h5ad 空间转录组分析。
- **Visium 输入**：`visium_h5` 和可选 `spatial_dir`。
- **自定义输入**：`input_h5ad`，必须包含 `adata.obsm["spatial"]` 空间坐标。
- **基础分析**：空间 QC、归一化、高变基因、PCA、空间聚类和空间 marker。
- **高级分析**：Squidpy 空间邻域和 Moran's I 空间自相关。
- **架构**：规则位于 `modules/spatial_scanpy/spatial_scanpy.smk`，本 subworkflow 只负责配置和编排。

cell2location 依赖已在环境模板中预留，但只有在明确参考 scRNA 表达矩阵和细胞类型 signature 输入后才应启用。

Visium 输入示例：

```json
{
  "visium_h5": "/path/filtered_feature_bc_matrix.h5",
  "spatial_dir": "/path/spatial"
}
```

自定义 h5ad 输入示例：

```json
{
  "input_h5ad": "/path/spatial.h5ad"
}
```

高级分析示例：

```json
{
  "visium_h5": "/path/filtered_feature_bc_matrix.h5",
  "spatial_dir": "/path/spatial",
  "Params": {
    "spatial": {
      "advanced": {
        "spatial_autocorrelation": true
      }
    }
  }
}
```

### 16. RIPseq.smk
- **用途**：RIP-seq（RNA 免疫沉淀测序）RNA-蛋白结合位点分析（IP vs Input）。
- **主要模块**：
  - fastqc：原始数据和修剪后质控
  - trim_galore：去接头
  - hisat2：建立索引和比对（splice-aware，适配 RNA 靶标）
  - gatk_prepare：addReadsGroup + MarkDuplicates
  - igv：dedup BAM → bigWig 可视化
  - track：IGV/UCSC track 生成
  - macs3：peak calling + cutoff 图
  - frip_score：FRiP 质控
  - deeptools_heatmap：bigWig ratio + 热图
  - homer：annotatepeaks 峰注释
  - peak_te_overlap：peak-TE overlap 分析 + 可视化
  - qc_summary：跨样本 QC 汇总（tsv + html）
  - RIPseq_report：汇总报告（PPT + Excel）
- **输入**：fastq，IP 样本和 Input 对照样本设计信息（design pairs）
- **输出**：比对 BAM、narrowPeak/broadPeak peak 文件、FRiP 分数、deeptools 热图、Homer 注释、peak-TE overlap、qc_summary、RIPseq_report.pptx/xlsx
- **特点**：
  - 支持有对照（IP vs Input）和无对照模式
  - RNA 感知的剪接比对（hisat2），区别于 PeakCalling 的 bowtie2
  - 支持多个基因组

## 使用说明

- 每个 .smk 文件可作为 Snakemake 主入口，需配合对应 config json/yaml。
- 支持 conda 环境自动管理。
- 具体参数和模块细节见各模块目录及主 config。
