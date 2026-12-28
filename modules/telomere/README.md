# telomere — 端粒分析父模块(family)

端粒分析家族,按 `modules/modules.md` layout C 组织:父目录 `telomere/` 共享 env(`telomere.yaml`)
与 helper,下设子模块。输出统一在 **`{outdir}/telomere/{sub}/{method}/{sample}/`**(method 在样本前)。

## 子模块

| 子模块 | 作用 | 输出 |
|---|---|---|
| [`length/`](length/) | **端粒长度**:telogator2 / assembly_scan / read_density / tidk / telseq + 参考注释 + 深度 QC + 合并图 | `{outdir}/telomere/length/{method}/{sample}/…` |
| [`composition/`](composition/) | **端粒组成/变异基序(TVR/ITS)+ 长度**(telomere_profile,多样本) | `{outdir}/telomere/composition/…` |
| [`regions/`](regions/) | **端粒区域 BED**(telomere_core/subtelomere,参考扫描) | `{outdir}/telomere/regions/{sample}/…` |
| [`terra/`](terra/) | **TERRA 转录定量**(T2T-CHM13 TERRA 注释区域读段计数,总/逐末端/ITS,RNA-seq) | `{outdir}/telomere/terra/…` |

## 共享约定

- **env/自含**:`conda: "../telomere.yaml"`、`container: sif("../telomere.yaml", …)`;
  子模块 `.smk` `include: "../../common/common.smk"`;`bin/` 自包含(规范#0)。
- **输入(字典模式)**:`inputs[<sub>][<key>][<sample>]`(仿 sexcheck `sample_bams`),
  缺失回退 shape A(`indir`+`bam_substring`)。见 `subworkflow/subworkflow.md`「传参规范」。
  读段输入一律为 **BAM**(不直接接 fastq;fastq 须先经上游比对产出 BAM),组装类方法输入组装 FASTA。
- **telseq(TelSeq)适用边界**:只适用于短读段 WGS/WES(`chunk_size=0`,`k=7`);长读长
  HiFi(Fiberseq/PacVar)中端粒阵列严重欠采样,`chunk_size=100` 仅削假阳性、结果仍为
  下界(实测低 3–8 倍),长读长流程不把它作为主要读数,默认方法列表不含它。详见
  `length/README.md`「TelSeq(⑥)详解」第 9 条。
- **参数**:`Params.telomere` 公共字段(`enabled`/`method`/`formats`)在顶,方法/子模块字段
  (如 `telogator2.species`、`read_density.n_chrom_arms`)在各自键下。
- **method**:`Params.telomere.method` 默认**全部方法**;缺输入的方法按 PacVar 接线约定处理。
- **参考引导**:`genome.fasta` 必填;`telomere_ref_annot` 一次生成参考各臂端粒长度、
  ITS 黑名单、基因组大小、端粒 GC 区间累计长度(`ref_annot/`)。assembly_scan 用 minimap2
  锚定 contig 末端到参考染色体臂(区分真末端 / ITS 断裂假阳性,逐臂对比参考),
  read_density 用基因组大小做覆盖度归一化,telseq 用端粒 GC 区间累计长度换算。
- **绘图**:每方法一张**全样本合并图**(`combined.{fmt}`)。多格式 `Params.telomere.formats`(规范#9)。
  合并图接 `comparisons` 模块配置键(`sample_params.comparisons` 展平):
  **对照组样本排最左**、按组配色并标注组名/角色。
- **深度 QC(⑥)**:输入比对 BAM 的方法用**参考端粒坐标 + 测序深度**作质控(见 `length/`)。

## 方法选择

模块定义全部 rule、不写条件分支;`Params.telomere.method`(列表)由 `node.py` 注册输出决定
跑哪些(「输出决定流程走向」)。详细方法原理、结果解读、图像元件见各子模块 `README.md`。
