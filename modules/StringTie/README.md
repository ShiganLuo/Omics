# StringTie — 短读长转录本组装与 TE(read-through)嵌合转录本模块

C 形态父模块:单基因组布局的 StringTie 组装(`StringTie.smk`)+ 两个子模块目录
(`polygenomes/` 多基因组布局,`longread/` 长读长 `-L`);共享环境
`StringTie.yaml` 与 `bin/` 脚本。`subworkflow/RNAseq.smk`、`DR.smk` 消费
`polygenomes/StringTie.smk`,`subworkflow/LRtranscriptome.smk` 消费
`longread/longread.smk`,父级 `StringTie.smk` 为单基因组布局
(`module_test/StringTie_StringTie` 使用)。子模块接口见各自 README。

本文按「怎么跑 → 核心口径 → 怎么读 → 怎么算」组织:
§1 输入输出与参数、§2 核心口径、§3 结果解读、§4 算法原理与统计设计、§5 参考文献。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `indir`(config) | 上游比对目录(形态 A):`{indir}/{sample_id}/{sample_id}.bam` |
| `samples`(config) | 样本 ID 列表;`stringTieMerge` 与 `TEChimericPlot` 的输入按此展开 |
| `sample_groups`(config) | 分组 → 样本列表字典,写成 `{outdir}/TE_chimeric/sample_groups.tsv`(`sample`、`group` 两列)供分组汇总与绘图;未列入的样本不参与 TEChimericPlot |
| `genome.gtf`(config) | 参考注释 GTF,`stringtie -G` 引导组装与 `--merge` 的 `-G` |
| `genome.TE_gtf`(config) | TE 注释 GTF,`TEChimericTranscripts.py -t` 必需 |
| `outdir` / `logdir`(config) | 输出/日志目录 |
| `ROOT_DIR`(config) | 仓库根,用于拼 `bin/` 脚本绝对路径 |

### 1.2 输出

```
{outdir}/raw/{sample_id}/{sample_id}.gtf                          # StringTie 组装转录本 GTF
{outdir}/raw/{sample_id}/{sample_id}_TE_chimeric_transcripts.txt  # 逐转录本 TE 位置表(§3.1)
{outdir}/stringtie_merged.gtf                                     # 多样本合并注释(--merge)
{outdir}/TE_chimeric/TE_chimeric_group_stacked.<fmt>              # 遗留图:分组位置堆叠柱
{outdir}/TE_chimeric/TE_chimeric_te_type_top.<fmt>                # 遗留图:总体 top TE 类型
{outdir}/TE_chimeric/TE_chimeric_te_type_by_group.<fmt>           # 遗留图:分组×TE 类型
{outdir}/TE_chimeric/TE_chimeric_structure.<fmt>                  # 四面板结构图(A-D,§3.2)
{outdir}/TE_chimeric/TE_chimeric_sample_summary.tsv               # 逐样本汇总(遗留)
{outdir}/TE_chimeric/TE_chimeric_group_summary.tsv                # 逐分组汇总(遗留)
{outdir}/TE_chimeric/TE_chimeric_te_type_counts.tsv               # 分组×TE 类型计数(遗留)
{outdir}/TE_chimeric/TE_chimeric_canonical_metrics.tsv            # 逐样本规范指标(§2.3)
{outdir}/TE_chimeric/TE_chimeric_family_metrics.tsv               # 逐样本逐 5' TE 名称指标(§2.3)
{outdir}/TE_chimeric/sample_groups.tsv                            # 模块自写的分组表(中间件)
```

`<fmt>` 为 `Params.StringTie.formats` 中的每个格式各出一份文件。回执脚本:
`raw/{sample_id}/stringTie.sh`、`raw/{sample_id}/TEChimericTranscripts.sh`、
`stringTieMerge.sh`、`TE_chimeric/TEChimericPlot.sh`。日志:
`{logdir}/{sample_id}/stringTie.log`、`{logdir}/{sample_id}/TEChimericTranscripts.log`、
`{logdir}/../group/stringtie/TEChimericPlot.log`、`{logdir}/../group/stringtie/stringTieMerge.log`。

### 1.3 参数

config 键 ↔ 引擎命令行 ↔ 默认值:

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `indir` / `outdir` / `logdir` | — | `input` / `output` / `log` | 输入/输出/日志目录 |
| `samples` | — | `[]` | 样本列表 |
| `sample_groups` | — | `{}` | 分组 → 样本列表(绘图分组与顺序;schema 未登记该键) |
| `Procedure.stringtie` | `stringtie` 可执行 | `stringtie` | 引擎路径 |
| `genome.gtf` | `stringtie -G` / `--merge -G` | — | 参考注释 GTF |
| `genome.TE_gtf` | `TEChimericTranscripts.py -t` | — | TE 注释 GTF |
| `Params.StringTie.formats` | `TEChimericPlot.py --format`(可重复) | `["png"]` | 图片格式,多种同时输出。合法值:`png` `pdf` `svg` `ps` `eps` `tif` `tiff` `jpg` `jpeg` `pgf` `raw` `rgba`(matplotlib 全集);非法值脚本启动期报错 |
| `Params.StringTie.dpi` | `TEChimericPlot.py --dpi` | `300` | 光栅格式分辨率,矢量格式忽略(代码读取;schema/json 示例未登记该键) |
| `ROOT_DIR` | — | `.` | 仓库根 |
| (threads) | `stringtie -p` | 5(`rule_res` 可覆盖) | 组装线程 |
| (mem_mb) | — | 16000(组装)/ 32000(merge)/ 8000(嵌合脚本) | `rule_res` 资源声明 |

`TEChimericTranscripts.py` 的 `-d/--internal-distance`(默认 200 bp,端区宽度)
与 `TEChimericPlot.py` 的 `--require-te`、`--no-plot`、`--no-group-plot`、
`--te-type-top`(默认 20)、`-s`、`-F`、`-d` 均未暴露为 config 键,模块按默认
行为调用;需要时直接调用脚本(见下例)。

直接调用示例(与规则生成的回执一致):

```bash
stringtie -o raw/s1/s1.gtf in/s1/s1.bam -G annotation.gtf -p 5
python modules/StringTie/bin/TEChimericTranscripts.py \
  -s raw/s1/s1.gtf -t TE.gtf -o raw/s1/s1_TE_chimeric_transcripts.txt
python modules/StringTie/bin/TEChimericPlot.py \
  -i raw -g TE_chimeric/sample_groups.tsv \
  -o TE_chimeric/TE_chimeric --format png --format pdf --dpi 300
stringtie --merge raw/s1/s1.gtf raw/s2/s2.gtf -o stringtie_merged.gtf -G annotation.gtf
```

## 2. 核心口径

### 2.1 TE 位置分类(逐转录本逐 TE)

`TEChimericTranscripts.py` 把组装转录本(transcript 行的 `start`/`end`,1-based
闭区间)与 TE 注释 GTF 的每条记录求交(intervaltree,只保留与转录本同染色体的
TE;TE 标识取 TE GTF 的 `gene_id` 属性)。对每个相交的 (转录本, TE) 对:

- 端区宽度 $t = \min(d,\ \max(1,\ \lfloor L/2 \rfloor))$,其中 $L$ 为转录本长度
  (bp),$d$ = `--internal-distance`(默认 200 bp,模块调用不覆盖)。
- 正链转录本 5' 端区 = 转录本起始 $t$ bp,3' 端区 = 末尾 $t$ bp;负链反之。
- 链未知(`.`)时不分 5'/3',与两端任一端区相交记 `end_unknown`,否则 `internal`。
- 已知链且 TE 同时与两端区相交:比较与两端的重叠长度,取重叠大的一端;相等记
  `five_prime`。
- 只与 5'(或 3')端区重叠记 `five_prime`(或 `three_prime`);与转录本重叠但不
  触及任一端区记 `internal`;无重叠记 `outside`(不计入)。

同一 (转录本, TE) 对只归入一个位置类别;同一 TE 名称在同一转录本只计一次。

### 2.2 逐转录本输出列(`*_TE_chimeric_transcripts.txt`)

| 列 | 口径 |
|---|---|
| `transcript_id` / `chrom` / `start` / `end` / `strand` | 组装转录本坐标(来自 StringTie GTF) |
| `cov` / `FPKM` / `TPM` | StringTie 转录本行属性原值透传 |
| `TE_count` | 与该转录本相交的 distinct TE `gene_id` 数(任一位置) |
| `TE_5p_count` / `TE_3p_count` / `TE_end_unknown_count` / `TE_internal_count` | 对应位置类别上的 distinct TE 名称数;同一条转录本多位置命中时在多个类别各计一次(不互斥) |
| `TE_5p_names` / `TE_3p_names` / `TE_end_unknown_names` / `TE_internal_names` | 对应类别的 TE 名称,`;` 分隔,无则 `.` |

### 2.3 汇总表口径

`TE_chimeric_sample_summary.tsv`(遗留,受 `--require-te` 影响):

- `total_tx` = `chimeric_tx` + `none`,即输入文件全部转录本行数(逐样本 distinct
  转录本);
- `chimeric_tx` = 任一位置带 TE 的转录本数(等价 `any_pos`);
- `five_any` / `three_any` / `end_any` / `internal_any` = 对应位置带 TE 的转录本
  数,多位置命中在多个类别各计一次(四类之和 ≥ `chimeric_tx`,不互斥)。

`TE_chimeric_group_summary.tsv`:分组内各样本上述四列**计数之和**;`te_type_counts.tsv`:
逐 (group, te_type) 的 5'/3' 端 distinct 名称计数与合计(`total_count` = `five_count` + `three_count`)。

`TE_chimeric_canonical_metrics.tsv`(规范指标,恒按输入文件全部行计算,不受
`--require-te` 影响):

| 字段 | 公式 |
|---|---|
| `total_tx` | 全部转录本行数 $N$ |
| `five_any` / `three_any` / `end_any` / `internal_any` / `any_pos` | 同 §2.3 分类口径的转录本数 |
| `total_tpm` | 全部行 TPM 之和 $T$ |
| `five_per1000` 等 5 项 | $1000 \times \text{count} / N$ |
| `five_tpm_pct` / `three_tpm_pct` / `internal_tpm_pct` | $100 \times \sum_{\text{该类行}} \mathrm{TPM} / T$ |
| `five_per1000_tpm1` | $\mathrm{TPM} \ge 1$ 子集内:该子集 `five` 行数 / 子集行数 $\times 1000$ |
| `five_tpm_pct_tpm1` | $\mathrm{TPM} \ge 1$ 子集内:该子集 five 行 TPM 和 / 子集 TPM 和 $\times 100$ |

`TE_chimeric_family_metrics.tsv`(逐样本 × 选定 5' TE 名称):

- `five_rows` = `TE_5p_names` 含该名称的转录本行数(同一行内重复名称只计一次);
- `five_per1000` = `five_rows` / `total_tx` × 1000;
- `five_tpm_pct` = 该名称所在行的 TPM 之和 / `total_tpm` × 100;
- 只输出选中的名称集(默认:全部样本池化 5' 行数前 6 名 + 名称前缀为
  `B1`/`B2`/`B3`/`B4`/`ID_B`/`MIR`/`L2` 且不在前 6 的最多 4 个,按池化计数降序;
  某名称在本数据集 0 命中则跳过)。「family」沿用脚本字段名,实为 TE GTF 的
  `gene_id` 取值(既可能是家族名也可能是拷贝/元件名)。

数值示例(§2.1):转录本 chr1:1001-2000(+),$L = 1000$,端区宽 $t = \min(200, 500) = 200$:
5' 端区 1001-1200、3' 端区 1801-2000。TE1 1101-1500(与 5' 端区重叠 100 bp)→
`five_prime`;TE2 1851-2100(与转录本重叠 150 bp,与 3' 端区重叠 150 bp)→
`three_prime`;TE3 1301-1500 → `internal`。该转录本行:`TE_count`=3、
`TE_5p_count`=1、`TE_3p_count`=1、`TE_internal_count`=1。若同一样本另有一条
仅 TE3 的转录本、两条无 TE 转录本,则 `total_tx`=4、`chimeric_tx`=2、`five_any`=1、
`three_any`=1、`internal_any`=2、`none`=2、`five_per1000` = 1/4×1000 = 250;
四条 TPM 为 10/5/0/0 时 `total_tpm`=15、`five_tpm_pct` = 10/15×100 = 66.67;
TPM ≥ 1 子集为前两条,`five_per1000_tpm1` = 1/2×1000 = 500。

## 3. 结果解读

### 3.1 表

- `*_TE_chimeric_transcripts.txt`:逐转录本一行(§2.2),无 TE 相交的转录本
  TE 各列写 0、名称写 `.`;用于追查单个嵌合转录本的坐标、表达量与 TE 身份。
- `TE_chimeric_sample_summary.tsv`:每行一个样本,`group` 来自 `sample_groups.tsv`。
- `TE_chimeric_canonical_metrics.tsv`:每行一个样本,字段口径见 §2.3;面板
  A/B/D 的数值即取自本表(面板 D 的 3'/internal 两项率脚本内计算,未落表,表内
  只有 `five_*_tpm1` 两列)。
- `TE_chimeric_family_metrics.tsv`:每行一个 (sample, family),是面板 C 与逐
  转录本表之间的聚合层。
- 组装 GTF(`raw/*.gtf`、`stringtie_merged.gtf`):transcript 行属性含 `cov`
  (平均覆盖度)、`FPKM`、`TPM`、`reference_id` / `ref_gene_id` / `ref_gene_name`
  (与 `-G` 注释匹配时);exon 行带 `exon_number`。本模块组装规则只用
  `-o/-G/-p`(merge 用 `--merge/-G`),不产出上游可选的 `-A` 基因丰度表、
  `-B` Ballgown 表、`-C` 全覆盖注释 GTF、`-e` 已知转录本定量(后两项由
  `longread` 子模块使用)。

### 3.2 图像结构与元件含义

所有图均由 `TEChimericPlot.py` 产出;图文件为「前缀 + 后缀」命名(§1.2)。
`formats` 只决定文件扩展名,不改变图内容。

**遗留三图**(node.py 注册的交付图):

| 图 | 布局与元件 | 读数 |
|---|---|---|
| `TE_chimeric_group_stacked` | 每分组一根竖直堆叠柱,自下而上按图例顺序堆 4 个类别(`end_any`、`five_any`、`internal_any`、`three_any`,按字母序;色为 Tableau 前 4 色 蓝/橙/绿/红);相邻分组同类别之间加同色半透明色带 | 柱高 = 分组内该类别计数之和(原始计数,非比例,分母为 0 时置 0);图例标题 `TE insert position`,x 轴 `Group`(标签倾斜 45°),y 轴 `Transcript(count)`,虚线 y 网格 |
| `TE_chimeric_te_type_top` | 水平棒图,每个 TE 类型两根棒:上(蓝)`5' count`、下(橙)`3' count`;按 five+three 合计降序取前 20;标题 `Top TE types by 5'/3' counts`,x 轴 `Transcript count` | 各 TE 类型在全部分组中 5'/3' 端的 distinct 名称计数(来自 `te_type_counts.tsv` 的池化) |
| `TE_chimeric_te_type_by_group` | 每分组一个子图并排,共享 y 轴与 TE 排序(上方 top 20 类型的总体顺序);每子图两根棒同 htop 图配色;子图标题 = 分组名,总标题 `TE types: 5'/3' counts by group`;图例只在首个子图 | 同一 TE 类型在各分组间的 5'/3' 计数对比 |

看图要点:遗留三图用的是**端区 distinct 名称计数且不互斥**——同一转录本在 5'
与 3' 各带 TE 时在两端各计一次,`group_stacked` 的柱高因此是类别计数之和
(≥ 分组内嵌合转录本数),不能读作「嵌合转录本数」。

**结构图 `TE_chimeric_structure`**(规范交付图):单数据集为 1 行 4 面板
(左→右 A B C D),图宽 10 in、每行高 3.4 in;无图题、无脚注,面板字母为
粗体衬线 12 pt 标在坐标框左上方,轴标签 9 pt、刻度 8 pt。x 轴分组顺序 = 分组
首次出现的顺序(`sample_groups` 字典序)。位置三类配色固定:5' 端蓝
`#4E79A7`、3' 端橙 `#F28E2B`、internal 绿 `#59A14F`;分组配色按分组顺序取
Tableau 调色板(`#4E79A7` `#F28E2B` `#59A14F` `#E15759` `#B07AA1` `#76B7B2`
`#EDC948` `#9C755F` `#BAB0AC`)。

| 面板 | 元件与含义 | 数值来源 |
|---|---|---|
| A | 分组簇状柱:每组 3 根位置柱(高 = 各样本率的均值),柱上叠加每个样本的小圆点(确定性水平抖动,黑点);左上角竖排 3 项位置图例;y 轴 `Transcripts with TE per 1000` | §2.3 `five/three/internal_per1000` |
| B | 每组 1 根柱(高 = 各样本均值)+ 样本小圆点;y 轴 `5' chimeric transcripts (% of total TPM)` | §2.3 `five_tpm_pct` |
| C | 每个 5' TE 名称一行的点图,x 轴对数刻度(`5' chimeric transcripts per 1000 (family)`),y 轴为名称(显示顺序 = 选中顺序);大圆点 = 分组均值(颜色=分组),同色小半透明点 = 单个样本;某分组均值为 0 时在该行左缘标数字 `0`(不落 log 轴);分组图例用圆点标记,优先放在面板内空白处、无空白时置于面板上方 | §2.3 `family_metrics.five_per1000` |
| D | 同 A 的布局,但只统计 TPM ≥ 1 的转录本子集;y 轴 `Transcripts with TE per 1000 (TPM >= 1)` | §2.3 `*_per1000_tpm1` |

看图要点:A 与 D 对照 = 去掉低表达转录本后位置结构是否仍成立;B 与 A 的分母不同
(行数 vs TPM 总和);C 的坐标跨数量级,先看大圆点的组间左右位移,再看小点离散度
与 0 值分布。

## 4. 算法原理与统计设计

### 4.1 实现规则

- **组装**:`stringtie -o <gtf> <bam> -G <gtf> -p <threads>`(注释引导模式);
  `--merge` 合并各样本 GTF 为统一转录本集(`-G` 同时给出),输出不带
  cov/FPKM/TPM。
- **嵌合检测**:`TEChimericTranscripts.py` 只读 StringTie GTF 的 `transcript`
  行;TE GTF 读全部数据行(不按 `feature` 过滤,同区间重复行由名称去重吸收),
  索引为 `gene_id` 属性的区间树;分类判定见 §2.1。
- **汇总/绘图**:`TEChimericPlot.py` 读取逐转录本表;`--require-te` 只过滤遗留
  输出(规范指标恒用全表);默认 `-F` 选家族规则见 §2.3;`--format`/`--dpi`
  先整体校验格式集再出图,任一非法格式则报错退出。
- **样本集合一致性**:`TEChimericPlot` 规则的输入由 `samples` 展开、分组表由
  `sample_groups` 写出,两个 config 键需覆盖同一批样本。
- 本模块不做假设检验、不产出 p 值(图/表均为描述统计);比较组间差异时其输出
  是下游统计的输入表。

### 4.2 生物学意义

StringTie 用读段覆盖流网络重建转录本结构并估计表达量,`--merge` 消除样本间
碎片/命名差异,使跨样本定量可比。TE 嵌合转录本指与外源转座元件注释(5'/3'
端区或内部)交联的组装转录本:5' 端带 TE 提示 TE 启动子/外显子化驱动转录本、
3' 端带 TE 提示 read-through 进入 TE、内部带 TE 提示外显子化 TE 片段。本模块
把每一端位置上的 TE 身份与转录本表达量同时保留,使「TE 作为调控/结构元件
参与转录本」的信号可跨样本、跨分组比较;TE 类型的构成与端分布变化可作为
转录组对 TE 去抑制或表观遗传状态的读出,但模块本身只给出描述性计数与占比,
不推断 TE 是否驱动转录本表达。

## 5. 参考文献

1. StringTie — https://github.com/gpertea/stringtie ,https://ccb.jhu.edu/software/stringtie/ (环境版本 stringtie=3.0.3)
2. Pertea M, Pertea GM, Antonescu CM, Chang TC, Mendell JT, Salzberg SL.
   *StringTie enables improved reconstruction of a transcriptome from RNA-seq
   reads*. Nature Biotechnology 33(3):290-295, 2015. DOI: 10.1038/nbt.3122.
3. Pertea GM, Kim D, Pertea M, Leek JT, Salzberg SL. *Transcript-level
   expression analysis of RNA-seq experiments with HISAT, StringTie and
   Ballgown*. Nature Protocols 11(9):1650-1667, 2016. DOI: 10.1038/nprot.2016.095.
   (merge + 再定量流程)
4. Kovaka S, Zimin AV, Pertea GM, Razavi R, Salzberg SL, Pertea M.
   *Transcriptome assembly from long-read RNA-seq alignments with StringTie2*.
   Genome Biology 20:275, 2019. DOI: 10.1186/s13059-019-1910-9. (`-L`,见 longread 子模块)
5. Li B, Dewey CN. *RSEM: accurate transcript quantification from RNA-Seq
   data with or without a reference genome*. BMC Bioinformatics 12:323, 2011.
   DOI: 10.1186/1471-2105-12-323. (TPM 定义)
6. Chen F, Zhang W, Xie D, et al. Histone chaperone FACT represses retrotransposon MERVL and MERVL-derived cryptic promoters[J]. Nucleic acids research, 2020, 48(18): 10211-10225.（嵌合转录本）
