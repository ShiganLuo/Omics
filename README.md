# Omics Workflow

[English](README_EN.md) | 中文

![Snakemake](https://img.shields.io/badge/Snakemake-9.16.3%2B-1f7a4d)
![Python](https://img.shields.io/badge/Python-3.12-3776ab)
![Apptainer](https://img.shields.io/badge/Apptainer-1.5.4-e2761b)
![Workflows](https://img.shields.io/badge/workflows-16-6a5acd)
![Modules](https://img.shields.io/badge/modules-86-2f7d32)

16 个组学分析工作流，一个入口跑完：`python run.py -w <workflow>`。转录组、单细胞、ChIP-seq、突变、长读长、蛋白组、群体基因组共享同一批可复用模块——整条 pipeline 一键跑，也能用 `run_module.py` 单独跑任意模块；所有运行参数沉淀在 `raw.json` 里可完整追溯，conda / Apptainer 环境自动装配，AI 可直接接手排查与扩展。

> 文档约定：`README.md` 给人读；仓库内各 `<名称>.md` 是给 AI agent 加载的 skill。

## 目录

- [亮点](#亮点)
- [快速开始](#快速开始)
- [支持的工作流](#支持的工作流)
- [数据与支持](#数据与支持)
- [环境依赖](#环境依赖)
- [目录结构](#目录结构)
- [运行指南](#运行指南)
- [修改指南](#修改指南)
- [计划](#计划)

## 亮点

### 参数全留痕，结果可复现

所有运行参数版本化在 `output/<workflow>/raw.json` 里，输入 → 输出的依赖由 Snakemake 描述，中间结果自动可恢复，事后可完整追溯每次运行用了什么参数、什么版本。

### schema 校验 + 运行时覆盖，配置随你改

所有工具参数渐进式披露在 `config/<workflow>.json`，人类可读、可直接改，并由 `schema.json` 约束合法值（非法值当场提醒，列表型参数自动识别）。不想改文件，就用嵌套 CLI 字段在运行时覆盖：

```bash
python workflow/Omics/run.py -m data/meta/fastq -w CLIP -o output \
  --Params.trim_galore.quality 10
```

图片输出格式同样可配置：默认 png，科研出图常用 pdf，还能一次输出多种格式。

### 一套入口，模块拼装

十余类分析收敛到同一入口，共享 `modules/` 与 `config/`，新流程建立在已有模块之上，不重复造轮子。

### 既能跑完整 pipeline，也能单独跑模块

整条流程用 `run.py` 一键跑完，也可以只跑其中一个模块：`run_module.py` 按模块自己的 json 输入单独运行，`--until`、`--target`、`--rules`、`--samples` 精确圈定要跑的范围，`--dry-run`、`--sdm` 容器模式等运行控制同样适用：

```bash
# 跑完整 pipeline
python workflow/Omics/run.py -m data/meta.tsv -w RNAseq -o output

# 只跑其中一个模块
python workflow/Omics/run_module.py -m macs3 --config my_macs3.json -o out/
```

### 加分支不改主线

加分支只声明新 output，不改已有 input——DAG 描述依赖而非命令式执行，主线天然不漂移。流程变更可被 git 追溯，重跑决策由 Snakemake 缓存。

### 精确重跑（只运行制定规则）

`--forcerun` 强制重跑任意规则（支持 `规则:wildcard=value` 精确到通配符组合），作用域到命名规则为止；`--forcerun-downstream` 进一步把依赖其输出的下游规则全部带上重跑：

```bash
# 强制重跑 somatic_spectrum，依赖它的 signature refit/NMF/报告自动跟进重跑
python workflow/Omics/run.py -m data/meta.tsv -w Mutation -o output \
  --forcerun-downstream somatic_spectrum

# 精准重跑带通配符的规则
python workflow/Omics/run.py -m data/meta.tsv -w scRNAseq -o output \
  --counters scTE cellranger --aligner cellranger \
  --forcerun scanpy_auto:tissue=Uterus,counter=scTE
```

### 环境免手动安装

各流程用到的软件不需要手动装：conda 模式由 Snakemake 按 `modules/*/*.yaml` 自动创建环境，容器模式直接用预构建 SIF 镜像，bind 路径由 `run.py` 自动推导。
环境精确到rule,后续可以合并不同环境，减少空间占用

### 中间文件去留，精确到 module 级别

`Params.<模块>.keep_intermediates` 按模块决定中间文件命运：缺省 `true` 全部保留，永远不会误删；显式 `false` 时该模块的中间文件（如比对中间 BAM、g.VCF）用完即删，磁盘占用收放自如。交付物、QC 证据、报告、index 等非中间文件永不包裹，同一工具被多个流程复用时各实例段独立控制、互不影响。

### 资源分配可控，多次运行越调越准

`resources` 字段按规则控制线程数和内存（`resources.default` 兜底、按规则名覆盖，支持 `scale` 两段式缩放：固定开销 + 随数据量线性放大的数据项，`min_mem_mb`/`max_mem_mb` 钳制），避免耗尽主机内存或打满 CPU，精确到 rule。

资源声明不用一步到位，运行表现随多次运行自动改进：每次运行的 Snakemake benchmark 记录各规则真实内存占用，`calibrate_resources.py` 将其累积进跨运行的 `resource_history.tsv`，按 p90 × 安全系数生成建议（≥3 个数据点才动、单次 ±30% 限幅防震荡、OOM 规则按下界抬升），`--apply` 一键写回 config。虚高的内存声明逐轮回落、OOM 过的规则逐轮抬升，跑得越多预留越贴近实测——同数据量的后续运行调度密度更高、OOM 重试更少：

```bash
python src/common/util/calibrate_resources.py --root output/RNAseq \
  --config config/RNAseq.json --apply
```

### 内置测试模式

`--test [MODE]` 用自带测试数据验证工作流（meta 与 schema 驱动的输入/产物占位自动创建、运行后清理；测试输出写到仓库外的系统临时目录或 `-o` 指定目录，绝不落在仓库内），流程用 `-w` 选单个、多个或 `all`。MODE 只有两个值：
  - `dag`（默认）：快速模式——只构建 DAG，验证流程接线与输入输出引用完整；
  - `shell`：严格模式，包含 dag 的全部验证——完整构建 DAG 并真实执行 run 块，但只落盘每条规则最终要执行的 shell 脚本（回执双写：输出目录 `<rule>_<sample>.sh` + `log/cmd/` 带时间戳备份），不执行任何工具，产出可跨版本 diff 的全量回执集；

推荐用法（改了什么测什么）：只改 subworkflow 时，`--test -w <该 subworkflow>`（默认 dag）测这一个流程即可；改了 module 时，先 `--test -w <用到该 module 的所有 subworkflow>`（默认 dag）保证相关流程 DAG 正确，再对修改的 module 用 `run_module.py --test shell -m <该 module>` 做严格回执验证。

```bash
python run.py --test -w RNAseq                                  # 测试数据构建 DAG(默认档,= --test dag)
python run.py --test shell -w RNAseq                            # 测试数据全量回执(严格档)
python run.py --test shell -w all                               # 全流程全量回执
```

模块级同样支持：`run_module.py --test dag -m <模块>` / `run_module.py --test shell -m <模块>`（自动测试路径注入与输入占位，`dag` 构建 DAG、`shell` 生成该模块全部回执）。机制细节见 modules.md「测试模式」。

### AI 友好，还带 LLM auto 模式

所有信息都沉淀在 JSON（配置、`raw.json`、schema）和日志文件中，无需人肉翻代码即可掌握每次运行的完整上下文；配合专有 skill（目录名.md），AI 可直接排查失败原因、提升流程性能、增加分析模块。`scRNAseq` 更进一步提供 `auto` 模式——内置 LLM 决策，自动挑 PC 数、调整 clustering resolution、过滤低质量 cluster、调用 LLM 做细胞类型注释并产出审计报告，只需要提供数据和组织名：

此外测试模式让 AI 迭代优化仓库后可以自证正确性，从原理上保证流程的完备与准确。AI 友好还体现在两点：

- **DAG 能顺利构建**：`--test dag -w all` 一遍跑通，即证明规则接线、输入输出引用、config 读取全部完整，AI 改完代码不需要人工翻日志确认"流程还是通的"；
- **对照检查实际执行参数有没有偏移**：回执 `.sh` 里是最终执行的命令与参数字面量。AI 改动配置读取、传参逻辑或模块接口后，用 `--forceall` 重新生成一套全量回执，与旧套 diff——逐字节不变即证明传参语义未变；有偏移立刻能定位到具体规则和参数，而不是等真实数据跑完才发现结果不对。

```bash
python workflow/Omics/run.py -m data/meta/fastq -w scRNAseq -o output \
  --auto --tissue ovaries
```

## 快速开始

1. 装基础环境：snakemake >= 9.16.3（容器模式再装 apptainer，见「环境依赖」）。

   ```bash
   conda create -n smk -c conda-forge -c bioconda "snakemake>=9.16.3" -y
   conda activate smk
   ```

2. 准备输入：传元信息文件（含样本、物种、测序布局等），或直接传 fastq 目录，`run.py` 会自己解析样本信息。
3. 选环境模式：conda 模式指定 `--conda-prefix`（`run.py` 自动加 `--use-conda`）；容器模式指定 `--sdm`（SIF 镜像运行，bind 路径自动推导）。
4. 启动：

   ```bash
   # conda 模式
   python workflow/Omics/run.py \
     -m data/meta/fastq \
     -w CLIP \
     -o output \
     -t 48 \
     --log log/CLIP.log \
     --conda-prefix /path/to/conda/envs \
     --Params.trim_galore.quality 10

   # 容器模式
   python workflow/Omics/run.py \
     -m data/meta/fastq \
     -w CLIP \
     -o output \
     -t 48 \
     --sdm \
     --rerun-triggers mtime
   ```

先加 `--dry-run` 看一遍要执行的 job 再放开跑；不放心流程本身，可先 `--test shell -w CLIP` 用自带测试数据做一次无副作用的验证（详见「运行指南」）。

## 支持的工作流

`run.py` 通过 `-w/--workflow_name` 选择工作流：

| 类别 | 工作流 | 说明 | 典型输出 |
| --- | --- | --- | --- |
| 转录组 | `RNAseq` | 常规转录组综合分析（表达定量、差异分析、融合基因、变异检测） | count 矩阵、TE 表达结果、DESeq2 差异分析、GO/KEGG/GSEA 富集、融合基因（arriba）、胚系 SNV/INDEL、转录本组装（StringTie）、HTML 报告 |
| 转录组 | `ncRNAseq` | 非编码 RNA 分析（含 tailer 和小 RNA） | demultiplexer、trim_galore、hisat2/star 比对、gatk dedup、small RNA 提取、star 3pass、tailer 分析、ncRNA 表达量 |
| 转录组 | `LRtranscriptome` | 长读长转录组分析 | minimap2 比对、StringTie 长读长组装/合并/定量（可跳过）、IsoQuant 异构体发现与定量（计数/TPM 矩阵、新异构体 GTF、外显子/剪接/内含子保留计数）、SQANTI3 异构体结构分类与 QC（FSM/ISM/NIC/NNC、classification/junctions/修正 GTF） |
| 转录组 | `CoCulture` | 共培养样本分析（物种分离 + TE 表达） | SOAPnuke QC、hisat2 比对、ngs_disambiguate 物种分离、TEtranscripts 表达定量 |
| 表观/修饰 | `MERIP` | MeRIP-seq / m6A-seq 分析 | dedup BAM、peak 结果、IGV 可视化 |
| 表观/修饰 | `CLIP` | iCLIP / CLIP-seq 分析 | 质控、比对、PureCLIP、bedGraph / bigWig、IGV 页面 |
| 表观/修饰 | `tRNAseq` | tRNA 修饰诱导错配测序分析（mim-tRNAseq） | 覆盖度、修饰定量、CCA 分析、DESeq2 差异表达 |
| 表观/修饰 | `Fiberseq` | Fiber-seq 表观遗传分析 | 甲基化检测、核小体定位、FIRE 活性区域、数据提取、SV 比较分析（exp-specific SV、富集、circos、OncoPrint） |
| 表观/修饰 | `PeakCalling` | ChIP-seq / ChIRP-seq / DIP-seq peak calling 分析 | fastqc、trim_galore、bowtie2 比对、gatk dedup、IGV/wig 可视化、MACS3 peak calling、FRiP score、deeptools 热图、Homer 注释、peak-TE overlap、汇总报告 |
| 表观/修饰 | `ATACseq` | ATAC-seq 开放染色质分析（无 IP/Input 配对，每样本独立 call peak） | fastqc、trim_galore、bowtie2 比对（ENCODE 参数）、GATK MarkDuplicates、BAM 过滤（MAPQ/chrM）、MACS3 ATAC 模式 call peak、FRiP、插入片段分布、TSS enrichment、deeptools 热图、Homer 注释、sexcheck、汇总报告 |
| 表观/修饰 | `Bisulfite` | WGBS / RRBS 甲基化分析（`Params.workflow.assay` 选分支；未指定时按 meta `assay` 列 > 原始读段 MspI CGG 5' 富集自动判定） | fastqc、trim_galore（RRBS 加 `--rrbs`）、bwa-meth 比对（WGBS 用 samtools markdup 去重）、MethylDackel 甲基化提取、methyl_qc 覆盖度 QC、DSS/methylKit DMC/DMR、sexcheck、汇总报告 |
| 表观/修饰 | `RIPseq` | RIP-seq RNA-蛋白结合位点分析（IP vs Input） | fastqc、trim_galore、hisat2 比对、gatk dedup、IGV/wig 可视化、MACS3 peak calling、FRiP score、deeptools 热图、Homer 注释、peak-TE overlap、汇总报告（PPT + Excel） |
| 变异/基因组 | `Mutation` | 体细胞/胚系突变分析（tumor vs normal）及 cfDNA 分析 | fastqc、cutadapt、bwa-mem2、GATK（Mutect2 体细胞 + 胚系）、突变频谱、cfDNA 片段长度、manta SV、cnvkit CNV |
| 变异/基因组 | `PacVar` | PacBio 长读长变异检测 | 结构变异 VCF、SNP VCF、phasing 结果、端粒长度（4种方法）、着丝粒统计、SV 比较分析（exp-specific SV、富集、circos、OncoPrint）、可选 eccDNA 重建（DECOIL）及可视化（统计图 + 跨样本对比 + IGV 交互 HTML） |
| 变异/基因组 | `Population_genomics` † | 群体基因组学分析 | GATK HaplotypeCaller + joint genotyping、bcftools 过滤、plink2/vcftools 统计、admixture 群体结构、easySFS 历史推断、PopLDdecay LD 衰减 |
| 单细胞/空间 | `scRNAseq` | 单细胞 RNA-seq 分析 | Cell Ranger/STARsolo 比对、scTE TE 定量、Scanpy QC/聚类/注释/高级分析 |
| 单细胞/空间 | `spatial_transcriptomics` † | 空间转录组分析 | Scanpy QC、聚类、高级分析（Squidpy 空间邻域、Moran's I） |
| 相互作用 | `KARRseq` | Kethoxal-Assisted RNA-RNA interaction sequencing | RNA-RNA 相互作用 pairs 文件 |
| 蛋白组 | `QuantMS` | 定量蛋白质组学分析（TMT/LFQ/DIA） | mzTab 定量结果、MSstats 统计分析 |

† `Population_genomics` 与 `spatial_transcriptomics` 尚未接入 `run.py -w`，通过 `snakemake -s subworkflow/<name>.smk --configfile <raw.json>` 直接运行。

各个流程详细介绍见 [subworkflow](./subworkflow/README.md)。

## 数据与支持

流程依赖的参考数据库（基因组、索引、种系资源等）统一放在 `Database/` 目录，**不随仓库分发**。
需要该数据库（含各物种参考基因组、MGP/gnomAD 种系变异资源、预构建 SIF 容器镜像等）的，
请邮件联系：**[goodzyx36@gmail.com](mailto:goodzyx36@gmail.com)**

`Database/` 下所有资源均可整体迁移后复用（跨服务器移动无需重新下载/构建），
但 **STAR 索引（`star_index_dir`）除外**——迁移后不能直接复用，需在目标服务器上重新构建。

更多生信相关内容欢迎访问：

- **博客**：<https://blog.shiganluo.top/home> —— 生信分析笔记与流程使用心得
- **生信云平台**：<https://bio.shiganluo.top/> —— 在线运行分析流程

## 环境依赖

基础环境需要 **snakemake**（>= 9.16.3）和 **apptainer**。各分析流程用到的具体软件
不需要手动安装——conda 模式下由 Snakemake 按 `modules/*/*.yaml` 自动创建环境，
容器模式下使用预构建的 SIF 镜像。

### snakemake（conda 安装）

```bash
conda create -n smk -c conda-forge -c bioconda "snakemake>=9.16.3" -y
conda activate smk

snakemake --version   # 期望 >= 9.16.3
```

### apptainer

仅使用 conda 模式（`--conda-prefix`）时可以不装 apptainer；使用 `--sdm` 容器模式
则必须有 `apptainer`（或 `singularity`）命令。其他安装方式见官方文档：
<https://github.com/apptainer/apptainer/blob/main/INSTALL.md>。

推荐安装官方 **deb 包**（setuid 版），依赖 `fakeroot` 和 `uidmap`：

```bash
# 依赖包
sudo apt install fakeroot uidmap

# 从 https://github.com/apptainer/apptainer/releases 下载 deb（不要选 trixie+ 后缀）
# apptainer 和 apptainer-suid 必须都装：suid 包提供 setuid root 的 starter-suid，
# 是 setuid 模式的关键文件；缺了它退回非特权模式，Ubuntu 24.04 上无法启动容器
sudo dpkg -i ./apptainer_1.5.4_amd64.deb ./apptainer-suid_1.5.4_amd64.deb
```

- Ubuntu 24.04 必须用 setuid 版，非特权版（含 conda 安装）会因 AppArmor 限制
  无法启动容器（见 [docs/apptainer.md](docs/apptainer.md)「常见问题」）。
- 安装后注意 PATH 优先级：若 conda 环境里也装过 apptainer，建议移除，确保使用
  系统安装的版本。

当前验证可用的组合：Python 3.12 + Snakemake 9.22.0 + Apptainer 1.5.4（setuid 版）。

容器模式的完整说明——SIF 构建、路径解析、bind 推导、手动调用 Snakemake、常见问题、`apptainer exec` 工具箱——见 **[docs/apptainer.md](docs/apptainer.md)**。

## 目录结构

- `run.py`：统一入口脚本，读取元信息、合并配置并调用 Snakemake。
- `run.sh`：历史运行命令存档（默认全部注释），需要时取消注释即可复用。
- `run_module.py`：单模块运行入口，配合各模块自己的 json 输入使用。
- `node.py`：各工作流的结果注册与配置分发。
- `config/`：各工作流的模板配置文件及 schema 约束。
- `subworkflow/`：各分析流程的 Snakemake 主入口。
- `modules/`：可复用模块定义（86 个），规范见 [modules/modules.md](modules/modules.md)。
- `src/`：公共工具与独立分析脚本（如 `common/util/EnvUtil.py`）。
- `docs/`：设计文档与专项指南。
- `assests/`：内置测试数据与测试 meta 模板。

## 运行指南

### 运行示例

仓库里的 `run.sh` 记录了实际跑过的命令，可直接参考或取消注释复用：

```bash
bash workflow/Omics/run.sh
```

如果需要手动调用 Snakemake，参考 `run.py` 最终拼接出来的命令形式即可。

### 运行特定步骤

`run.py` 提供 `--forcerun` 和 `--forcerun-downstream` 参数，用于精确重跑特定规则。`--forcerun` 不只是精确重跑：命名规则被直接作为 snakemake 的 target，DAG 只构建这些规则及其上游，其余规则一律不跑——兼作“只运行指定规则、避免过度跑”的入口；`--forcerun-downstream` 才以整条工作流为范围。

#### `--forcerun`：强制重跑规则

接受规则名、文件路径或 `规则:wildcard=value` 格式。规则名自动补前缀。作用域到命名规则为止：只强制这些规则（及其上游），下游规则不跟进。运行范围同样止于此——target 就是命名规则本身（`规则:wildcard=value` 走 `--target-jobs`），工作流其余部分不会被顺带运行，避免过度跑。

```bash
# 重跑某个规则（所有 wildcards）
python workflow/Omics/run.py \
  -m data/meta.tsv -w RNAseq -o output --sdm \
  --forcerun function_gsea

# 重跑文件路径对应的规则
python workflow/Omics/run.py \
  -m data/meta.tsv -w RNAseq -o output --sdm \
  --forcerun /path/to/output/some_file.txt

# 同时重跑多个规则
python workflow/Omics/run.py \
  -m data/meta.tsv -w RNAseq -o output --sdm \
  --forcerun trimming_Paired function_gsea
```

规则名自动补全：subworkflow 中通过 `use rule ... as <WorkflowName>_...` 重命名了规则。`run.py` 会自动补前缀，用户只需写原始规则名：

| 用户输入 | 自动转换为 |
| --- | --- |
| `function_gsea` | `RNAseq_function_gsea` |
| `RNAseq_function_gsea` | `RNAseq_function_gsea`（已带前缀，不变） |
| `all` | `all`（特殊规则名，不变） |
| `/path/to/file` | `/path/to/file`（文件路径，不加前缀） |

#### `--forcerun` 精准重跑（带通配符）

带通配符的规则（如 `scanpy_auto` 有 `{tissue}` 和 `{counter}`）写裸规则名即重跑该规则的全部通配符组合——`run.py` 自动探测全部实例并转为 `--target-jobs RULE:wildcard=value --force`；要精确到某个组合时才用 `规则:wildcard=value` 格式：

```bash
# 重跑 Uterus 组织的 scTE scanpy_auto
python workflow/Omics/run.py \
  -m data/meta.tsv -w scRNAseq -o output --sdm \
  --counters scTE cellranger --aligner cellranger \
  --forcerun scanpy_auto:tissue=Uterus,counter=scTE

# 同时重跑多个通配符组合
python workflow/Omics/run.py \
  -m data/meta.tsv -w scRNAseq -o output --sdm \
  --counters scTE cellranger --aligner cellranger \
  --forcerun \
    scanpy_auto:tissue=Uterus,counter=scTE \
    scanpy_auto:tissue=Uterus,counter=cellranger
```

#### `--forcerun-downstream`：强制重跑并继续下游

与 `--forcerun` 接受完全相同的三种格式，但作用域扩展到整条工作流：命名规则被强制重跑，依赖其输出的下游规则会因输入更新自动跟进重跑。适合修改了上游产出逻辑后连带刷新下游结果的场景：

```bash
# 重跑 somatic_spectrum 后，signature refit/NMF/报告自动跟着重跑
python workflow/Omics/run.py \
  -m data/meta.tsv -w Mutation -o output --sdm \
  --forcerun-downstream somatic_spectrum
```

两个参数可以混用（`--forcerun A --forcerun-downstream B`）：A、B 都被强制重跑，作用域取整条工作流。

#### `--touch`：更新输出文件时间戳

重跑某个规则后，用 `--touch` 把下游输出的时间戳刷新为最新，避免下次执行时把下游规则又跑一遍：

```bash
# 标记所有输出为最新（不实际运行）
python workflow/Omics/run.py \
  -m data/meta.tsv -w RNAseq -o output --sdm \
  --touch
```

`--touch` 和 `--dry-run` 不能同时使用，同时指定时会输出警告并忽略 `--touch`。

#### `--list-target-rules`：查看可执行的顶层规则

列出工作流中可作为目标的规则（不含通配符的顶层规则）。用于快速了解工作流有哪些入口。

```bash
python workflow/Omics/run.py \
  -m data/meta.tsv -w scRNAseq -o output --sdm \
  --list-target-rules
```

输出示例：

```
all
scRNAseq_cellranger_ref
scRNAseq_scTE_build_index
```

#### `--list-rules`：查看所有规则

列出工作流中所有规则（包括带通配符的中间规则），完整展示 DAG 可用的规则。

```bash
python workflow/Omics/run.py \
  -m data/meta.tsv -w scRNAseq -o output --sdm \
  --list-rules
```

输出示例（比 `--list-target-rules` 更全，包含带通配符的规则）：

```
all
scRNAseq_cellranger_ref
scRNAseq_scTE_build_index
scRNAseq_scanpy_auto
scRNAseq_scanpy_cluster
...
```

**`--list-target-rules` vs `--list-rules`**：

- `--list-target-rules`：只显示可直接作为 `snakemake` 命令目标的规则（无通配符），适合日常查看。
- `--list-rules`：显示所有规则（含带通配符的），适合调试和了解完整 DAG 结构。

#### 查看 DAG 和调试

```bash
# 查看将要执行的 job(配合 --dry-run)
python workflow/Omics/run.py \
  -m data/meta.tsv -w RNAseq -o output --sdm \
  --forcerun function_gsea --dry-run

# 透传其他 snakemake 参数
python workflow/Omics/run.py \
  -m data/meta.tsv -w RNAseq -o output --sdm \
  --forcerun function_gsea \
  --snakemake-args --printshellcmds

# 生成 DAG 图
snakemake -s workflow/Omics/subworkflow/RNAseq.smk \
  --configfile output/RNAseq/raw.json \
  --cores 1 --sdm apptainer \
  --target-jobs 'RNAseq_function_gsea:contrast=your_contrast' --force \
  --dag | dot -Tpng > dag.png
```

#### 跳过指定规则

如需跳过某个规则及其下游，可通过 `--snakemake-args` 透传 snakemake 的 `--omit-from`：

```bash
python workflow/Omics/run.py \
  -m data/meta.tsv -w RNAseq -o output --sdm \
  --snakemake-args --omit-from RNAseq_generate_report
```

### 测试模式（`--test`）

`run.py` 支持内置测试模式，用自带测试数据验证工作流（流程选择用 `-w`）：

```bash
# 测试单个工作流:构建 DAG(默认档,可省略 MODE)
python workflow/Omics/run.py \
  --test -w ncRNAseq \
  -o output

# 测试所有工作流:每条规则输出 shell 回执脚本但不执行(严格档)
python workflow/Omics/run.py \
  --test shell -w all \
  -o output
```

MODE 只有两个值（其它一律非法）：

- `dag`（默认）：快速模式——只构建 DAG，验证配置解析、`raw.json` 生成、规则接线完整；
- `shell`：严格模式，包含 dag 的全部验证——完整构建 DAG 并真实执行 run 块，但只落盘每条规则最终要执行的 shell 脚本（回执双写），不执行任何工具。

推荐用法（改了什么测什么）：只改 subworkflow 时，`--test -w <该 subworkflow>`（默认 dag）测这一个流程即可；改了 module 时，先 `--test -w <用到该 module 的所有 subworkflow>`（默认 dag）保证相关流程 DAG 正确，再对修改的 module 用 `run_module.py --test shell -m <该 module>` 做严格回执验证。

测试模式会自动：

- 使用 `workflow/Omics/assests/test/meta_<workflow>.tsv`
- 从 `workflow/Omics/assests/test/data/` 生成测试路径，并为 meta 引用的输入自动创建占位空文件（运行后清理，不进 git）
- 输出到 `output/test/`（或你指定的输出目录下的 `test/`）
- 模块级同语义：`run_module.py --test dag -m <模块>` / `run_module.py --test shell -m <模块>`

如果某个工作流没有对应的测试 meta 文件，`run.py` 会跳过该工作流并提示警告。

### `run.py` 参数说明

- `-m, --meta`：元信息文件或 fastq 目录。
- `--design`（别名 `--design-file`）：实验对比设计 JSON（形状同 `sample_params.design`，逐组织 `groups` + `comparisons`，支持 `coding` 多组序列展开）。指定后不读 meta design 列，派生 group_pairs / 逐样本对；格式与样例见 `assests/test/meta_tsv_filling.md`「design JSON」一节和 `assests/test/design_example.json`。
- `-w, --workflow_name`：工作流名称，可选 `CoCulture`、`MERIP`、`RNAseq`、`ncRNAseq`、`scRNAseq`、`tRNAseq`、`CLIP`、`Mutation`、`PacVar`、`KARRseq`、`PeakCalling`、`ATACseq`、`Bisulfite`、`QuantMS`、`Fiberseq`、`LRtranscriptome`（`Population_genomics`、`spatial_transcriptomics` 见「支持的工作流」脚注），或 `all` 选全部；可多个并行。
- `-o, --output_dir`：输出目录。
- `-t, --threads`：Snakemake 线程数。
- `--dry-run`：只生成计划，不执行。
- `--test [dag|shell]`：测试模式（见「测试模式」一节），流程用 `-w` 选。
- `--log`：日志文件路径。
- `--conda-prefix`：conda 包缓存目录（conda 模式必需，容器模式下省略）。
- `--sdm`：使用 Apptainer 容器后端（SIF 镜像）。设置后 `run.py` 不添加 `--use-conda`，改用 `container:` 指令解析的 SIF 运行。自动从配置 JSON 提取路径生成 `--singularity-args --bind ...`。
- `--singularity-args`：手动指定 singularity/apptainer 参数，如 `--singularity-args '--bind /path1,/path2'`（与 `--sdm` 配合使用，覆盖自动生成的 bind 列表）。
- `--rerun-trigger`（别名 `--rerun-triggers`）：Snakemake 的重跑触发条件，默认全部五个（与 Snakemake 默认一致）。指定后只检查指定的触发器：

  | 参数 | 含义 |
  | --- | --- |
  | `code` | rule 定义代码（.smk 文件）发生变化时重跑 |
  | `input` | 输入文件内容（哈希）发生变化时重跑。**需要 `.snakemake/metadata/` 中的历史哈希记录；metadata 为空时无法对比，所有 rule 都会重跑** |
  | `mtime` | 输入文件修改时间比输出文件新时重跑 |
  | `params` | rule 的 params 发生变化时重跑 |
  | `software-env` | conda 环境发生变化时重跑 |

  例如 `--rerun-triggers mtime` 表示**仅**在输入比输出新时重跑，不检查 code/input/params/software-env，更轻量；`--rerun-trigger input` 只看内容哈希，依赖 metadata。

- `--conda-frontend`：`conda` 或 `mamba`（默认 mamba）。
- `--forcerun`：强制重跑指定规则或文件路径，格式：`RULE` 或 `/path/to/file` 或 `RULE:wildcard=value`。规则名自动加 workflow 前缀；带通配符的规则写裸规则名即重跑其全部通配符组合。作用域到命名规则为止，不重跑下游；运行范围同样只到这些规则及其上游——只运行指定规则，避免过度跑。`规则:wildcard=value` 内部转译为 snakemake 的 `--target-jobs ... --force`。
- `--forcerun-downstream`：同 `--forcerun` 格式，但作用域为整条工作流——命名规则的下游依赖会因输入更新自动跟进重跑。
- `--touch`：更新输出文件时间戳，不实际运行。与 `--dry-run` 冲突。
- `--list-target-rules`：列出工作流中可作为目标的规则（不含通配符），不执行。
- `--list-rules`：列出工作流中所有规则（含带通配符的），不执行。
- `--no-schema-validate`：禁用 schema 感知的 extra_args 类型矫正（默认启用）。
- `--callback-url` / `--callback-execution-id` / `--callback-token` / `--no-callback`：执行状态回调（BI 平台），见「执行状态回调」。
- `--snakemake-args`：透传给 Snakemake 的额外参数，放在这个标志后面，例如 `--snakemake-args --keep-going --rerun-incomplete`。

`run.py` 还支持额外参数透传给配置文件：

- `--key value`
- `--key=value`
- 嵌套字段：`--Params.trim_galore.quality 10`

### 基因组来源与优先级（`organism` vs `genome.default`）

所有工作流统一由 `node._resolve_genome_ref` 解析运行使用的参考基因组，优先级：

1. 显式 `genome.default`（config JSON 写入，或 CLI `--genome.default GRCh38` 覆盖）；
2. meta 的 `organism` 列（全样本唯一时使用；多个 organism 告警取第一个）；
3. 两者都没有时直接报错（提示补 config 或 meta）。

config 模板的 `genome.default` 均为 `null`，因此默认跟随 meta `organism`；解析结果写入 `<outdir>/<WF>/raw.json` 的 `genome.default`，`genome.default_source` 记录来源（`config` / `meta`）。`CoCulture`（固定双基因组）与 `spatial_transcriptomics`（不使用参考基因组）不参与该解析。

### 执行状态回调（BI 平台）

`run.py` 在流程结束或异常终止时向 BI 平台的执行回调接口发一条状态消息（POST,免登录,凭每执行专属令牌）：

```
POST http://127.0.0.1:8083/api/public/executions/callback
{
  "executionId": 12,
  "token": "<每执行专属>",
  "status": "SUCCESS | FAILED | CANCELLED",
  "message": "失败原因等(可选)",
  "exitCode": 0
}
```

配置来源（CLI 优先于环境变量，两者可混用）：

| 字段 | CLI | 环境变量 | 说明 |
| --- | --- | --- | --- |
| 接口地址 | `--callback-url` | `BIPLATFORM_CALLBACK_URL` | 默认 `http://127.0.0.1:8083/api/public/executions/callback` |
| executionId | `--callback-execution-id` | `BIPLATFORM_EXECUTION_ID` 或 `EXECUTION_ID` | 必填，数字自动转 int |
| token | `--callback-token` | `BIPLATFORM_CALLBACK_TOKEN` | 必填，每执行专属 |

行为约定：

- **id 与 token 都到位才布防**；只给其一只告警不上报。`--no-callback` 强制关闭（手工重跑时避免打扰平台）。
- 状态映射：全部成功 → `SUCCESS`（exitCode=0）；任意失败/异常 → `FAILED`（exitCode=退出码，`message` 带异常文本）；SIGTERM → `CANCELLED`（exitCode=143），SIGINT → `CANCELLED`（exitCode=130）。
- **每个进程只发一次**（信号与异常竞态也有守护），回调失败（超时/拒绝）只记告警，**绝不改变流程退出码**；单次超时 10 秒，失败重试 1 次。
- `run_module.py` 不发回调（一次执行只报一次）。

示例：

```bash
BIPLATFORM_EXECUTION_ID=12 BIPLATFORM_CALLBACK_TOKEN=xxx \
python workflow/Omics/run.py -m data/meta.tsv -w RNAseq -o output --sdm
```

### 单模块运行（`run_module.py`）

模块（`modules/<name>/`）是独立单元：有自己的 Snakefile 和 json 输入，与工作流的 meta.tsv 无关。`run_module.py` 不解析 meta、不做工作流分发，直接以模块自己的 Snakefile 为入口、模块 json 为唯一配置单独运行；环境装配（conda/SIF 解析、bind 路径收集、跨服务器 Database 路径迁移、内存探测）复用 `run.py` 同一套逻辑：

```bash
# 用模块自带的 json 跑 cutadapt（smk/json 自动发现，优先 polygenomes/ 变体）
python workflow/Omics/run_module.py -m cutadapt \
  -i /path/to/fastq_dir -o /path/to/cutadapt_run \
  --samples SampleA SampleB --sdm

# 指定自己的 config，运行时用嵌套字段覆盖参数
python workflow/Omics/run_module.py -m cutadapt \
  --config my_cutadapt.json \
  -o /path/to/out --samples SampleA SampleB \
  --Params.cutadapt.quality 30 --sdm

# 跑到指定规则为止 / 只构建一个目标
python workflow/Omics/run_module.py -m star --samples SampleA --sdm --until star_align
python workflow/Omics/run_module.py -m macs3 --samples SampleA --sdm \
  --target /path/to/out/SampleA/SampleA_peaks.narrowPeak

# 列出模块规则；测试单个 / 所有模块（dry-run 校验，不真正执行）
python workflow/Omics/run_module.py -m cutadapt --list-rules
python workflow/Omics/run_module.py --test cutadapt -o /path/to/module_test
python workflow/Omics/run_module.py --test all -o /path/to/module_test
```

输入约定：模块 json 里的输入相对 `indir` 描述（如 cutadapt 期望 `indir/<sample>/<sample>_1.fq.gz`）；把 `indir` 指向数据目录、`outdir` 指向运行目录即可（`-i` / `-o`、改 json、嵌套字段覆盖都可以）。

目标选择：多数模块 Snakefile 没有 `rule all`（首条规则带通配符，Snakemake 拒绝其作为默认目标）。不带 `--until` / `--target` 时，脚本会展开各规则的输出路径（用 `--samples` 的值替换 `{sample_id}`），生成包装 Snakefile（`<outdir>/.run_module/all.smk`，只补一个无通配符的 `rule all`，不改模块本体）再交给 Snakemake；因此带样本通配符的规则必须提供 `--samples`，否则报 "No output patterns generated"。

生效配置会写为 `<outdir>/<module>.config.json`（可完整追溯），模块仓库里的原 json 保持不动。

#### `run_module.py` 参数说明

- `-m, --module`：模块名；smk/json 在 `modules/<name>/` 下自动发现（优先 `polygenomes/` 变体，找不到再退回其他可解析的入口 smk）。给了 `--snakefile` 时可省略（从路径推断）。
- `--config`：模块 config JSON，默认取 snakefile 同目录的同名 `<stem>.json`。
- `--snakefile`：直接指定模块 Snakefile（例如用 `modules/star/star.smk` 单基因组变体替代默认的 `polygenomes/` 版本），其同名 json 自动作为 config。
- `-o, --outdir`：运行/输出目录（覆盖 config 的 outdir；默认 `./<module>_run`）。
- `-i, --indir`：输入目录（覆盖 config 的 indir）。
- `-t, --threads`：线程数（默认 8）。
- `--samples`：`sample_id` 通配符取值（空格分隔多个），把每样本规则展开成具体目标，没有 `rule all` 的模块由此可直接运行。
- `--rules`：限定参与目标展开的规则（模块本地规则名）；默认所有带通配符的每样本规则。
- `--genome`：限定 `genome` 通配符取值（多基因组模块）。
- `--until`：跑到此规则为止（上游自动构建）。
- `--target`：只构建该输出文件/规则（此模式不生成包装 Snakefile，直接运行模块 smk）。
- `--list-rules`：列出模块规则后退出。
- `--dry-run`、`--sdm`、`--conda-prefix`、`--conda-frontend`、`--singularity-args`、`--rerun-trigger`、`--snakemake-args`：含义与 `run.py` 相同。注意不加 `--sdm` 时 `--conda-prefix` 必填（脚本会直接报错提示）。
- `--test [MODULE]`：模块测试模式。dry-run 校验所有独立模块（或指定一个）：config 加载 + schema 校验、目标展开、DAG 构建。模块没有固定测试输入，缺输入导致的 DAG 停止算通过；解析错误、接线错误、配置键名错误才算失败，任一失败退出码非零。
- `--log`：日志文件路径。
- 嵌套字段覆盖：与 `run.py` 相同，支持 `--key value`、`--key=value`、`--Params.cutadapt.quality 30`；逗号分隔的值自动转列表（如 `--genome_paired_samples.GRCm39=S1,S2`）。

## 修改指南

### 约定

#### 输入约定

- 为了确保 Wildcards 正常生成，sample_id 尽量不能包含 `.`，避免被错误识别。
- 单端文件：通常识别为单个 `fq.gz` / `fastq.gz` 文件。
- 双端文件：通常识别为成对的 `*_1.fq.gz`、`*_2.fq.gz`，或 `*_R1.fq.gz`、`*_R2.fq.gz`。
- `trim_galore` 只是包装命令，实际运行时仍需要 `cutadapt`。
- 如果样本物种名包含空格，配置文件内部会统一规范化，例如 `Mus musculus` -> `Mus_musculus`。

#### 输出约定

每次运行都会在 `output/<workflow_name>/` 下生成对应结果，同时写出 `raw.json` 和 `log/` 目录。

### 一般修改流程

新增 workflow 时同步补充：

- `config/<workflow>.json` 和 `config/<workflow>.schema.json`（总输入和总约束）
- `subworkflow/<workflow>.smk`（流程主体）
- `modules` 中的 json,yaml,smk和README.md（功能主体及约束）
- `node.py` 中的分发逻辑（注册结果）

添加功能时的相关规范见 [modules/modules.md](modules/modules.md)。

## 计划

- [x] 整合所有曾经分析过的流程
- [x] 实际执行包装成 shell，兼容 HPC
- [x] 添加项目 skill 文档
- [x] 完善 meta 设计
- [x] 添加 json 值校验模块
- [x] schema 感知的 extra_args 类型矫正
- [x] 完成所有 pipeline 的双 shell 记录，即在结果文件目录始终保留最终执行 shell 脚本，在 log/cmd 目录记录所有执行过的 shell 脚本
- [x] 支持多基因组并行运行
- [x] 根据数据量，确保资源消耗平衡，不会出现耗尽主机内存或者爆满 CPU 的情况，需要将数据量和计算资源联系起来
- [x] 所有图片输出支持多种格式可选
- [x] 测试模式生成shell脚本，方便检查
- [x] 精准控制每个module的中间文件是否保留
- [x] 资源设计增加磁盘感知，防止并行任务数量过多导致磁盘IO过重带来的磁盘损坏和任务抢占时间损耗