---
name: modules编写规范
description: 撰写Snakemake模块时需要遵循此套规范
---

# 目的

统一模块的输入输出、参数命名和日志/环境配置方式，确保模块可被 subworkflow 复用。

# 适用范围

- 本文规范适用于 `workflow/Omics/modules/` 下的所有模块。
- 模块通过 subworkflow 的 `module` + `use rule` 引用，不直接读取 `run.py`。
- 模块只消费 subworkflow 传入的 `config`。

# 核心原则：最小可复用单元

## 输出决定流程走向

Snakemake 的核心机制是**反向推理**：从请求的输出文件出发，反向推导需要执行哪些规则。这是唯一正确的流程控制方式。

**三条铁律：**

1. **输出文件决定规则走向** — node.py 注册哪些输出文件 → Snakemake 反向推导需要跑哪些 rule。不被请求的输出对应的 rule 不会执行。
2. **输入是被动的** — input 函数只为已确定要执行的 rule 准备数据，不能决定 rule 是否执行。
3. **输入永远不可能决定流程走向** — 不要在 input 函数里写条件分支来"阻止" rule 执行，这是用输入控制流程，违反 Snakemake 设计原则。

**错误示例**（用输入控制流程）：
```python
# ❌ 错误：用 input 函数的返回值来阻止 rule 执行
def _get_gtf_for_heatmap(wildcards):
    if per_gene_mode:
        return []  # 想通过返回空来阻止 rule 执行
    return gtf
```

**正确示例**（用输出控制流程）：
```python
# node.py 中：per_gene 模式不注册 heatmap 输出，只注册 heatmap_gene 输出
if per_gene:
    for gene in gene_names:
        outfiles.append(f"{outdir}/heatmap/{sample}_{gene}_heatmap.png")
else:
    outfiles.append(f"{outdir}/heatmap/{sample}_genes_heatmap.png")
# Snakefile 中：input 函数只管准备数据，不做条件判断
def _get_gtf_for_heatmap(wildcards):
    return gtf  # 总是返回 GTF，流程由 node.py 输出控制
```

**判断标准：** 如果删除某个 input 函数的条件分支后，流程行为发生了变化，说明你正在用输入控制流程——这是错误的。

每个模块封装**一个工具**或**一个原子分析步骤**。规则只负责校验和调用，所有逻辑在 `bin/*.py` 中。

## 逻辑收敛到 bin/ 脚本（强制）

规则 run 块里出现下列任一情况，就是把支撑逻辑写错了地方，必须抽到 `bin/*.py`
引擎脚本、规则只留一条调用命令：

- **多阶段编排**：守卫分支（如空 BAM 占位输出）、前置数据加工（格式转换、
  索引、null 构建）、工具调用、清理，两段以上拼在同一个回执 `.sh` 里；
- **shell 控制流**：`if/then/else`、命令替换 `$(...)`、管道 `|` 出现在
  f.write 生成的脚本里（管道只允许作为两条列表构建命令之间的连接符）；
- **inline awk/sed/printf 魔法**：字段下标、转义符堆积的文本加工——这类
  逻辑在 Python 里是流式逐行 + 具名函数，可测试、可读。

标准形态：回执里只有 `python bin/<engine>.py --a x --b y` 一条命令（无收尾
echo，完成标记由 run 块的 `finally` 日志行承担）；引擎脚本自包含（规范 #0）、入口 `main()` 只编排、阶段函数单一职责、
声明型输出（含占位文件）在每条退出路径上都落盘。参照实现：
`modules/fibertools/bin/call_peaks.py` + `fibertools_analysis.smk::ft_call_peaks`。

## 模块不得引用外部脚本（强制）

模块**不得调用其他模块目录下的脚本**（`ROOT_DIR + "/modules/<B>/bin/y.py"`
这类跨模块路径出现在 cmd 里即违规）。可复用的分析能力是一个独立模块，
消费方通过 subworkflow 的 `module` + `use rule` 接线消费它的**输出文件**，
而不是 import/执行它的代码。理由：模块目录整体拷走即能运行是 modules
可迁移性的底线（同规范 #0 的脚本自包含），跨模块脚本引用在拷走后全部断裂。
上游模块只负责准备好输入文件（长表、矩阵、BED），下游模块以文件为接口。
参照实现：`fiberseq/mods` 准备 `{metric}_long.tsv` → subworkflow
`use rule sigtest_run from sigtest` 消费该表 → `fiberseq/mods` 的后处理规则
拆分显著对象；三个模块互不引用对方代码。

**模块 .smk 中禁止条件分支**（`if`/`else` 包裹 rule 定义）。模块应该定义所有可能的 rule，由 subworkflow 决定 `use rule` 哪些。条件逻辑（如是否启用 batch correction、是否跑 velocity）属于 subworkflow 层，不属于模块层。

判断标准：
- 该模块是否可以被独立复用？如果不能，说明它太大了。
- 该模块是否包含两个不同的可执行工具？如果是，拆成两个模块。
- 该模块的 conda 环境是否混入了不相关的依赖？如果是，说明职责不单一。

示例：
- `telomere` 模块是"端粒长度分析"这一个原子分析步骤,内含 telogator2 / 组装扫描 /
  读段密度 / tidk / telseq(TelSeq)多种**测量方法**(同一分析的多种实现,由 `Params.telomere.method` 选择),
  合为一个模块合理
- `hifiasm` 组装被 `centromere`（着丝粒分析）与 telomere `assembly_scan`/`tidk` 等多个下游消费，按「可复用的分析能力是一个独立模块」拆为独立的 `hifiasm` 模块，下游经 subworkflow `module` + `use rule` 消费其输出文件（布局契约 `{outdir}/{sample_id}/assembly/asm.bp.p_ctg.fa`）；`centromere` 模块 = RepeatMasker 注释 + 统计提取两步，同为一个原子分析步骤的上下游，合为一个模块合理
- 将 telomere 和 centromere 合为一个模块是**错误的**：两者工具链完全不同

# 目录布局

## A. 简单模块（3 文件 + README，最常见）

```
modules/<tool>/
  <tool>.smk
  <tool>.json
  <tool>.yaml
  README.md
```

代表：samtools、fastqc、deepvariant、hiphase、pbsv、tabix、trgt

## B. 3 文件 + README + bin 目录（自定义脚本）

```
modules/<tool>/
  <tool>.smk
  <tool>.json
  <tool>.yaml
  README.md
  bin/
    xxx.py
    xxx.py
```

代表：StringTie、arriba、spectrum、RmrRNA、track、bowtie2、scanpy

`bin/` 存放该模块需要的 Python/R 辅助脚本，通过 `ROOT_DIR + "/modules/<tool>/bin/<script>.py"` 引用。

## C. 父目录 + 子模块目录

```
modules/<tool>/
  bin/                      # 存放主模块 + 子模块所有依赖脚本
    xxx.py
    xxx.r
  <tool>.smk                # 主规则或 prepare 规则
  <tool>.yaml               # 主模块 conda 环境
  <tool>.json
  README.md
  <subtool>/
    <subtool>.smk           # 子工具规则
    [<subtool>.yaml]        # 子工具独立 conda 环境（可选；省略则共享父目录 yaml）
    <subtool>.json
    README.md
```

代表：gatk（gatk_prepare.smk + gatk_bqsr/ + gatk_germline/ + gatk_somatic/ + gatk_RNAseq/）、samtools（samtools.smk + sort/）、openms（decoydatabase/ + searchengine/ + psmfdr/ + ...）

子模块默认引用父目录的 `<tool>.yaml`（`conda: "../<tool>.yaml"`）。当子模块需要不同环境时，在自己的目录下放 `<subtool>.yaml`，文件名 stem 必须唯一（见"环境命名规范"）。

## D. 公共模块

```
modules/common/
  common.smk
```

提供所有模块共享的工具函数（`setup_logger`、`sif` 等）。详见 [Common 模块](#common-模块)。

## 导入去重（强制）

common.smk 已 `import` 的名字（`sys / os / time / shutil / tempfile /
subprocess / shlex / re / snakemake.logging.logger`）随 `include` 一并进入
模块命名空间——模块 .smk **不得重复导入**它们，也不得在 include 之前预先
导入。新写规则前先查 common.smk 的 import 区：只有它没有的包（numpy、
pandas、json、gzip …）才在模块里 import。重复导入不报错、不省时间，
纯属噪音（102 个文件 186 行存量曾因此堆积）。

# 模块 README.md（强制）

每个模块目录必须有 `README.md`（与 `<tool>.smk` 同级；C 形态的子模块目录
各自一份）。它是模块的说明书：目录整体拷走时随行，消费方（subworkflow
编写者、复用者）不读 .smk 也能完成接线与调用。

结构按**"怎么跑 → 核心口径 → 怎么读 → 怎么算"**组织,章节各司其职、互不混合:

1. **模块输入输出与参数**(怎么跑)— 输入(config 键、文件形态与格式
   要求、路径由谁拼接)、输出(路径/命名模式)、参数表(config 字段 ↔
   引擎 CLI ↔ 默认值 ↔ 说明)、直接调用引擎的示例命令。引擎内部的解析/
   预处理规则属于"怎么算",写进第 4 部分,不在本节重复;
2. **核心口径**(量怎么算出来的)— 图/表上出现的每个量,从原始输入到
   数字分几步:调用/映射/过滤/聚合的链条、公式(LaTeX 排版,见下)、
   分子分母各是什么,并给一个单观察/单记录走完全链的数值示例。图轴
   标签上的英文术语(如 "modified calls / own-strand observations")
   必须在此有口径解释——定义先于解读:读者不知道量怎么来的,"怎么读"
   就是天书。无自算量(纯工具读数透传)的模块可省本章,量定义并入
   第 3 部分开头;
3. **结果解读**(怎么读)— 输出怎么读。出图模块必须独立成「图像结构与
   元件含义」章节:整体布局(自上而下行序)、每个视觉元件(颜色/形状/
   标注)的呈现与含义、看图要点;只写"图上长什么样、表示什么",量的
   定义与计算方式以对应标题交叉引用(如「核心口径」),不在本节重复。不出图的模块(纯
   表/纯 VCF 交付)把列/字段含义并入 1.2 输出即可,不强设本章;
4. **算法原理与统计设计**(怎么算)— 引擎实现与统计口径:坐标映射、
   归属判定、阈值与优先级等内部规则,只写推导,不写任何颜色/绘图描述;
   含假设检验的模块另须满足下方「统计口径」强制项。纯工具封装模块可
   简写为工具用途并与第 3 部分合并。**算法不得脱离背景与交付物**:章首须
   说明要解决的生物学/数据问题(为什么需要这一步推断),并把每个算法步骤
   或设计选择落到它产生的具体交付物/表列/图上(可给 问题→手段→交付物 的
   对应表);不得写成与输入、输出脱节的纯公式百科;
5. **参考文献** — 方法出处:论文与 DOI、软件/文档链接与版本。

**标题不带编号(强制)**:README 的所有 Markdown 标题一律写纯标题文字,不得加
`1.`/`1.1`/`2.3`/`4.1.1` 等数字前缀(写 `## 模块输入输出与参数`、`### 输入`,
不写 `## 1. 模块输入输出与参数`、`### 1.1 输入`);章节之间的交叉引用以标题名
定位(如「核心口径」「尺寸分箱的依据与局限」),不写 `§x.y`。批准原因:数字前缀
迫使章节号随结构调整重排、引用容易失配,标题文字本身才是稳定锚点。

**算法与图像元件必须分开**(强制):"这个数值怎么算"归第 2 部分(口径)
与第 4 部分(实现),"这个色块/轨道代表什么"归第 3 部分;同一条事实只写
一处,另一处以章节标题交叉引用(如「核心口径」)。混合写法(算法章节里描述颜色、元件
表里塞公式、输入章节里塞解析规则)是本规范要消除的根因。

**参数表必须完整**(强制):以引擎 argparse/config schema 为准逐项核对,
覆盖每个 config 键与 CLI 旗标(含默认值与选择集),不得凭记忆或照抄兄弟
模块的表格——缺项是最常见的 README 失真(fiberbrowser 曾漏 `gtf` /
`zoom_center` / `zoom_center_mode` / `sample_order` 四项)。

**生物学意义段(强制)**:模块 README 须以「生物学意义:」段收束算法
原理章(或将该章标题写作「算法原理与生物学意义」),说明该模块读数
连接到什么生物过程/机制、样本间对比能观察什么;只写读数口径与文献
支撑得住的关联,不作超出口径的机制/因果结论。

**统计口径(强制,含假设检验的模块)**:每个画进图/表的检验必须写全三
件事,缺一则读者无法审计"这颗星到底主张了什么":
① 原假设的精确操作化表述——$H_0$ 是关于什么单元的什么命题(不要只写
   检验方法名;如"配对 Wilcoxon"不构成 $H_0$ 陈述);
② 检验设计的推导链——研究主张 → 数据结构(什么才是独立单元、什么算
   伪重复)→ 检验单元与方法选择(为何它而非备选)→ $H_0$ → 拒绝后
   结论的边界(买到什么、买不到什么:效应量归效应量,来源归因与外推
   单列封顶);
③ 多重性口径——同一主张被探测几次、family 如何定义、是否校正及方法
   (Holm/BH)、图上星号按原始 p 还是校正 p。
效应量与显著性永远分开报。参照实现:`modules/fiberseq/mods_relationship/README.md` 的
「算法原理与统计设计」章节(五步推导链 + Holm 族定义 + 星号语义)。

**公式排版(强制)**:README 中数学公式一律 LaTeX——独立公式 `$$…$$`
显示块、行内 `$…$`;禁止用反引号代码样式承载公式(渲染器不排版,
下标/分数线/上标全失)。数学环境内只用 ASCII 减号(`-`,勿用 Unicode
`−`)。公式里用正式数学符号($S_m$、$n_{\mathrm{obs}}$ 这类),不把表字段名
直接塞进公式(`\mathrm{sum\_pm}` 这类转义拼名可读性差);字段名与符号的
映射在口径章节一次性给出(`sum_pm` → $S_m$),正文引用表字段时保持代码
样式;与图轴标签字面镜像的记号(如 Δ5mC rate)保持与图面一致,不擅自
转写成另一套符号。

参照实现:`modules/fiberbrowser/README.md`(出图模块,五章节全形态);
核心口径计算链 + 单观察示例 + 统计推导链全形态见
`modules/fiberseq/mods_relationship/README.md`(§2/§4);
生物学意义段见 `modules/fiberseq/nucpos/README.md` §3 收束段。
存量模块在下次触碰时补齐,不要求一次性回改。

# 配置入口

模块通过 `config.get()` 读取参数。subworkflow 组装 config dict 传入模块，字段约定：

| 字段 | 用途 | 使用场景 |
|---|---|---|
| `indir` | 输入目录 | 所有模块 |
| `outdir` | 输出目录 | 所有模块 |
| `logdir` | 日志目录 | 所有模块 |
| `samples` | 样本 ID 列表 | 大多数模块 |
| `paired_samples` / `single_samples` | 双端/单端样本列表 | 比对模块 |
| `sample_groups` | 样本分组字典 | StringTie |
| `comparisons` | 对比组定义 | DESeq2 |
| `bam_dir` / `vcf_dir` | 独立 BAM/VCF 目录 | hiphase |
| `Procedure` | 工具可执行路径字典 | 所有模块 |
| `Params` | 工具参数字典 | 需要额外参数的模块 |
| `genome` | 参考文件路径字典 | 需要参考基因组的模块 |
| `ROOT_DIR` | 项目根目录，用于引用 bin/ 脚本 | 有自定义脚本的模块 |
| `env` | conda/SIF 环境映射 | 所有模块（通过 common.smk） |

## per-sample 输入的两种形态与选择（2026-11 sexcheck 定案）

> 传参形态的完整三种写法(含"仅通配符"形态一)见 `subworkflow/subworkflow.md`
> 「传参规范」:本节形态 A = 其形态二(wildcards+suffix)、形态 B = 其形态三(dict);
> 形态一(wildcards 仅通配符推导)以 subworkflow.md 为准。

模块消费 per-sample 文件（BAM/VCF/表）有两种合法形态，按**模块的复用面**选择：

**形态 A：`indir` + 布局参数（单一布局模块）** —— `indir`（上游 config 的 `outdir`）+ `bam_suffix` 等布局参数 + 样本列表，模块 input 函数自己拼 `{indir}/{sample_id}/{sample_id}{suffix}`（参照 `msi.smk::_bam`、`cnvkit.smk`、`fragment_size.smk`）。适用于模块只接一种上游布局的场景。

**形态 B：`sample_bams` 字典（跨布局公用模块）** —— config 传「样本 ID → 完整文件路径」字典（参照 `sexcheck.smk`、`hiphase` 的 `bam_dir` 键）。适用于一个模块被**布局互不相同**的多个流程复用（markdup/.dedup/.sorted/STAR 直出/polygenomes 多层）——布局差异本来就该 subworkflow 知道，字典把模块从布局知识里解耦。

**形态 B 的三条强制约束**（否则退回形态 A）：

1. **字典值必须引用上游 config 的 `outdir` 拼**（f-string 引用 `xxx_config["outdir"]`），禁止手拼裸路径副本——路径知识仍只写一次，上游改布局字典自动跟随（同 subworkflow.md 衔接规范）；
2. **DAG 依赖验证**：字典值路径必须能被 Snakemake 反推出生产者规则。dry-run 中消费规则的 reason 应出现 "Input files updated by another job: <字典指向的 BAM>"；若字典指向**未被任何规则声明为 output** 的文件（副产物/外部文件），依赖会静默缺失——这类输入不能只用字典，需另行声明 input 锚点；
3. **样本 ID 必须是纯 sample_id**：per-genome 布局把 genome 放进值的路径段（`f"{cfg['outdir']}/{g}/{s}/..."`），**禁止**把 `genome/sample` 斜杠串当字典键——键污染 wildcards 和日志目录。

节点侧配套：形态 B 同样要在 node.py 注册模块产出（outfiles 驱动 DAG）——注册缺失时模块静默不跑，与写法无关（2026-11 实录：node.py 注册被误 checkout 回退未察觉，sexcheck 消失于 DAG，排查时一度误判为字典写法破坏依赖；dry-run reason 证实字典路径的依赖追踪完好）。

判断标准：模块 config 出现 sample→路径字典时检查上述三条；违反任何一条 = 改回形态 A。

# 脚本撰写规范（任意语言）

模块 `bin/` 下的脚本、辅助工具、交付给下游的任何代码一律遵守，不限语言：

0. **脚本自包含（强制）** — `modules/` 内的脚本不得引用模块目录之外的任何代码：禁止 `sys.path.insert` 引向仓库根、禁止 `from src.common... import`、禁止跨模块 `import`（`modules/<A>/bin/x.py` 导入 `modules/<B>/bin/y.py` 同样禁止）。模块目录整体拷走即能运行，这是 modules 可迁移性的底线。需要 `src/common/util/` 里的工具（如 `setup_logger`）时，把该函数（连同其依赖）直接复制进本模块 `bin/` 下的脚本或私有 helper 文件，保持行为与格式一致即可；`.smk` 规则层不受此条约束（`include: "../common/common.smk"` 由 subworkflow 的 `ROOT_DIR` config 保证，且 Snakemake 模块机制本身支持相对 include）。参照实现：`modules/sigtest/bin/sigtest.py`（直接复制了 LogUtil 的 `setup_logger`）。存量模块中引用 `src.common` 的脚本（fiberseq、DESeq2、arriba 等）在下次触碰时收敛为本规范，不要求一次性回改。

1. **功能注释只写函数与脚本头部，用英文（强制）** — 原则：**经常变动的内容不写注释**——注释随代码演进极易过时，过时注释比没有注释更有害，会误导后来者。只保留两类变动慢的功能性注释：① 函数/方法 docstring（做什么、参数含义与单位、返回什么、何时返回空/报错）；② 脚本/模块文件顶部 docstring（整体功能）。其余一律不写：行内 `#` 解释、区块/段落分隔注释、修改缘由/背景/设计动机、"当前实现是 X"类快照描述、复述代码的无信息注释（`# 循环`）。说明性内容写进规范文档（modules.md / subworkflow.md / 模块 README.md）或函数 docstring——文档与变更同步维护，代码只表达事实，"为什么"归文档。
2. **能抽函数就抽函数** — 独立步骤、重复逻辑、超过 ~30 行的代码块提取为单一职责函数，函数名自解释（动词开头）；入口（`main` / `__main__`）只做编排：解析参数 → 按序调用阶段函数 → 收尾日志。
3. **支持类型的语言必须标注形参与返回类型** — Python 用 PEP 484 注解（`def f(x: str) -> int`，复杂结构先定义类型别名，如 `Rec = Dict[str, Any]`）；R/Rust/Go/Java/TS 等用各自类型系统。类型是文档的一部分，也让静态检查能抓出真实的不精确。
4. **优雅优先** — 命名自解释；控制流扁平（早返回/卫语句）；同一数据的读取与规范化只写一次（单一来源）；删除恒真恒假的死代码；不做多余包装（如单字符串包列表再 `[0]` 解包）；错误信息带修复指引；同一函数的返回值语义一致（不混返 bool/str/None）。
5. **能向量化不用循环** — 表格/数组运算用 pandas/numpy 向量化（布尔掩码、`groupby().agg()`、`np.where`、`.str` 访问器），不写逐行 Python 循环；纯循环只留给无法向量化的控制流。
6. **能并行不串行** — 相互独立的工作单元（多样本、多文件、分块）用多线程（I/O 密集）或多进程（CPU 密集）；注意库级锁陷阱（如 HDF5 全局锁会把多线程串行化，实测更慢，须换多进程）；并行度从 `--threads` 参数传入，合并结果后排序，保证输出确定性。琐碎工作不要为并行而并行。
7. **大文件流式读取** — VCF/GTF/BED/FASTA 等可能上 GB 的文件逐行或分块读取（生成器、`pandas.read_csv(chunksize=...)`），不整读进内存；确需全量驻留时在注释中说明内存预算。
8. **长耗时脚本必须有缓存机制** — 输入不变时复用已有产物，不重算：输入指纹（内容哈希或路径+大小+mtime、全部影响输出的参数）写入 stamp 文件，命中即跳过；缓存粒度对准最贵的步骤（外部工具调用），输入变了要能精确失效；提供强制重算开关（如 `--force-rerun`），默认使用缓存；开关暴露到流程配置 JSON 中。
9. **输出图片的脚本必须支持多格式（强制）** — 凡产出图片的脚本（matplotlib/R ggplot2 等），格式必须可调且支持多种格式**同时**输出，默认支持全部格式：`png pdf svg ps eps tif tiff jpg jpeg pgf raw rgba`（matplotlib `savefig` 全集；R 侧对应 `ggsave` 设备集）。统一形态（与既有实现 `modules/DESeq2/bin/te_subfamily_bar.py`、`src/download/LogUtil.py` 的 `PlotFormat` 一致）：
    - 函数签名 `image_formats: Optional[List[PlotFormat]] = None`，`None` 时默认 `["png"]`；保存循环 `for fmt in image_formats: fig.savefig(f"{out_prefix}.{fmt}", ...)`，输出文件 = 前缀 + `.{fmt}`；
    - CLI 用 `--format FMT`（`action="append"`，可重复传）暴露，如 `--format png --format pdf`；
    - 流程配置 JSON 的参数段（如 `Params.<module>.formats`）为 list 类型，经 rule 的 params 逐个展开成 `--format`；规则 `output:` 用 expand 逐一声明每种格式的输出文件（格式列表来自配置，parse 期展开）；
    - dpi 只对位图格式（png/jpg/tif 等）生效，矢量格式忽略之，无需按格式特判；
    - 不合法格式直接报错退出并列出合法值（快速失败），不要静默跳过。
    参照实现：`modules/DESeq2/bin/te_subfamily_bar.py`（CLI + 函数双层）；`src/eccDNA/plot_rna_dna_ratio.py`。存量出图脚本在下次触碰时收敛，不要求一次性回改。

    **rule 层如何声明多格式 output**（真实样例摘自 `modules/regionplot/regionplot.smk`，三段缺一不可）：

    ```python
    # ① parse 期读入(output 指令无法调用函数,格式列表必须是模块级变量;
    #    str 收成单元素 list。格式合法性由 schema 声明,模块不再断言)
    _formats = p.get("formats", ["png", "svg"])

    rule regionplot:
        output:
            # ② 按格式展开，每种格式一个输出文件
            plots = [outdir + "/{panel}/{panel}." + fmt for fmt in _formats],
        params:
            # ③ 转发给 run 块，展开成脚本 CLI 参数
            formats = _formats,
        run:
            cmd = ["python", params.script, ..., "--formats", *params.formats]

    # 收尾规则用 expand 聚合全部格式（node.py 侧 outfiles 注册同形）
    rule regionplot_result:
        input:
            plots = expand(outdir + "/{panel}/{panel}.{fmt}",
                           panel=_panels, fmt=_formats),
    ```

    配置 JSON 侧：参数段带 `"formats": ["png", "svg"]` 默认值，schema 声明
    `"type": "list"`。嵌套参数段（各段独立出图）每段一个 `formats` key
    （参照 `modules/decoil/decoil.smk` 的 `structure`/`plot`/`compare`）。
    subworkflow 接线与 node.py 注册侧的规范见 `subworkflow/subworkflow.md`
    的「绘图模块的 formats 参数」。

10. **坐标排序大文件随产随建索引（强制）** — 规则/脚本产出按坐标排序的大文件（BED/BED12、VCF、GFF 等，bgzip 压缩）时，必须同时产出对应索引（tabix `.tbi`/`.csi`、BAM `.bai` 等）并**声明为规则输出**（建索引命令写进回执脚本，随产物一起被 DAG 跟踪；索引与数据同目录、同命名 `<file>.tbi`）。消费方一律**按区域跳读**（pysam/tabix fetch），不得全文件流式扫描——本条优先于第 7 条：流式只是无索引、无缓存时的兜底路径。参照实现：产出侧 `modules/fibertools/fibertools_analysis.smk` 的 `ft_extract`/`ft_extract_hap`（`.tbi` 声明 + 回执 `tabix -f -p bed`）；消费侧 `modules/fibercluster/bin/fiber_cluster.py` 的三级访问顺序（索引跳读 → 区域缓存 → 流式兜底）。

> 向量化与流式的取舍:向量化要求数据在内存——中小表格直接向量化;超大文件先流式过滤/聚合出小结果集,再对结果向量化。两者冲突时以"不整读大文件"优先。

## 函数化与功能化(强制)

引擎脚本的两条结构红线,`bin/*.py` 与 `src/` 分析脚本一律遵守。
判断标准:重构只动结构不动行为,产物逐字节不变。

### 函数化(结构拆分)

1. **`main()` 只做编排**:解析参数 → 按序调用阶段函数 → 写出产物 →
   收尾日志,硬上限 ~30 行。`main` 里出现业务控制流(数据加工分支、
   绘图细节、逐行循环)即违规,往下拆。
2. **阶段函数单一职责**:读取、变换、计算、写出、绘图各归各,动词开头
   自解释(`load_counts` / `prepare_species` / `write_group_tables` /
   `draw_heatmap` / `save_figure`)。出图脚本按「布局 → 各面板绘制 →
   注记 → 保存」分函数;绘图函数只消费算好的表,不倒推数据加工。
3. **辅助函数放模块顶层**。只有捕获局部状态的纯闭包(如注记避让的
   hit-test)允许内嵌在单一职责函数内;内嵌一整个业务流程(面板绘制
   全流程写在 `main` 里)是"换了个地方的 main",照样拆。
4. 同一数据的读取与规范化只写一次(单一来源);重复 ≥2 次的逻辑抽
   函数(同第 2 条);支持类型标注(同第 3 条)。
5. 超长函数拆分时先锁行为:重构前后同一命令的全部产物逐字节对比
   (`cmp`),再谈结构。变的是结构不是语义。

### 功能化(参数化)

1. **禁止数据集身份硬编码(强制)**:样本名、分组名、样本布局/顺序表、
   剔除名单等随数据集变化的值一律经 CLI/config 传入,代码里出现
   `EXCLUDE = {"TLSC2", ...}`、`SPECIES_LAYOUT = {...样本名单...}` 这类
   "本批数据的知识"即违规——换数据集要么跑不起来,要么悄悄丢样本/改
   列序(论文图表悄悄变形,比报错更糟)。
2. **分析口径的值不设内置默认**:剔除样本、模块/分组顺序、阈值、排序
   检查这类影响结果数字的值,必须显式传入,或按显式数据结构推导
   (GMT 行序、TSV 行序、raw.json 键序——数据自己携带顺序,不查表)。
   被删除的旧默认值以**参考命令**形式写进脚本 docstring 与模块
   README(如复刻旧图需 `-e TLSC2`),可复现路径不断。
3. **呈现类的值可带通用默认**:配色、显示名等只影响外观的值允许内置
   默认,但必须 ① 未知值有回退(调色板余色、显示名回落标签本身),
   ② 提供覆盖旗标(如 `--group-colors` JSON)。
4. 内置常量的判断标准:**换一个课题组的数据集,这个默认值还对吗?**
   不对就必须走参数。物种→文件名、assembly→学名这类"通用知识"映射
   可以留,但必须有 `get(tag, tag)` 式回退,且未知 tag 报错要带修复
   指引(指出该传哪个旗标),不抛裸 KeyError。
5. **多值 CLI 兼容两种传法**:`nargs` 多值与逗号拼接在解析处归一化
   (模块回执两种形态都出现过,见 ReplicationStress 引擎的
   `flatten_tags`);dict/嵌套结构经 `json.dumps` 直传,同「引擎 CLI 吃
   config 原生形态」。

参照实现:`modules/ReplicationStress/bin/replication_stress_figure.py`
(main() 纯编排,~30 行;EXCLUDE / SPECIES_LAYOUT / ORDERINGS 三个
数据集身份表全部参数化)。

## 输出声明:禁用 `directory()`,用标记文件或文件清单(强制)

规则的 `output:` 不要写 `directory()`。Snakemake 在每次 job 执行前会**强制
删除** directory() 输出的整个目录(`IOFile.remove` 对 `is_directory` 走
`remove_non_empty_dir=True`,非空目录保护对它无效),脚本级缓存、手工管理
的中间产物会被连锅端;且 directory() 只跟踪"目录存在",内容变化不触发重跑。
正确做法:

1. **标记文件**(推荐):产物目录不声明为输出,规则成功后 touch 一个标记
   (如 `outdir/{comparison}/mei/mei.done`)作为 DAG 跟踪的输出;
2. 或声明**具体文件清单**:真正要交付的那几个文件逐个列出。

长耗时脚本带缓存时尤其依赖此条——缓存放在 directory() 输出里,每次重跑
都会被清空,永远命不中。

## 高扇出产物必须按父单元批处理(强制)

一个规则的输出基数随「父单元 × 子项」(如 单元×基因集、样本×位点、对比×集合)
相乘增长，且总量可能达到 $10^5$–$10^6$ 时，**禁止把每个子项文件逐个声明为
rule output/wildcard job**。每个文件一个 job 会让 Snakemake 每次解析都实例化
同量级 job、逐个 stat 输出并膨胀 `.snakemake` 元数据(实例：pseudobulk_ora_gsea
set_focus 1.2M 文件/11 万目录/18GB metadata，单次解析 >1 小时)。

正确形态：**父单元级批处理 + 标记文件**

1. rule 的 wildcards 只保留父单元(如 `{counter}/{mode}/{tissue}/{contrast}/{cell_type}`)；
2. 引擎脚本一次加载父单元共享输入(表/GMT/阈值)，循环该单元全部子项，产物
   仍按原目录布局落盘(交付物路径不变)；按子项做 mtime 缓存(产物齐备且不早于
   输入则跳过)，`params` 暴露 `force_rerun` 开关并同步模块/流程 JSON+schema+README；
3. 规则 `output:` 只声明一个哨兵标记(如 `<unit>/set_focus.done`)，由引擎在全部
   子项成功后写入；`targets` 函数按名册/清单返回哨兵列表；
4. 下游消费者若需要子项文件，输入声明**该单元哨兵**保证依赖顺序，子项路径经
   派生/清单交给引擎解析(不要再把每个子项路径列为 input，否则 DAG 仍在逐文件
   建节点，且缺文件时建图期即失败)。

判断标准：输出数 = 父单元×子项且子项数可达万级 → 必须批处理。
实例补充：pseudobulk_ora_gsea 的 set_locus（151 个 单元×stem 批作业替代 23,252 行逐集合作业）与
set_locus_overview（6 个 comparison 批作业替代 4,756 个集合作业）按同一模式改造；
批作业引擎按子项 mtime 缓存，且共用大表（chains.tsv/gsea.csv）须一次性加载或按
(path, mtime) 缓存索引，不能在每个 wildcard 输入函数/每个子项里重扫。

# temp 中间产物规范(强制)

## temp 原则

只给"本次跑完后大概率不会再用到"的中间文件标 `temp()`。交付物、QC 证据
(如 Markdup-metrics、trimming/bowtie2 报告)、报告、index、clean fastq 等
**非中间文件永不包裹**——它们是各模块确定的常量,不属于字段范围。一个模块
的中间文件清单是穷尽的:要么全部受字段控制,要么该模块无中间文件、不设字段。

## keep_intermediates 字段

- 用户配置:`Params.<模块实例段>.keep_intermediates`(bool)。模块被多次使用
  时(如 star 的 STAR_TEtranscripts / STAR_featureCounts / STAR_fusion /
  STAR_SNP),每个实例段各一个字段,互不影响。
- 语义:`true` = 全部中间文件常驻;`false` = 全部中间文件用完即删。
- **缺省 = true(兜底保留)**:保留中间文件不影响任何交付产物;未传字段的
  流程一律按 true 处理,永不误删。
- 无中间产物的模块(qc_summary、sexcheck、report 等)不设该字段。

## 用法

    # modules/common/common.smk 提供 maybe_temp;模块 output 中:
    bam = maybe_temp(outdir + "/{genome}/{sample_id}/{sample_id}.bam", "<mod>")

`maybe_temp(path, mod_key)` 读 `Params.<mod_key>.keep_intermediates`(缺省
True),显式 false 时返回 `temp(path)`,否则原样返回。子流程负责把用户实例段
的取值翻译到模块 config dict 的 `Params.<mod>.keep_intermediates`(整体透传
的实例段自动直达,无需翻译)。

## 已确认的前置事实

- 同一 output 块内 temp 与非 temp 混用合法(temp 文件在全部消费 job 完成后
  自动删除,非 temp 常驻)。
- temp 只作用于声明的 output;工具旁路输出(如 STAR 的 Log.out /
  Chimeric.out.*)不受管理,需清理要显式声明或另跑清理。
- temp 文件在后续 `--forcerun` 单步重跑时会级联重算上游——接受的代价。

# 命名约定

- 规则名描述动作：`*_index` / `*_align` / `*_run` / `*_phase`
- **规则名不得带流程名前缀（强制）**：模块规则名就是 `<模块>_<动作>`
  （`censat_run`、`mods_split`、`repeatmasker_run`），禁止 `fiberseq_censat_run`
  这类把流程名烧进规则名的写法。流程级命名空间由 subworkflow 的
  `use rule ... as <流程名>_<原始规则名>` 别名承担（见
  `subworkflow/subworkflow.md` 命名约定）。原因：run.py 的 `--forcerun` /
  `--forcerun-downstream` 接收模块的直接规则名、自动补 `<流程名>_` 前缀
  定位工作流内规则；规则名自带流程前缀会叠加成 `Fiberseq_fiberseq_*`，
  用户就无法按模块规则名重跑产物。派生命名同规则：resources 键
  （`resources.<rule_name>`）、`Params.<模块>.<规则名>` 子段、日志/回执
  文件名里的规则名段，一律跟随规则名，同样不带流程前缀。
- 输出目录按模块名组织：`{outdir}/<module>/{sample_id}/...`
- 收尾规则：`<tool>_result`，仅声明 `input:` 作为依赖聚合点（无 `shell`/`run`），不加 `threads:`/`resources:`（纯聚合无实际工作）
- 报告规则：`<tool>_report`，聚合所有样本输出生成跨样本报告

# 日志规范

规则日志（`log:` 指令）按**规则粒度**分两种路径，模块从 config 读取 `logdir`：

- **单样本规则**（一次处理一个样本，log 路径含 `{sample_id}` 通配符）：

```python
log:
    logdir + "/{sample_id}/{规则名}.log"
```

- **多样本规则**（一次任务处理多个样本 / 组级聚合，log 路径无 `{sample_id}`）：

```python
log:
    logdir + "/{module名}/{规则名}.log"
```

subworkflow 会把 `logdir` 指到对应分段目录：单样本模块收到 `{总logdir}/sample`，
多样本模块收到 `{总logdir}/group`（分流规则见 `subworkflow/subworkflow.md` 的日志规范）。

## 同时包含单样本与多样本规则的模块

必须读取**两个变量**，subworkflow 会同时传入：

```python
logdir = config.get("logdir", "log")
logdir_combine = config.get("logdir_combine", logdir)
```

- 单样本规则用 `logdir + "/{sample_id}/{规则名}.log"`
- 多样本规则一律用 `logdir_combine + "/{module名}/{规则名}.log"`

参考实现：`modules/trgt/trgt.smk`（纯单样本）、`modules/fragment_size/fragment_size.smk`
（混合模块：`samtools_stats` 单样本、`getFragmentSize`/`plotFragmentSize` 走 `logdir_combine`）。

# 规则编写风格：`run:` 块 + shell 脚本生成

所有规则统一使用 `run:` 块，不允许使用纯 `shell:` 块。命令通过列表构建，写入 `.sh` 脚本后执行。

## 标准模板

```python
rule <tool>_<action>:
    input:
        ...
    output:
        ...
    log:
        logdir + "/{sample_id}/<tool>_<action>.log"
    threads: rule_res("<tool>_<action>").get("threads", N)
    benchmark: logdir + "/{sample_id}/<tool>_<action>.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "<tool>_<action>", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", N),
    conda:
        "<tool>.yaml"
    container:
        sif("<tool>.yaml")
    params:
        <tool> = config.get("Procedure", {}).get("<tool>") or "<tool>",
        ...
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("<tool>_<action>", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start <tool> <action> for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.xxx))
            os.makedirs(sample_outdir, exist_ok=True)
            # 带时间戳的备份(log/cmd 历史);outdir 只放无时间戳的当前命令(见"命令回执双写")
            script = receipt_script(f"<tool>_<action>_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"<tool>_<action>_{wildcards.sample_id}.sh")
            cmd = [
                params.<tool>, "<action>",
                ...
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if not SCRIPT_ONLY:  # 测试模式只落盘回执脚本,不执行
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during <tool> <action> for sample {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during <tool> <action> for sample {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            # 结束标记:与 Start 行同格式时间戳 + 执行耗时,成功失败都落一行
            elapsed = time.time() - start_ts
            rule_logger.info(f"<tool> <action> for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
```

每个module snakefile必须含有一个面板规则记录module主要输出，便于node.py确定输出文件，格式如下：

```python
rule <module>_result:
    input: ...
```
## 命令回执双写（强制）

每条规则生成的 `.sh` 回执**必须同时写到两个位置**：

| 位置 | 文件名 | 行为 |
|---|---|---|
| 输出目录（`sample_outdir`） | `<rule>_<sample>.sh`（**无时间戳**） | 每次运行覆盖，始终对应当前命令，与结果同在，可直接复制重跑 |
| `<OUTDIR_ROOT>/log/cmd/`(**扁平,无子目录**) | `<rule>_<sample>_<时间戳>.sh` | 备份池:按运行累积,`receipt_script()` 原子占位保证唯一(撞名自动加 `_1` 后缀);基名超 240 字节由 `receipt_basename()` 截断加 sha1 尾(NAME_MAX 防护),输出树内副本同名 |

`OUTDIR_ROOT`（大写常量，common.smk 提供）= 流程总输出目录，由 subworkflow
统一传入（`"OUTDIR_ROOT": outdir`），缺省回退 `ROOT_DIR`。配套常量
`RECEIPT_DIR = <OUTDIR_ROOT>/log/cmd`，common.smk 已 `makedirs`，规则经
`receipt_script()` 拼文件路径（内部 `os.path.join(RECEIPT_DIR, name)` +
O_EXCL 原子占位）：

```python
# ✅ 正确
script = receipt_script(f"<rule>_{wildcards.sample_id}_{current_time}.sh")
plain_script = os.path.join(sample_outdir, f"<rule>_{wildcards.sample_id}.sh")
...
shutil.copyfile(script, plain_script)
shell(f"bash {plain_script} >> {log_path} 2>&1")

# ❌ 错误
script = os.path.join(RECEIPT_DIR, f"...")                          # 禁直拼:同秒并行 job 同名互撞,截断后 copyfile 会拷出空回执
script = os.path.join(logdir, "cmd", str(wildcards.sample_id), f"…")  # 挂在模块 logdir 下,不收敛
script = receipt_script(f"{wildcards.sample_id}/xxx.sh")             # 备份池是扁平的,禁子目录
os.makedirs(os.path.join(logdir, "cmd", ...))                        # 目录已由 common 保证
```

`receipt_script()` 防撞语义：备份基名只带 规则+样本+秒级时间戳，不同 counter /
上游路径的并行 job 会共用同一基名，直接 `open("w")` 会截断同名文件，且
`shutil.copyfile(script, plain_script)` 可能把截断中的空内容拷成树内正式回执。
`receipt_script()` 以 `O_CREAT|O_EXCL` 原子创建空文件占位，撞名时基名追加
`_1`/`_2` 后缀，每个 job 独占唯一备份；无碰撞时文件名不变。注意：它**预占**
文件名，调用后必须紧跟无条件写入；若某分支跳过命令执行，把 `receipt_script()`
调用移进实际写入的分支，否则备份池会留下空壳回执。

写文件顺序：先写时间戳备份版（`script`），`shutil.copyfile` 复制为无时间戳
版（`plain_script`），然后 `shell()` 执行 `plain_script`。注意 plain 文件名若
含通配符插值（`{wildcards.sample_id}`）必须是 f-string。

## 测试模式：输出 shell 脚本但不执行

`run.py --test shell -w <Workflow|all>`（`--test dag` 则只构建 DAG）给 snakemake
注入环境变量 `OMICS_SCRIPT_ONLY=1`，common.smk 据此置 `SCRIPT_ONLY` 常量
（模块级同语义：`run_module.py --test shell -m <模块>`）。shell 模式下每条
规则照常走完整个 run 块——命令列表构建、时间戳回执与 plain 回执双写落盘、
日志与登记照旧——只在最后一行跳过执行：

```python
shutil.copyfile(script, plain_script)
if SCRIPT_ONLY:  # 测试模式只落盘回执脚本,不执行;touch 占位保 DAG 走完(事后清理)
    script_only_touch(output)
else:
    shell(f"bash {plain_script} >> {log_path} 2>&1")
```

`script_only_touch(output)`（common.smk）为产物写占位文件——不占位的话每个
job 都以 MissingOutputException"失败"、下游被跳过，回执只能覆盖 DAG 根规则
（实测 4/55）。约束：**只创建缺失的产物**（绝不 touch 已存在的真实产物，
不污染其 mtime），占位登记进 `log/cmd/.script_only_placeholders` 清单，
run.py 在 snakemake 结束后统一删除，真实输出目录**零残留**。输入侧同理：
测试模式自动为 meta 引用的输入创建占位空文件（`run.py touch_test_inputs`，
meta 记载的路径是唯一依据），同属运行时产物、不进 git。多命令
回执（一个 `.sh` 内多条命令）只在唯一的 `shell()` 处判断一次，不要拆。配合
`--forceall` 可全量重跑、让每条规则重新生成回执（不带 `--forceall` 时已
up-to-date 的规则不会重生成）。

**用途**：回执脚本里是完整的命令与参数字面量。跨版本（或参数读取重构前后）
用 `--forceall` 各生成一套全量回执，diff 两套 `.sh` 即可逐条对照参数传递语义
是否变化——配置读取重构后回执逐字节不变，即证明传参语义未变。

## 输出目录卫生（强制）

- **中间大文件不留输出目录**：规则不得在自己的 outdir 里复制/重排上游大文件（BAM/大 BED）。需要排序/索引版上游文件时，让上游规则产它或直接引用上游路径
- **未压缩大 BED 一律 bgzip**：BED 超过 1G 的产出用 bgzip+tabix（容器选含 htslib 的环境），下游用流式读取（`open_maybe_gzip`）
- **`.tmp` 中间物用前清理**：`path.unlink(missing_ok=True)`，失败中断的残留下次运行前清掉
- **转换成功即删中间物**：如 bedGraph→bigWig 成功后删除 bedGraph

## 要点

1. **`open(log_path, "a").close()`** — 追加模式保留历史日志（重跑/重试不清掉上一轮，失败现场不被下一次运行抹掉）；本次运行边界由 Start/finished 标记行界定
2. **`setup_logger`** — 从 common.smk 导入，统一日志格式
3. **`rule_logger.info(...)`** — 开始/结束标记，便于定位问题
4. **`current_time` 时间戳** — 脚本名加时间戳避免并发写冲突
5. **`cmd` 列表构建** — 参数逐项添加，条件参数用 `if` 追加
6. **`" ".join(cmd)` vs `" ".join(shlex.quote(str(x)) for x in cmd)`** — 不用 `shlex.join()`（需 Python 3.8+，scTE/mimseq 等模块 conda env Python < 3.8 不兼容）
   - **`" ".join(cmd)`** — 参数不含空格/特殊字符时使用（工具路径、flag、数字、标准路径）
   - **`" ".join(shlex.quote(str(x)) for x in cmd)`** — 参数可能含空格或特殊字符时使用（用户输入、含空格路径、动态文件名），兼容 Python 3.3+
7. **`#!/bin/bash` + `set -euo pipefail`** — 脚本内任何命令失败立即退出，非零状态回传给 `shell()`
8. **`finally` 完成标记** — `start_ts = time.time()` 在 `try` 前取，`finally` 打印与 `Start ... at {current_time}` 同格式的结束时间并计算执行耗时（`elapsed {n}s`），成功失败都落一行；回执 `.sh` 内不再写 `echo "... completed successfully"`（完成标记由 finally 的日志行承担）
9. **`shell(f"bash {script} >> {log_path} 2>&1")`** — 直接路径为一般方法，不加 `shlex.quote` 包装；当 `plain_script`/`log_path` 插值含数据派生段（样本/对比/基因集名等，可能含空格或特殊字符）时，两路径用 `shlex.quote` 包装防 shell 拆行（2026-12-14 定）
10. **`rule_logger.error(...)` + `raise RuntimeError(...)`** — 错误落日志后抛带 log 文件指引的 RuntimeError（与标准模板一致）；不裸 `raise e`（丢失 log 指引）
11. **`import shutil`** — 模块头部需要（回执双写的 `shutil.copyfile`）

## 线程限流环境变量

Snakemake 的 `threads:` 只约束**调度器记账**，不会约束进程内数值库的线程数：
numpy/BLAS、numba 等默认开满全部物理核。实测一个声明 4 线程的 scanpy_auto
进程开出 645 个 OS 线程，多个 job 并行时互相抢占、白白增加切换开销。因此
生成的 shell 脚本必须在命令**之前**导出以下变量，把线程预算传给数值库：

| 变量 | 约束对象 |
|---|---|
| `OMP_NUM_THREADS` | OpenMP 并行（C/C++ 数值库、scipy 部分例程） |
| `OPENBLAS_NUM_THREADS` | OpenBLAS（numpy 矩阵乘法、线性代数） |
| `MKL_NUM_THREADS` | Intel MKL（numpy 链接 MKL 后端时生效） |
| `NUMBA_NUM_THREADS` | numba JIT（scanpy/pynndescent 的 kNN、UMAP） |
| `VECLIB_MAXIMUM_THREADS` | macOS Accelerate/vecLib（Linux 导出无害，保跨平台一致） |

写法（`set -euo pipefail` 之后、命令之前）：

```python
with open(script, "w") as f:
    f.write("#!/bin/bash\nset -euo pipefail\n")
    f.write(f"export OMP_NUM_THREADS={threads}\n")
    f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
    f.write(f"export MKL_NUM_THREADS={threads}\n")
    f.write(f"export NUMBA_NUM_THREADS={threads}\n")
    f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
    f.write(" ".join(cmd) + "\n")
```

要点：

1. **值取 run 块的 `threads` 变量，禁止写死。** 链路：workflow config JSON 的
   `resources.<rule>.threads` → `rule_res()` → 规则 `threads:` → run 块的
   `threads` 变量。JSON 是资源数量的唯一入口，改线程数只改 config；且
   `threads` 拿到的是调度器**实际分配**的值（声明超出可用核时被自动缩放），
   限流跟着调度走，两头永远一致。
2. 带 `--threads`/`--localcores` 类参数的 CLI 工具（cellranger、STAR 等）应
   把 `threads` 传给工具自身参数；环境变量是给**不接受线程参数的数值库**
   （BLAS/numba）兜底的，两者可以并存。
3. 线程数取值参考真实并行度：numba kNN/harmony 类负载（scanpy_auto、
   scanpy_advanced）12~16 之后收益趋平，申报更多只增加调度压力。

## 带条件参数

```python
cmd = [params.tool, "--required-flag", input.file]
if params.optional_param:
    cmd += ["--optional", params.optional_param]
```

注意：nargs+ 式参数必须逐项拆分，不能 `["-f", "heatmap volcano pca"]`，而要 `"-f", "heatmap", "volcano", "pca"`。

## 多命令序列

```python
with open(script, "w") as f:
    f.write("#!/bin/bash\nset -euo pipefail\n")
    f.write(" ".join(cmd1) + "\n")
    f.write(" ".join(cmd2) + "\n")
```

## Python 数据处理 + shell 命令混合

当需要先用 Python 准备文件再调用外部工具时，Python 逻辑直接写在 `run:` 块中：

```python
run:
    log_path = str(log)
    # Python 准备
    with open(map_file, "w") as f:
        for k, v in mapping.items():
            f.write(f"{k}\t{v}\n")
    # shell 执行
    with open(script, "w") as f:
        f.write("#!/bin/bash\nset -euo pipefail\n")
        f.write(" ".join(cmd) + "\n")
    shell(f"bash {script} >> {log_path} 2>&1")
```

## 为什么不使用纯 `shell:` 块

- 无法记录结构化日志（时间戳、样本名、开始/结束）
- 无法在失败时追加错误信息到日志
- 无法动态构建参数列表

# 动态输入函数模式

比对类模块需要根据样本类型选择不同输入文件：

```python
def get_alignment_input(wildcards):
    """Dynamically determine paired-end or single-end input."""
    paired_r1 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_1.fq.gz"
    paired_r2 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_2.fq.gz"
    single = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}.single.fq.gz"

    if wildcards.sample_id in paired_samples:
        return [paired_r1, paired_r2]
    elif wildcards.sample_id in single_samples:
        return [single]
    else:
        raise ValueError(f"Sample {wildcards.sample_id} not in paired_samples or single_samples")
```

代表：fastqc、star、bowtie2、hisat2

索引回退模式（优先用配置中的已有索引，否则用模块生成的）：

```python
def get_hisat2_index(wildcards):
    config_prefix = config.get('genome', {}).get('index_prefix')
    if config_prefix:
        first_file = f"{config_prefix}.1.ht2"
        if os.path.exists(first_file):
            return [f"{config_prefix}.{idx}.ht2" for idx in [1,2,3,4,5,6,7,8]]
    return [outdir + f"/index/genome.{idx}.ht2" for idx in [1,2,3,4,5,6,7,8]]
```

代表：bowtie2、hisat2、star

# 输入文件校验与 run 块规范（强制）

## 消费的文件必须声明为 input

规则消费的一切文件（参考序列、GTF、索引、TE 数据库、上游输出）都必须出现在 `input:` 中。Snakemake 在 **DAG 构建期**校验 input 存在性：缺文件在任何 job 启动前抛 `MissingInputException`。藏在 `params:` 或 run 块里的路径则要到**执行期**才报错——dry-run 假通过，job 跑到一半死于缺文件这类非代码原因。

❌ 错误（文件不进 input，执行期才炸）：
```python
params:
    gtf = config.get("genome", {}).get("gtf"),
run:
    if params.gtf:
        cmd += ["--gtf", params.gtf]   # 路径写错/文件缺失，job 跑到一半才发现
```

✅ 正确（一个输入函数声明全部文件，rule 里 `unpack` 展开）：
```python
def sv_mei_inputs(wildcards):
    """声明全部输入文件；缺文件在建图期即失败。"""
    files = {
        "merged_vcf": outdir + f"/{wildcards.comparison}/{wildcards.comparison}_merged.vcf",
        "classifier": classifier,
    }
    for name, key in (("fasta", "fasta"), ("gtf", "gtf")):
        if genome.get(key):
            files[name] = genome[key]   # 可选文件：配置了才进 input
    return files

rule sv_mei:
    input:
        unpack(sv_mei_inputs),
```

## 可选文件的两种合规写法

1. **推荐**：配置了才加入输入函数返回的 dict，run 里 `getattr(input, "gtf", "")` 安全取值；
2. `[x] if x else []` 列表形式，run 里 `if input.x:` 门控。

必填文件永远返回裸字符串；把单个字符串包成单元素列表再 `[0]` 解包是噪音，禁止。静态参考文件（genome fasta/GTF/数据库）也不例外——"它一直都在"不是免检理由。

## 模块全局区:只做串联与派生名,不做校验、不做逻辑(强制)

run 块只允许引用 `input / params / wildcards / output / log`;配置值经
`params` 传入。模块级全局区(标准 config 头之后)只允许三类内容:

1. **config 一等字段**:`indir/outdir/logdir/samples/ROOT_DIR` 等直读赋值;
2. **指令派生名**:`output:`/`log:`/`threads:` 等 parse 期指令无法调用函数,
   其所需的派生值(输出文件名、轴开关、expand 列表)定义为全局,变量名 = config
   原名(禁止 `_axis` 式缩写别名——JSON 里叫什么,代码里就叫什么);
3. **input 函数**:声明/串联输入文件(建图期存在性校验由此触发)。

**input 串联 helper 的归属**:只被 input 函数调用的纯串联/派生函数(路径解析、
别名映射、面板清单拼装等),能内联进 input 函数的优先内联;仅当被**多条规则的
input 共用**时才允许定义为全局 helper。单一规则专用的 helper 必须写在该规则
input 函数的正上方,不得集中堆放。

**配置形状校验不属于模块**:配置正确性由 schema(run.py 加载期)与 node.py
(生成方)保证,模块对配置只取值不审判;模块校验的对象只有**输入文件**
(input 指令 + `_require`)。在模块里写配置形状断言是重复防御,删除。
分支逻辑归 run 块/引擎脚本,全局区不写 `if/else` 逻辑(指令里的
`x if cond else y` 三元式不算逻辑)。

活样例(`modules/fiberseq/mods/mods.smk` 全局区全文):

```python
include: "../../common/common.smk"
import json  # noqa: E402  (common.smk 未导入而本模块需要的包)

indir  = config.get("indir", "common/4_elements")
outdir = config.get("outdir", "fiberseq_analysis/mods")
logdir = config.get("logdir", "log")
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR", ".")

# 指令串联所需的派生名(变量名 = config 原名)
region_axis = config.get("Params", {}).get("fiberseq_mods", {}).get("region_axis") or {}
mod_type = config.get("Params", {}).get("fiberseq_mods", {}).get("mod_type", "m6a")
te_axis = region_axis.get("default", "fire_peaks") == "te"
sigtest_contrasts = [str(c) for c in (config.get("contrasts") or [])]

def _mods_longtable_inputs(wildcards):   # input 函数:串联输入文件
    ...

rule mods_longtable:
    output:
        longtable = (outdir + f"/te_{mod_type}_long.tsv" if te_axis
                     else outdir + f"/{region_axis['options']['fire_peaks'].get('metric', f'{mod_type}_per_fiber')}_long.tsv"),
    params:
        # <- Params.fiberseq_mods.region_axis.options.te.min_fibers
        min_fibers = int(region_axis["options"]["te"].get("min_fibers", 3)),
        group_samples = config.get("Params", {}).get("fiberseq_mods", {}).get("group_samples", {}),
    run:
        # run 只碰 params;config dict 经 json.dumps 直达引擎 CLI
        cmd += ["--group-samples", json.dumps(params.group_samples)]
```

判断标准:全局区出现**函数**(input 函数与其共用串联 helper 除外)、**缩写别名**、**配置断言**、
**被 run 块引用的配置全局**之一即违规。**配置读取表达式一律写完整嵌套路径**
(`config.get("Params", {}).get("<mod>", {}).get("<key>", ...)` 从根写全),
禁止先取子树存中间别名(`rs = config.get("Params", {}).get("rs", {})` 再
`rs.get(...)`)——别名把参数链条掐断,读点上看不出字段的真实归属路径;
派生名本身允许(`basename = config.get(...).get("basename") or 默认`),参照
活样例的 `mod_type`。input 函数体内同理。

## 引擎 CLI 吃 config 原生形态,禁止中间格式

自有引擎(bin/*.py)的 CLI 参数直接消费 config 的数据形态(经
`json.dumps` 序列化),不发明 `gA:s1+s2,gB:s3` 这类自定义字符串格式——
那会迫使模块层写序列化函数、引擎层写反解析函数,数据 dict→str→dict
走一圈变形记,两头都要维护。config 是 dict 就传 JSON dict;列表、嵌套
对象同理。引擎收到即 `json.loads`,形态与 config 完全一致。
活样例:`te_modification.py --group-samples '{"youth":["s1"],...}'`
(与 `Params.fiberseq_mods.group_samples` 同形);反例(已清除):
`_group_samples_spec()` 拼 `g:s1+s2` 串 + 引擎 `split(",")/split("+")` 解剖。

## 配置错误的归属:schema 与 node.py,不是模块

模块对配置只取值不审判(见上节)。配置形状/取值错误由两层拦截:
**schema**(`config/<Workflow>.schema.json`,run.py 加载期校验,判别式对象
要声明嵌套的 default enum + options 子键)与 **node.py**(生成派生键的
一方,生成前检查上游键存在)。物种、基因组等科学参数禁止静默猜测
(never guess a species)——这条约束 node.py 与 schema 同样适用。
模块内 input 函数可对任何错误主动 `raise`(缺输入、索引缺行、内容不符等),
报错尽量带修复指引(2026-12-14 放开,不再限定为输入文件缺失)。

## bin/*.py 入口配套

入口脚本 `main()` 只做编排（解析参数 → 各阶段函数按序调用），阶段逻辑拆单一职责函数；外部工具调用校验返回码与产物存在性，失败信息带修复指引。

# 资源分配机制（rule_res + 校准闭环，强制）

资源数量的唯一入口是 workflow config JSON 的 `resources` 段；模块代码只留
回退值，改线程/内存只改 config。四层接线缺一即静默失效：

1. `modules/common/common.smk`：`rule_res(name, input_size=None, attempt=1)`
   （唯一定义，模块不自建同类函数）；
2. `config/<Workflow>.json`：顶层 `resources` 段（`default` + 每规则键）；
3. `subworkflow/<Workflow>.smk`：**每个**模块 config dict 透传
   `"resources": config.get("resources", {})`（漏传 = 该模块只能吃 default，
   调参静默无效）；
4. 规则指令（见「标准模板」）：`threads: rule_res(...)` + `benchmark:` +
   `resources: mem_mb = lambda ...`。

## 规则声明（主流形态，静态写法禁止）

```python
    threads: rule_res("<tool>_<action>").get("threads", N)
    benchmark: logdir + "/{sample_id}/<tool>_<action>.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "<tool>_<action>", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", N),
```

- **键名 = snakemake 规则名，一规则一键**：一个规则服务多个流程实例（如
  `star_align` 复用于 TEtranscripts/featureCounts/SNP/fusion）时也只能用
  规则名——`star_align_for_SNP` 式 per-stage 键永远匹配不上，静默落 default；
- 内存声明全仓统一 **lambda 形态**，`mem_mb = <int>` 静态写法禁止；
- 回退值 N = workflow JSON 的**优化值**，不是旧硬编码值：JSON 漏键/误改时
  规则仍按优化值跑（共享模块被其他 subworkflow 复用时同样继承优化值，
  这是既定行为）；
- 收尾/聚合规则（无 shell/run）不配 `benchmark:`、不加 `threads:`/
  `resources:`（纯聚合无实际工作）。

## rule_res 四步（顺序固定，clamp 必须最后）

1. **静态合并**：`resources.default` < `resources[<规则名>]`；
2. **scale 缩放**：配了 `scale` 段且传了 `input_size` 才生效（见下节）；
3. **attempt 翻倍**：重试时 `mem_mb × 2**(attempt-1)`；重试由 run.py
   `--restart-times`（默认 2）全局透传 snakemake，规则不写 `retries:`；
4. **host clamp**：`mem_mb ≤ 预算×0.8`、`threads ≤ cpus`。caps 来自 raw.json
   注入的 `resource_caps` / `OMICS_RESOURCE_CAPS` 环境变量（run.py 的
   CmdUtil 按各进程 configfile 导出；run_module.py 独立运行无 caps 即无
   clamp）。截断做在返回 dict 的 `get`/`__getitem__` 上，调用点回退值同样
   被封堵——放大值绕不过主机预算。

## 输入规模 helper 选用

| helper | 用于 | 语义 |
|---|---|---|
| `input_size_named(input, "bam"/"fastq"/"vcf")` | 命名输入的规则（优先） | 指定键的字节和；键不存在自动回退全输入求和 |
| `input_size_mb(input)` | 位置输入、全输入求和 | 全部输入文件字节和 |
| `sample_count()` | 聚合类规则 | 跨 genome_paired/single_samples/samples 去重样本数 |

三者无数据时返回 `None` → 规则回退静态值（绝不返回 0——0 会把 mem 压到
min_mem_mb）。scale 的 `size_metric` 与所传 helper 对应。

## scale 段（数据感知缩放）

`resources.<规则名>.scale` 五字段必填：`size_metric`（`fastq_mb` | `bam_mb` |
`sample_count`）、`ref_input_size`、`fixed_frac`、`min_mem_mb`、`max_mem_mb`。
字段缺失/非法在 dry-run 解析期报错。

    mem = base × (fixed_frac + (1 − fixed_frac) × input_size / ref_input_size),
    clamp 到 [min_mem_mb, max_mem_mb]

`fixed_frac` 按规则内存行为给：索引驻留型 ≈0.9，随数据增长型 0~0.3；
`ref_input_size` = 手调值验证时的输入规模。单参数幂律与 per-host 覆盖层
已被否决，不要再引入。

## benchmark 指令（执行型规则必配）

路径从该规则 log 表达式派生（同 wildcards 天然防多 job 写同一文件）：
log `logdir + "/{sample_id}/<tool>_<action>.log"` ↔ benchmark
`logdir + "/{sample_id}/<tool>_<action>.benchmark.tsv"`。三约束：

1. 路径携带与 output/log **相同的 wildcards**（静态路径 + 带 wildcard 规则
   = 建图期 "Not all output, log and benchmark files contain the same
   wildcards" 假死）；
2. **不接 callable**（只有 input/log 接受函数）；
3. 值保持**单行**（多行括号表达式会被 snakemake 解析器当成新指令）。

## 校准闭环（跑完不校准 = 资源表只进不出）

每次真实运行后在 workflow 输出目录下跑
`src/common/util/calibrate_resources.py`：扫描 `benchmarks/*.tsv` 追加进
`resource_history.tsv`（append-only）→ 按规则取 p90×安全系数（默认 1.3）出
`resources_suggest.tsv`（≥3 点才正式建议、单次调整限幅 ±30%）→ **人工审核
后合入 config**，脚本绝不自动改写 config。config 一级键序：Params, genome,
env, resources, Procedure, outfiles, ROOT_DIR, tmp_dir；schema
（`config/<Workflow>.schema.json`）同步声明 resources 段。完整设计与公式见
repo `docs/resource-balancing-proposal.md`。线程预算传给数值库的配套见
「线程限流环境变量」。

# 收尾规则（_result）

每个模块提供 `<tool>_result` 规则，仅声明 `input:` 作为依赖聚合点，供 subworkflow 的 `use rule ... as ...` 引用：

```python
rule deepvariant_result:
    input:
        vcf = outdir + "/{sample_id}/{sample_id}.vcf.gz",
        tbi = outdir + "/{sample_id}/{sample_id}.vcf.gz.tbi"
```

```python
rule scanpy_result:
    input:
        h5ad = expand(auto_dir + "/{t}_auto.h5ad", t=tissues)
```

# 报告模块（_report）

报告模块消费上游所有模块的输出（TSV/CSV/PNG/BAM/log），生成 PPTX + XLSX 报告。不重复计算上游分析，只读取已有结果文件。

代表：RNAseq_report、ncRNAseq_report、PeakCalling_report

## 目录结构

```
modules/<Workflow>_report/
  <Workflow>_report.smk        # generate_report + report_result 两个 rule
  <Workflow>_report.json
  <Workflow>_report.yaml       # python-pptx, matplotlib, pandas, openpyxl
  bin/
    generate_report.py
```

## 两个 rule

```python
REPORT_SCRIPT = os.path.join(ROOT_DIR, "modules", "<Workflow>_report", "bin", "generate_report.py")

rule generate_report:
    input:
        # 用 expand() 声明所有上游依赖文件
        ...
    output:
        report = outdir + "/<Workflow>_report.pptx",
        file_inventory = outdir + "/<Workflow>_report_files.xlsx",
    log:
        logdir + "/<Workflow>_report.log"
    threads: rule_res("generate_report").get("threads", 1)
    conda:
        "<Workflow>_report.yaml"
    container:
        sif("<Workflow>_report.yaml")
    params:
        samples = samples,
        title = config.get("Params", {}).get("report", {}).get("title") or "Default Title",
        lang = config.get("Params", {}).get("report", {}).get("lang") or "zh",
        img_dir = outdir + "/ppt_results",
        script = REPORT_SCRIPT,
    run:
        # 标准 run 块模板
        ...

rule report_result:
    input:
        report = outdir + "/<Workflow>_report.pptx",
        file_inventory = outdir + "/<Workflow>_report_files.xlsx",
```

## subworkflow 集成

```python
# subworkflow/<Workflow>.smk 末尾
<Workflow>_report_config = {
    "ROOT_DIR": ROOT_DIR,
    "env": config.get("env", {}),
    "outdir": outdir,
    "logdir": logdir,
    "samples": all_samples,
    "Params": {
        "report": config.get("Params", {}).get("report", {}),
    },
}
module <Workflow>_report:
    snakefile: "../modules/<Workflow>_report/<Workflow>_report.smk"
    config: <Workflow>_report_config
use rule generate_report from <Workflow>_report as <Workflow>_generate_report
use rule report_result from <Workflow>_report as <Workflow>_report_result
```

# Subworkflow 跨模块衔接（强制）

subworkflow 中后一个模块消费前一个模块的输出时，**输入目录一律引用上游
config 的 `outdir`**，不得手拼同一路径的 f-string 副本：

```python
# ✅ 正确：路径知识只写一次，wiring 跟随 DAG
fiberseq_footprint_config = {
    "indir": elements_dir,                        # = extract 步的 outdir
    "motif_dir": fiberseq_motif_config["outdir"], # 上游模块 config["outdir"]
    "outdir": f"{analysis_outdir}/footprint",
    ...
}

# ❌ 错误：同一路径出现两个手拼副本，改一处漏一处
"motif_dir": f"{outdir}/fiberseq_analysis/motif",   # 与 motif 模块的 outdir 重复定义
```

规则：
- 上下游目录在 subworkflow 里定义**模块级常量**（`elements_dir`、
  `phased_dir`），由产出方 config 引用同一常量；Snakefile 是顺序执行的，
  **禁止前向引用**后面才定义的 config 字典（NameError）
- 模块 .smk 内部接收这类输入用独立 config 键（`motif_dir`/`quant_dir`/
  `annot_dir`/`hap_dir`/`vcf_dir`），fallback 用 `config.get("xxx") or indir`
- 判断标准：一个物理路径在整个 subworkflow 里只出现一次字面定义

# 模块测试（run_module.py --test）

模块没有固定输入（不走 meta.tsv），但必须可独立加载、可建 DAG。
`run_module.py --test [dag|shell] -m <模块>` 用自带测试数据验证单个模块
（自动测试路径注入：复用 `SchemaValidator.generate_test_paths` 填空路径
字段，输入自动创建占位空文件，与 workflow 测试同一机制）：

- `dag`（默认）：快速模式——只构建 DAG，验证 config 加载 + schema 校验（"Required
  field is empty" 视为待填模板，不判失败）+ `default_targets()` 目标展开
  + wrapper 生成 + snakemake 干跑；
- `shell`：严格模式，包含 dag 的全部验证——真实执行 run 块，生成
  该模块全部规则的 shell 回执（双写落盘），但不执行任何工具。

不再提供全模块遍历测试（原 `run_module.py --test all` sweep 已取消）。

# Conda 环境模板（.yaml）

```yaml
name: <tool>
channels:
  - conda-forge
  - bioconda
  - defaults
dependencies:
  - <tool>>=<version>
```

> channel 顺序必须是 `conda-forge` -> `bioconda` -> `defaults`。bioconda 依赖 conda-forge 的包，顺序颠倒会导致依赖解析失败。

## 环境命名规范（强制）

YAML 文件名、`name:` 字段、SIF 文件名必须三者一致，等于模块目录名：

| 文件 | 命名 |
|------|------|
| YAML 文件名 | `<module_dir>.yaml` |
| YAML `name:` 字段 | `<module_dir>` |
| SIF 文件名 | `<module_dir>.sif` |

`common.smk` 中的 `sif()` 函数用 YAML 文件名 stem 查找 SIF 路径，不读取 YAML 内容。命名不一致会导致容器路径解析失败。

> **例外**：如确实需要名称与目录不同，在 config 的 `env` 字典中显式映射：`"yaml_stem": "/path/to/actual.sif"`。

## SIF 镜像选用：优先复用，按需新建（强制）

依赖的唯一来源是 `<module_dir>.yaml`；SIF 只是它的构建产物或经验证的等价镜像。选用顺序：

1. **优先复用已有镜像**（纯 Python 脚本模块）：镜像库里已有镜像经下述探针验证
   完整覆盖 yaml 依赖时，直接复用并在 `env` 字典显式映射
   （如 `sexcheck -> fragment_size/fragment_size.sif`、`qc_summary -> report/report.sif`）：
   `"<module_dir>": "/data/16T/Database/env/<owner>/<owner>.sif"`。
   显式映射是唯一合法的复用方式——禁止依赖 `sif()` 的文件系统回退路径去找别人的镜像。
2. **新建专用镜像**：模块带二进制工具链（ft/pbmm2/...）、yaml 钉了版本且结果
   要求长期可复现、或没有镜像覆盖依赖时。命名按上节规范。

### 复用前必须跑验证探针（强制）

候选镜像必须对 yaml 的**每一个**依赖都可用，并实际跑通模块 bin 脚本——缺任何
一个依赖（哪怕只是 scipy）都会等到任务运行期才报错：

```bash
# 1) 依赖覆盖检查：yaml 里每个包都要 import 成功
apptainer exec <candidate.sif> python -c \
    "import numpy, scipy, pandas, matplotlib; print('covered')"
# 2) bin 脚本冒烟：小 fixture 或 --help 走一遍；--bind 要带齐，
#    容器内看不到未绑定的路径（"host 有文件但容器说没有"就是这个）
apptainer exec --bind <repo/data roots> <candidate.sif> \
    python modules/<tool>/bin/<script>.py --help
```

探针通过后才允许写入 `env` 映射。复用镜像由它**自己的**模块 yaml 治理，
重建后版本可能跨大版本漂移（如 pandas 2.x → 3.x）：升级共享镜像后必须对
所有复用方重跑探针；要求版本钉死的模块不要复用，建专用镜像。

### 新建专用镜像流程

```bash
# def 由 yaml 生成；改 yaml 必须同步改 def 并重建
apptainer build /data/16T/Database/env/<module_dir>/<module_dir>.sif \
    modules/<module_dir>/<module_dir>.def
```

- 构建**直接输出到** `sif()` 会解析的路径，不留 scratch 再拷贝（部署遗漏
  或版本不一致时，规则实际用的和你验证的不是同一个文件）；完成后跑同样的探针。
- 镜像较大（约 1~2 GB），复用能省就省；但不要为省镜像把共享镜像的
  漂移风险转嫁给钉版本的模块。

### env 注册（强制，两处都写）

镜像就绪后，映射必须同时写进**模板** `config/<Workflow>.json` 和**已生成的
raw.json**（raw.json 不会从模板自动刷新，下次 node.py 重建才带上）：

```json
"env": {
  "sigtest": "/data/16T/Database/env/sv/sv.sif"
}
```

漏注册不在建图期报错：`sif()` 落到文件系统回退路径
`<env_dir>/<basename(workflow.basedir)>/<stem>.sif`（通常不存在），任务开始
执行才以 apptainer 退出码 255 失败，规则日志只有
`returned non-zero exit status 255`。

# Common 模块

`modules/common/common.smk` 提供所有模块共享的工具函数。

## 包含内容

```python
import sys, os, time, shutil
from snakemake.logging import logger
import shlex

ROOT_DIR = config.get("ROOT_DIR", ".")

# 自动将 ROOT_DIR/src 加入 sys.path
from download.LogUtil import setup_logger

# SIF 容器路径解析
def sif(yaml_filename: str, rule_name: str = "") -> str:
    """用 YAML 文件名 stem 查找 SIF 路径，优先级从高到低：
    1. config["env"][<rule_name>]      -- 规则级显式映射
    2. config["env"][<yaml_stem>]      -- 模块级显式映射（复用/别名写这里）
    3. <env_dir>/<rule_name>/<yaml_stem>.sif  -- 仅当文件存在时
    4. <env_dir>/<basename(workflow.basedir)>/<yaml_stem>.sif -- 约定回退
    """
```

1/2（`env` 显式映射）是唯一可靠来源；3/4 是文件系统回退，4 在 subworkflow
组装下通常指向不存在的目录——落到回退说明 `env` 注册漏了，见
[SIF 镜像选用](#sif-镜像选用优先复用按需新建强制)。

## 使用方式

```python
# modules/<tool>/<tool>.smk
include: "../common/common.smk"

# 子目录模块
include: "../../common/common.smk"

# subworkflow
include: "../modules/common/common.smk"
```


# Pitfalls

## 1. 子目录 conda 路径

引用父目录的共享 yaml 时用 `conda: "../<parent>.yaml"`；引用子目录自己的 yaml 时用 `conda: "<subtool>.yaml"`。不能写 `conda: "../modules/<tool>/<tool>.yaml"`。

## 2. run 块中的 shell 脚本路径

使用 `current_time` 时间戳避免并行冲突：
```python
current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
script = f"{outdir}/{wildcards.sample_id}/tool_{current_time}.sh"
```

## 3. outfiles 路径一致性

run.py 中 `outfiles` 的路径必须与规则的 `output` 完全匹配，否则 Snakemake 静默跳过或全量重建。

## 4. expand() 中的通配符转义

在 `expand()` 内引用外部通配符时用双花括号 `{{}}`：
```python
expand(outdir + "/{case}/{case}.{{genome_version}}.msisensor", case=samples.index)
```

## 5. bin/*.py 使用 logging 而非 print

所有 bin/*.py 脚本必须使用 Python `logging` 模块，不能用 `print()` 输出信息。在 `main()` 中调用 `setup_logging()` 初始化。

## 6. nargs+ 参数拆分

命令列表中 nargs+ 参数必须逐项拆分：`"-f", "heatmap", "volcano", "pca"`，不能 `"-f", "heatmap volcano pca"`（shlex 会认为是一个字符串）。

## 7. output 不能是函数（只有 input 可以）

Snakemake 只允许 input 指定为函数（`Only input files can be specified as
functions`），output 必须是 parse 期可确定的 str 或 str 列表。配置驱动的
可变输出（如按 `Params.*.formats` 出多种图）用 parse 期列表推导展开：

```python
output:
    plot = [outdir + "/{sample_id}/viz/struct." + fmt
            for fmt in (p.get("formats") or ["png"])],
```

用字符串拼接保留 `{sample_id}` 给通配符解析（f-string 要写成 `{{sample_id}}`）。
同一份 config 列表放 `params` 回读给 run 块，保证脚本产出与声明一一对应。
运行时才知道产物的场景用 `directory()` / marker / checkpoint，不要把可能
产物全声明成 output 靠"能产哪个产哪个"（MissingOutput 不允许部分满足）。

## 8. directory() 输出会在规则运行前被清空

声明 `directory(path)` 为 output 的规则，Snakemake 在运行前删除整个目录
（含其中"别人写的"文件）。多个规则向同一目录写文件时，后跑的会清掉先跑
的产出（sv 模块 `enrichment/` 被 `sv_exp_enrichment` 清空、exp_specific
的 RepeatMasker 结果被误删即是实例）。规矩：一个 directory 输出只属于一条
规则；其他规则要写就写自己的目录。

## 9. outdir 里的时间戳回执会无限堆积

带时间戳的 `.sh` 每次重跑多一份，结果目录因此逐渐变脏。回执一律双写：
outdir 放无时间戳版（覆盖），`log/cmd/` 放时间戳版（历史），见
「命令回执双写」。

## 10. 扁平输出目录下 plain_script 不带样本名会并发互踩

多样本规则的输出若都在同一目录（如 `outdir/idxstats/{sample}.tsv`，dirname
相同），`plain_script` 写成固定名 `rule.sh` 时并行 job 互相覆盖，A 样本会执行
到 B 样本的命令（症状：产出串样本 / MissingOutput，日志却显示成功）。规矩：
`plain_script = <rule>_<wildcards.<key>}.sh`，key 必须含区分并行 job 的通配符
（样本/对比/基因组）；out-dir 含通配符目录（`outdir/{sample_id}/`）的规则不受
影响。实例：sexcheck_idxstats 曾因固定名在 6 并行下 5 个 job 串台。

## 11. 高扇出产物改批处理后，旧树缺标记文件不会自动触发迁移

Snakemake 9 在 `--rerun-triggers mtime` 下，下游输出已存在而上游输入是**缺失的
标记文件**时不会判定需要重跑（"Nothing to be done"；缺失 input 无 mtime 可比较）。
因此把「逐子项 wildcard 输出」重构为「父单元批处理 + 标记文件」后，已有产物树
里没有哨兵文件，直接跑 run.py 不会补建哨兵，后续输入改动也失去失效链路。
迁移必须显式建哨兵一次：对父级收尾规则 `--forcerun`（如
`--forcerun scRNAseq_pseudobulk_ora_gsea_done`）让全部单元批作业跑一遍——引擎
按 mtime 缓存会跳过已完成子项、只补写哨兵；或先校验产物齐全后 touch 哨兵。
此后输入变化经「输入 mtime 更新 → 哨兵重跑 → 下游重跑」正常传播。

## 12. 输入模式判定不能只看列是否存在

meta 同时携带 bam/bai 与 cellranger_dir 列时，`bam` 列存在不代表使用 BAM 输入
模式（也可能是路径已过期的历史列）。分发与校验必须按实际输入模式短路：
`cellranger_dir` 有效时用它并跳过 BAM/BAI 存在性校验；仅在无有效 cellranger_dir
时才 fallback 到 BAM/BAI 并报缺文件 warning。实例：luancao mouse meta 的
bam/bai 与 cellranger_dir 同路径前缀迁移后全部失效，prepare_bam_meta 先校验
BAM 导致 12 个样本全被跳过 → tissue_samples 为空 → pseudobulk_overlap 等下游
全部静默 skipped（日志是两级误报，根因在输入模式判定顺序）。

# QC 指标接入规范（新增 QC 产物时，强制）

任何模块产出 QC 类指标（metrics/统计表/日志推断值）并希望进入
`qc_summary.tsv` 时，必须一次完成以下四件事，缺一即视为接入未完成：

1. **解析器**：在 `modules/qc_summary/bin/qc_summary.py` 新增 `parse_<stage>`
   函数（输入 stage_dir + sample，返回扁平 `{metric: value}` dict，键小写、
   值保持字符串；文件缺失返回 `{}`），并注册进 `PARSERS`。选入指标走模块级
   白名单常量（如 `_HS_METRICS_FIELDS`），不要整行收录无关列。
2. **subworkflow 接线**：对应 `subworkflow/<Workflow>.smk` 的
   `qc_summary_config` 加三处——`qc_dirs` 加 `"<stage>": <producer>_config["outdir"]`
   （引用上游 config dict，禁止重拼路径字符串）；产物被 node.py 注册或必然
   生成时同步加 `qc_anchors` 的 `{sample}` 模板锚点（保证排序与重跑联动），
   产物可能缺席（如按 assay 门控）时锚点用条件语句注入、不得无条件声明；
   锚点只对部分样本存在时加 `qc_anchor_samples` 覆盖。
3. **指标登记**：在 `modules/qc_summary/metrics.md` 对应 stage 章节登记每个
   新列：指标名（=tsv 列名）、含义、计算原理（原始文件哪行哪字段、如何换算）、
   反映什么/怎么看（含典型范围与阈值）；stage 概览表同步加一行。三要素不齐
   全不算收录完成（metrics.md 顶部既有约定，此处升格为模块级强制规范）。
4. **列序与出图**：核心指标加入 `build_table()` 的 `core_order`（数值核心项
   排前），需要出图的加 `render_plots()` 分支并扩 `--plot` choices。

node.py 侧按 assay/配置门控该 QC 规则的 outfiles 注册（如 exome 才有
collectHsMetrics），WGS 等不适用场景的列为 NA 属预期，不构成接入缺失。
消费方（报告着色阈值等）同步要求见 metrics.md 的「指标登记规范」。
