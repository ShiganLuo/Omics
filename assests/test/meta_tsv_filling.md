# meta.tsv 填充通用指南

从 run.tsv 和 fastq 实际路径生成 meta.tsv 的标准流程。

python /data/16T/luosg/workflow/Omics/assests/test/gen_meta.py -d /path/to/your/dir

## meta.tsv 标准列定义

| 列名 | 说明 | 来源 |
|---|---|---|
| `sample_id` | 样本唯一标识，用于流程输出目录命名 | 从 run.tsv "Run title" 列提取，若无则用 Accession |
| `data_id` | 数据库登录号（CRR/SRR/ERR 等） | 从 run.tsv "Accession" 列提取 |
| `design` | 实验分组或比较设计 | 分组型（MERIP/RNAseq）：从 sample_id 去重复后缀；比较型（PeakCalling）：`ctrl_TAG` / `exp_TAG` 两两简写（归一到 design 表示，配对语义不变）；多因子/角色翻转用 design JSON（`run.py --design`） |
| `fastq_1` | R1 绝对路径（单端则为唯一定向文件） | 实际 fastq 文件路径 |
| `fastq_2` | R2 绝对路径（单端留空） | 实际 fastq 文件路径，单端测序留空 |
| `workflow` | 工作流名称 | 根据数据类型和 parametes.txt 判断 |
| `data_type` | 数据类型：`DNA` / `RNA`（大小写不敏感，自动规范为大写） | 多链工作流（如 DR）必填：决定原始数据软链落点，DNA 行→`{outdir}/DNA/common/1_raw_data`，RNA 行→`{outdir}/RNA/common/1_raw_data`；单链工作流留空，软链走共享 `{outdir}/common/1_raw_data` |
| `assay` | 测序类型：Mutation / DR 填 `WGS` / `Exome`（同 `WES`）/ `Panel`（同 `amplicon`）；Bisulfite 填 `WGBS` / `RRBS` | Mutation / DR 工作流（DR 仅 DNA 行填，RNA 行留空）：node.py 由此推导 CNVkit `--seq-method`（wgs→wgs、exome/wes→hybrid、panel/amplicon→amplicon）及外显子捕获区域 targets BED（供 GATK `-L`、CNVkit `--targets`）；同一批 WES 样本须同一 assay，混合或未知值直接报错。留空时回退 config 默认（DR 的 WES 链默认 hybrid）。Bisulfite 工作流：`WGBS` / `RRBS` 选分支（trim_galore `--rrbs`、dedup 开关、extractor ignore/contexts、coverage 后缀），同批样本须一致，混合或未知值报错；留空时按原始读段 MspI `CGG` 5' 富集自动识别（≥10% RRBS、≤4% WGBS，灰区报错要求显式填写），仅无法读取原始读段时才回退 config `Params.workflow.assay` |
| `strain` | 小鼠品系名（**目前仅支持小鼠**），如 `129P2_OlaHsd`、`C57BL_6NJ` | Mutation / DR 工作流：填品系名启用品系感知的种系资源过滤（FilterMutectCalls 用品系专属 germline 资源替代全品系资源）；**仅当 `genome.references.<基因组>.strain_resource` 指向带分品系基因型的 VCF（如 MGP REL-2021）时生效**。品系名须与该 VCF 的样本列名完全一致（`bcftools query -l <vcf>` 查看）。非小鼠样本（人/猴等）或不确定品系时**留空**——留空自动退回全品系/人群种系资源，无任何副作用 |
| `organism` | 参考基因组或物种别名：`GRCm39` / `mouse` / `GRCh38` 等；**PacVar / Fiberseq 推荐填 T2T 基因组**（小鼠 `T2T_mhaESC_v1.5`、猕猴 `Mmul_T2T`） | 手填或 gen_meta.py `--organism`（PacVar/Fiberseq 留空时默认 `T2T_mhaESC_v1.5`）。**物种别名按流程解析**（resolve_genome 的 workflow 参数，取 meta workflow 列或运行时流程名）：`mouse` 在 PacVar/Fiberseq 下解析为 `T2T_mhaESC_v1.5`、`macaque` 解析为 `Mmul_T2T`，其他流程仍为 `GRCm39` / `Mmul_10`；显式基因组名（`mm39` / `GRCm39`）永不改道。留空/缺失时 MetaUtil 解析会打一条 "Failed to resolve genome" ERROR 日志且样本 organism 记为 UNKNOWN。**genome 优先级（所有 workflow 统一）**：显式 `genome.default`（config 模板里写入或 `--genome.default` 覆盖）> meta 本列（全样本唯一；多个 organism 告警取第一个）> 报错；模板已把 `genome.default` 置 null，所以默认跟随 meta 本列；raw.json 的 `genome.default_source` 记录来源（config / meta） |

## 填充流程

### Step 1: 读取 run.tsv 并解析列结构

run.tsv 的列结构可能因数据来源（GSA/NCBI/DDBJ）而异。常见列映射：

```
GSA 格式: ID / Accession / Run title / ... / Read filename 1 / Read filename 2 / ...
NCBI SRA: Run / ReleaseDate / LoadDate / spots / bases / spots_with_mates / avgLength / ...
```

关键提取字段：
- **样本名**: GSA 用 "Run title"，NCBI SRA 用 "Sample Name" 或自己构造
- **登录号**: GSA 用 "Accession"（CRR 开头），NCBI 用 "Run"（SRR 开头）
- **文件名**: GSA 用 "Read filename 1"（含文件大小），NCBI 用 "download_path"
- **是否 paired**: 检查 "Read filename 2" 列是否非空

### Step 2: 确认 fastq 文件实际位置

```bash
# 列出所有 fastq 文件
find /path/to/fastq_dir -name "*.fastq.gz" -o -name "*.fq.gz" | sort

# 统计数量与 run.tsv 行数对比
ls /path/to/fastq_dir/*.fastq.gz | wc -l
```

文件命名约定：
- `{accession}.fastq.gz` — GSA 下载，文件名即 Accession
- `{accession}_1.fastq.gz` / `{accession}_2.fastq.gz` — paired-end
- `{accession}.single.fq.gz` — 项目内部单端命名

### Step 3: 填写 design 列

design 列有两种模式，根据 workflow 类型选择：

#### 模式 A：分组型（MERIP / RNAseq 等）

design 值 = sample_id 去除重复编号/生物学重复后缀。规则：

1. **末尾数字后缀**: `-1` / `-2` / `-3` → 去掉（`GV-1` → `GV`）
2. **Rep 后缀**: `_Rep1` / `_Rep2` → 去掉（`mA_A_0_4_Rep1` → `mA_A_0_4`）
3. **保留有意义的数字**: `mESC-1ng` 中的 `1ng` 是浓度，不去掉
4. **保守原则**: 不确定时保留原样，让用户确认

常见 pattern：
```
# 发育阶段样本: Stage-Rep → Stage
GV-1, GV-2, GV-3 → GV
MII-1, MII-2 → MII
4C-1, 4C-2, 4C-3 → 4C

# 细胞系+处理量: CellType-Amount-Rep → CellType-Amount
mESC-10ng-1, mESC-10ng-2 → mESC-10ng
MEF-100cell-1 → MEF-100cell

# 下划线分隔 + Rep: Remove _RepN suffix
mA_A_0_4_Rep1, mA_A_0_4_Rep2 → mA_A_0_4
```

#### 模式 B：比较型（PeakCalling 等需要 ctr/exp 配对的 workflow）

格式：`ctrl_TAG` 或 `exp_TAG`，TAG 是下划线分隔的 token 集合。

**匹配规则**：ctrl 和 exp 的 TAG 按 `_` 分割成 token 集合，有交集即配对。

```
# 一个对照服务多个实验组
sample_id       design
Input_WT        ctrl_WT_KO_IP       ← token={WT,KO,IP}，同时是下面3个的对照
H3K4me3_WT      exp_WT              ← token={WT}，交集={WT} → 匹配 Input_WT
H3K4me3_KO      exp_KO              ← token={KO}，交集={KO} → 匹配 Input_WT
H3K4me3_IP      exp_IP              ← token={IP}，交集={IP} → 匹配 Input_WT

# 多个对照各自匹配
Input_WT        ctrl_WT             ← token={WT}
Input_KO        ctrl_KO             ← token={KO}
H3K4me3_WT      exp_WT              ← 交集={WT} → 匹配 Input_WT
H3K4me3_KO      exp_KO              ← 交集={KO} → 匹配 Input_KO

# 向后兼容：简单 ctr_x / exp_x
Input_WT        ctr_WT              ← token={WT}
H3K4me3_WT      exp_WT              ← 交集={WT} → 匹配
```

**注意**：
- `ctrl_KOWT` 不会匹配 `exp_KO`（token 是 `KOWT` 而非 `KO`+`WT`，需要显式写 `ctrl_KO_WT`）
- 也支持 `ctr_` 前缀（向后兼容），推荐用 `ctrl_` 更清晰
- 多个 ctrl 样本同 tag 时只取第一个

### Step 4: 确定 workflow

根据数据类型和 parametes.txt / 实验描述判断：

| 数据特征 | workflow |
|---|---|
| 单端 + UMI 提取 + tRNA 分析 | `tRNAseq` |
| 双端 RNA-seq（mRNA） | `RNAseq` |
| 双端 small RNA / ncRNA | `ncRNAseq` |
| 双端 ChIP-seq / CUT&Tag | `PeakCalling` |
| 双端 ATAC-seq | `ATACseq` |
| 双端 WGBS / RRBS(甲基化) | `Bisulfite` |
| 双端 WGS / Exome | `Mutation` |
| PacBio HiFi 长读长 | `PacVar` |
| CLIP / iCLIP / eCLIP | `CLIP` |
| MeRIP / m6A-seq | `MERIP` |

ATACseq 无 ip/input 配对(design 列留空,每样本独立跑 MACS3);Bisulfite 的
WGBS/RRBS 填 meta `assay` 列（优先）；留空时按原始读段 MspI CGG 5' 富集
自动识别（≥10% RRBS、≤4% WGBS、灰区报错要求显式填写），仅无法读取原始
读段时才回退 config `Params.workflow.assay`；group/design 列用于派生
DMC/DMR 对比。

### Step 5: 组装并验证

1. 用脚本或手动组装 TSV（tab 分隔）
2. **验证所有 fastq 路径存在**：
   ```bash
   awk -F'\t' 'NR>1 && $4!="" {if(system("test -f "$4)!=0) print "MISSING: "$4}' meta.tsv
   ```
3. **验证 design 分组合理性**：
   ```bash
   awk -F'\t' 'NR>1{d[$3]++} END{for(k in d) print k"\t"d[k]}' meta.tsv | sort
   ```
4. **验证无重复 sample_id**：
   ```bash
   awk -F'\t' 'NR>1{print $1}' meta.tsv | sort | uniq -d
   ```

## design JSON：实验对比设计（--design）

复杂实验对比设计住 design JSON（形状同 `sample_params.design`，样例见
`assests/test/design_example.json`），`run.py --design design.json` 装载。
meta 的 design 列保留为两两简写入口（配对语义不变，归一到 design 表示；
同名异样本的组自动加数字后缀消歧，如 mESC1、mESC2；`--design` 传入时不读
该列）；旧 `--comparison` 已完全删除。多对比、角色
翻转、多组序列（coding 展开）由 design JSON 表达（见 Pitfall 7）。

### 文件格式

```json
{
  "<tissue>": {
    "groups": {"<组名>": ["<sample_id>", "..."]},
    "comparisons": {
      "<对比名>": {
        "groups": ["<组名>", "..."],
        "ref": "<基线组名>",
        "coding": "consecutive"
      }
    },
    "tests": ["pairwise"]
  }
}
```

- scope 键 = 样本 tissue 属性（无 tissue 列时全体归单一 scope，写 `"UNKNOWN"`）；
  下划线开头的键为注释位，解析/校验跳过；
- `groups` 有序 = 生物学顺序，2 元即普通两两；`ref` 仅 `vs_ref` 读取（缺省首组）；
  `coding` = `consecutive`（相邻两两，前者参照）/ `vs_ref` / `all_pairs` /
  `helmert`（第 k 组对此前各组均值，参照名 `prev_mean`）；
- 组内样本同 data_type、条目内样本同组织；同一条对比引用的组之间样本互斥；
  角色翻转用不同组名表达；派生对比名（`参照组名_vs_检验组名`）同名时解析内容（组名+样本列表）须相同（多条目共享同一对比时只派生一次），同名不同内容（组名跨 scope 复用）视为冲突；
- 有 group 值的样本都会进组注册表（没有对比也注册，后续可随时补对比）；
- 逐样本对（Mutation / DR 的 tumor-normal、PeakCalling/RIPseq/ncRNAseq 的
  ip-input）只从两两 entry 派生：实验样本 ↔ 该对比第一个对照样本。

### 用法

```bash
python run.py -m meta.tsv -w PacVar -o output -t 30 --design design.json
```

## 常见 Pitfalls

### 1. fastq_2 列：单端留空，不是填 "NA" 或 "none"
Snakemake 配置解析时，空字符串代表单端。填 "NA" 会导致路径拼接错误。

### 2. design 分组过度聚合
`mESC-1ng-1` 和 `mESC-1ngRNA-1` 的 design 不同（`mESC-1ng` vs `mESC-1ngRNA`），不要错误合并。

### 3. sample_id 必须唯一且不含特殊字符
避免空格、斜杠、冒号。下划线和连字符安全。

### 4. fastq 路径必须是绝对路径
Snakemake 的工作目录可能与 meta.tsv 所在目录不同，相对路径会导致找不到文件。

### 5. Run title 可能为空
GSA 的某些记录没有 Run title，此时用 Accession 作为 sample_id。

### 6. paired-end 的 fastq_1/fastq_2 对应关系
同一 sample_id 的 `_1.fq.gz` 和 `_2.fq.gz` 必须成对出现，路径在 fastq_1 和 fastq_2 两列。

## 输出模板

### 分组型（RNAseq / MERIP）

```tsv
sample_id	data_id	design	fastq_1	fastq_2	workflow
Sample1	SRR000001	GroupA	/path/to/SRR000001_1.fq.gz	/path/to/SRR000001_2.fq.gz	RNAseq
Sample2	SRR000002	GroupA	/path/to/SRR000002_1.fq.gz	/path/to/SRR000002_2.fq.gz	RNAseq
```

### 比较型（PeakCalling 等 ip-input）

design 列填 `ctrl_TAG` / `exp_TAG` 两两简写，词元交集配对（归一到 design
表示后派生）；等价的 design JSON 写法见上文「design JSON」一节。

```tsv
sample_id	data_id	design	fastq_1	fastq_2	workflow
Input_WT	CRR000001	ctrl_WT_KO	/path/to/CRR000001_1.fq.gz	/path/to/CRR000001_2.fq.gz	PeakCalling
Input_KO	CRR000002	ctrl_WT_KO	/path/to/CRR000002_1.fq.gz	/path/to/CRR000002_2.fq.gz	PeakCalling
H3K4me3_WT	CRR000003	exp_WT	/path/to/CRR000003_1.fq.gz	/path/to/CRR000003_2.fq.gz	PeakCalling
H3K4me3_KO	CRR000004	exp_KO	/path/to/CRR000004_1.fq.gz	/path/to/CRR000004_2.fq.gz	PeakCalling
```

上面的 design 配对结果：
- Input_WT（ctrl_WT_KO）→ H3K4me3_WT（exp_WT）共享 token `WT`
- Input_WT（ctrl_WT_KO）→ H3K4me3_KO（exp_KO）共享 token `KO`
- Input_KO（ctrl_WT_KO）→ H3K4me3_WT（exp_WT）共享 token `WT`
- Input_KO（ctrl_WT_KO）→ H3K4me3_KO（exp_KO）共享 token `KO`

### 7. 多因子设计与角色翻转（design JSON 表达）

meta design 列是"每样本一个值"的角色模型，无法表达一个样本参与多个对比且
角色翻转（2×2 处理 × 时间）。**复杂对比设计写 design JSON**
（`run.py --design`）：逐对比显式写 groups/ref，角色翻转天然合法。例
（处理 × 时间 2×2，期望 4 个对比）：

```json
"groups": {
  "DMSO_P6": ["DMSO_P6_1", "DMSO_P6_2"], "PlaB_P6": ["PlaB_P6_1", "PlaB_P6_2"],
  "DMSO_P20": ["DMSO_P20_1", "DMSO_P20_2"], "PlaB_P20": ["PlaB_P20_1", "PlaB_P20_2"]
},
"comparisons": {
  "trt_P6":    {"groups": ["DMSO_P6", "PlaB_P6"],   "ref": "DMSO_P6"},
  "trt_P20":   {"groups": ["DMSO_P20", "PlaB_P20"], "ref": "DMSO_P20"},
  "time_DMSO": {"groups": ["DMSO_P6", "DMSO_P20"],  "ref": "DMSO_P6"},
  "time_PlaB": {"groups": ["PlaB_P6", "PlaB_P20"],  "ref": "PlaB_P6"}
}
```

方向一律"参照 vs 检验"（ref 为参照）；一个样本出现在任意多个对比里均可。
