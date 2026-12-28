# burden 模块

体细胞变异负荷（mutation burden）计算：从过滤后的体细胞 SNV/InDel VCF 算 TMB
与 InDel 负荷，从体细胞 SV VCF 算结构变异负荷，从 CNVkit `.cns` 分段表算拷贝数
负荷，最后跨样本汇总成一张总表。

逻辑移植自 `/data/16T/luosg/workflow/genome-stability/index/burden`，并做了
加固：去除硬编码路径、CLI 全参数化、混合语言注释统一、输出原子写入、每行记录
分母来源。

## 规则一览

| 规则 | 范围 | 输入 | 输出 |
|---|---|---|---|
| `burden_snv_indel` | 单样本 | 过滤后体细胞 VCF（`sample_snv_vcf_dict`） | `{outdir}/{sample}/{sample}.snv_indel_burden.tsv` |
| `burden_sv` | 单样本 | 体细胞 SV VCF（`sample_sv_vcf_dict`） | `{outdir}/{sample}/{sample}.sv_burden.tsv` |
| `burden_cnv` | 单样本 | CNVkit `.cns`（`sample_cnv_dict`） | `{outdir}/{sample}/{sample}.cnv_burden.tsv` |
| `burden_aggregate` | 全组 | 以上全部单样本 TSV | `{outdir}/burden_summary.tsv` |
| `burden_result` | 收口 | 以上全部 | — |

样本名是**肿瘤**样本 id；配对调用时配置里把每个肿瘤映射到它的配对 VCF（如
`KSR-1 -> .../E14-1_vs_KSR-1/E14-1_vs_KSR-1.filtered.vcf.gz`）。

## 计入规则（决定哪些变异进入计数）

SNV/InDel 按**等位基因（ALT）**计数，多等位位点逐个 ALT 拆开判断，一个 ALT
要走完下面四道关才计入：

1. **染色体宇宙**：只数标准常染色体（人 1–22、小鼠 1–19）；`include_sex_chroms`
   打开时加上 X/Y。计数与分母用同一宇宙。
2. **FILTER**：默认只数 `PASS` 或 `.`；`--include-filtered` 可放开。
3. **后果白名单**（`annotate` 模式，默认开）：记录必须带 VEP `CSQ` 注释（先跑
   `bin/vep_ann.py` 离线 cache 注释，注释副本留存为 `<sample>.vep.vcf`；species/assembly
   cache 缺失时自动调用 `vep_install` 下载，自定义基因组可经 `genome.custom_gtf` /
   `genome.custom_fasta` 走 VEP `--gtf`/`--fasta` 模式绕过 cache），该 ALT
   的 CSQ Consequence 与白名单有交集才计入。白名单 =
   {transcript_ablation, splice_acceptor_variant, splice_donor_variant,
   stop_gained, frameshift_variant, stop_lost, start_lost, feature_elongation,
   feature_truncation, inframe_insertion, inframe_deletion, missense_variant,
   protein_altering_variant}。全程无 CSQ 会直接报错。`--no-annotate` 时跳过
   这一关，凡通过前两关的等位基因全部计入。
4. **VAF 下限**：肿瘤样本中该 ALT 的 VAF ≥ `min_vaf`（默认 0.05）。VAF 取
   FORMAT `AF` 的对应 ALT 分量；无 `AF` 时回退用 `AD` 算：
   `VAF = AD_alt / (AD_ref + AD_alt)`；两者都取不到的等位基因跳过并计数告警。

SNV 与 InDel 的划分：`len(REF) == 1 且 len(ALT) == 1` 记 SNV，否则记 InDel。

**TMB 的分子只含通过第 3 关的等位基因**：TMB（肿瘤突变负荷）只计入后果严重的突变
——蛋白影响/核心剪接白名单内的 SNV 与 InDel；同义、UTR、内含子、非编码区、
调控区、上游/下游等后果不计入。`--no-annotate` 模式没有后果信息，TMB 分子
退化为全部通过过滤的等位基因，不能作为 TMB 报告。

SV 不做上述任何过滤：VCF 每条非头记录都计入 `sv_total`，按 INFO `SVTYPE` 分桶。

CNV 的"altered（拷贝数改变）"判定分两种：`.cns` 表有 `call` 列且非空时，`call`
不为 `0`/`neutral` 即 altered（`+`/`1`/`+1`/`gain` 记增益，`-`/`-1`/`loss` 记
缺失）；无 `call` 列时用 `|log2| ≥ min_abs_log2`（默认 0.3），`log2 ≥ 0.3` 记
增益、`log2 ≤ -0.3` 记缺失。

## 计算公式

### SNV/InDel 与 TMB

分母（territory，单位 Mb）按优先级三选一，来源记入 `denominator` 列：

```
genome.targets（捕获 BED） > genome.gtf（exon/CDS 合并长度） > size_mb（固定 34.0）
```

BED / GTF 分母都是先把区间按染色体合并重叠再求和（BED 取 0-based 半开坐标的
start/end，GTF 取 1-based 闭区间的 start/end），除以 1e6 转 Mb；配置的来源在
计数染色体上合出 0 bp 时回退固定值并告警。

```
tmb_count        = snv_count + indel_count          # 仅后果白名单内的等位基因总数（SNV + InDel）
tmb_per_mb       = tmb_count   / territory_mb
snv_per_mb       = snv_count   / territory_mb
indel_per_mb     = indel_count / territory_mb
frameshift_count = InDel 中 CSQ 含 frameshift_variant 的个数（仅 annotate 模式）
```

注意 `tmb_count` 是"计入的 SNV+InDel 等位基因数"（仅蛋白影响/核心剪接白名单，
TMB 只计严重后果突变），是分子；`tmb_per_mb` 才是通常说的 TMB（个/Mb）。
`--no-annotate` 模式下 `tmb_count`/`tmb_per_mb` 不含后果过滤，不得按 TMB 报告。分母口径（捕获区 / GTF 特征 / 固定编码区大小）直接决定
数值可比性，跨样本比较时必须确认 `denominator` 列一致。

### SV

```
sv_total = VCF 非头记录数
sv_DEL / sv_DUP / sv_INV / sv_INS / sv_BND = INFO SVTYPE 等于该类型的记录数
sv_OTHER = SVTYPE 缺失或不属于上述五类的记录数
```

### CNV（CNVkit .cns）

```
cnv_total_segments      = 分段表总行数
cnv_gain_segments       = altered 且判为增益的段数
cnv_loss_segments       = altered 且判为缺失的段数
cnv_altered_length_mb   = Σ(end − start)（altered 段，坐标可解析的）/ 1e6
cnv_altered_gene_count  = altered 段基因列去重后的基因符号数
```

基因列取 `.cns` 表的 `gene`/`genes`/`gene_names`/`name` 之一，逗号分割后剔除
`.` 与 `-`，跨段去重。段数受 CNVkit 分割参数支配，不等于离散事件数；解读时以
altered 长度和基因数为主。

### 汇总

`burden_aggregate` 把同类型单样本表按行拼接，三类表再按 `sample` 列外连接：
某样本只做了部分类型时其余列留空。无输入时只写表头。

## 输出列

- `{sample}.snv_indel_burden.tsv`：`sample snv_count indel_count tmb_count
  frameshift_count tmb_per_mb snv_per_mb indel_per_mb territory_mb denominator`
- `{sample}.sv_burden.tsv`：`sample sv_total sv_DEL sv_DUP sv_INV sv_INS
  sv_BND sv_OTHER`
- `{sample}.cnv_burden.tsv`：`sample cnv_total_segments cnv_gain_segments
  cnv_loss_segments cnv_altered_length_mb cnv_altered_gene_count`
- `burden_summary.tsv`：以上三表按 `sample` 外连接

计数为零时也照常写表（表头 + 全零行）。

## 配置键

| 键 | 含义 |
|---|---|
| `sample_snv_vcf_dict` | `{样本: 过滤后体细胞 VCF}` |
| `sample_sv_vcf_dict` | `{样本: 体细胞 SV VCF}` |
| `sample_cnv_dict` | `{样本: CNVkit .cns}` |
| `Params.burden.min_vaf` | 肿瘤等位基因频率下限（默认 0.05） |
| `Params.burden.size_mb` | 固定编码区大小，Mb（默认 34.0） |
| `Params.burden.gtf_feature` | GTF 分母特征：`exon` 或 `CDS`（默认 `exon`） |
| `Params.burden.include_sex_chroms` | 是否把 X/Y 计入（默认 false，只数常染色体） |
| `Params.burden.include_filtered` | 是否计入 FILTER 非 PASS 的记录（默认 false） |
| `Params.burden.min_abs_log2` | 无 `call` 列时 CNV altered 阈值（默认 0.3） |
| `Params.burden.annotate` | VEP 注释 + 有意义变异过滤（默认 true） |
| `Params.burden.vep_cache` | VEP cache 根目录（默认 `~/.vep`） |
| `Params.burden.vep_species` | VEP 物种名（node.py 按 genome 自动填） |
| `Params.burden.vep_assembly` | VEP 组装名（node.py 按 genome 自动填） |
| `genome.targets` | 捕获靶区 BED，优先作为 per-Mb 分母 |
| `genome.gtf` | 基因注释 GTF，特征合并长度作为分母 |
| `genome.custom_gtf` | 自定义基因组 GTF/GFF（bgzip+tabix，VEP `--gtf` 模式，绕过 Ensembl cache） |
| `genome.custom_fasta` | 自定义基因组 FASTA（与 `genome.custom_gtf` 配套） |

## 独立 CLI

```bash
# TMB：VEP 注释 + 有意义变异过滤（默认）
python modules/burden/bin/burden.py snv-indel \
    -i somatic_snv_indel/E14-1_vs_KSR-1/E14-1_vs_KSR-1.filtered.vcf.gz \
    -s KSR-1 -o KSR-1.snv_indel_burden.tsv -b targets.bed -v 0.05 \
    -c ~/.vep -p mus_musculus -y GRCm39

# 不注释：通过过滤的等位基因全部计入
python modules/burden/bin/burden.py snv-indel \
    -i somatic_snv_indel/E14-1_vs_KSR-1/E14-1_vs_KSR-1.filtered.vcf.gz \
    -s KSR-1 -o KSR-1.raw_burden.tsv --no-annotate

python modules/burden/bin/burden.py sv \
    -i somatic_sv/E14-1_vs_KSR-1/results/variants/somaticSV.vcf.gz \
    -s KSR-1 -o KSR-1.sv_burden.tsv

python modules/burden/bin/burden.py cnv \
    -i cnv/KSR-1/KSR-1.cns -s KSR-1 -o KSR-1.cnv_burden.tsv -m 0.3

python modules/burden/bin/burden.py aggregate \
    -n *.snv_indel_burden.tsv -v *.sv_burden.tsv -c *.cnv_burden.tsv \
    -o burden_summary.tsv
```

所有子命令都支持 `-l/--log`（日志文件）和 `-w/--overwrite`（覆盖已有输出；
不加时已有输出保留不动）。

## 环境

Conda 环境 `burden.yaml`（python + pandas）。SIF 镜像构建一次：

```bash
apptainer build /data/16T/Database/env/burden/burden.sif \
    modules/burden/burden.def
```

然后在工作流配置 `env` 映射里登记
`"burden": "/data/16T/Database/env/burden/burden.sif"`（`config/Mutation.json`
里已有）。
