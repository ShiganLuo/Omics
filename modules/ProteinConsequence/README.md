# ProteinConsequence — 截短型体细胞变异的阅读框与结构后果

对 `variantmap` 程序基因后果表中的**截短型事件**（`display_class == nonsense`，以及
经典剪接位点 `splice_acceptor_variant` / `splice_donor_variant`）给出两类后果：
转录本/阅读框层面（受累外显子、终止位置、NMD 距离、跳读肽链）与蛋白结构层面
（AlphaFold 模型上保留/缺失区段）。引擎为本模块自研脚本 `bin/proteinconsequence.py`
（`analyze` 仅标准库；`figures` 需 matplotlib/pillow，结构面板需 pymol 与 AlphaFold 模型）。

## 1. 怎么跑

### 1.1 在流程中的位置

DR 与 Mutation 子流程各订阅一次本模块（`use rule * from ProteinConsequence as
DR_proteinconsequence_*` / `Mutation_proteinconsequence_*`），各自传入独立配置：

| 消费方 | outdir |
|---|---|
| DR | `{outdir}/DNA/stability/ProteinConsequence` |
| Mutation | `{outdir}/stability/ProteinConsequence` |

流程侧自动派生：`program_variant` 取 `variantmap` 的
`variantmap_program_variant.tsv`；`sample_vep_vcf_dict` 取
`Params.ProteinConsequence.sample_vep_vcf_dict`，缺省回退回
`Params.variantmap.sample_vep_vcf_dict`（node.py 按样本从 burden 的 `<sample>.vep.vcf`
聚合）；`gtf`/`genome` 取流程 genome 参考（`genome_ref.gtf` / `fasta` / `fai_index`）。
`node.py` 的 `_enabled(..., "ProteinConsequence")` 控制是否在 runDR / runMutation 中注册
输出清单（`Params.ProteinConsequence.enabled`，由 node.py 消费，`.smk` 不读）。

### 1.2 输入

| 配置键 / 文件 | 形态 | 来源 | 说明 |
|---|---|---|---|
| `program_variant` | TSV | `variantmap` 模块 `variantmap_program_variant.tsv` | 程序基因体细胞 SNV 后果表（含 `sample_id / gene / variant / consequence / display_class / gene_sets` 等）；本模块从中挑截短型事件 |
| `sample_vep_vcf_dict` | `{sample: vcf}` | burden 模块 `<sample>.vep.vcf` | 需含 `##INFO=<ID=CSQ` 头；解析 CSQ 的 `Feature`（转录本）、`Protein_position`、`HGVSc`/`HGVSp`、`SWISSPROT`/`TREMBL`、`CANONICAL`/`MANE`，只保留 `CANONICAL=YES` 或 `MANE=YES` 的记录 |
| `gtf` | GTF | GENCODE basic（含 CDS 记录） | 提供外显子/编码区结构与 `Ensembl_canonical` 标签；蛋白长度 = CDS 长度 / 3 |
| `genome.fasta` + `genome.fai_index` | FASTA + .fai | genome 参考 | 按基因组坐标重建跳读转录本序列并翻译；引擎自读 `.fai` 建立随机访问索引 |
| `structures_dir`（可选） | 目录，模型文件名 `<GENE>*.pdb` | AlphaFold DB 模型（如 `/data/16T/Database/Reference/mouse/AlphaFold`） | 配置则画结构面板；留空跳过结构图（只出阅读框图与明细表） |

### 1.3 输出（`{outdir}/` 下）

| 输出 | 形态 | 说明 |
|---|---|---|
| `variant_consequence_detail.tsv` | TSV | 逐截短事件后果表，行序按 `gene, sample, variant` 排序；列定义见下表 |
| `protein_sequences_wildtype.fasta` | FASTA | 每个截短事件的**野生型**蛋白全长序列（与 `transcript` 一致，无终止密码子） |
| `protein_sequences_mutant.fasta` | FASTA | 每个截短事件的**变异后产物**蛋白序列（无义=1..p−1；移码=shared+新 C 端；in-frame=去除受累外显子对应的密码子段），可直接送建模（ColabFold / ESMFold） |
| `readingframe_<GENE>.png` | PNG（每个基因一张） | 截短事件的密码子级阅读框图（无义 + 经典剪接）：同基因事件每块一块，块内 `wild type` / `mutant`（无义）或 `exon skipped`（剪接）两行逐列对齐 |
| `readingframe_figures.tsv` | TSV | 阅读框图清单（gene / file / sample / variant / consequence / transcript / wildtype_aa / product_aa / frame），作为 figures 该图的声明输出 |
| `structure_<GENE>.png` | PNG（每个基因一张） | 结构后果图（需 `structures_dir` 且命中模型）：左 `A` 野生型模型（灰=保留，半透明红=缺失/移码改变），右 `B` 产物模型（仅保留段，青色）；5.8×3.0 in，`dpi` 可调 |
| `structure_figures.tsv` | TSV | 结构图清单，同时作为 `proteinconsequence_figures` 的声明输出（避免依赖动态文件名） |
| `proteinconsequence_vcf_map.tsv` | TSV | `analyze` 规则写出的 `experiment_sample_id → vcf` 映射（回执/追溯用） |
| `proteinconsequence_analyze.sh` / `proteinconsequence_figures.sh` | bash | 两条规则的回执命令副本（可单独重放） |

`variant_consequence_detail.tsv` 列定义（24 列）；变异后产物长度不单列：无义为
$p-1$，移码/框内为 `skip_peptide_aa`，野生型全长即 `protein_aa` 与
`protein_sequences_wildtype.fasta`：

| 列 | 含义 |
|---|---|
| `sample` / `gene` / `variant` / `consequence` / `display_class` | 事件标识。`consequence` 取 consequence 字符串中第一个经典剪接项（若有），否则取第一项；`display_class` 沿用 `variantmap` 的粗类 |
| `transcript` | 实际使用的 GENCODE 转录本 ID（含版本） |
| `protein_aa` | 该转录本野生型蛋白长度（CDS 碱基数 / 3，向下取整；CDS 不含终止密码子） |
| `exon_total` | 该转录本外显子总数（含非编码外显子） |
| `affected_exon` | 受累外显子序号，按转录本 5'→3' 方向 1-based 计（不含非编码外显子以外的偏移，即含全部外显子） |
| `protein_pos` | `stop_gained` 的终止密码子编号（VEP `Protein_position` 的首个数值） |
| `retained_frac` | 保留比例 `protein_pos / protein_aa`，保留 3 位小数 |
| `jul_dist_bp` | 终止密码子位置到最后一个外显子边界的碱基距离（见 §2.3 公式） |
| `nmd` | 50–55 nt 规则判定：`escape`（末次外显子或 `jul_dist_bp <= 55`）/ `prone`（其余） |
| `affected_exon_len` | 剪接事件受累外显子长度（bp，含 UTR 部分） |
| `frame` | 外显子跳读假设下长度模 3 判定：`in-frame`（3 整除）/ `frameshift` |
| `skip_peptide_aa` | 跳读转录本从 CDS 起点翻译到首个终止密码子的肽链长度（aa） |
| `skip_stop_aa` | 跳读肽链首个终止密码子的 0-based 密码子序号 |
| `skip_shared_aa` | 跳读肽链与野生型一致的前缀残基数 |
| `skip_alt_peptide` | 移码时跳读肽链与野生型不同的 C 端序列（单字母串）；`in-frame` 时为空 |
| `cds_hgvsc` | VEP `HGVSc`（仅剪接行） |
| `exon_codon_start` / `exon_codon_end` | 受累外显子覆盖的密码子范围（1-based，仅剪接行） |
| `hgvsp` | VEP `HGVSp`（含蛋白 ID 前缀，仅无义行） |
| `hu_protein` | VEP `SWISSPROT` / `TREMBL` 的 UniProt 登录号（去版本号） |

`structure_figures.tsv` 列定义见 §3.3。

### 1.4 参数表（config 键 ↔ 引擎 CLI ↔ 默认值）

| config 键 | 引擎 CLI | 默认 | 说明 |
|---|---|---|---|
| `program_variant`（顶层） | `analyze --program-variant` | 无（DR/Mutation 自动取 variantmap 输出） | 截短型事件来源表 |
| `sample_vep_vcf_dict`（顶层重写自 `Params.ProteinConsequence.sample_vep_vcf_dict`） | `analyze --vcf-map`（规则先写 `outdir/proteinconsequence_vcf_map.tsv`，列为 `experiment_sample_id`、`vcf`） | `{}`（必填） | 样本→VEP 注释 VCF |
| `gtf`（顶层重写） | `analyze --gtf`、`figures --gtf` | `null`（必填；流程回退 `genome_ref.gtf`） | GENCODE 注释（须含 CDS） |
| `genome.fasta` | `analyze --fasta`、`figures --fasta` | 无（必填） | 基因组 FASTA |
| `genome.fai_index` | 不传引擎；`.smk` 用作输入声明 | `fasta + ".fai"` | FASTA 索引（引擎自身按 fasta 读 .fai） |
| `structures_dir` | `figures --structures-dir` | `""`（空则跳过结构图） | AlphaFold 模型目录，匹配 `glob(<GENE>*.pdb)` 取字典序第一个 |
| `Params.ProteinConsequence.dpi` | `figures --dpi` | `300` | 输出图像分辨率 |
| `Params.ProteinConsequence.enabled` | 无（node.py 消费） | `true` | DR/Mutation 输出注册开关 |
| `Params.ProteinConsequence` 的其余键（`program_variant` / `sample_vep_vcf_dict` / `gtf` / `structures_dir`） | 无 | `""` / `{}` / `null` / `""` | DR/Mutation 配置模板里的占位；subworkflow 会把这些值注入顶层对应键（见 1.1 与 1.3 的输入表），模块 `.smk` 只读顶层键；`Params.ProteinConsequence` 下实际生效的旋钮只有 `dpi` 与 `enabled` |
| `outdir` | `--outdir` | `output/ProteinConsequence` | 产出目录 |
| `logdir` | 无（规则 log 路径前缀） | `log/group` | 日志与 benchmark 目录 |
| `ROOT_DIR` | 无（定位 `bin/proteinconsequence.py`） | `.` | 仓库根 |
| `Procedure.python3` | 无（规则解释器命令） | `python3` | 容器内解释器 |
| `env.ProteinConsequence` | 无 | 流程配置中的 SIF 路径 | 运行时容器镜像（`ProteinConsequence.yaml` 构建） |
| `resources`（流程注入） | 无 | 规则内置：analyze mem 4000 MB / figures mem 8000 MB，threads 1 | `rule_res()` 可按历史 benchmark 覆盖 |

`analyze` 子命令只有上述 5 个必填旗标；`figures` 有 `--detail --gtf --fasta --outdir`
（必填）与 `--structures-dir`、`--dpi`（可选）。

### 1.5 建模用蛋白序列（FASTA）

`analyze` 同时写出两份 FASTA，共用一套记录命名规则：
`>{gene}_{sample}_{pos}_{ref}{alt}_{WT|MUT}`，其后空格后为说明字段（基因、
`chrom:pos ref>alt`、后果、转录本、长度；`MUT` 另含 `stop_at_codon=` 或
`exon<k>_skipped frame=`）。

| 文件 | 记录 | 序列口径 |
|---|---|---|
| `protein_sequences_wildtype.fasta` | `..._WT` | 该转录本野生型蛋白全长 $L$（CDS 长度 / 3，不含终止密码子） |
| `protein_sequences_mutant.fasta` | `..._MUT` | 变异后产物：无义 = 野生型前 $p-1$ 个残基（$p$ 为终止密码子编号，如 p.Glu978Ter → 977 aa）；移码 = 前 `skip_shared_aa` 个残基 + `skip_alt_peptide`（总长 `skip_peptide_aa`）；in-frame = 野生型去掉受累外显子覆盖的密码子段（长 `skip_peptide_aa`） |

两份 FASTA 与明细表逐行对应（同 9 个事件），header ID 不含空格，可直接作为
ColabFold/ESMFold 的批量输入；建模后 PDB 可用作图替换 `structure_<GENE>.png`
的右侧产物面板。

### 1.6 运行

模块测试（结果与日志写在外置目录，不污染仓库）：

```bash
python run_module.py -m ProteinConsequence --config <module_config.json> \
    -t 2 --sdm --singularity-args "-B /data/16T -B <scratch_dir>"
```

直接调用引擎（等同两条规则的命令）：

```bash
python3 bin/proteinconsequence.py analyze \
  --program-variant /data/16T/luosg/results/22/DR/DNA/stability/variantmap/variantmap_program_variant.tsv \
  --vcf-map out/proteinconsequence_vcf_map.tsv \
  --gtf /data/16T/Database/Reference/mouse/GENCODE/GRCm39/gencode.vM38.primary_assembly.basic.annotation.gtf \
  --fasta /data/16T/Database/Reference/mouse/GENCODE/GRCm39/GRCm39.primary_assembly.genome.fa \
  --outdir out

python3 bin/proteinconsequence.py figures \
  --detail out/variant_consequence_detail.tsv \
  --gtf /data/16T/Database/Reference/mouse/GENCODE/GRCm39/gencode.vM38.primary_assembly.basic.annotation.gtf \
  --fasta /data/16T/Database/Reference/mouse/GENCODE/GRCm39/GRCm39.primary_assembly.genome.fa \
  --structures-dir /data/16T/Database/Reference/mouse/AlphaFold \
  --dpi 300 --outdir out
```

`analyze` 若在输入表中找不到任何截短型事件会直接报错（`ValueError: No truncating
event ...`），不产出空表；`figures` 无剪接事件时报错（阅读框图要求至少一个经典剪接
事件）；有事件但 `structures_dir` 内一个模型都没匹配到也报错（`No structure model
matched ...`）。

## 2. 核心口径 — 从输入到表里的一个数

字段符号映射（正文用符号，表字段用代码样式）：`protein_aa` → $L$、`protein_pos` →
$p$、`retained_frac` → $r$、`affected_exon` → $k$、`exon_total` → $N$、`jul_dist_bp` →
$d$、`affected_exon_len` → $e$、`skip_shared_aa` → $s$、`skip_peptide_aa` → $m$。

1. **事件集合**：`display_class == "nonsense"` 的（即 `stop_gained`），或 `consequence`
   按 `&` 拆分后含 `splice_acceptor_variant` / `splice_donor_variant` 的行。`splice_region`
   等弱注释不入；`display_class=splice` 表类中的非经典项被排除。
2. **转录本选择**（`pick_transcript`，优先级固定）：
   ① VEP CSQ `Feature`（去版本号）在 GENCODE 中按基础 ID 命中 → 用该转录本；
   ② 否则用该基因带 `Ensembl_canonical` 标签的转录本；
   ③ 否则取 CDS 最长者。
   选中后所有外显子序号、蛋白长度、跳读序列都按该转录本计算。
3. **无义变异**（`stop_gained`）：
   $$r = \frac{p}{L}, \qquad L = \left\lfloor \frac{\sum_j |\text{CDS}_j|}{3} \right\rfloor, \qquad L_{\text{product}} = p - 1$$
   $p$ 为 VEP `Protein_position`（被终止密码子替换的残基编号），故 `retained_frac` 是
   **截断位点占野生型的比例**，而实际产物长度为 $p-1$（如 p.Glu978Ter → 977 aa；
   p.Ser543Ter → 542 aa）。
   $k$ 为变异基因组位点落入的外显子在 5'→3' 外显子列表中的名次；$d$ 为终止密码子到
   末次外显子边界的碱基数：正链 $d = (\text{last\_exon.start}-1) - p_{\text{genomic}}$，
   负链 $d = p_{\text{genomic}} - (\text{last\_exon.end}+1)$。`nmd` 判定：$k = N$ 或
   $d \le 55$ → `escape`，否则 `prone`（50–55 nt 规则取 55 nt 上限）。
4. **经典剪接**（`splice_acceptor_variant` / `splice_donor_variant`）：
   - $k$：变异位点距受体/供体边界 ≤ 3 bp 的外显子（正链受体 = exon.start−1，
     供体 = exon.end+1；负链相反），取第一个命中者；
   - $e$：该外显子全长（含 UTR）；
   - `frame`：$e \bmod 3 = 0$ → `in-frame`，否则 `frameshift`；
   - `exon_codon_start` / `exon_codon_end`：该外显子与 CDS 重叠区间换算成 1-based
     密码子号（外显子 3' 端 UTR 不计入）；
   - 跳读肽链：把该转录本的**第 $k$ 个外显子整段去掉**，其余外显子按转录方向拼接
     （负链逐段反向互补），从 CDS 起点偏移 `cds_offset` 起截取后按标准密码子表翻译，
     到首个终止密码子（TAA/TAG/TGA）为止；`skip_peptide_aa` = 终止前肽链长度 $m$，
     `skip_stop_aa` = 终止密码子的 0-based 密码子序号；`skip_shared_aa` = 与野生型
     肽链逐位比较的相同前缀长度 $s$；仅当 `frameshift` 时写 `skip_alt_peptide`
     （跳读肽链第 $s+1$ 位起的余下残基）；`in-frame` 时该列留空。

**单事件数值示例**（Gmnn，LCDM-5，13:24940582 C>A，`splice_donor_variant`）：
转录本 `ENSMUST00000110382.9`；$N=7$、$k=4$、$e=136$ bp → $136 \bmod 3 = 1$ →
`frameshift`；`exon_codon_start`=44、`exon_codon_end`=89；去掉 exon 4 后重建转录本，
翻译到停：$m=65$ aa、`skip_stop_aa`=65、$s=43$、`skip_alt_peptide` 长度 22
（`RTHLLSIGKKWQSSGGKLSTKR`），即 43 aa 同野生型 + 22 aa 新 C 端，野生型为 206 aa。

**单事件数值示例**（Herc2，2iL-5，7:55749853 C>A，`stop_gained`）：$L=4836$、
$p=543$ → $r=543/4836=0.112$；`affected_exon`=13/93；$d=130754$ bp > 55 → `prone`；
`hu_protein`=Q4U2R1。

## 3. 结果解读（怎么读）

### 3.1 `readingframe_<GENE>.png`（每个基因一张，图像结构与元件含义）

整体：每个有截短事件的基因一张 6.1 in 宽的图（高度随该基因事件数，每事件 2.45 in）；
同基因的无义 / 经典剪接事件各占一块，自上而下排列（顺序同明细表）；
剪接块的两行是 `wild type` / `exon skipped`，无义块的两行是 `wild type` / `mutant`
（`mutant` 行把目标密码子换成深红终止密码子），其余元件与配色见下表；块左上有分块字母
`A, B, C …` 与标题（基因 / 后果类型 / `HGVSc` / 野生型长度）。每块主体是一个横向
密码子格：上行 `wild type`，下行 `exon skipped`；两行同一竖列位置对齐（同一位置
的密码子在一列），竖直虚线标出外显子连接处。

| 元件 | 颜色/形态 | 含义 |
|---|---|---|
| 灰色密码子格 | 浅灰底（`#F2F2F2`）+ 3 个碱基字母 + 下方 1 个氨基酸字母 | 野生型与跳读产物**共同**的密码子（同一位点、同一序列） |
| 橙色密码子格 | 淡橙底（`#FDE3C8`）+ 棕色字 | 野生型中落在受累外显子内的密码子（将被跳掉/移位） |
| 红色密码子格 | 淡红底（`#F7D4CB`）+ 红字 | 跳读后与野生型同位点不同的新密码子（移码框） |
| 深红密码子格 | 深红底（`#B2182B`）+ 白字 + `*` | 跳读肽链第一个终止密码子 |
| 橙色/灰色块（矩形） | 文本 `exon k aa x–y`（in-frame）/ `deleted n aa`（带斜线纹理，跳读行） | 被跳外显子整体占位；标出其覆盖的密码子范围或缺失残基数 |
| `…` 块 | 白底薄矩形 | 序列省略（野生型终止位置与跳读后果之间的间隔） |
| 行末注释 `→ 206 aa` / `→ ends: 65 aa` / `→ 3004 aa` | 黑字小字 | 野生型长度 / 跳读产物长度 |
| 块底说明文字 | 2–3 行英文 | `frame` 与后果的一句话解释（in-frame 说明删除密码子范围；frameshift 说明移位碱基数、从第 $s$ 个密码子起改变、终止位置与长度） |
| 分类标签（行左侧） | `wild type` / `exon skipped` | 上行野生型、下行外显子跳读产物 |
| 连接线标签 | 虚线顶 `exon k-1 \| exon k`、底 `exon k-1 \| exon k+1` | 说明上行/下行该处对应的外显子边界；移码行还标出受累外显子覆盖的密码子范围 |

看图要点：颜色只编码“同野生型 / 出自被跳外显子 / 移码后改变 / 终止”，不代表
表达量或概率；`probe:readingframe issues: 0` 为出图文字重叠/出画布自检通过。

### 3.2 `structure_<GENE>.png`（图像结构与元件含义）

每个命中 AlphaFold 模型的基因一张，5.8×3.0 in（`dpi` 默认 300），两面板 + 标题行 +
底部说明与三色图例：

- **左 `A` wild-type model**：AlphaFold 模型全长的卡通图；灰色（`#BDBDBD`）为
  终止密码子之前的保留段；半透明红（`#D6604D`，透明度约 0.35）为终止后丢失段
  （移码事件为被改变的 C 端段）。
- **右 `B` product after the change**：把同一模型截到 1..`cutoff_aa` 后的保留段
  （青色/teal），单独重新 orient 渲染；不是重新预测的突变体结构，也不是缺失段
  的折叠。
- **标题行**：`<GENE> <HGVSp> · <pct>% retained`；移码事件为
  `frameshift at aa <s+1> · <m> aa peptide`。
- **底部说明**：无义写 `product: residues 1-<cutoff> (<pct>% of wild type),
  <L-cutoff> residues lost`；移码写产物残基组成（`1-s + <alt> new residues,
  <m> aa total`）并给出新 C 端氨基酸序列全文，同时注明结构面板只画 1..s。
- **图例**：retained（灰）/ lost after the stop (or altered by the frameshift)（红）/
  product model（青）。

同基因多个事件：`cutoff_aa` 取该基因所有无义事件 `protein_pos - 1` 的最小值
（图面按最靠前的截短画），`variants` 列列出全部事件；移码优先于无义（若基因同时有移码，
按移码的 `skip_shared_aa` 作 cutoff）。

### 3.3 `structure_figures.tsv`

| 列 | 含义 |
|---|---|
| `gene` | 基因名 |
| `file` | 对应 PNG 文件名（`structure_<GENE>.png`） |
| `label` | 图内标题标签（HGVSp · 保留百分比，或移码标注） |
| `cutoff_aa` | 保留段末位残基编号（结构面板截断点；无义 = `protein_pos - 1`） |
| `protein_aa` | 该转录本野生型蛋白长度 |
| `sequence_change` | 无义为 `L -> cutoff aa`；移码为新 C 端序列（单字母串） |
| `variants` | 该基因汇总的事件列表，`sample:variant`，`;` 分隔 |

### 3.4 `readingframe_figures.tsv`

| 列 | 含义 |
|---|---|
| `gene` / `file` | 基因名与对应 PNG（`readingframe_<GENE>.png`） |
| `sample` / `variant` / `consequence` / `transcript` | 事件标识与所用转录本 |
| `wildtype_aa` | 野生型蛋白长度 |
| `product_aa` | 外显子跳读产物肽链长度（`skip_peptide_aa`） |
| `frame` | `in-frame` / `frameshift`；无义事件记 `nonsense`（`product_aa = 密码子编号 - 1`） |

## 4. 算法原理与生物学意义

### 4.1 实现细节

- **坐标与链方向**：外显子列表按基因组升序存储；转录方向由 `strand` 决定（负链
  外显子顺序取反，每段取反向互补）。`cds_offset` 为从转录本 5' 端起第一个 CDS 碱基
  的偏移（正链取 `CDS[0].start`，负链取 `CDS[-1].end`，逐外显子累计）。
- **VEP CSQ 解析**：逐行扫描 `<sample>.vep.vcf`，仅保留 `CANONICAL=YES` 或
  `MANE=YES` 的 CSQ 条目；键为 `(sample, chrom, pos, ref, alt)`（染色体统一补
  `chr` 前缀，多等位取第一个 ALT）。
- **基因组随机访问**：引擎内 `Fasta` 类读 `.fai` 建索引，按需取区间序列；不依赖
  pysam。跳读转录本重建 = 去掉第 $k$ 个外显子后按转录方向拼接 + 从 CDS 起点截取
  + 标准遗传密码表翻译（遇 TAA/TAG/TGA 停）。
- **结构渲染**：`_render_structure` 用 pymol（`pymol-open-source`）无头渲染：
  `cartoon` 表示，`ray_opaque_background=0`，`ray 900×900`；产物面板先
  `remove resi cutoff+1-9999` 再 `orient`。单基因出图前用 `tmpdir` 存两张中间 PNG，
  matplotlib 合成面板并叠图例/文字。
- **图面自检（强制）**：`_probe()` 在保存前检查所有可见文本/刻度标签的包围盒两两
  重叠与出画布（边距 3 px），打印 `[probe:<tag>] issues: N`；`issues` 非 0 即需修版。
- **资源**：`analyze` 默认 `mem_mb=4000`、`figures` 默认 `mem_mb=8000`，threads 1；
  实际可由流程 `resources` / `rule_res()` 按 benchmark 覆盖。`analyze` 在本数据集
  9 个事件上约 2 s；`figures`（pymol 渲染 12 次）约 6 min（1 核）。
- **排序**：输出表按 `gene, sample, variant` 字典序；阅读框图按基因首次出现顺序出图（明细表已按基因排序），同基因内块顺序同明细表；
  结构图清单顺序为事件首次出现的基因顺序（`OrderedDict`）。

### 4.2 生物学意义

截短型变异（无义 SNV 与经典剪接位点变异）通常导致蛋白产物截短或移码，是
loss-of-function 的主要来源之一。本模块把 VEP 的序列后果落到三个可核查的层面：
① 转录本层面（受累外显子、提前终止位置与末次外显子连接的距离）——距末次连接
超过 50–55 nt 的提前终止密码子通常触发无义介导降解（NMD），据此给出
`prone/escape` 的序列学分类；② 肽链层面（外显子跳读假设下的长度、移码后新 C 端
序列）——直接展示阅读框是否保持、若移位则新的 C 端由什么残基组成；③ 结构层面
（AlphaFold 模型上保留/缺失区段）——把截短映射到三维折叠的保留与丢失区域，用于
判断关键结构域或折叠核是否被移除。读数连接到 DNA 损伤应答、同源重组修复、纺锤体
检查点、复制许可等基因组稳定性通路的核心蛋白时，截短造成的功能域丢失可作为
“候选功能后果”的定性证据；但本模块只给序列与结构层面的推断，NMD 是否发生、
蛋白是否稳定、通路活性是否改变都需要 RT-PCR / 蛋白 / 功能实验验证，不能由本
模块单独下机理结论。

## 5. 局限与已知问题

- **无义阅读框块**：按所选转录本的密码子编号绘制；当 VEP 注释转录本不在本地 GTF、回退到其他转录本时（如 Blm），
  块标题仍显示 VEP HGVSp（如 p.E978*），图中 codon 编号为回退转录本编号并在说明里同时注明
  `(transcript codon X; VEP codon Y)`，`product_aa` 按回退转录本计算。
- **外显子跳读假设**：剪接后果按“受累外显子整段跳过”预测；真实产物可能是内含子
  保留、隐蔽剪接位点激活或部分跳跃，需 RT-PCR / 长读长测序确认。
- **NMD 只是序列规则**：`nmd` 为 55 nt 规则判定，不等于已测定的降解；不同组织/
  无义介导降解效率有差异。
- **VEP 转录本与本地 GTF 版本不一致的风险**：VEP 缓存版本（如 Ensembl 116）的
  转录本可能不在 GENCODE vM38 中，此时按 §2 规则回退到 `Ensembl_canonical`，蛋白
  编号可能与 VEP `HGVSp` 不同步。实例：Blm 的 VEP 转录本 `ENSMUST00000554612.1`
  （1416 aa，p.Glu978Ter）不在 GENCODE vM38 中，回退到 `ENSMUST00000170315.3`
  （1419 aa），其编号与 VEP 相差 4 个残基；下游引用 `protein_pos`/`protein_aa`
  时应核对 `transcript` 与 `hgvsp` 的蛋白 ID 是否一致，不一致以 VEP 注释口径为准
  （或把 GTF 换为与 VEP 缓存同版本的注释）。
- **移码的新 C 端没有结构模型**：结构面板右图仅为保留段（1..cutoff）的截断模型，
  移码新 C 端只给序列。
- **AlphaFold 模型限制**：无模型的长蛋白（超过 AF DB 建模上限，如 Herc2 4836 aa、
  Ranbp2 3053 aa 等）不出面板（`[structure] no model for <gene>`）；低置信度无序区
  （如 Cep131、Cep250 的部分卷曲螺旋）在图上形状不可解读为“折叠结构”，仅表示
  区段归属。
- **`display_class=splice` 的弱注释**：只取经典受体/供体（±1/±2 位点）；
  `splice_region_variant` 等不入表。
- **生物学重复有限**：本模块给事件级分类，不做样本间统计；每基因每样本
  单个等位事件，不能据此推断克隆频率或选择。
- **已知输出退化**：若目标基因所有事件都没有本地 AlphaFold 模型，`figures` 会因
  manifest 为空报错——需在 `structures_dir` 补模型或清空该参数只出阅读框图。

## 6. 参考文献

- McLaren W, et al. The Ensembl Variant Effect Predictor. *Genome Biology*,
  2016, 17:122. doi:10.1186/s13059-016-0974-4
- Frankish A, et al. GENCODE reference annotation for the human and mouse genomes.
  *Nucleic Acids Research*, 2019, 47(D1):D766–D773. doi:10.1093/nar/gky955
- Jumper J, et al. Highly accurate protein structure prediction with AlphaFold.
  *Nature*, 2021, 596:583–589. doi:10.1038/s41586-021-03819-2
- Varadi M, et al. AlphaFold Protein Structure Database: massively expanding the
  structural coverage of protein-sequence space with high-accuracy models.
  *Nucleic Acids Research*, 2022, 50(D1):D439–D444. doi:10.1093/nar/gkab1061
- Nagy E, Maquat LE. A rule for termination-codon position within intron-containing
  genes: when nonsense affects RNA abundance. *Trends in Biochemical Sciences*,
  1998, 23(6):198–199. doi:10.1016/S0968-0004(98)01208-0
- Lindeboom RGH, et al. Towards a computational model of NMD. *Nature Genetics*,
  2016, 48:1112–1118. doi:10.1038/ng.3644
