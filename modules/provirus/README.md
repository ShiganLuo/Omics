# provirus — 候选 ERV 位点结构 DNA 层验证

两种入口二选一:**候选位点清单**(loci TSV,`Params.provirus.loci_tsv`,优先)或
**家族对派生**(`ltr_family`+`int_family`,从 rmsk 全基因组派生近完整 LTR-int-LTR 簇;
loci_tsv 省略时启用)。两条入口共用下游:侧翼 megablast 桥接到比对侧
组装坐标,再用 Fiber-seq 长读逐位点验证结构真实性,并对共有序列 ORF 块做完整性
分级,输出三张核心图(纤维验证、基因级损伤、逐位点真实元件结构)。
位点清单可由 tescreen 模块产出(RNA 层证据链判别的分级候选)。

模块只消费 subworkflow 传入的 config;所有逻辑在 `bin/*.py` 引擎中。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `Params.provirus.loci_tsv` | **候选位点清单(唯一入口)**:TSV,表头必含 `locus_id, chrom, start, end, family`;可选 `copy_id`(代表拷贝)、`category`(类别列)。`family` 列须全等于 `int_family`(一家族一个 run);chrom 可带或不带 `chr` 前缀;坐标 1-based。 |
| `rmsk_gtf` | 注释侧 RepeatMasker TE GTF(int 段定位与元件结构;contig 命名 = 注释组装) |
| `te_lib`(可选) | 家族共识序列库。**省略时按 `int_family` 从 `assests/consensus_map.tsv` 解析数据库路径**(HERVK-int→rhesus_te_lib.fa;MacERV*→famdb/repbase_macerv.fa),无需逐 run 配置 |
| `Params.provirus.gene_map`(可选) | 基因解剖图 TSV。省略时用 `assests/gene_maps/<int_family>.tsv` 内建图;解析到才会生成基因级损伤图 |
| `mm10_fasta` | 注释侧基因组 FASTA(侧翼序列提取) |
| `t2t_fasta` | 比对侧基因组 FASTA(侧翼 megablast 靶;BAM 必须比对到该组装) |
| `te_lib` | famdb TE 库 FASTA(前病毒家族共有序列,ORF 分级参照) |
| `sample_bams` | sample_id → fiber-seq FIRE BAM(形态 B:值由上游比对 config 的 outdir f-string 拼出;键为纯 sample_id) |
| `lifted_bed`(可选) | 比对侧 TE 元件投影 BED(仅作桥接交叉核对列) |
| `Params.provirus.per_copy_tsv`(可选) | 逐拷贝位置注释表(copy_id + primary_category 列,可由 teposition 模块产出),填充位点类别列;缺省 NA |

### 1.2 输出

```
{outdir}/
  provirus_loci.tsv                  # 位点表(注释侧坐标)
  provirus_locus_names.tsv           # locus_id → 代表拷贝名
  provirus_flanks.bed                # 桥接用侧翼窗口
  provirus_loci_t2t.tsv              # 桥接后的比对侧坐标 + lift 交叉核对
  provirus_fiber_reads.tsv           # 位点 × 样本 判定主表
  provirus_spanning_molecules.tsv    # 跨越分子覆盖明细
  provirus_fiber_validation.{fmt}    # 图 1:覆盖矩阵 + 单分子覆盖
  provirus_orf_completeness.tsv      # 位点 × ORF 块完整性
  provirus_gene_damage.tsv           # 位点 × 基因(gag/pro/pol/env+LTR)损伤表
  provirus_gene_damage.{fmt}         # 图 2:共识基因解剖条 + 损伤矩阵
  provirus_element_structure.tsv     # 全部元件的家族/拷贝/偏移/链向
  provirus_element_structure.{fmt}   # 图 3:逐位点真实元件结构
  provirus_*.sh                      # 各规则无时间戳回执
```

### 1.3 参数

| config 键 | 引擎 CLI | 默认 | 说明 |
|---|---|---|---|
| `enabled` | — | false | 节点门(node.py 注册;false = 接线但不出产物) |
| `loci_tsv` | `--loci-tsv` | — | 候选位点清单 TSV(见 §1.1);给出时走候选入口,省略时走家族对入口 |
| `ltr_family` | `--ltr-family` | — | 家族对入口:配对 LTR 家族(逗号并列=集合) |
| `min_int_bp` | `--min-int-bp` | 5000 | 家族对入口:近完整判据(簇内 int 合计长度) |
| `cluster_gap` | `--cluster-gap` | 1000 | 家族对入口:相邻元件间隙 ≤ 此值归同簇 |
| `solo_copies` | `--solo-copies` | [] | 家族对入口:追加 solo int 拷贝号 |
| `int_family` | `--int-family` | —(必填) | 内部区家族(如 HERVK-int);loci 表 family 列须与其一致 |
| `consensus_id`(可选) | `--consensus-id` | 内建映射 | 共识记录 id;省略时由 `assests/consensus_map.tsv` 按 int_family 解析 |
| `per_copy_tsv` | `--per-copy-tsv` | — | 位点类别填充表(可选) |
| `gene_map` | `--gene-map` | — | 基因损伤层的家族基因图 TSV(可选;列 = gene/orf_block/cons_start/cons_end,LTR 行后两列留空;`# key: value` 注释携带 family_label/int_len/ltr_label/ltr_len 供图面文本;缺省 = HERVK-K113 锚定图,非 HERVK 家族必须提供) |
| `sample_notes` | `--sample-notes` | — | JSON:sample_id → 备注串(判定主表) |
| `sample_order` | `--sample-order` | — | 图 1 样本显示顺序(逗号) |
| `sample_label` | `--sample-label` | — | JSON:sample_id → 图 1 显示名 |
| `flank_pad` | `--flank-pad` | 500 | 跨越判据:位点两侧翼各覆盖碱基数 |
| `fetch_pad` | `--fetch-pad` | 2000 | BAM fetch 窗口 |
| `consensus_id` | `--consensus-id` | —(必填) | te_lib 中共识记录 id(如 `HERVK#LTR/ERVK`) |
| `formats` | `--format`(可重复) | png, svg | 图格式(matplotlib savefig 全集) |
| `dpi` | `--dpi` | 300 | 位图分辨率;矢量忽略 |

直接调用示例(与规则回执同形):

```bash
apptainer exec --bind /data/16T <fiberseq.sif> \
  python modules/provirus/bin/assess_fiber_reads.py \
  --loci-tsv provirus_loci_t2t.tsv \
  --sample-bams '{"s1": "/path/s1.bam", "s2": "/path/s2.bam"}' \
  --out-tsv provirus_fiber_reads.tsv --out-molecules provirus_spanning_molecules.tsv
```

blast 步骤(桥接、ORF)的规则直接在 blast 环境(`env.provirus_blast` SIF,含
python3 + makeblastdb/blastn)内运行、直调 blast 工具;引擎的 `--blast-sif`
仅用于在裸环境直跑时套 apptainer 壳(缺省 = 直调 PATH)。

### 1.4 规则

`provirus_loci` → `provirus_bridge` → `provirus_reads` → `provirus_fiber`;
`provirus_loci` → `provirus_orf` → `provirus_damage`;`provirus_loci` →
`provirus_elements`;`provirus_result` 聚合(收尾规则,无工作)。

运行模式:回执为裸引擎命令(`python bin/<engine>.py ...`),容器化由规则
`container:` 指令承担——`--sdm apptainer` 时 snakemake 把 shell 执行包进
对应 SIF(bridge/orf 为 centromere.sif,其余 fiberseq.sif);
`--conda-prefix` 模式走本模块 yaml conda 环境(含 blast)。回执内不得再包
一层 `apptainer exec`(镜像内无 apptainer 二进制,嵌套必死 127)。

## 2. 结果解读(三张图)

- **图 1 `provirus_fiber_validation`**:Panel A = 样本 × 位点覆盖矩阵(格内
  `a/b` = 全长覆盖分子数/总跨越分子数,颜色 = 覆盖度中位数);Panel B = 单分子
  覆盖分布(双峰即结构多态等位基因)。
- **图 2 `provirus_gene_damage`**:顶部 = 家族共有序列基因解剖条(5'LTR—gag—
  pro—pol—env—3'LTR,坐标为共有序列坐标);下方矩阵 = 每位点每基因的损伤等级
  (intact/frameshifted/disrupted/partial/absent,格内数字 = 提前终止/移码数)。
- **图 3 `provirus_element_structure`**:x = 位点(代表拷贝名),y = 位点内偏移
  (kb);色块 = rmsk 注释元件(LTR 家族橙、int 家族蓝、其它灰),按真实坐标等比;
  白字 5'/3' 按链向。

## 3. 算法原理

**分析单位 = 位点(聚簇),不是注释行**。rmsk 的一行不是"一个转座子",
而往往只是"一次插入的一片":完整前病毒至少拆成 3 行(5'LTR / int /
3'LTR),退化拷贝被后续插入与重组打得更碎(一次插入的注释残骸可由
许多行拼成)。本模块的问题("该插入在个体长读上是否真实/完整")
只在插入整体上可表述——所以先聚簇再分析:

- 验证量在位点级:纤维判定、桥接侧翼(取 span 外 3 kb,须罩住整个
  插入)都定义在插入跨度上;对单条片段问"完整吗"永远是"部分";
- ORF 分级的输入是 span 内全部 int 段的拼接序列(碎片逐段评级全部
  都是 partial,"还剩多少 int"测不出);
- "近完整"(两端配对 LTR)只在整体上定义,单片段没有两端;
- 不聚簇则一次插入拆成多个"位点"重复计数,且百 bp 级碎片泛滥
  (死对照家族注释中位长仅 128-150 bp)。

cluster_gap(1000 bp)量级依据:打断元件的插入/缺口多为几 bp 到几百
bp;间隙 >1 kb 更可能是两次独立插入,不应并位。tescreen 侧
merge_gap(100 bp)同理,为转录证据层的更紧合并。纯长度分布统计
(如片段级"≥6 kb 拷贝数")则应按注释行统计,两个口径互不包含、
不可直接对数。

0. **内建资源解析**:模块启动时读 `assests/consensus_map.tsv`(int_family→数据库 fasta+记录 id)与 `assests/gene_maps/<int_family>.tsv`(基因解剖图)。config 显式给出的 `te_lib`/`consensus_id`/`gene_map` 优先。基因图来源:HERVK-int = K113 锚定图(gag/pro/pol/env);MacERV1/3 = 同源转移核心段——以 ERV1 参考家族(ERV24_Prim/ERV24B_Prim)翻译 ORF 为 query 对家族共识 tblastn(e≤1e-3),取 gag/pro-pol/env 的保守核心命中区间为基因 span(保守区间,非全长 ORF;gag/env 的可变末端不含在内)。

1. **位点装载**(load_loci,候选入口):读入 loci 清单,校验 family 一致性;
   扫描 rmsk GTF 取每位点 span 内的全部注释元件(跨相邻位点时按最大重叠
   归属),统计 int 段数/合计长度与**非本家族 LTR 类元件数**(n_ltr =
   class_id 为 LTR 且 family ≠ int_family 的行——rmsk 中 ERV int 行本身
   class_id 也是 LTR,必须排除本家族 int 段;该数是"span 内旁邻/外来 LTR
   残段",非完整 5'/3'LTR 判定,后者属 census 入口);写出下游三件套
   (loci 表、名字表、3 kb 外/300 bp 内侧翼 BED)。位点 span 内无 int 段
   → 报错点名。
1b. **家族对派生**(derive_loci,仅当 loci_tsv 缺省 = census 入口):rmsk
   GTF 的 LTR/int 行按坐标排序链式聚簇(相邻间隙 ≤ cluster_gap;ltr_family
   逗号并列家族集内所有 LTR 行参与);近完整 = 簇首尾均为集合内 LTR 且簇内
   int 合计 ≥ min_int_bp;n_ltr 按簇内集合家族 LTR 行计数(配对语义)。
2. **坐标桥接**(resolve_t2t):位点两端外侧取唯一侧翼序列(避开 300 bp 边缘),
   megablast(evalue 1e-10)到比对侧组装;接受条件:命中长度 ≥90% 侧翼长、
   bitscore 最优、唯一性 = 无其它染色体命中且同染色体无 >10 kb 远端次优;
   T2T 跨度 = 两翼内侧命中边缘之间;lifted bed 元件计数仅作交叉核对。
3. **纤维验证**(assess_fiber_reads):逐位点 × 样本取 primary 比对 reads(去重),
   跨越 = 覆盖两侧翼各 ≥ flank_pad;complete = 覆盖 ≥95% 且最大内部缺口 ≤50 bp;
   verdict:complete 分子 ≥ max(2, 50%×spanning) → carried-complete。
4. **ORF 分级**(assess_orf):共有序列 3 个正链读框扫 ≥300 bp 无终止的 ORF 块;
   每位点 int 段按坐标拼接后 blastn(evalue 1e-5)对共有序列;逐块计覆盖/移码
   (非 3n 缺口)/提前终止(首个移码前的共有读框终止);cov<0.80 uncalled,
   0 终止 0 移码 intact,≥1 终止 disrupted,仅移码 frameshifted。
5. **基因损伤**(map_gene_damage):ORF 块按共有序列坐标归属 gag/pro/pol/env,
   归属表由 `gene_map` TSV 提供(env 可由参考蛋白 tblastn 锚定,其余按顺序/
   尺寸/移码架构推定并在交付文档标注"推定");LTR 以家族共有长度记;
   等级取块内最差。损伤图格内计数 = 提前终止 / 移码事件(定义同上;
   提前终止 = 首个移码前沿共识读框走出的终止密码子,移码引入后的乱码不计),
   NA = 该位点此基因无 ORF 行(无 HSP 或 cov<0.80);LTR 格 present =
   LTR 计数 ≥2(census 入口按配对家族,候选入口按 span 内非本家族 LTR
   类元件),none = 无;行序 = 按六列状态签名聚类,结构相似的位点相邻。
   缺省 gene_map = HERVK-K113 锚定图,非 HERVK 家族必须提供。
6. **元件结构**(plot_element_structure):取与位点跨度相交的全部 rmsk 注释行
   (裁到边界)按真实坐标等比绘制;5'/3' 按最大 int 拷贝链向。

生物学意义:该模块把"注释里的前病毒"变成"个体 DNA 上验证过的前病毒"——
位点是否真实存在(长读连续跨读)、结构是否与共有序列一致(ORF 完整性)、
注释结构本身长什么样(真实元件组成)。样本间对比观察的是携带状态与结构
多态(如杂合缺失/重排等位基因),不是表达活性;表达层证据属 scRNA 侧模块
(teposition),两层互补不互替。

## 4. 参考文献

- RepeatMasker: Smit AFA, Hubley R, Green P. RepeatMasker Open-4.0. repeatmasker.org
- Fiber-seq FIRE 调用与判读:模块 fiberbrowser/fibertools 文档及 Vermeersch et al.,
  Fiber-seq (2022/2024 系列)。
- blastn/megablast: Camacho C et al., BLAST+, BMC Bioinformatics 2009.
