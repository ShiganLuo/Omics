# provirus — 候选 ERV 位点结构 DNA 层验证

两种入口二选一:**候选位点清单**(loci TSV,`Params.provirus.loci_tsv`,优先)或
**家族对派生**(`ltr_family`+`int_family`,从 rmsk 全基因组派生近完整 LTR-int-LTR 簇;
loci_tsv 省略时启用)。两条入口共用下游:侧翼 megablast 桥接到比对侧
组装坐标,再用 Fiber-seq 长读逐位点验证结构真实性,并对共有序列 ORF 块做完整性
分级,输出两张核心图(纤维验证、逐位点真实元件结构);位点开启
`Params.provirus.allele_structure.loci` 时,另出该位点的读段组装等位基因
结构图(全前病毒坐标)。
位点清单可由 tescreen 模块产出(RNA 层证据链判别的分级候选)。

模块只消费 subworkflow 传入的 config;所有逻辑在 `bin/*.py` 引擎中。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `Params.provirus.loci_tsv` | **候选位点清单(唯一入口)**:TSV,表头必含 `locus_id, chrom, start, end, family`;可选 `copy_id`(代表拷贝)、`category`(类别列)。`family` 列须全等于 `int_family`(一家族一个 run);chrom 可带或不带 `chr` 前缀;坐标 1-based。 |
| `rmsk_gtf` | 注释侧 RepeatMasker TE GTF(int 段定位与元件结构;contig 命名 = 注释组装) |
| `te_lib`(可选) | 家族共识序列库。**省略时按 `int_family` 从 `assests/consensus_map.tsv` 解析数据库路径**(HERVK-int→rhesus_te_lib.fa;MacERV*→famdb/repbase_macerv.fa),无需逐 run 配置 |
| `Params.provirus.gene_map`(可选) | 基因解剖图 TSV。省略时用 `assests/gene_maps/<int_family>.tsv` 内建图;仅作 ORF 分级的基因归属注释 |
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
  provirus_element_structure.tsv     # 全部元件的家族/拷贝/偏移/链向
  provirus_element_structure.{fmt}   # 图 2:逐位点真实元件结构
  provirus_*.sh                      # 各规则无时间戳回执
  alleles/<locus>/                   # 仅 Params.provirus.allele_structure.loci 非空
    <sample>.reads.fa / .reads.tsv   #   位点读段 FASTA + 逐读段 TSV
    <sample>.p_ctg.fa                #   hifiasm 主 contig
    <sample>.locus_query.fa          #   位点查询序列(T2T span ± query_pad)
    <sample>.windows.fa / .windows.tsv  # 等位基因窗口 FASTA + 命中表
    allele_windows.fa                #   全部样本窗口合并(打分输入)
    allele_windows_vs_provirus.blast.tsv  # 窗口 × 全前病毒 blastn 原始输出
    provirus_allele_structure.tsv    #   等位基因 × 基因结构分值表
    provirus_allele_blocks.tsv       #   逐 HSP 比对块(含 LTR 侧判定)
    provirus_allele_structure.{fmt}  #   读段组装等位基因结构图
  alleles/reference/                #   未配置 full_provirus_* 时由模块构建
    <int_family>_full_provirus.fa   #     家族共识 LTR+int+LTR 参考
    <int_family>_full_provirus.gene_map.tsv  # 全前病毒坐标基因图
  provirus_allele_structure.tsv     # 任务级:全部位点结构分值表(首列 locus_id)
  provirus_allele_blocks.tsv        # 任务级:全部位点比对块(首列 locus_id)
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
| `consensus_id`(可选) | `--consensus-id` | 内建映射 | te_lib 中的 int 共识记录 id(如 `HERVK#LTR/ERVK`);省略时由 `assests/consensus_map.tsv` 按 int_family 解析。位点实际亚家族与默认共识不符时显式覆盖(见 §3 末) |
| `per_copy_tsv` | `--per-copy-tsv` | — | 位点类别填充表(可选) |
| `gene_map` | `--gene-map` | — | ORF 分级基因归属用的家族基因图 TSV(可选;列 = gene/orf_block/cons_start/cons_end,LTR 行后两列留空;`# key: value` 注释携带 family_label/int_len/ltr_label/ltr_len 供图面文本;缺省 = HERVK-K113 锚定图,非 HERVK 家族必须提供;亚家族与默认共识不符、或目标亚家族无校订图需投影时,按 §3 末「参考序列的选择与构建」另给) |
| `sample_notes` | `--sample-notes` | — | JSON:sample_id → 备注串(判定主表) |
| `sample_order` | `--sample-order` | — | 图 1 样本显示顺序(逗号) |
| `sample_label` | `--sample-label` | — | JSON:sample_id → 图 1 显示名 |
| `flank_pad` | `--flank-pad` | 500 | 跨越判据:位点两侧翼各覆盖碱基数 |
| `fetch_pad` | `--fetch-pad` | 2000 | BAM fetch 窗口 |
| `formats` | `--format`(可重复) | png, svg | 图格式(matplotlib savefig 全集) |
| `dpi` | `--dpi` | 300 | 位图分辨率;矢量忽略 |
| `allele_structure.loci` | `--locus-id`(逐位点规则) | [] | 读段组装结构层的位点清单(locus_id 取自 `provirus_loci_t2t.tsv`);空 = 该层不入 DAG |
| `allele_structure.full_provirus_fasta` | `--ref-fasta` | — | 全前病毒参考 FASTA(LTR+int+LTR,取第一条记录);可选,两个参考路径都留空时由 `provirus_allele_reference` 用家族共识 LTR+int+LTR 构建 |
| `allele_structure.full_provirus_gene_map` | `--gene-map` | — | 全前病毒坐标基因图 TSV(0-based 半开区间 + `# ltr_len`/`# total_len` 元数据);可选,须与 `full_provirus_fasta` 同时给出或同时留空 |
| `allele_structure.fetch_pad` | `--fetch-pad` | 5000 | BAM 读段抓取窗口(T2T 位点 span 两侧各加) |
| `allele_structure.flank` | `--flank` | 500 | 读段跨越判据(位点两侧各覆盖) |
| `allele_structure.query_pad` | `--query-pad` | 1000 | megablast 位点查询序列两侧外延 |
| `allele_structure.min_len` | `--min-len` | — | 全长等位基因命中的最小比对长度;留空则取 `min_len_frac` × 位点 query 长度 |
| `allele_structure.min_len_frac` | `--min-len-frac` | 0.8 | `min_len` 留空时命中须覆盖的 query 长度比例(短位点不再被固定 8 kb 门槛筛掉) |
| `allele_structure.min_pident` | `--min-pident` | 99.0 | 全长等位基因命中的最小一致性(%) |
| `allele_structure.pad` | `--pad` | 1500 | 从 contig 切等位基因窗口时两侧保留碱基 |
| `allele_structure.blast_extra` | `--blast-extra` | — | 追加给窗口 × 全前病毒 blastn 的参数(缺省 `-task blastn -evalue 1e-5 -max_hsps 200`) |
| `allele_structure.title` / `subtitle` / `note` | `--title` / `--subtitle` / `--note` | — | 结构图标题/副标题/脚注(可选) |
| `allele_structure.block_label` | `--block-label` | `aligned block (blastn)` | 图例中比对块的标注;用了非默认 blast 参数时在此写明(如 `aligned block (blastn, word_size 7)`) |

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
`provirus_loci` → `provirus_orf`;`provirus_loci` → `provirus_elements`;
可选层 `provirus_loci` → `provirus_allele_reads` → `provirus_allele_assembly`
→ `provirus_allele_windows` → `provirus_allele_score` → `provirus_allele_plot`
→ `provirus_allele_result`(位点 × 样本通配,仅 `allele_structure.loci` 非空时
入 DAG;未配置 `full_provirus_*` 时另加 `provirus_allele_reference` 构建家族
默认参考);`provirus_result` 聚合(收尾规则,无工作)。
`provirus_allele_result` 产出任务级 `provirus_allele_structure.tsv` /
`provirus_allele_blocks.tsv`,模块模式下由它把整条组装链拉进默认 DAG。

运行模式:回执为裸引擎命令(`python bin/<engine>.py ...`),容器化由规则
`container:` 指令承担——`--sdm apptainer` 时 snakemake 把 shell 执行包进
对应 SIF(bridge/orf 与组装/窗口/打分/绘图用 `env.provirus_blast` =
centromere.sif,含 hifiasm + blastn + matplotlib;读段提取与其余规则用
fiberseq.sif,含 pysam);
`--conda-prefix` 模式走本模块 yaml conda 环境(含 blast)。回执内不得再包
一层 `apptainer exec`(镜像内无 apptainer 二进制,嵌套必死 127)。

## 2. 结果解读(三张图)

- **图 1 `provirus_fiber_validation`**:Panel A = 样本 × 位点覆盖矩阵(格内
  `a/b` = 全长覆盖分子数/总跨越分子数,颜色 = 覆盖度中位数);Panel B = 单分子
  覆盖分布(双峰即结构多态等位基因)。
- **图 2 `provirus_element_structure`**:x = 位点(代表拷贝名),y = 位点内偏移
  (kb);色块 = rmsk 注释元件(LTR 家族橙、int 家族蓝、其它灰),按真实坐标等比;
  白字 5'/3' 按链向。
- **可选层图 `provirus_allele_structure`**(每位点一张):x = 全前病毒坐标
  (5'LTR—gag—pro—pol—env—3'LTR);每个样本的等位基因窗口一条 block track
  (色块 = 相对全前病毒参考的比对块,空白 = 缺失/未覆盖);顶部 anatomy 条按基因
  给出元件位置,逐基因覆盖度(cov)以图例列出,灰色 backbone = 基因图 span
  之外的参考区(5'/3' UTR 与小间隔,非缺失)。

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

### 3.1 内建资源解析与参考序列构建

模块启动时解析三类资源,config 显式给出的键优先于内建资源:

- `te_lib` + `consensus_id`:`consensus_id` 省略时按 `int_family` 从
  `assests/consensus_map.tsv` 解析数据库 FASTA 与共识记录 id;
- `gene_map`(基因解剖图):省略时用 `assests/gene_maps/<int_family>.tsv`;
- 基因图头部的 `# key: value` 元数据:`family_label`、`ltr_label`、`ltr_len`、
  `int_len`(以及构建后的 `total_len`)。

`build_family_reference.py`(规则 `provirus_allele_reference`,仅当
`allele_structure.full_provirus_fasta`/`full_provirus_gene_map` 均未配置时
入 DAG)按以下步骤生成整前病毒参考:

1. 读基因图头部元数据与 int 共识坐标下的基因 span(`gene` 行,0-based 半开);
2. 从 `te_lib` 取 `consensus_id` 与 `ltr_label` 两条记录(精确 id 优先,
   否则按 `#` 前的前缀取第一条匹配);
3. 校验两条序列长度分别等于基因图声明的 `int_len`、`ltr_len`,不等即报错
   (防止换库后坐标静默错位);
4. 拼接 `5'LTR + int + 3'LTR`(两侧用同一条 LTR 共识)为单条 FASTA 记录;
5. 基因图所有 int 坐标整体 `+ ltr_len` 平移,写出 0-based 半开的全前病毒
   基因图(`5'LTR` 固定 `0..ltr_len`,`3'LTR` 固定 `total-ltr_len..total`)。

所以 `provirus_loci`/`assess_orf` 用 int 共识坐标,`score_allele_structure`/
`plot_allele_structure` 用全前病毒坐标,两套坐标系靠 `ltr_len` 严格对齐。

### 3.2 候选位点装载(load_loci,候选入口)

1. 读 `loci_tsv`:表头至少含 `locus_id, chrom, start, end`;`family` 列
   (若有)必须全等于 `int_family`,否则整批报错——一次运行只处理一个家族。
   `chrom` 两侧都接受 `chr` 前缀(内部统一去掉前缀);`start,end` 为 1-based
   闭区间,`span_bp = end - start + 1`。
2. 扫描 rmsk GTF:对每条注释行,计算它与所有输入位点 span 的 overlap 长度
   `min(e, le) - max(s, ls) + 1`,归给 overlap 最大的位点(不是第一个命中的
   位点)。这样相邻位点(尤其 solo 位点)即使 span 有 1–2 bp 重叠也不会重复
   计数或把某位点饿成空序列。
3. 该位点内 `gene_id == int_family` 的注释行为 int 段:至少 1 段,否则报错点名;
   `int_bp` 为这些段长度之和,`n_int` 为段数。
4. `n_ltr` = 位点内、`class_id == "LTR"` 且 `gene_id != int_family` 的注释行
   数(注意 rmsk 里 ERV 的 int 行 `class_id` 也是 LTR,必须用家族名排除本期
   int 段;该列统计的是 span 内其它 LTR 类元件/残段,不是完整 5'/3'LTR 互配
   判定)。
5. 类别列 `int_cats`:位点 TSV 自带 `category` 时优先用它,否则按 int 段的
   `transcript_id` 去 `per_copy_tsv` 的 `copy_id -> primary_category` 查表,
   都没有写 `?`;多个段取集合按字典序逗号连接。
6. 代表拷贝(`provirus_locus_names.tsv`):位点行给了 `copy_id` 就用它(并在
   rmsk 里找对应的 `transcript_id` 长度,找不到写 `NA`);未给则取最长 int 段
   的 `transcript_id`,`representative_bp` 为其长度。
7. 侧翼窗口(`provirus_flanks.bed`):每个位点两条 BED——左翼
   `[start-3000, start-300)`、右翼 `[end+300, end+3000)`。内侧留 300 bp 是
   为了让侧翼避开插入边界处的注释抖动/缺口,外侧 3 kb 是为了给 megablast
   足够的唯一锚定长度。

### 3.3 家族对派生(derive_loci,`loci_tsv` 缺省时的 census 入口)

1. 只读 rmsk GTF 中 `gene_id` 属于 LTR 家族集合(`ltr_family`,可逗号并列
   多个亚家族)或等于 `int_family` 的行,按染色体分组、坐标排序。
2. 链式聚簇:相邻元件间隙 `e_next.start - e_prev.end <= cluster_gap`
   (默认 1,000 bp)就归入同一簇,否则另起簇。负间隙(互相重叠)自然满足条件。
3. 近完整判定:簇内必须有 int 段;簇的**首、尾元件**的 `gene_id` 都在
   LTR 家族集合内(即簇两端各有一个该家族 LTR);簇内 int 段长度合计
   `int_bp >= min_int_bp`(默认 5,000 bp)。三条同时满足才输出为
   `kind = near_complete`,否则计入 excluded 只写日志不删数据。
4. 位点 span = 簇首元件起点 .. 簇尾元件终点;位点 id 依次 `locus01...`;
   近完整位点按 `int_bp` 降序排列后再追加 solo 位点。
5. `solo_copies`:对每个请求的 int `copy_id`,找到含该 `transcript_id` 的
   簇;若该簇已被某个 `near_complete` 位点的 span 覆盖则跳过,否则单独派生
   一个 `kind = <copy_id>_solo` 位点,span 取携带该 copy 的元件的最小起点
   到最大终点,`int_bp` 只累计该 copy 的段长。
6. 输出 `loci`/`names`/`flanks` 三件套,列与 `load_loci` 完全同构(代表拷贝
   取最长 int 段,侧翼同样 3,000/300 bp 窗口)。

### 3.4 坐标桥接(resolve_t2t)

1. 从注释侧基因组 FASTA 按 `.fai` 随机读取左右侧翼序列;侧翼所在 contig
   不在 `.fai` 索引中时跳过并告警(这类位点后续无 T2T 坐标,不进入纤维验证)。
2. 对 T2T 基因组建 blast nucl 库,用 `blastn -task megablast
   -max_target_seqs 20 -max_hsps 1 -evalue 1e-10` 比对侧翼,每条侧翼取
   bitscore 最高的命中。
3. 每侧命中过滤与唯一性:
   - 接受条件:比对长度 `length >= 0.9 * query_len`(侧翼大部分必须比上);
   - 按 bitscore 降序后,`unique` 当且仅当:(a) 没有其它 T2T contig 的合格
     命中,且 (b) 同 contig 上没有起点与最优命中相差 `> 10 kb` 的次优命中;
     否则记 `multi`。`no_hit` 表示没有合格命中。
4. 只有左右两翼都命中、在同一个 T2T contig 上、且链向一致(都正或都负)时
   才给出 T2T span:
   - 正链:`t2t_start = 左翼内侧边缘 + 1`,`t2t_end = 右翼内侧边缘 - 1`;
   - 负链(`sstart > send`):两翼交换角色后同样取内侧边缘并 ±1 修正;
   - 内侧边缘按"朝向插入的那一端":左翼取 query 末端(`qend`)对应位置,
     右翼取 query 首端(`qstart`)对应位置,再按命中链向换算成 T2T 坐标。
5. 合理性检查:`t2t_span` 与注释侧 `mm10_span_bp` 相差超过 50% 时在状态列
   记 `span-mismatch(…)`;若内侧边缘算出的起止倒置(两翼重叠/反向)记
   `flanks-overlap-or-inverted`,此时 span 列写 `NA`;两翼落在不同 T2T
   contig 记 `flanks-on-different-t2t-contigs`。
6. 可选 `lifted_bed`:统计 T2T span 内与该家族(int_family 或 LTR 家族)
   同名的 lifted 元件数,写入 `lifted_hk_elements_in_span` 只作交叉核对,
   不参与坐标计算或过滤。
7. `flank_hit_status` 形如 `L:unique;R:unique;…`,把两侧命中状态与上述
   异常串起来,便于追查桥接失败原因。

### 3.5 纤维验证(assess_fiber_reads)

输入为有 T2T 坐标的位点表与 sample→BAM 的映射;对每个 sample × 位点:

1. BAM fetch `[t2t_start - fetch_pad, t2t_end + fetch_pad]`(默认
   `fetch_pad = 2000`);跳过 secondary/supplementary;`n_reads_overlap`
   统计所有 primary 重叠 reads(去重前),再按 `query_name` 去重(同名只保留
   第一条,避免同一分子因双末端/多重记录重复计)。`n_spanning` 为去重后满足
   跨越条件的分子数。
2. 跨越分子(spanning molecule)定义:
   `read.reference_start <= t2t_start - flank_pad` 且
   `read.reference_end >= t2t_end + flank_pad`(默认 `flank_pad = 500`),
   即单条 long read 两端各再伸出位点 span 至少 500 bp。
3. 单分子覆盖(`aligned_in`):取该 read 与 `[t2t_start, t2t_end]` 相交的
   全部比对块(CIGAR 的 M/=/X 段,不把 D/N 当覆盖),裁剪到 span 后统计:
   - `covered_bp` = 覆盖的参考碱基数(块内拼接);
   - `largest_gap` = 从 `t2t_start` 起算的未覆盖最长连续区间(包含前导缺口、
     块间缺口、尾部缺口);`cov_frac = covered_bp / span_len`。
4. `deletion_bp`:CIGAR 中 `D` 操作与该 span 相交部分的长度和(只统计 read
   在参考上缺失的区段,不统计软/硬剪切)。
5. 判定:
   - 完整分子:`cov_frac >= 0.95` 且 `largest_gap <= 50`(允许 ≤50 bp 的
     内部缺口,通常是测序/比对 indel;>50 bp 的内部缺失视为结构不完整);
   - 空等位基因分子:`deletion_bp >= 0.8 * span_len`(读段在参考上几乎整段
     缺失,视为该位点不存在的等位基因证据);
   - `median_cov_frac` = 所有跨越分子 `cov_frac` 的中位(排序后取
     `index len//2`,偶数个时取上中位;无可跨分子写 `NA`)。
6. 位点×样本 verdict 判定顺序(先命中先返回):
   - `n_spanning == 0`:`no-coverage`(且 `n_reads_overlap == 0`)或
     `no-spanning-read`(有重叠 read 但都不跨越位点);
   - `complete >= max(2, 0.5 * n_spanning)`: `carried-complete`
     (至少 2 条且不低于跨越分子的半数都是完整分子);
   - `empty_alleles >= 1 且 complete == 0`: `not-carried(empty-allele-reads)`;
   - `complete > 0`(未达上条阈值): `carried-mixed`;
   - 其余: `carried-partial-or-rearranged`。
7. 输出两表:任务级 `provirus_fiber_reads.tsv`(位点×样本一行,含上述计数、
   中位覆盖与 verdict)和 `provirus_spanning_molecules.tsv`(每个跨越分子一行:
   read 名、长度、参考起止、`cov_frac`、`largest_gap_bp`、`deletion_bp`),
   后者供单分子分布图使用。

### 3.6 共有序列 ORF 分级(assess_orf)

1. 取 consensus:从 `te_lib` 按 `consensus_id` 精确取序列(找不到报错)。
2. 在共识 **+ 链 3 个读框** 内找无终止密码子的读框块:`TAA/TAG/TGA` 作为
   终止切分,只保留长度 `>= 300 bp` 的连续无终止区段,按起点排序命名
   `ORF1..ORFn`。同时把 gene map 的 int 基因 span(0-based 半开,block 非空
   的行:`gag/pro/pol/env`)作为额外的命名块一起评分。注意 ORF1..是共识序列
   自身的 de novo 读框块,不是基因注释;逆链读框不参与评分(共识序列按
   provirus 正向给出)。
3. 组装位点 int 序列:从 rmsk GTF 取 `gene_id == int_family` 且与位点 span
   相交的注释段(同样按最大 overlap 归属位点),按注释侧坐标排序,从注释侧
   FASTA 依次取段(1-based 闭区间转 0-based 半开)直接首尾拼接,段间不补
   N/间隔——拼接后的序列即该位点"还能拼出来的 int 部分";contig 不在
   `.fai` 中或拼接为空的位点跳过并告警。
4. 用 `blastn -task blastn -evalue 1e-5 -num_alignments 50` 把拼接序列比对
   到共识库(outfmt 带 `qseq sseq` 以便逐列解析),每条 HSP 提供
   pident/length/qstart/qend/sstart/send/qseq/sseq。
5. 逐 HSP 走比对列(`score_locus`):
   - `cov_pos`:共识位置 → 位点碱基,按 HSP 依次写入(`setdefault`,同一共识
     位置被多个 HSP 覆盖时保留首个);`cs` 从 `sstart` 起,遇 query 或 subject
     的 gap 字符时:若 `sb != '-'` 则 `cs` 前进,否则 `cs` 不动;对齐列为普通
     碱基时写 `cov_pos[cs] = qb` 后 `cs += 1`;
   - 缺口事件:连续 gap 列记一个 `(gap_start, gap_len)`,只保留
     `gap_len % 3 != 0` 的事件(3 的整数倍 indel 不改变读框,不算移码);
   - 汇总 `hsp_pident = Σ(pident_i × length_i) / Σ length_i`,
     `hsp_aln_len = Σ length_i`(单条 HSP 长度和,不做位置去重)。
6. 对每个读框块 `[bs, be)`(0-based 半开):
   - `aligned_cov = |{p ∈ [bs,be) : p ∈ cov_pos}| / (be - bs)`;
   - 移码事件数 `frameshift_events`:起点落在块内的非 3n gap 数,加上
     "上游累积移码"——所有起点 `< bs` 的非 3n gap 长度之和若 `% 3 != 0`,
     说明进入该块时读框已偏移,再记 1 个事件;此时把该块的
     `first_fs` 设为 `bs`(否则 `first_fs` 为块内最早 gap 起点,缺省 `be`);
   - `premature_stops_pre_fs`:从 `bs` 起按 3 步进、在
     `p < min(be, first_fs) - 2` 范围内取共识密码子:
     * 若共识参考本来的密码子 `cons[p:p+3]` 就是终止密码子,跳过(那是参考
       自身已有终止,不是位点变异);
     * 否则用 `cov_pos` 取位点碱基拼成密码子(缺位补 `N`),是终止密码子就
       计数 +1。
     只统计第一个移码之前的提前终止——移码后的读框已不可按参考阅读,停止
     计数以免把移码下游的随机终止重复计入;
   - 分级 `grade`: `cov < 0.80` → `uncalled`;否则
     `stops == 0 且 fs == 0` → `intact`;`stops > 0` → `disrupted`;
     仅 `fs > 0` → `frameshifted`。
7. 位点没有任何 HSP 时写一行 `orf_block = "-"`、`grade = no_hsp` 记录,不丢
   位点。

### 3.7 读段组装等位基因结构层(可选层)

这一层把"该位点的两种等位基因长什么样"从 fiber 读段组装出来,再逐基因打分;
仅当 `allele_structure.loci` 非空时整条链入 DAG。

#### 3.7.1 读段提取(extract_allele_reads)

- BAM fetch `[t2t_start - 1 - fetch_pad, t2t_end + fetch_pad]`(默认
  `fetch_pad = 5000`,给组装留足够侧翼);跳过 secondary/supplementary/
  unmapped;按 `query_name` 去重;
- 输出每条分子的原始 `query_sequence`(BAM 内存储方向:反向链 read 的 SEQ
  已经反向互补过,组装本身与方向无关);FASTA 头写
  `sample|read_name ref=chrom:start-end strand=… mapq=… len=…`;
- 逐 read TSV 记录:mapq、read_len、参考起止(1-based)、strand、
  `spans_locus`(参考起止覆盖位点 span 两侧各 `flank` bp,默认 500)、
  `big_indel_in_locus`(扫描 CIGAR:与位点 span 相交的 `D` 且长度 `>= 20` 记
  `D{len}@{pos}`,位于 span 内的 `I` 且长度 `>= 20` 记
  `I{len}@{pos}`;无则 `-`)、`NM` tag。

#### 3.7.2 组装(hifiasm)

对每个样本的 `reads.fa` 跑 `hifiasm -l0`(无 Hi-C 连接,单倍型非相位组装),
从输出的 primary GFA 中取 `S` 记录生成 `<sample>.p_ctg.fa`(只保留主 contig)。
二倍体样本的读段同时含两条等位基因,因此同一 contig 集里可能有分别代表两条
等位基因(或杂合重排)的序列。

#### 3.7.3 等位基因窗口调用(call_allele_windows)

1. 从 T2T 参考 FASTA 取位点 query:`[t2t_start - query_pad,
   t2t_end + query_pad]`(默认 `query_pad = 1000`);
2. `blastn -task megablast -evalue 1e-20` 将 query 对样本 contigs 比对;
3. 过滤:比对长度 `>= min_len`(显式给出时用 `min_len`,否则
   `floor(min_len_frac × query_len)`,默认 `min_len_frac = 0.8`),且
   `pident >= min_pident`(默认 99.0)——高一致性阈值确保命中的是同一位点的
   同源等位基因,而不是其它 ERV 拷贝;长度阈值排除拼接不完整的片段,默认
   0.8 倍 query 长度使短位点不会按固定 kb 门槛被误删;
4. 每个合格 HSP 视为一条组装等位基因:在 contig 上取
   `[min(cstart,cend) - pad, max(cstart,cend) + pad]`(默认 `pad = 1500`,
   夹到 contig 边界)切成窗口 FASTA,记录 id
   `sample|contig|window_start-window_end`;同一 contig 上的多个合格 HSP
   各产出一条记录不合并;
5. 输出 `locus_query.fa`、`windows.fa`、`windows.tsv`(含 pident、aln_len、
   query/contig 坐标与窗口坐标),供打分与绘图使用。

#### 3.7.4 全前病毒结构打分(score_allele_structure)

拿全前病毒参考(5'LTR + int + 3'LTR,默认由 `build_family_reference.py`
用家族共识 LTR+int+LTR 构建)对全部样本的窗口做 `blastn -task blastn
-evalue 1e-5 -max_hsps 200`(可用 `blast_extra` 追加敏感参数),按基因 span
打分:

1. **HSP 过滤/去重**:同一窗口的 HSP 按 bitscore 降序,若某 HSP 与已接受
   HSP 的 query 区间 overlap 超过较短 span 的 50% 就丢弃。作用:5'/3'LTR 是
   同一条序列,blastn 会把一个 LTR 区段同时报给两个拷贝;同源窗口也可能产生
   重叠的重复 HSP,保留高 bitscore 的最佳代表即可。
2. **逐列走 HSP**(`walk_hsp`):subject 为参考、query 为等位基因窗口;
   `sstart > send` 表示比对在参考负链,沿 subject 坐标反向走,位点碱基取
   query 碱基的反向互补,统一映射到参考正链位置(0-based)→`cov_pos`;连续
   gap 记 `(gap_start, gap_len)`,只保留 `% 3 != 0` 的移码缺口;同时累计
   加权 `hsp_pident`(按 HSP length 加权)与总 `aln_len`;多数链向
   `minus_major` 由接受 HSP 中负链所占比例决定(>50% 为 minus)。
3. **基因打分**(`gag/pro/pol/env`,span 来自全前病毒 gene map 的 int 基因
   行):与 §3.6 同一套算法——`aligned_cov` = 基因 span 内被任何 HSP 覆盖的
   位置比例;`frameshift_events` = 块内非 3n gap 起点数 + 上游非 3n gap
   累积长度 `%3 !=0` 的进入移码;`premature_stops_pre_fs` = 首移码前、参考
   密码子非终止处出现的位点终止密码子数;`grade` 同
   `uncalled/intact/disrupted/frameshifted`。差别在于 `status_of` 还要给出
   结构状态:`cov < 0.2` → `absent`;`0.2 ≤ cov < 0.8` → `partial`;否则取
   grade(`uncalled` 记 `partial`,其余同名)。
4. **LTR 侧向归属**:参考的 5'LTR 与 3'LTR 序列完全相同,单凭 subject 坐标
   无法知道一个 LTR-only HSP 属于哪一端。算法按共线性归属:
   - 带 int 序列的 HSP(subject 区间不完全落在任一 LTR:即
     `shi > int_lo` 且 `slo <= int_hi`)按 subject 直接计入:位置
     `< ltr_len` 计入 `5'LTR`,位置 `>= total - ltr_len` 计入 `3'LTR`
     (减去 `int_hi` 得 LTR 局部坐标);
   - 纯 LTR HSP(`shi <= int_lo` 或 `slo > int_hi`):先取所有带 int 的
     接受 HSP 的 query 坐标范围 `[int_lo_q, int_hi_q]`。若没有 int 命中,
     或该 LTR HSP 的 query 区间落在 int 范围之内,无法判定 → `side = both`
     且 `ltr_side_ambiguous = 1`,同一覆盖位置同时记入 5'LTR 与 3'LTR;
     否则按其 query 相对 int 的方向 + 多数链向定侧:
     `qhi < int_lo_q` → 正链为 5'LTR、负链为 3'LTR;
     `qlo > int_hi_q` → 正链为 3'LTR、负链为 5'LTR;
   - LTR 覆盖 = 去重后的 LTR 局部覆盖碱基数 / `ltr_len`;LTR 行
     `grade` 写 `-`,状态 `present`(cov ≥ 0.2)/`absent`(< 0.2)。
5. 输出两张表:
   - `provirus_allele_structure.tsv`:每个等位基因窗口 × (gag/pro/pol/env,
     5'LTR,3'LTR)一行,列包括 `window_len_bp`、`full_provirus_span`、
     `block_len_bp`、`aligned_cov`、`premature_stops_pre_fs`、
     `frameshift_events`、`grade`、`status`、`hsp_pident`、`hsp_aln_len`、
     `strand_vs_provirus`、`ltr_side_ambiguous`;
   - `provirus_allele_blocks.tsv`:每个被接受的 HSP 一行(样本、contig、
     窗口、query/subject 起止、strand、pident、length、bitscore、region=
     5'LTR/int/3'LTR、ltr_side、ltr_local_span),供图上的 block track 与
     核查使用。

#### 3.7.5 绘图与聚合(plot_allele_structure / merge_allele_structure)

- 图:每个位点一张(见 §2),x = 全前病毒坐标;顶部 anatomy 条按 gene map
  的 span 画色块(LTR 米色、基因交替蓝),逐基因 cov 以图例列出(每个基因
  取所有等位基因行 `aligned_cov` 的唯一值集合:单值写 `cov X`,多值写
  `cov min-max`);下方每个等位基因窗口一条 block track——int 区 HSP 用
  subject 坐标画,位于 LTR 的 HSP 用 `ltr_local_span` 平移回
  5'LTR(`off=0`)或 3'LTR(`off=total-ltr_len`),`ltr_side=both` 时两端都画;
  空白 = 该等位基因相对参考缺失/未覆盖的区段;右侧标注该位点的
  `hsp_aln_len · hsp_pident% id`(取 `pol` 行);基因图 span 未覆盖的参考
  区以灰 backbone 显示,若未覆盖长度 `> max(50, 1% total)` 会在图例出现
  "outside gene-map spans";绘图后用文本包围盒探测重叠/越界。
- 聚合:`merge_allele_structure.py` 把各位点的 `provirus_allele_structure.tsv`
  与 `provirus_allele_blocks.tsv` 首列加 `locus_id` 合并成任务级表,要求所有
  位点表头一致;没有合格窗口的位点保持表头-only 不伪造成数据行。

### 3.8 元件结构(plot_element_structure)

取与位点 (mm10) span 相交的全部 rmsk 注释行(同样按最大 overlap 归属位点,
并把每行裁剪到 `[span_start, span_end]` 后换算为位点内 0 基偏移),写
`provirus_element_structure.tsv`(locus_id、代表拷贝名、family、copy_id、
offset_start、offset_end、strand),并按真实坐标等比画图:每列一个位点,灰底
表示 span 全长;其它家族 LTR 类元件橙色、本家族 int 蓝色、其它 repeat 灰色
(≥100 bp 的块加白边);只有 `kind = near_complete` 且簇内 ≥2 个 LTR 家族元件
的位点标 5'/3':用最长 int 注释行的 strand 作位点链向,正链时首 LTR 标 5'、
尾 LTR 标 3',负链反之。

### 3.9 生物学意义

生物学意义:该模块把"注释里的前病毒"变成"个体 DNA 上验证过的前病毒"——
位点是否真实存在(长读连续跨读)、结构是否与共有序列一致(ORF 完整性)、
注释结构本身长什么样(真实元件组成)。样本间对比观察的是携带状态与结构
多态(如杂合缺失/重排等位基因),不是表达活性;表达层证据属 scRNA 侧模块
(teposition),两层互补不互替。

### 参考序列的选择与构建(家族共识 + 基因图)

结构层与等位基因结构层的参照物是**家族共识序列**,不是该位点自己的注释/T2T 序列——
拿位点自身当参照等于自己比自己,结构完整性无从判读。每次运行要定三件事:int
共识、LTR 共识、基因边界来源。三者都可能被 `int_family` 的默认值带偏,因为
rmsk 的家族名是大类名。

1. **int 共识**:缺省按 `int_family` 从 `assests/consensus_map.tsv` 解析
   (HERVK-int → `rhesus_te_lib.fa` 的 `HERVK#LTR/ERVK`,即 HML2)。但
   `HERVK-int` 是大类,底下还有 HERVK13 等亚家族,默认共识只对应其中一个。
2. **LTR 共识**:由基因图注释的 `ltr_label`/`ltr_len` 给出(HERVK-int =
   LTR5B,1,002 bp),同样不能沿用 int 侧的默认。
3. **基因图**:优先用家族自带图;目标亚家族没有校订图时只能由近缘家族投影,
   投影图的基因级读数必须带 caveat(见下)。

**位点级核对(必做)**:把位点窗口(或组装出的等位基因窗口)对 `te_lib` 做
blastn,分别看 int 段与 LTR 段的最优命中家族。判据以**一致性**为主——敏感
参数下错误亚家族也能比出很长的覆盖,长度不具判别力。命中与默认值不符时,用
`te_lib`/`consensus_id`/`gene_map` 三个键显式覆盖,不改模块。

**实例(HERVK_int_16_54588113,猕猴 chr16;4 个等位基因窗口对 rhesus_te_lib
blastn,evalue 1e-5)**

| 层 | 默认 | 实测最优 | 依据(4 个窗口合计) |
|---|---|---|---|
| int | `HERVK#LTR/ERVK`(HML2,7,536 bp) | `HERVK13#LTR/ERVK`(8,116 bp) | HERVK13 78.6–88.0%(主体 85–88%,27.2 kb);HERVK 60.8–63.1%(24.6 kb);其余 ERVK int 家族 55.9–68.9% |
| LTR | `LTR5B`(1,002 bp) | `LTR13_v`(954 bp) | 同一 LTR 区段 LTR13_v 87.8%/975 bp、LTR13A 76.3%/977 bp;LTR5B 无命中 |
| 基因图 | `assests/gene_maps/HERVK-int.tsv`(K113 锚定) | HERV-K 图投影到 HERVK13 | HERVK13 无校订基因图 |

窗口对 LTR13_v 的 74.1% 低值来自紧邻该 LTR 外侧的一段 solo LTR 样序列(对
LTR13A 75.0–75.2% 略优),不是前病毒自身的 LTR。

**整前病毒参考** = `5'LTR + int + 3'LTR`(两侧用同一条 LTR 共识),三条记录
逐字取自 `/data/16T/Database/Reference/famdb/rhesus_te_lib.fa`:
HERVK13 全长 10,024 bp = LTR13_v 954 + int 8,116 + LTR13_v 954;默认 HERVK
全长 9,540 bp = LTR5B 1,002 + int 7,536 + LTR5B 1,002。

用错参考的后果(同一批窗口、同一打分命令,数值为 aligned_cov):

| 参考 | 一致性 | 比对长度 | gag | pro | pol | env | 5'LTR | 3'LTR |
|---|---|---|---|---|---|---|---|---|
| HERVK13 全前病毒 | 85.1% | 8,801 bp | 0.467 | 0.983 | 0.958 | 0.994 | 0.000 | 0.995 |
| HERVK 全前病毒(默认 blastn) | 65.5% | 3,647 bp | 0.016 | 0.813 | 0.753 | 0.329 | 0.000 | 0.000 |
| HERVK 全前病毒(敏感参数) | 61.4% | 6,246 bp | 0.479 | 0.984 | 0.985 | 0.777 | 0.000 | 0.098 |

默认参考下 gag 近乎无命中、两侧 LTR 全失,结论会写成"该位点不是 HERVK",
而它只是不是 HML2。

**基因图投影的做法与代价**:HERVK13 无校订基因图,把 HERV-K 图的 int 坐标
(gag 3–2144、pro 1946–2950、pol 2911–5664、env 5484–7534)经 HERVK int →
HERVK13 int 的 blastn 比对(3 条 HSP:1–389→1–388、1070–4796→1475–5258、
4820–7534→5393–8114)投影,**只映射每个基因的两个端点**,得到全前病毒坐标
gag 956–3503、pro 3304–4309、pol 4269–7191、env 7010–9061。代价:

- 投影区间内含目标亚家族特有序列:HERVK13 int 389–1474(1,086 bp,落在投影
  gag 内)与 5259–5392(134 bp,落在投影 pol 内),HERVK 侧无对应区;
- 供体侧基因内部有未比对区:HERVK gag 390–1069(680 bp)、pol 4797–4819
  (23 bp);
- 因此投影图上的**基因长度与覆盖度不能与供体家族直接对读**,只能读作"相对
  该共识的覆盖/indel";LTR 与 int 的覆盖度本身仍是可靠信号。

本例参考文件在该位点工作目录
`/data/16T/luosg/output/luanchao_mulatta/Fiberseq/provirus/HERVK/read_assembly/ref/`
(`HERVK13_full_provirus.fa`、`HERVK13_full_provirus.gene_map.tsv`、
`hervk_vs_hervk13.blast.tsv`)。

## 4. 参考文献

- RepeatMasker: Smit AFA, Hubley R, Green P. RepeatMasker Open-4.0. repeatmasker.org
- Fiber-seq FIRE 调用与判读:模块 fiberbrowser/fibertools 文档及 Vermeersch et al.,
  Fiber-seq (2022/2024 系列)。
- blastn/megablast: Camacho C et al., BLAST+, BMC Bioinformatics 2009.