# length — 端粒长度子模块(Telogator2 / 组装扫描 / 读段密度 / tidk / TelSeq / 深度 QC)

五种端粒长度测量方法并存:① Telogator2 逐染色体臂端粒长度;② 组装 contig
末端端粒重复扫描(推荐小鼠 30–150 kb 端粒,HiFi 读段 15–25 kb 跨不全);
③ 读段级 k-mer 密度全基因组平均;④ tidk 社区工具组装扫描;⑥ TelSeq
(WGS/WES/长读长 BAM 端粒读段占比 × GC 匹配读段校正,单端平均 kb)。模块私有脚本
`bin/scan_assembly_telomere.py`、`bin/read_density_telomere.py`、`bin/telseq_telomere.py`、
`bin/reference_telomere_annot.py`、`bin/plot_combined.py`、`bin/plot_telseq_combined.py`、
`bin/plot_util.py`、`bin/LogUtil.py`。

**参考引导**(`genome.fasta` 必填):一次生成的参考端粒注释
(`bin/reference_telomere_annot.py`,rule `telomere_ref_annot`)输出参考各臂
端粒长度、ITS 黑名单、基因组大小,供 ② minimap2 锚定 contig 末端到参考
染色体臂(区分真染色体末端 / ITS 断裂假阳性,逐臂对比样本 vs 参考)与
③ 覆盖度归一化(`--genome_size`,修掉 total_tel_bp 直接除臂数的虚高)共用;
同时输出端粒 GC 区间(48–52%,100 bp 窗)的累计参考长度
(`reference_genome_tel_gc_length.txt`)供 ⑥ TelSeq 换算。

另有**诊断脚本** ⑤ `bin/telomere_region_depth.py`:统计端粒区比对测序深度、
量化比对恢复率,**证明"区域比对深度法"测端粒长度不可取**(见「比对偏差诊断:为什么"区域比对深度法"测端粒长度不可取」),本身不估长度。

> **方法选择在哪控制**:模块定义全部 rule、不写条件分支;`Params.telomere.method`
> (列表)决定跑哪几种,由 `node.py` 据此注册输出(见「参数」)——符合"输出决定流程走向"。

---

## 模块输入输出与参数

### 输入

本模块的读段输入只有 **BAM(不是 fastq)** 与 **组装 FASTA** 两类:fastq 必须先经上游
比对(BWA/PBMM2/极小比对)产出 BAM 后再接本模块。各方法要的输入形态:

| 方法 | 输入形态 | 说明 |
|---|---|---|
| ① telogator2 | 比对 BAM + `.bai` | `inputs.telogator2.bam/bai` 或形态 A |
| ② assembly_scan | 组装 FASTA(+参考 FASTA) | `assembly_dir` / `inputs.assembly_scan.fasta` + `genome.fasta` |
| ③ read_density | BAM(原始/unmapped 最佳) | `inputs.read_density.bam` 或形态 A;数读段序列 k-mer,比对与否都能读(偏好原始 BAM) |
| ④ tidk | 组装 FASTA | 同 ② |
| ⑤ depth_qc | 比对 BAM + 端粒区 BED | `Params.telomere.depth_qc.telomere_bed` |
| ⑥ telseq | **BAM(原始或比对均可,不是 fastq)** | `inputs.telseq.bam` 或形态 A;pysam 读读段序列,不看比对坐标。WGS/WES 给 markdup BAM,Fiberseq/PacVar 给 `common/1_raw_data` 原始 BAM。rule 会统计 mapped/unmapped/无 SEQ 记录数,unmapped=0 或有无 SEQ 记录时告警(见「TelSeq(⑥)详解」) |

| 输入键 | 说明 |
|---|---|
| `indir` + `bam_substring` | 形态 A 拼接:`{indir}/{sample_id}/{sample_id}[.{bam_substring}].bam`(+ `.bai`,Telogator2 需要) |
| `inputs.<method>.bam` | 字典模式每样本 BAM 路径(优先于形态 A):`{"telseq": {"bam": {sample: path}}}` 等 |
| `assembly_dir` | hifiasm 组装目录(centromere 模块产出):`{assembly_dir}/{sample_id}/assembly/asm.bp.p_ctg.fa`。assembly_scan/tidk 需要;也可用 dict-mode `inputs.assembly_scan.fasta`/`inputs.tidk.fasta` 每样本指定。**均未配置时直接报错(无回退路径)** |
| `genome.fasta` | **参考基因组 FASTA(参考引导必填)**:`telomere_ref_annot` 一次性生成参考各臂端粒长度/ITS 黑名单/基因组大小/端粒 GC 区间累计长度(`ref_annot/`),assembly_scan 锚定、read_density 覆盖度归一化与 telseq 换算共用 |
| `samples` | 样本列表 |
| `comparisons` | 对比设计(平铺 `{对比名: {control_group_name, experimental_group_name, control_samples, experimental_samples}}`,subworkflow 从 `sample_params.comparisons` 嵌套展平)。合并图据此**对照组样本排最左**并标注组名/角色;缺省不排序 |
| tidk 数据库 | `~/.local/share/tidk/tidk_database.csv`;不存在时先跑 `tidk_init`(`tidk build`)建库 |

### 输出

```
{outdir}/telogator2/{sample_id}/tlens_by_allele.tsv             # 逐等位端粒长度
{outdir}/telogator2/{sample_id}/all_final_alleles.png           # 逐等位端粒长度图
{outdir}/telogator2/{sample_id}/violin_atl.png                  # 端粒长度(ATL)小提琴图
{outdir}/assembly_scan/{sample_id}/{sample_id}_assembly_telomere.tsv        # contig 末端端粒(+锚定列)
{outdir}/assembly_scan/{sample_id}/{sample_id}_assembly_telomere_stats.txt  # 汇总(+锚定/逐臂对比)
{outdir}/assembly_scan/{sample_id}/{sample_id}_assembly_telomere_length.{fmt}    # 图2 contig 端长度(多格式)
{outdir}/assembly_scan/{sample_id}/anchor_flanks.fa / .paf      # 锚定用亚端粒侧翼 + minimap2 PAF
{outdir}/read_density/{sample_id}/{sample_id}_read_telomere.tsv
{outdir}/read_density/{sample_id}/{sample_id}_read_telomere_stats.txt
{outdir}/read_density/{sample_id}/{sample_id}_read_telomere_content.{fmt}         # 图1 竞争/长度分布(多格式)
{outdir}/tidk/{sample_id}/{sample_id}_tidk_telomeres.tsv        # tidk 结果(原生 tsv 改名)
{outdir}/tidk/{sample_id}/{sample_id}_tidk_telomeres.{fmt}       # 图3 tidk 端粒(多格式)
{outdir}/depth_qc/{sample_id}/{sample_id}_telomere_region_depth.tsv        # 每区域比对深度(⑤诊断)
{outdir}/depth_qc/{sample_id}/{sample_id}_telomere_region_depth_stats.txt  # 恢复率+可取/不可取判定(⑤)
{outdir}/depth_qc/{sample_id}/{sample_id}_telomere_region_depth_diagnostic.{fmt}  # 图4 比对深度(多格式)
{outdir}/.tidk_build.done                                       # tidk 建库标记
{outdir}/read_density/combined.{fmt}                            # 图6 全样本合并分布图
{outdir}/telseq/{sample_id}/{sample_id}_telseq.tsv              # TelSeq 估计(单行汇总)
{outdir}/telseq/{sample_id}/{sample_id}_telseq_stats.txt        # TelSeq 统计 + motif 计数分布
{outdir}/telseq/{sample_id}/{sample_id}_telseq.{fmt}            # 图7 TelSeq 单样本(motif 分布+长度)
{outdir}/telseq/combined.{fmt}                                  # 图7 TelSeq 全样本合并柱图
{outdir}/ref_annot/reference_telomere_tracts.bed                # 参考端粒 tract(末端+ITS)
{outdir}/ref_annot/reference_its_blacklist.bed                  # ITS 黑名单(读段过滤预留)
{outdir}/ref_annot/reference_ref_arm_telomeres.tsv              # 参考各臂端粒长度(锚定对比用)
{outdir}/ref_annot/reference_genome_size.txt                    # 基因组大小(read_density 归一化)
{outdir}/ref_annot/reference_genome_tel_gc_length.txt           # 端粒 GC 区间(48–52%,100 bp 窗)累计长度(telseq 换算)
{outdir}/ref_annot/reference_ref_telomere_stats.txt             # 参考注释汇总
{outdir}/ref_annot/reference_ref_telomere_lengths.{fmt}         # 图0 参考各臂端粒长度(多格式)
```

> **图片格式说明(限制)**:`all_final_alleles.png` / `violin_atl.png` 由
> telogator2 内部直接渲染,**无格式开关**(实测 `telogator2 --help` 只有
> `[ALL_FINAL_ALLELES.PNG]` / `[VIOLIN_ATL.PNG]` 两组坐标轴参数,无任何
> 图片格式选项),因此本模块不提供 `formats` 参数、不做多格式展开,输出
> 固定为 png。其他模块的多格式 `formats` 参数不适用于此处(不伪造支持)。

### 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `indir` / `outdir` / `logdir` | — | `input` / `output` / `logs` | 目录 |
| `bam_substring` | 文件名插入段 | `""` | 见输入 |
| `assembly_dir` | — | `""` | 见输入 |
| `Params.telomere.enabled` | — | `false` | 是否启用端粒步骤 |
| `Params.telomere.method` | — | 全部 5 种 | **列表**:要跑的方法(`telogator2`/`assembly_scan`/`read_density`/`tidk`/`telseq`)。空/缺省=全跑;由 `node.py` 据此注册输出,Snakemake 反推只跑所选。选法与模块无关 |
| `Params.telomere.species` | `-t` | `human` | 非 human 时自动找 telogator2 安装内 `non-human/telogator-ref-<species>.fa.gz`,找不到回退默认;`node.py` 在 `genome.references.<genome>.subtel_ref` 未配置且 species≠human 时跳过 telogator2 方法(告警,不报错)并保留其余方法 |
| `Params.telomere.assembly_scan_length` | `-L` | `50000` | 组装末端扫描长度(bp) |
| `Params.telomere.read_density.n_chrom_arms` | `-n` | `40` | 染色体臂数(读段密度法分母;`node.py` 按 `genome.default` 自动填,显式配置优先) |
| `Params.telomere.telseq.n_chrom_arms` | `-n` | `40` | 染色体端数(=二倍体染色体数,人 46、小鼠 40;TelSeq 公式分母;`node.py` 按 `genome.default` 自动填,显式配置优先) |
| `Params.telomere.telseq.k` | `-k` | `7` | 判为端粒读段的最少 TTAGGG/CCCTAA motif 数(`k=7` 为原文默认) |
| `Params.telomere.telseq.gc_lower` / `gc_upper` | `--gc_lower` / `--gc_upper` | `0.48` / `0.52` | 端粒 GC 匹配区间(用于归一化测序 GC 偏倚) |
| `Params.telomere.telseq.chunk_size` | `--chunk_size` | `0` | 读段切块长度(bp):`0`=整读段计数(短读段原版);`100`=把每条 read 切成 100 bp 不重叠块、块当读段计数(长读段必须开;仍受端粒读段覆盖不足影响,结果只作下界,见「TelSeq(⑥)详解」第 9 条) |
| `Params.telomere.formats` | `-F` | `["png"]` | **列表**:出图格式(png/pdf/svg…,可多选)。各分析图据此出多格式 |
| `Params.telomere.threads` | — | 16(rule_res) | Telogator2 线程 |
| `Procedure.telogator2` / `tidk` | `telogator2 -i` / `tidk search` | — | 可执行路径 |
| `Params.telomere.depth_qc.telomere_bed` | `-d` | 无(**必填才跑 ⑤**) | ⑤诊断的端粒区 BED(参考基因组坐标,`telomere_core`/`subtelomere` 四列)。仅配置此键才注册 depth_qc 交付;未配置不产出(**无回退路径**) |
| `Params.telomere.depth_qc.control` | `-c` | `""` | 对照区域(如 `chr1:120000000-120100000`) |
| 固定 | `tidk search --string TTAGGG` | — | 端粒 motif |

脚本 CLI 补充(每选项均有短旗标 + 长名;`-l/--log` 可选写日志文件,缺省只打 stdout):

- `reference_telomere_annot.py`(参考注释,一次):`-f/--fasta`、`-n/--ref_name`、
  `-o/--output_dir`、`-p/--end_proximity`、`-t/--min_tract`、`-g/--max_gap`、`-l/--log`;
- `scan_assembly_telomere.py`:`-f/--fasta`、`-s/--sample_name`、`-o/--output_dir`、
  `-L/--scan_length`、`-w/--window_size`、`-e/--step_size`、`-t/--min_tel_frac`、
  `-E/--end_flank`(末端触及判定)、`-r/--ref_fasta`(参考锚定)、`--ref_arm_tsv`、
  `--minimap2`、`--threads`、`--anchor_window`、`--flank_len`、`-l/--log`;
- `read_density_telomere.py`:`-b/--bam`、`-s/--sample_name`、`-o/--output_dir`、
  `-n/--n_chrom_arms`、`--genome_size` / `--genome_fasta`(覆盖度归一化)、
  `-m/--min_read_length`、`-k/--min_tel_kmers`、`-l/--log`;
- `telseq_telomere.py`:`-b/--bam`、`-s/--sample_name`、`-o/--output_dir`、
  `-n/--n_chrom_arms`、`--genome_length_at_tel_gc`(ref_annot 的
  `reference_genome_tel_gc_length.txt`)、`-k/--k`、`--gc_lower`、`--gc_upper`、
  `--chunk_size`(长读段切 100 bp 计块)、`-t/--threads`(BGZF 多线程解压,默认 1;大 BAM 必开)、
  `-F/--format`、`--dpi`、`-l/--log`;
- `plot_telseq_combined.py`(TelSeq 多样本合并柱图):`-s/--sample LABEL=TSV`(可重复)、
  `-D/--design`、`-o/--outdir`、`-b/--out_base`、`-F/--format`、`--dpi`、`-l/--log`;
- `telomere_region_depth.py`(⑤诊断):`-b/--bam`、`-d/--bed`、`-c/--control`、
  `-s/--sample_name`、`-o/--output_dir`、`-m/--min_recovery`、`-l/--log`;
- `plot_combined.py`(多样本合并图):`-m/--method`、`-s/--sample LABEL=TSV`(可重复)、
  `-c/--col`、`-D/--design`(对比设计 JSON,对照组排最左)、`-o/--outdir`、
  `-b/--out_base`、`-F/--format`、`-l/--log`。

环境:`conda: "telomere.yaml"`(模块目录内,pysam/telogator2/tidk/minimap2)。

直接调用示例(等价引擎命令 + 模块脚本):

```bash
telogator2 -i s1.bam                                  # 非人:加 -t telogator-ref-<species>.fa.gz
# 参考端粒注释(一次;产出臂端粒表/ITS 黑名单/基因组大小)
python modules/telomere/length/bin/reference_telomere_annot.py \
  -f ref.fa -n reference -o out/ref_annot
# 组装扫描(带参考锚定 + 逐臂对比)
python modules/telomere/length/bin/scan_assembly_telomere.py \
  -f asm.bp.p_ctg.fa -s s1 -o out/assembly_scan/s1 -L 50000 \
  -r ref.fa --ref_arm_tsv out/ref_annot/reference_ref_arm_telomeres.tsv
python modules/telomere/length/bin/read_density_telomere.py \
  -b s1.bam -s s1 -o out/read_density/s1 -n 44 --genome_size 3115120525
python modules/telomere/length/bin/telseq_telomere.py \
  -b s1.bam -s s1 -o out/telseq/s1 -n 46 --genome_length_at_tel_gc 332720800 -k 7
tidk build && tidk search --string TTAGGG --output s1_tidk_search \
  --dir out/tidk/s1 asm.bp.p_ctg.fa
# ⑤ 比对偏差诊断(不估长度;量化纯端粒区比对恢复率,判定区域深度法可取与否)
python modules/telomere/length/bin/telomere_region_depth.py \
  -b s1.bam -d telomere_regions.bed \
  -c "chr1:120000000-120100000" -s s1 -o out/depth_qc/s1
```

---

---

## 核心口径

表/图上出现的量的定义、计算公式与单观察示例(字段名 → 符号映射在此给出,正文与图像章节
只引用符号)。

### 读段密度法(③)的量

| 字段 / 图轴 | 符号 | 定义 |
|---|---|---|
| `read_length` | $L_i$ | 第 $i$ 条读段长度(bp;仅计 $L_i \ge$ `min_read_length` 的读段) |
| `tel_kmer_count` | $k_i$ | 读段内 `TTAGGG` / `CCCTAA` 六碱基 motif 命中数(非重叠匹配) |
| `tel_bp_estimate` | $t_i$ | 单读段端粒碱基估计,$t_i = 6 k_i$ |
| `tel_fraction` | $f_i$ | 单读段端粒占比,$f_i = t_i / L_i$ |
| `terminal_tel_len` | $l_i^{\mathrm{term}}$ | 读段末端 500 bp 内 motif 聚簇跨度(相邻 gap < 30 bp),无则 0 |
| `Telomeric fraction` | $T / B$ | $T = \sum_{i \in \mathrm{tel}} t_i$,$B = \sum_i L_i$(全部合格读段) |
| `Sequencing coverage` | $C$ | $C = B / G$,$G$ 为基因组大小(`--genome_size`) |
| `Genomic telomeric bp` | $T / C$ | 覆盖度归一后的基因组端粒碱基总量 |
| `Avg telomere per arm` | $\bar{TL}$ | $\bar{TL} = T / (C \cdot n_{\mathrm{arms}})$(含 ITS) |

单观察示例:一条 $L_i = 15{,}000$ bp 读段命中 $k_i = 20$ 个 motif → $t_i = 120$ bp、
$f_i = 0.008$。若 $B = 9.0\times10^{9}$ bp、$T = 2.46\times10^{7}$ bp、
$G = 2.73\times10^{9}$ bp、$n_{\mathrm{arms}} = 40$,则 $C \approx 3.30$、
$T/C \approx 7.45\times10^{6}$ bp、$\bar{TL} \approx 1.86\times10^{5}$ bp。

### 组装扫描法(②)的量

- `tel_length`:contig 末端贴住末端(`--end_flank`,默认 100 bp)的最长 telomeric
  tract 跨度(tract 起止 = 簇内首/末 motif 边界,相邻 gap < `--max_gap` 30 bp)。
- `tel_bases`:簇内 motif 命中碱基之和。
- `supporting_windows`:200 bp 窗 / 50 bp 步进、端粒占比 $\ge$ `--min_tel_frac` 的窗口数。
- 有参考锚定时 `ref_tel_length` 为参考同臂端粒长、`Diff` = 样本值 − 参考值。

### TelSeq(⑥)的量

| 字段 | 符号 | 定义 |
|---|---|---|
| `total_reads` | $N$ | 计数单元总数:整读段模式=有序列记录数;块模式(`chunk_size>0`)=$\lfloor L_i/\text{chunk\_size}\rfloor$ 块数之和 |
| `telomeric_reads` | $n_{\mathrm{tel}}$ | motif 计数 $\ge k$ 的读段数 |
| `gc_tel_reads` | $n_{\mathrm{gc}}$ | GC 比例在 $[\text{gc\_lower}, \text{gc\_upper})$ 的读段数 |
| `t_k` | $t_k$ | $t_k = n_{\mathrm{tel}} / N$ |
| `s` | $s$ | $s = n_{\mathrm{gc}} / N$ |
| `genome_length_at_tel_gc` | $L_{\mathrm{GC}}$ | 参考基因组 GC 48–52% 的 100 bp 非重叠窗口累计长度(bp) |
| `n_chrom_arms` | $n_{\mathrm{arms}}$ | 二倍体染色体数(人 46、小鼠 40) |
| `mapped_records` / `unmapped_records` | — | BAM 的比对/未比对(FLAG 0x4)记录数(输入 BAM 完整性 QC) |
| `records_without_seq` | — | SEQ 缺失被跳过的记录数 |
| `chunk_size` | — | 计数块长(bp;0=整读段,100=100 bp 块) |
| `records_scanned` | — | 有 SEQ 的 BAM 记录数(块模式下 `total_reads` 是块数) |
| `telomere_length_kb` | $TL$ | 平均端粒长度(kb),见下式 |

$$TL = \frac{n_{\mathrm{tel}}}{n_{\mathrm{gc}}} \cdot \frac{L_{\mathrm{GC}}}{1000 \cdot n_{\mathrm{arms}}}$$

单观察示例:$n_{\mathrm{tel}} = 1000$、$n_{\mathrm{gc}} = 1{,}000{,}000$、
$L_{\mathrm{GC}} = 332{,}720{,}800$ bp、$n_{\mathrm{arms}} = 46$
→ $TL = 10^{-3} \times 332{,}720{,}800 / 1000 / 46 \approx 7.23$ kb。

### 其它量的定义

- ① telogator2:`TL_p75` 为逐读段经典端粒重复长的 75 分位数,`tvr_len` 为亚端粒
  变异区长度;均为读段级片段读数,不是染色体全长。
- ④ tidk:`*_tidk_telomeres.tsv` 为 10 kb 窗内 `TTAGGG` 基序拷贝数与区间,
  长度封顶于窗口、TVR 不计,只作半定量旁证。
- ⑤ 比对深度诊断:恢复率 = 纯端粒区平均比对深度 ÷ 常染色质对照区平均比对深度
  ($< 0.5$ 自动判"不可取")。

## 结果解读

### 表格 / 文本输出怎么读

- `*_telseq.tsv` / `*_telseq_stats.txt`(telseq):单行汇总(估计长度 kb/bp、
  telomeric_reads、gc_tel_reads、total_reads、t_k、s、k、GC 区间、
  genome_length_at_tel_gc、n_chrom_arms)+ motif 计数分布;
  长度口径 = $\dfrac{n_{\mathrm{tel}}}{n_{\mathrm{gc}}} \times \dfrac{L_{\mathrm{GC}}}{1000 \times n_{\mathrm{arms}}}$ kb(符号定义见「核心口径」)。
- `*_stats.txt`(assembly_scan / read_density):给**平均端粒长度**与分布统计
  (Count/Mean/Median/Std/Min/Max/Q25…);read_density 还给 `Telomeric fraction`
  (端粒碱基占比,覆盖无关)与 `Avg telomere per arm`(覆盖度归一化,
  = total_tel_bp ÷ 覆盖度 ÷ n_chrom_arms,口径见「n_chrom_arms 与两个指标的区别」);assembly_scan 有锚定时
  追加「Reference Anchoring」(terminal/internal_hit/unanchored 计数)与
  「Per-Arm Sample vs Reference」逐臂表(样本 vs 参考 Diff)。
- `tlens_by_allele.tsv`(telogator2):**逐等位**(per-allele)端粒长度,每行一个等位;
  端粒等位间差异大,这是它的价值。
- `*_assembly_telomere.tsv`:每 contig 每端的端粒长(位置/长度/motif/支持窗口数),
  有锚定时追加 `ref_tname`/`ref_dist_to_end`/`anchor_class`/`arm_id`/`ref_tel_length`
  列(`internal_hit` = 组装在 ITS 处断裂的假阳性,详见「组装扫描(②)详解:末端触及判定与参考锚定」)。
- `*_tidk_telomeres.tsv`:tidk 原生输出,组装上搜到的端粒重复段。
- ⑤ `*_telomere_region_depth.tsv/stats.txt`:每区域比对深度 + 恢复率 + "可取/不可取"判定。
- `ref_annot/reference_ref_arm_telomeres.tsv` / `reference_its_blacklist.bed`:
  参考各臂端粒长(② 逐臂对比基准)/ ITS 黑名单(读段级过滤预留)。

方法间互验:②/③/④ 互为验证;小鼠以 ② 为准,样本 ATL 以 ③ 为准。
② 锚定给出的臂指派可与 ① telogator2 的 `#chr` 互验——同一臂两边都该出现。

### 图像结构与元件含义

> 各图默认 png,可用 `Params.telomere.formats`(列表)同时出多格式(png/pdf/svg…,
> 规范#9)。telogator2 两图是它自带、固定 png(无格式开关,例外)。

- **图 1 · `{s}_read_telomere_content.{fmt}`(read_density,3 面板)**:
  ①逐读段端粒片段长度直方(横=端粒 bp/log,纵=读段数)——长度代理,看中位/高分位;
  ②末端端粒长度直方(仅锚定读段)——端粒长度代理;n 标注锚定读段数;
  ③全基因组端粒占比柱(= total_tel_bp/总读段碱基,覆盖无关)——**含量**。①②是长度、
  ③是含量,二者分开看(含量≠长度)。
- **图 2 · `{s}_assembly_telomere_length.{fmt}`(assembly_scan;有参考锚定 3 面板,
  无锚定退回 2 面板)**:①contig 端端粒长度直方(ends ≥1kb,n=其数量);
  ②逐臂 样本 vs 参考(灰柱=参考各臂端粒长,蓝圆/红三角=样本 5'/3' 末端,图例在
  面板上方不压数据;标题 n=锚定末端总数及其 ≥1kb 子集);③样本 vs 参考散点
  (虚线 y=x =端粒阵列被完整跨越,线下 =组装截断,测得是下限)。
  **组装/参考**端粒长(非样本个体);看长度分布集中度、逐臂截断程度。
  无 `--ref_fasta` 时②③退化为「逐 contig 端长度散点(5'/3' 不同色/形)」。
- **图 3 · `{s}_tidk_telomeres.{fmt}`(tidk,2 面板)**:①tidk 端粒重复长度/大小分布;
  ②逐 contig 均值柱。社区工具独立验证组装端粒,与图 2 互验。列名自适应解析。
- **图 4 · `{s}_telomere_region_depth_diagnostic.{fmt}`(⑤诊断,2 面板)**:
  ①各区域类平均比对深度柱(telomere_core/subtelomere/对照);②恢复率条形 + 0.5 阈值线。
  **方法学 QC**:看纯端粒深度骤降、恢复率远低于阈值 → 证明区域深度法测长不可取(非生物学结论)。
- **图 5 · `violin_atl.png` / `all_final_alleles.png`(telogator2,自带)**:
  端粒长度(ATL)小提琴图(中位/分布宽窄);逐等位端粒长度(等位间长度差)。
- **图 6 · `read_density/combined.{fmt}`(read_density 多样本合并,2 面板)**:
  ①逐读段 `tel_bp_estimate` 密度直方(横轴 log,`density` 归一——样本读段数不同,
  计数不可直接比);②各样本小提琴+箱线(纵轴 log),中位数标数值。
  配色按对比设计分组;有 `comparisons` 时**对照组样本排最左**,x 轴标签
  标注「组名 · control/experiment」,图例为唯一图级图例(无标题,轴标签带
  方法/列名)。跨样本比较优先看 `tel_fraction`(见「n_chrom_arms 与两个指标的区别」),`tel_bp_estimate`
  受测序量影响。
- **图 7 · `{s}_telseq.{fmt}` / `telseq/combined.{fmt}`(telseq)**:
  单样本 2 面板:① motif 计数分布柱(log y,虚线 = 阈值 k);② 估计端粒长度柱
  (标 kb 与 telomeric/GC 读段数)。合并图为每样本一根柱(标数值),配色按对比
  设计分组、对照组排最左;`NA` 表示无 GC 匹配读段。

---

## 算法原理与统计设计

端粒(TTAGGG 重复)长度是细胞衰老与基因组稳定性的经典指标。难点:**纯端粒
(TTAGGG)n 超出 HiFi 读长、且极难唯一比对**——这直接决定哪些方法可信。模块并行
多种方法,并用诊断脚本 ⑤ 摆出证据说明"比对/区域深度法"为何不可取。

### 端粒长度估计的本质问题:被测量是什么、误差从哪来

**"端粒长度"不是一个数**。单条染色体末端的 (TTAGGG)n 阵列长度,在不同细胞、
不同等位、不同臂之间都不同;"样本端粒长度"只能是某个统计量——某条臂的值、
逐臂分布、或全基因组平均。先明确要哪个量,再选方法;任何报告都应写清口径。

**四个根本难点**:

1. **序列无锚点**:(TTAGGG)n 均一重复,读段落进去两头都对不上位置——比对不上
   (「比对偏差诊断:为什么"区域比对深度法"测端粒长度不可取」:纯端粒区比对深度 ~0.1×),组装里塌缩或断开。
2. **长度超读长**:阵列 5–15 kb(猕猴/人)、30–150 kb(小鼠),HiFi 读段只有
   15–25 kb——多数读段跨不全,阵列中部的读段连"属于哪条臂"都无法指派。
3. **长度 = 两端距离**:只有单分子同时带上亚端粒边界与染色体物理末端才能给出
   真长。多条读段聚合覆盖只能给统计平均(③ 的用法),不能还原单臂两端距离——
   "多条 reads 覆盖了端粒"≠"跨越了端粒"。
4. **伪影同序列**:ITS、亚端粒散在重复与真端粒序列完全相同(见「表格 / 文本输出怎么读」的
   `internal_hit`、「组装扫描(②)详解:末端触及判定与参考锚定」的末端触及过滤)。任何不做位置判定的计数都混入假阳性。

**各方法实际测的量与系统偏差**(都号称"端粒长度",实测各是其中一段):

| 方法 | 实测量 | 系统偏差方向 | 能下的结论 |
|---|---|---|---|
| ① telogator2 | 读段末端经典重复长(TL_p75)+ 变异区(tvr_len) | 读段片段 < 真长(读长限制) | 逐臂片段分布、等位差异;**不是全长** |
| ② assembly_scan | contig 末端连续 tract 跨度 | 组装在阵列内断 → **下限**;跨全时 = 全长 | 逐臂下限;Diff≈0 的臂可报全长 |
| ③ read_density | 全基因组端粒含量 ÷ 覆盖度 ÷ 臂数 | 含 ITS(小,可扣);统计平均,抹平臂间差异 | 全基因组平均长度;**不能给单臂** |
| ④ tidk | 10 kb 窗内经典基序拷贝数 | TVR 不计、长阵列跨窗封顶 | 半定量旁证 |
| ⑤ 比对深度 | 端粒区比对深度 | ~99.7% 读段丢失 | **不可测长**(「比对偏差诊断:为什么"区域比对深度法"测端粒长度不可取」) |

另注意:`terminal_tel_len`(读段末端 500 bp 内的重复聚簇)不是染色体末端的
证据——读段断在内部 ITS 同样给出"末端"信号;此指标在参考锚定前没有意义。

**从数据到结论的推理链**(结论只能落在界内):

1. 单臂真值的**界**:下限 = ② tract 跨度;量级参照 = ③ 全局平均与参考臂长;
   "完整跨越"的确认 = ② 逐臂 Diff ≈ 0(样本值达到参考量级、散点落在对角线)。
2. 只有界内表述合法:"chr16:5end ≥15.4 kb(达参考量级,判为跨全)"✓;
   "端粒长 2.4 kb"✗(只能说 ≥2.4 kb)。
3. 互验规则:②④ 同在组装上,排序应一致;② 的臂指派与 ① 的 `#chr` 同臂应
   双双出现;③ 的平均应落在 ② 的分布区间内,明显超出即有口径问题。
4. 参考(Mmul_T2T)是**另一个个体**,其臂长是量级参照而非期望值,Diff 列
   偏负是常态。

**误差来源清单**(报告应带的限定):TVR 丰富 → ②④ 均低估(经典基序被打散,
实测 ptg000067l 两端法差 20 倍);组装断点在阵列内 → ② 为下限;ITS 残留 →
③ 略高;`n_chrom_arms` 口径(见「n_chrom_arms 与两个指标的区别」)→ 整体比例缩放;参考个体差异 → Diff 解读。

### 各方法原理、输入数据与适用

| # | 方法 | 输入数据 | 原理 | 输出粒度 | 受比对偏差影响 | 适用 / 推荐 |
|---|---|---|---|---|---|---|
| ① | Telogator2 | 比对 BAM + 索引(`.bai`) | 读段种子-延伸匹配端粒/亚端粒参考 | 逐染色体臂、逐等位 | **是**(走参考比对) | 人/端粒较短;逐臂分布 |
| ② | Approach A 组装扫描 | 组装 FASTA(hifiasm)+ 参考 FASTA(锚定) | contig 两端 `-L` 窗口找**末端触及**的 CCCTAA/TTAGGG tract,再 minimap2 锚定参考染色体臂(「组装扫描(②)详解:末端触及判定与参考锚定」) | 每 contig 每端 + 逐臂 | 否(在组装上) | **小鼠首选**(30–150 kb);给的是**参考/组装**端粒长,非样本 |
| ③ | Approach B 读段密度 | **原始 / unmapped BAM 或 reads(须含全部读段)** | **全读段** telomeric k-mer 总碱基数 ÷ 染色体臂数 | 全基因组平均 | **否**(不比对,数 k-mer) | **无偏 ATL 首选**;数原始读段,含未比对 |
| ④ | Approach C tidk | 组装 FASTA | 社区工具 `tidk search` 在组装上搜端粒重复 | 每 contig | 否(在组装上) | 组装端粒验证 |
| ⑤ | `telomere_region_depth.py` | **比对 BAM** + 端粒区 BED | 统计端粒区**比对**测序深度 + 恢复率 | 每区域 | 是(仅诊断) | **不估长度**,只证明 ①/区域深度法的偏差 |
| ⑥ | TelSeq | **WGS/WES/长读长 BAM(原始或比对)** | 端粒 motif 读段占比 ÷ GC 48–52% 读段占比 × 参考端粒 GC 累计长度 ÷ 染色体端数 | 全基因组平均(单端 kb) | 否(不依赖参考比对位置) | **WGS/WES 首选**;长读长可作补充(「TelSeq(⑥)详解:读段 motif 计数 + GC 匹配校正」) |

> **输入数据怎么选(③ 的关键)**:③ 用 pysam 读 BAM,但数的是**读段序列的 k-mer**
> (`fetch(until_eof=True)`,含 `is_unmapped` 但有序列的读段),方法参考无关——
> **但只在输入 BAM 含全部读段时成立**。故 ③ 必须喂**原始/unmapped BAM(如
> `1_raw_data/*.HiFi.bam`)或 reads**;喂**比对+过滤 BAM(如 `3_align_bam/*.sorted.bam`,
> 实测 unmapped=0、纯端粒区深度≈0)会丢掉纯端粒读段,即使方法参考无关也照样低估 ATL**。
> "bam 天然不合适"要精确成:**比对/过滤 BAM 不合适,原始 unmapped BAM 合适**。
>
> **方法 ② 与 ③ 的区别要分清**:② 扫的是**组装 contig 末端**,给的是参考/组装的
> 端粒长度(不反映样本个体端粒);③ 数的是**样本原始读段**,给样本真实 ATL。
> 测"样本端粒长度"应选 ③。

### 组装扫描(②)详解:末端触及判定与参考锚定

实现:`bin/scan_assembly_telomere.py`(rule `assembly_telomere_scan`)。流程五步:

1. **末端 tract 识别**:每条 contig 的 5'/3' 端各取 `-L`(默认 50 kb)序列,
   正则找 CCCTAA/TTAGGG 单次命中,相邻命中 gap <30 bp 聚成 tract
   (tract 长 = 起止跨度,内部变异重复也计入)。
2. **末端触及判定**(`-E/--end_flank`,默认 100 bp):只保留**贴住 contig 末端**
   的 tract(起止距末端 ≤100 bp)。扫描窗内的**内部 tract 是 ITS 或断裂假象,
   不是染色体末端**——无此过滤时实测 37 个"末端信号"里 11 个是这类假象。
   每端取最长的末端 tract;命中门槛 `tel_length > 100 bp`,汇总统计只算 ≥1 kb。
3. **支持窗口**(`supporting_windows`):200 bp 窗 / 50 bp 步进、端粒占比 ≥50%
   (`-w/-e/-t`)的窗口数,tract 纯度 QC;为 0 说明命中散、慎信。
4. **参考锚定**(`-r/--ref_fasta`,调用 minimap2 `-x asm5 --secondary=no`,
   PAF 存 `anchor_flanks.paf`):取命中末端**内侧 `--flank_len`(默认 20 kb)
   亚端粒侧翼**比对参考,按最优命中分类:
   - `terminal`:命中距参考染色体末端 ≤`--anchor_window`(默认 2 Mb)→
     真染色体末端,并指派 `arm_id = chrN:5end/:3end`(按命中靠近参考哪一端);
   - `internal_hit`:命中在参考内部 → **组装在 ITS 处断裂的假阳性**。
     多条 contig 命中同一内部位点是其签名(实测 2 条 contig 同断在
     chr18 距末端 14.61 Mb 的同一 ITS);
   - `unanchored`:无命中 → 亚端粒在参考缺失/分歧,保留结果但不指派臂。
5. **逐臂对比**:配 `--ref_arm_tsv`(telomere_ref_annot 的
   `reference_ref_arm_telomeres.tsv`)后,stats 输出「样本 vs 参考」逐臂表
   (Sample/Ref/Diff)。解读:Diff ≈ 0 或正值 = 端粒阵列被完整跨越(测得接近
   全长);大幅负值 = 组装在阵列内截断,**测得是下限**。

图 2 三面板与之一一对应(见「图像结构与元件含义」)。**局限**:HiFi 组装常在端粒阵列内断裂,
② 整体偏下限;全长需 ONT ultra-long 或 T2T 级组装。同一臂出现多条 contig
锚定 = 单倍型冗余/组装重复,可作 purge 线索。

### 保留多重比对会怎样?

纯端粒读段在多条端粒间高度相似,比对时会**多重比对**(1 条 primary + N 条 secondary,
flag 0x100),每条记录的 `query_sequence` 是**同一条物理读段**。此时:

- **保留 secondary 一起数 k-mer** → 同一条端粒读段被数 N+1 次 → **端粒量虚高(重复计数)**;
- **丢弃 secondary(如 `-F 0x900`)** → 端粒信号丢失 → **低估**;
- 即:比对 BAM 里无论去留多重比对都有问题——**去则漏、留则重**。

而**原始(unmapped)读段不做比对,每条读段只出现一次**,天然没有多重比对/重复计数问题。
这正是 ③ 用原始 reads 作输入能绕开整个问题的原因。**结论:别在比对 BAM 上纠结多重比对
去留;直接用原始/unmapped 读段。**

### n_chrom_arms 与两个指标的区别

③ 报两个量——端粒碱基占比 $f = T / B$(**覆盖无关、稳健**)与每臂平均端粒长度
$\bar{TL} = T / (C \cdot n_{\mathrm{arms}})$(绝对长度,**已覆盖度归一化**);
覆盖度 $C = B_{\mathrm{all}} / G$($G$ = `--genome_size`,由 ref_annot 的
`reference_genome_size.txt` 提供;不传基因组大小则不报此指标)。符号与单观察示例见
「核心口径」。归一化消除"测得越多越大"的虚高——未归一化口径随测序深度线性
放大(实测 254,157 bp vs 归一化后 6,161 bp,比值 ≈ 覆盖度 41×)。

- `n_chrom_arms` 要按物种/倍性设:模块默认 40(小鼠 20 染色体二倍体计数);
  恒河猴二倍体计数 42(20 对常染色体 + XY;Mmul_10 参考的 22 条序列是
  1–20 + X + Y,X/Y 同属一对性染色体,不能按 22×2 计;与 GRCh38=46、
  GRCm39=40 同一换算口径——人参考 24 条序列同样不按 48 计),若按端粒端数
  (每染色体 2 端 ×2 拷贝)则为 84,口径不同绝对值差一倍。
  node.py 会按 `genome.default` 自动填(`GENOME_N_CHROM_ARMS`:小鼠 40、
  恒河猴 42、人 46),显式配置优先;未收录的基因组必须在配置里手动设置。
- 归一化后的 `per arm` 仍**含 ITS**(可按 ref_annot 的 ITS 基线扣除,通常 <1 kb/臂),
  与 `Telomeric fraction` 交叉验证更稳;不同深度样本可直接比。
- 跨样本比端粒长度:归一化 `per arm` 与 `Telomeric fraction` 都可直接比;
  未归一化的 `total_tel_bp`/`tel_bp_estimate` 受测序量影响,不可直接比。

### 比对偏差诊断:为什么"区域比对深度法"测端粒长度不可取

直觉上可在端粒区取比对读段、按覆盖深度/重复量推端粒长度。**但纯 (TTAGGG)n 读段
几乎比对不上**——诊断脚本 ⑤ 实测(恒河猴 ovary HiFi,luanchao-21310):

| 区域 | 平均比对深度 | 相对常染色质 |
|---|---|---|
| `telomere_core`(纯 TTAGGG) | **0.00–0.11×** | **~0–0.3%** |
| `subtelomere` | 33.9× | ~80% |
| 常染色质对照 | 42–43× | 100% |

即**纯端粒区比对深度比基因组平均低 ~300 倍,~99.7% 的纯端粒读段未比对/多比对而丢失**。

**为何不可取:**
1. 端粒长度 = 端粒重复的量;长度信息恰在那 99.7% 丢失的读段里 → 用比对深度/重复量
   估计 ATL 会**系统性低估**,且几乎无数据(0.1× 覆盖)。
2. 残留能比对的读段是带**唯一亚端粒锚点的偏倚子集**,不是随机样本,不能外推。
3. 结论:**区域比对深度法不可取**。测 ATL 用 ③(参考无关 k-mer)或 ①(逐臂);
   组装端粒长用 ②/④。脚本 ⑤ 把恢复率打印出来,低于阈值(默认 0.5)即自动判定"不可取"。

**如何判断某数据是否也中招(通用判据)**:用脚本 ⑤ 比较 `telomere_core` 深度 vs
常染色质对照深度,恢复率 = 二者之比;恢复率越低,比对深度法越不可信(本例≈0)。

> **补充(与 motif 分析的差别)**:比对偏差对**基序普查**影响小——普查只需"重复单元"
> 而非均匀深度,带锚点读段虽稀疏但携带长端粒束(数千 TTAGGG/TVR 单元),足以枚举基序谱;
> 但**逐端粒精确定量与长度估计**则完全不可靠。故 motif 结果可留,长度必须走 ③/①。

---

### TelSeq(⑥)详解:读段 motif 计数 + GC 匹配校正

实现:`bin/telseq_telomere.py`(rule `telseq_telomere`),复现 Ding et al.
(2014) *Estimating telomere length from whole genome sequence data*, Nucleic
Acids Research 42(9):e75 的口径。**输入是 BAM,不是 fastq**:`--bam` 用 pysam
逐条读记录(含读段序列),不依赖比对坐标(可比对 BAM,也可原始/unmapped BAM);
上游 WGS/WES 流程给 markdup BAM,Fiberseq/PacVar 给 `common/1_raw_data` 原始 BAM:

**为何参考缺端粒序列仍可用**:TelSeq 的信号取自读段序列本身的 TTAGGG/CCCTAA motif,
不要求参考组装或注释出端粒阵列——原文献正是针对 GRCh37 多数染色体末端仅为 N 的情况
设计的(端粒区无法可靠比对,标准比对给不出长度);参考在本方法里只用于两件事:
① $L_{\mathrm{GC}}$ = 参考中 GC 48–52% 区间累计长度(按 100 bp 窗从参考序列现算,
与端粒是否组装无关;含 N 的窗口不计入,参考组装缺口多时会略低估 $L_{\mathrm{GC}}$
并等比缩小 TL);② $n_{\mathrm{arms}}$ 染色体端数。会让结果失效的是**读段里缺端粒读段**
(只给过滤/去重后只剩比对读段的 BAM、或只含 mapped reads 的 BAM),而不是参考缺端粒。
BAM 默认会保留未比对读段(FLAG 0x4,RNAME=`*`、POS 0,配对中未比对端落在配对坐标处;
坐标排序时无配对参照的 unmapped 排到文件末尾),`pysam fetch(until_eof=True)` 能读到;
但上游 `samtools view -F 4`/`-q`、只导出比对端或去掉 SEQ 的步骤会把它们丢掉。
用 `samtools flagstat x.bam`(看 unmapped 计数)或 `samtools view -c -f 4 x.bam` 确认输入
BAM 未丢未比对读段。`telseq_telomere.py` 在扫描时记录 `mapped/unmapped/missing_seq`
计数写进 `*_telseq.tsv` 与 stats:若 `unmapped_records == 0` 则告警"输入 BAM 可能已过滤
unmapped 读段、估计可能低估",`records_without_seq > 0` 也告警。

1. **端粒读段计数**:逐读段统计非重叠 `TTAGGG` 与 `CCCTAA` 的 motif 数(取
   两方向较大值),$\ge k$(默认 7)记为端粒读段($n_{\mathrm{tel}}$)。
2. **GC 匹配读段(`n_gc`)**:GC 比例落在 `[gc_lower, gc_upper)`(默认
   0.48–0.52)的读段数。端粒 `(TTAGGG)n` 的 GC 恰为 50%,而测序文库存在
   GC 偏倚(高 GC 易扩增),用 GC 匹配读段作分母可消掉该偏倚。
3. **长度换算**:

   $$TL = \frac{n_{\mathrm{tel}}}{n_{\mathrm{gc}}} \cdot \frac{L_{\mathrm{GC}}}{1000 \cdot n_{\mathrm{arms}}}$$

   单位 kb,其中
   - $L_{\mathrm{GC}} =$ `genome_length_at_tel_gc`,即参考基因组中 GC 48–52% 的 100 bp 非重叠窗口累计长度
     (人参考约 332.7 Mb,原文即用该常数),由 `telomere_ref_annot.py` 按参考序列现算写入
     `reference_genome_tel_gc_length.txt`(非人物种自动用自身参考值);
   - $n_{\mathrm{arms}}$ = `n_chrom_arms` 为二倍体染色体数(人 46、小鼠 40;与
     「n_chrom_arms 与两个指标的区别」同口径,`node.py` 自动填)。
4. **输入 BAM 完整性检查**:扫描同时记录 mapped / unmapped(FLAG 0x4) /
   missing_seq 记录数(写入 TSV 与 stats);`unmapped_records == 0`(输入可能被
   `samtools view -F 4`/只导出比对读段过滤过)或存在无 SEQ 记录时告警,提示
   估计可能低估;`total_reads == 0` 时长度为 NA。
5. **输出 NA 的情形**:无 GC 匹配读段(或 BAM 无读段)→ 长度为 NA;
   有读段但无端粒读段 → 长度为 0。
6. **WES 适用性**:原文证明外显子组捕获后 10–50% 的 off-target 读段仍可估计
   相对端粒长度(与 WGS 估算 Spearman ρ≈0.78,`k=7`),故 WES 流程同样接入;
   WGS 上结果最稳定。
7. **长读长(Fiberseq / PacVar)适配**:`k=7` 与 100 bp 读长绑定(≥42 bp 端粒
   片段);直接把整条 20 kb HiFi read 拿来数 6-mer 会因随机命中(TTAGGG 在
   20 kb 中期望 ~5 次/方向)使 >10% 读段被判为 telomeric、长度虚高到 Mb 级。
   长读段流程(Fiberseq/PacVar)设 `Params.telomere.telseq.chunk_size=100`:
   每条 read 切成 100 bp 不重叠块、把块当读段按原公式计数(等价恢复 100 bp
   shotgun 设计);块尾不足 100 bp 的残段丢弃。短读段流程(WGS/WES Mutation)
   保持 `chunk_size=0`(整读段,原版 TelSeq)。与 ③ 一样从 `common/1_raw_data`
   的原始读段 BAM 输入(避免比对 BAM 的多重比对重复计数,「保留多重比对会怎样?」)。
8. **局限**:不区分端粒/ITS 读段的来源(ITS 略抬高值);对标比对 BAM
   (WGS/WES 的 markdup BAM、Fiberseq/PacVar 原始 BAM)计数所有记录、不做 flag
   过滤(与 TelSeq 原文一致),重复/次级比对会重复计入;结论按**组间相对比较**
   使用,不与 mTRF/Q-FISH 绝对长度等同。
9. **核心假设与长读长缺陷(必读)**:TelSeq 的前提是**读段对全基因组(含端粒阵列)
   均匀随机抽样**——原文献只在短读段 WGS/WES(100 bp reads)上验证。长读长 HiFi
   (Fiberseq/PacVar)不满足该前提:端粒 TTAGGG 阵列在原始 HiFi 读段中严重欠采样
   (聚合酶通过/CCS 过滤的覆盖偏倚),`chunk_size=100` 只能消除"整条 20 kb 读段里
   随机 6-mer 命中"的假阳性,不能校正覆盖不足,结果仍系统性偏低,只可当**下界**。
   实测(cynomolgus 卵巢 Fiberseq,2 样本):块模式 telseq 0.49/0.52 kb,而同批数据
   `assembly_scan`(hifiasm 组装末端,terminal-anchored,≥1 kb)均值 3.95/3.43 kb
   (中位 3.12/2.38 kb)、telogator2 逐臂 `TL_p75` 中位 1.19 kb(部分臂 2.5–9 kb),
   telseq 低 3–8 倍;整读段 k=7 在长读段上更是虚高到 16/13 Mb(随机 6-mer 命中),
   必须用 `chunk_size=100`。因此**长读长流程(Fiberseq/PacVar)不把 telseq 作为
   主要端粒读数**,默认方法列表不含它,仅作下界/质量参考;定量结论以 ②/① 为准。
   短读段 WGS/WES(Mutation 流程,`chunk_size=0`、`k=7`)是原版适用场景。

**生物学意义:** 端粒长度是细胞复制史与复制潜能的读数:端粒酶失活或 ALT 阴性时端粒随复制
逐代缩短,端粒缩短与 replicative senescence 及基因组不稳定性风险相关(综述见参考文献 3)。
本模块把同一份测序数据转成不同口径的端粒读数:② 给出组装/参考层面的逐臂下限,③ 与 ⑥
给出样本全基因组平均,⑤ 证明比对深度法不可取。样本间相对差异可用于比较不同培养条件/
状态的端粒维持水平,但各方法口径不同(全基因组平均 vs 逐臂下限),只做同方法内对比与互验,
不跨方法等同绝对长度。

## 参考文献

1. Telogator2 — https://github.com/telomere-toolkit(Telomere toolkit;
   如引用请以官方页面为准)
2. tidk — https://github.com/tolkit/tidk
3. 端粒与衰老综述:López-Otín C et al. *Hallmarks of aging: An expanding
   universe*. Cell 186(2):243–278, 2023. DOI: 10.1016/j.cell.2022.11.001
4. Ding Z, Mangino M, Aviv A, Spector T, Durbin R. *Estimating telomere length
   from whole genome sequence data*. Nucleic Acids Res 42(9):e75, 2014.
   DOI: 10.1093/nar/gku181
