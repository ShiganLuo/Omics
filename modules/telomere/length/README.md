# length — 端粒长度子模块(Telogator2 / 组装扫描 / 读段密度 / tidk / 深度 QC)

四种端粒长度测量方法并存:① Telogator2 逐染色体臂端粒长度;② 组装 contig
末端端粒重复扫描(推荐小鼠 30–150 kb 端粒,HiFi 读段 15–25 kb 跨不全);
③ 读段级 k-mer 密度全基因组平均;④ tidk 社区工具组装扫描。模块私有脚本
`bin/scan_assembly_telomere.py`、`bin/read_density_telomere.py`、`bin/reference_telomere_annot.py`、
`bin/plot_combined.py`、`bin/plot_util.py`、`bin/LogUtil.py`。

**参考引导**(`genome.fasta` 必填):一次生成的参考端粒注释
(`bin/reference_telomere_annot.py`,rule `telomere_ref_annot`)输出参考各臂
端粒长度、ITS 黑名单、基因组大小,供 ② minimap2 锚定 contig 末端到参考
染色体臂(区分真染色体末端 / ITS 断裂假阳性,逐臂对比样本 vs 参考)与
③ 覆盖度归一化(`--genome_size`,修掉 total_tel_bp 直接除臂数的虚高)共用。

另有**诊断脚本** ⑤ `bin/telomere_region_depth.py`:统计端粒区比对测序深度、
量化比对恢复率,**证明"区域比对深度法"测端粒长度不可取**(见 §3.6),本身不估长度。

> **方法选择在哪控制**:模块定义全部 rule、不写条件分支;`Params.telomere.method`
> (列表)决定跑哪几种,由 `node.py` 据此注册输出(见 §1.3)——符合"输出决定流程走向"。

---

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 说明 |
|---|---|
| `indir` + `bam_substring` | 形态 A 拼接:`{indir}/{sample_id}/{sample_id}[.{bam_substring}].bam`(+ `.bai`,Telogator2 需要) |
| `assembly_dir` | hifiasm 组装目录(centromere 模块产出):`{assembly_dir}/{sample_id}/assembly/asm.bp.p_ctg.fa`。assembly_scan/tidk 需要;也可用 dict-mode `inputs.assembly_scan.fasta`/`inputs.tidk.fasta` 每样本指定。**均未配置时直接报错(无回退路径)** |
| `genome.fasta` | **参考基因组 FASTA(参考引导必填)**:`telomere_ref_annot` 一次性生成参考各臂端粒长度/ITS 黑名单/基因组大小(`ref_annot/`),assembly_scan 锚定与 read_density 覆盖度归一化共用 |
| `samples` | 样本列表 |
| `comparisons` | 对比设计(平铺 `{对比名: {control_group_name, experimental_group_name, control_samples, experimental_samples}}`,subworkflow 从 `sample_params.comparisons` 嵌套展平)。合并图据此**对照组样本排最左**并标注组名/角色;缺省不排序 |
| tidk 数据库 | `~/.local/share/tidk/tidk_database.csv`;不存在时先跑 `tidk_init`(`tidk build`)建库 |

### 1.2 输出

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
{outdir}/ref_annot/reference_telomere_tracts.bed                # 参考端粒 tract(末端+ITS)
{outdir}/ref_annot/reference_its_blacklist.bed                  # ITS 黑名单(读段过滤预留)
{outdir}/ref_annot/reference_ref_arm_telomeres.tsv              # 参考各臂端粒长度(锚定对比用)
{outdir}/ref_annot/reference_genome_size.txt                    # 基因组大小(read_density 归一化)
{outdir}/ref_annot/reference_ref_telomere_stats.txt             # 参考注释汇总
{outdir}/ref_annot/reference_ref_telomere_lengths.{fmt}         # 图0 参考各臂端粒长度(多格式)
```

> **图片格式说明(限制)**:`all_final_alleles.png` / `violin_atl.png` 由
> telogator2 内部直接渲染,**无格式开关**(实测 `telogator2 --help` 只有
> `[ALL_FINAL_ALLELES.PNG]` / `[VIOLIN_ATL.PNG]` 两组坐标轴参数,无任何
> 图片格式选项),因此本模块不提供 `formats` 参数、不做多格式展开,输出
> 固定为 png。其他模块的多格式 `formats` 参数不适用于此处(不伪造支持)。

### 1.3 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `indir` / `outdir` / `logdir` | — | `input` / `output` / `logs` | 目录 |
| `bam_substring` | 文件名插入段 | `""` | 见输入 |
| `assembly_dir` | — | `""` | 见输入 |
| `Params.telomere.enabled` | — | `false` | 是否启用端粒步骤 |
| `Params.telomere.method` | — | 全部 4 种 | **列表**:要跑的方法(`telogator2`/`assembly_scan`/`read_density`/`tidk`)。空/缺省=全跑;由 `node.py` 据此注册输出,Snakemake 反推只跑所选。选法与模块无关 |
| `Params.telomere.species` | `-t` | `human` | 非 human 时自动找 telogator2 安装内 `non-human/telogator-ref-<species>.fa.gz`,找不到回退默认;`node.py` 在 `genome.references.<genome>.subtel_ref` 未配置且 species≠human 时跳过 telogator2 方法(告警,不报错)并保留其余方法 |
| `Params.telomere.assembly_scan_length` | `-L` | `50000` | 组装末端扫描长度(bp) |
| `Params.telomere.n_chrom_arms` | `-n` | `40` | 染色体臂数(读段密度法分母) |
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
tidk build && tidk search --string TTAGGG --output s1_tidk_search \
  --dir out/tidk/s1 asm.bp.p_ctg.fa
# ⑤ 比对偏差诊断(不估长度;量化纯端粒区比对恢复率,判定区域深度法可取与否)
python modules/telomere/length/bin/telomere_region_depth.py \
  -b s1.bam -d telomere_regions.bed \
  -c "chr1:120000000-120100000" -s s1 -o out/depth_qc/s1
```

---

## 2. 结果解读

### 2.1 表格 / 文本输出怎么读

- `*_stats.txt`(assembly_scan / read_density):给**平均端粒长度**与分布统计
  (Count/Mean/Median/Std/Min/Max/Q25…);read_density 还给 `Telomeric fraction`
  (端粒碱基占比,覆盖无关)与 `Avg telomere per arm`(覆盖度归一化,
  = total_tel_bp ÷ 覆盖度 ÷ n_chrom_arms,口径见 §3.5);assembly_scan 有锚定时
  追加「Reference Anchoring」(terminal/internal_hit/unanchored 计数)与
  「Per-Arm Sample vs Reference」逐臂表(样本 vs 参考 Diff)。
- `tlens_by_allele.tsv`(telogator2):**逐等位**(per-allele)端粒长度,每行一个等位;
  端粒等位间差异大,这是它的价值。
- `*_assembly_telomere.tsv`:每 contig 每端的端粒长(位置/长度/motif/支持窗口数),
  有锚定时追加 `ref_tname`/`ref_dist_to_end`/`anchor_class`/`arm_id`/`ref_tel_length`
  列(`internal_hit` = 组装在 ITS 处断裂的假阳性,详见 §3.3)。
- `*_tidk_telomeres.tsv`:tidk 原生输出,组装上搜到的端粒重复段。
- ⑤ `*_telomere_region_depth.tsv/stats.txt`:每区域比对深度 + 恢复率 + "可取/不可取"判定。
- `ref_annot/reference_ref_arm_telomeres.tsv` / `reference_its_blacklist.bed`:
  参考各臂端粒长(② 逐臂对比基准)/ ITS 黑名单(读段级过滤预留)。

方法间互验:②/③/④ 互为验证;小鼠以 ② 为准,样本 ATL 以 ③ 为准。
② 锚定给出的臂指派可与 ① telogator2 的 `#chr` 互验——同一臂两边都该出现。

### 2.2 图像结构与元件含义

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
  方法/列名)。跨样本比较优先看 `tel_fraction`(§3.5),`tel_bp_estimate`
  受测序量影响。

---

## 3. 算法原理

端粒(TTAGGG 重复)长度是细胞衰老与基因组稳定性的经典指标。难点:**纯端粒
(TTAGGG)n 超出 HiFi 读长、且极难唯一比对**——这直接决定哪些方法可信。模块并行
多种方法,并用诊断脚本 ⑤ 摆出证据说明"比对/区域深度法"为何不可取。

### 3.1 端粒长度估计的本质问题:被测量是什么、误差从哪来

**"端粒长度"不是一个数**。单条染色体末端的 (TTAGGG)n 阵列长度,在不同细胞、
不同等位、不同臂之间都不同;"样本端粒长度"只能是某个统计量——某条臂的值、
逐臂分布、或全基因组平均。先明确要哪个量,再选方法;任何报告都应写清口径。

**四个根本难点**:

1. **序列无锚点**:(TTAGGG)n 均一重复,读段落进去两头都对不上位置——比对不上
   (§3.6:纯端粒区比对深度 ~0.1×),组装里塌缩或断开。
2. **长度超读长**:阵列 5–15 kb(猕猴/人)、30–150 kb(小鼠),HiFi 读段只有
   15–25 kb——多数读段跨不全,阵列中部的读段连"属于哪条臂"都无法指派。
3. **长度 = 两端距离**:只有单分子同时带上亚端粒边界与染色体物理末端才能给出
   真长。多条读段聚合覆盖只能给统计平均(③ 的用法),不能还原单臂两端距离——
   "多条 reads 覆盖了端粒"≠"跨越了端粒"。
4. **伪影同序列**:ITS、亚端粒散在重复与真端粒序列完全相同(见 §2.1 的
   `internal_hit`、§3.3 的末端触及过滤)。任何不做位置判定的计数都混入假阳性。

**各方法实际测的量与系统偏差**(都号称"端粒长度",实测各是其中一段):

| 方法 | 实测量 | 系统偏差方向 | 能下的结论 |
|---|---|---|---|
| ① telogator2 | 读段末端经典重复长(TL_p75)+ 变异区(tvr_len) | 读段片段 < 真长(读长限制) | 逐臂片段分布、等位差异;**不是全长** |
| ② assembly_scan | contig 末端连续 tract 跨度 | 组装在阵列内断 → **下限**;跨全时 = 全长 | 逐臂下限;Diff≈0 的臂可报全长 |
| ③ read_density | 全基因组端粒含量 ÷ 覆盖度 ÷ 臂数 | 含 ITS(小,可扣);统计平均,抹平臂间差异 | 全基因组平均长度;**不能给单臂** |
| ④ tidk | 10 kb 窗内经典基序拷贝数 | TVR 不计、长阵列跨窗封顶 | 半定量旁证 |
| ⑤ 比对深度 | 端粒区比对深度 | ~99.7% 读段丢失 | **不可测长**(§3.6) |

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
③ 略高;`n_chrom_arms` 口径(§3.5)→ 整体比例缩放;参考个体差异 → Diff 解读。

### 3.2 各方法原理、输入数据与适用

| # | 方法 | 输入数据 | 原理 | 输出粒度 | 受比对偏差影响 | 适用 / 推荐 |
|---|---|---|---|---|---|---|
| ① | Telogator2 | 比对 BAM + 索引(`.bai`) | 读段种子-延伸匹配端粒/亚端粒参考 | 逐染色体臂、逐等位 | **是**(走参考比对) | 人/端粒较短;逐臂分布 |
| ② | Approach A 组装扫描 | 组装 FASTA(hifiasm)+ 参考 FASTA(锚定) | contig 两端 `-L` 窗口找**末端触及**的 CCCTAA/TTAGGG tract,再 minimap2 锚定参考染色体臂(§3.3) | 每 contig 每端 + 逐臂 | 否(在组装上) | **小鼠首选**(30–150 kb);给的是**参考/组装**端粒长,非样本 |
| ③ | Approach B 读段密度 | **原始 / unmapped BAM 或 reads(须含全部读段)** | **全读段** telomeric k-mer 总碱基数 ÷ 染色体臂数 | 全基因组平均 | **否**(不比对,数 k-mer) | **无偏 ATL 首选**;数原始读段,含未比对 |
| ④ | Approach C tidk | 组装 FASTA | 社区工具 `tidk search` 在组装上搜端粒重复 | 每 contig | 否(在组装上) | 组装端粒验证 |
| ⑤ | `telomere_region_depth.py` | **比对 BAM** + 端粒区 BED | 统计端粒区**比对**测序深度 + 恢复率 | 每区域 | 是(仅诊断) | **不估长度**,只证明 ①/区域深度法的偏差 |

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

### 3.3 组装扫描(②)详解:末端触及判定与参考锚定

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

图 2 三面板与之一一对应(见 §2.2)。**局限**:HiFi 组装常在端粒阵列内断裂,
② 整体偏下限;全长需 ONT ultra-long 或 T2T 级组装。同一臂出现多条 contig
锚定 = 单倍型冗余/组装重复,可作 purge 线索。

### 3.4 保留多重比对会怎样?

纯端粒读段在多条端粒间高度相似,比对时会**多重比对**(1 条 primary + N 条 secondary,
flag 0x100),每条记录的 `query_sequence` 是**同一条物理读段**。此时:

- **保留 secondary 一起数 k-mer** → 同一条端粒读段被数 N+1 次 → **端粒量虚高(重复计数)**;
- **丢弃 secondary(如 `-F 0x900`)** → 端粒信号丢失 → **低估**;
- 即:比对 BAM 里无论去留多重比对都有问题——**去则漏、留则重**。

而**原始(unmapped)读段不做比对,每条读段只出现一次**,天然没有多重比对/重复计数问题。
这正是 ③ 用原始 reads 作输入能绕开整个问题的原因。**结论:别在比对 BAM 上纠结多重比对
去留;直接用原始/unmapped 读段。**

### 3.5 n_chrom_arms 与两个指标的区别

③ 报两个量——`Telomeric fraction = total_tel_bp / total_read_bp`(端粒碱基占比,
**覆盖无关、稳健**)与 `Avg telomere per arm`(绝对长度,**已覆盖度归一化**):
`Avg = total_tel_bp ÷ 覆盖度 ÷ n_chrom_arms`,覆盖度 = `total_all_bp ÷ 基因组大小`
(`--genome_size`,由 ref_annot 的 `reference_genome_size.txt` 提供;不传基因组大小
则不报此指标)。归一化消除"测得越多越大"的虚高——未归一化口径随测序深度线性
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

### 3.6 比对偏差诊断:为什么"区域比对深度法"测端粒长度不可取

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

## 4. 参考文献

1. Telogator2 — https://github.com/telomere-toolkit(Telomere toolkit;
   如引用请以官方页面为准)
2. tidk — https://github.com/tolkit/tidk
3. 端粒与衰老综述:López-Otín C et al. *Hallmarks of aging: An expanding
   universe*. Cell 186(2):243–278, 2023. DOI: 10.1016/j.cell.2022.11.001
