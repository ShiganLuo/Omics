# eccdna/repeat — eccDNA 断点/环体/junction 重复序列特征与汇总图

C 形态子模块（父模块 `modules/eccdna`），四条规则：
`eccdna_repeat_breakpoint`（断点重复含量，3 个零模型）、
`eccdna_repeat_body`（环体重复富集，同染色体同长度背景）、
`eccdna_repeat_microhomology`（junction 微同源）、
`eccdna_repeat_figure`（2×2 汇总图）。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 配置键 / 来源 | 说明 |
|---|---|---|
| `{ecdna_dir}/{sample_id}/decoil/reconstruct.ecDNA.filtered.bed` | `ecdna_dir`（= `decoil_config["outdir"]/sample`）、`samples` | 过滤后 ecDNA 片段 BED（0-based half-open） |
| `{ecdna_dir}/{sample_id}/decoil/reconstruct.links.ecDNA.filtered.txt` | 同上 | decoil junction links（`n1 n2 n1.side n2.side circ_id`；节点号 = filtered.bed 数据行序号 1-based；side 1 = end 侧、0 = start 侧） |
| `genome.rmsk_gtf` | 流程从 `genome.references.<g>.rmsk_gtf` 投影（**必需**；缺则 `_require` 报错） | UCSC rmsk GTF（含 `family_id`/`class_id` 属性；纯文本或 `.gz`） |
| `genome.fai` | 流程从 `genome.references.<g>.fai_index` 投影 | chromosome sizes：脚本只读每行前两列（`chrom\tsize`），`.fai` 可直接用 |
| `genome.fasta` | 流程从 `genome.references.<g>.fasta` 投影 | 参考 FASTA（需有同名 `.fai`；`junction_microhomology` 随机读序列） |

### 1.2 输出（均在 `{outdir}/analysis/repeat/`）

```
breakpoint_loci.tsv                   # 断点位点表（跨样本折叠 + 窗口命中 + 最近重复距离）
breakpoint_window_summary.tsv         # 窗口 × key × 零模型：obs_frac/null_frac/enrichment/p_emp/p_emp_low
breakpoint_family_composition.tsv     # ±comp_window 家族组成 vs 3 零模型（含 p_fdr）
ecdna_regions.tsv                     # 全部样本 eccDNA 片段合并区间表
ecdna_repeat_enrichment_class.tsv     # class/any 级环体重复覆盖 vs 匹配背景
ecdna_repeat_enrichment_family.tsv    # family 级环体重复覆盖 vs 匹配背景
ecdna_repeat_per_sample.tsv           # 每样本 eccDNA bp 与 any/LINE/SINE/LTR/DNA 占比
junction_microhomology.tsv            # 每 junction 微同源长度与 flank 序列
microhomology_summary.tsv             # 阈值 mh>=t：obs_n/null_mean_n/enrichment/p_emp
eccdna_repeats_summary.<fmt>          # 2×2 汇总图（fmt ∈ repeat.formats）
```

回执 `*.sh` 在 `{outdir}/analysis/repeat/`；日志 `{logdir_combine}/eccdna/eccdna_repeat_*.log`；
rmsk 解析缓存 `{outdir}/analysis/repeat/_cache/{breakpoint,body}/`（按规则隔离，输入不变时复用）。

### 1.3 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `Params.eccdna.repeat.enabled` | —（node.py 闸门） | `true` | 是否注册本子模块产物（还需 `rmsk_gtf` 非空） |
| `Params.eccdna.repeat.formats` | `-f/--format`（repeatable） | `["png","pdf"]`（模块模板 `["png"]`） | 汇总图格式（matplotlib savefig 全集） |
| `Params.eccdna.repeat.dpi` | `--dpi` | 200 | 栅格格式分辨率 |
| `...repeat.breakpoint.windows` | `--windows` | `0,25,50,100,250,500,1000,2000,5000` | 断点两侧半窗（bp），逗号分隔 |
| `...breakpoint.comp_window` | `--comp-window` | 500 | 家族组成统计的半窗（bp） |
| `...breakpoint.tolerance` | `--tolerance` | 200 | 跨样本断点折叠距离（bp） |
| `...breakpoint.local_flank` | `--local-flank` | 50000 | 局部零模型：环跨度两侧 ±flank 范围（bp） |
| `...breakpoint.n_draws` | `--n-draws` | 1000 | 每个断点位点的置换次数（每个零模型） |
| `...breakpoint.seed` | `--seed` | 0 | RNG 种子 |
| `...repeat.enrichment.n_draws` | `--n-draws` | 1000 | 每个 eccDNA 区间的背景放置次数 |
| `...enrichment.seed` | `--seed` | 0 | RNG 种子 |
| `...repeat.microhomology.flank` | `--flank` | 50 | junction 两侧各取向内 bp 数 |
| `...microhomology.tolerance` | `--tolerance` | 200 | junction 跨样本折叠距离（bp） |
| `...microhomology.n_draws` | `--n-draws` | 1000 | 零模型随机断点对抽取次数 |
| `...microhomology.seed` | `--seed` | 0 | RNG 种子 |
| `...repeat.figure.min_family_bp` | `--min-family-bp` | 5000 | 面板 C 只画 eccDNA 覆盖 ≥ 该 bp 的 family |
| `...figure.top_n` | `--top-n` | 10 | 面板 B/C 最多画多少个 family |
| — | `--cache-dir` | `{outdir}/analysis/repeat/_cache/<rule>` | rmsk 索引 pickle 缓存目录（规则私有） |
| `genome.rmsk_gtf` / `genome.fai` / `genome.fasta` | `--rmsk` / `--chrom-sizes` / `--genome-fasta` | — | 必须由流程配置投影 |
| (resources) | — | breakpoint/body 1/16000；microhomology 1/8000；figure 1/4000 | `rule_res` 可覆盖 |

直接调用示例：

```bash
python modules/eccdna/bin/breakpoint_repeat.py \
  --ecdna-bed S1=results/45/PacVar/eccdna/sample/S1/decoil/reconstruct.ecDNA.filtered.bed \
  --rmsk <rmsk.gtf.gz> --chrom-sizes <genome.fa.fai> --out-dir out/repeat

python modules/eccdna/bin/ecdna_repeat_enrichment.py \
  --ecdna-bed S1=.../reconstruct.ecDNA.filtered.bed \
  --rmsk <rmsk.gtf.gz> --chrom-sizes <genome.fa.fai> --out-dir out/repeat

python modules/eccdna/bin/junction_microhomology.py \
  --ecdna-bed S1=.../reconstruct.ecDNA.filtered.bed \
  --ecdna-links S1=.../reconstruct.links.ecDNA.filtered.txt \
  --genome-fasta <genome.fa> --out-dir out/repeat

python modules/eccdna/bin/plot_eccdna_repeats.py --out-dir out/repeat \
  --min-family-bp 5000 --top-n 10 --dpi 200 -f png -f pdf
```

## 2. 核心口径

### 2.1 断点重复含量（`breakpoint_repeat.py`）

- **断点位点**：把全部样本 filtered BED 的每个片段两端（`start`、`end`）记为边界记录；
  同染色体按坐标排序，相邻边界间距 $\le \texttt{tolerance}$ 归入同一簇
  （单趟顺序折叠，传递链）；位点坐标 = 簇内坐标的中位数，`locus_id = BP001…`。
- **窗口命中**：对每个位点与每个窗口 $w$：
  - $w = 0$：`contains(chrom, pos)`，位点落在 rmsk 合并区间内即命中；
  - $w > 0$：`overlap_bp(chrom, pos-w, pos+w) > 0`。
  key 集合 = `any` + 每个 rmsk class。观察值
  $\text{obs\_frac}_{w,k} = \frac{1}{L}\sum_{i=1}^{L} \mathbb{1}[\text{hit}_{i}(w,k)]$。
- **三个零模型**（每个位点每次置换抽一个随机位置，共 `n_draws` 次；
  按位点类型保持同样的计算）：
  - `local`：在环跨度 $[s, e]$ 两侧各扩 `local_flank` 的区间内均匀抽，
    $[ \max(0, s-\text{flank}), \min(\text{chromSize}, e+\text{flank}) )$；
  - `circle_interior`：在环自身 merged 片段区间并集内按长度加权均匀抽
    （即“真正上了环的那段 DNA”）；
  - `genome`：在该染色体全长均匀抽。
  每次置换统计命中位点数占比；`null_mean_frac` = 置换均值；
  $\text{enrichment} = \text{obs\_frac} / \text{null\_mean\_frac}$；
  单侧经验 p = $\frac{1 + \#\{\text{null} \ge \text{obs}\}}{1 + n_{\text{draws}}}$，
  `p_emp_low` 用 $\le$ 端。
- **最近重复距离**：`nearest_distance(chrom, pos)`，位点在重复区间内记 0，
  否则到最近合并区间端点的 bp 距离（`breakpoint_loci.tsv` 的 `nearest_repeat_bp`）。
- **家族组成**：位点 $\pm\texttt{comp\_window}$ 内命中的全部 rmsk 元素按 family 去重；
  某 family 的 `obs_locus_frac` = 区间与含该 family 的位点占比；零模型对随机位置做同法统计；
  $p_{\text{emp}}$ 单侧、`p_fdr` 为该零模型下所有 observed>0 的 family 的 BH-FDR。

### 2.2 环体重复富集（`ecdna_repeat_enrichment.py`）

- **环体区间**：把全部样本的 filtered BED 片段按 `sample` 收集后合并重叠区间（跨样本并集，
  同一位点只算一次）→ `ecdna_regions.tsv`；总长 $B = \sum (e-s)$。
- **观测覆盖**：对每个 key（`any`、每个 class、每个 family），
  $\text{obs\_frac}_k = \frac{1}{B}\sum_{r \in R}\text{overlap\_bp}(r, k)$。
- **背景**：每次置换，每个 eccDNA 区间独立随机重放到同染色体的 `[0, chromSize-len]`
  内随机起点（长度保持）→ 背景覆盖比 $b_d$；$\text{bg\_frac\_mean} = \frac{1}{D}\sum_d b_d$；
  $\text{enrichment} = \text{obs\_frac}/\text{bg\_frac\_mean}$；
  $p_{\text{emp}} = \frac{1+\#\{b_d \ge \text{obs\_frac}\}}{1+D}$（下尾 `p_emp_low` 对称）；
  `p_fdr` = 同一张表内所有 key 的 BH-FDR（class 表 = `any`+classes；family 表 = families）。
- **genome_frac** = 该 key 的合并覆盖碱基数 ÷ 全基因组碱基数（`chrom-sizes` 之和）；
  `enrichment_vs_genome = obs_frac / genome_frac`。

### 2.3 junction 微同源（`junction_microhomology.py`）

- **junction 几何**：links 行 `n1 n2 side1 side2` 对应 filtered BED 的 1-based 行号；
  side 1 = 片段的 end 坐标端、side 0 = start 坐标端；按片段链方向（当前全为 `+`，
  `-` 做反向互补防御）判定上游 3' 端与下游 5' 端。
- **flank 与 k**：上游取分子方向末 `flank` bp，下游取分子方向首 `flank` bp；
  微同源长度 $k = \max\{k: \text{up}[-k:] = \text{down}[:k]\}$（无则 0）——
  即跨连接点的短直接重复（放置歧义足迹）。
- **跨样本折叠**：key = 两个断点坐标各自除以 `tolerance` 取整后的无序对
  $((\text{chrom}, \lfloor p_1/\text{tol}\rfloor), (\text{chrom}, \lfloor p_2/\text{tol}\rfloor))$；
  同 key 取 $k$ 最大的记录作为唯一代表（`unique_representative=yes`）。
- **零模型**：对每个唯一 junction 每次置换重新抽两个同染色体断点位置
  （3' 端在 $[w, \text{size}]$ 均匀、5' 端在 $[0, \text{size}-w]$ 均匀），同法算 $k$；
  阈值表 $t \in \{1,2,3,5,8,10\}$：`obs_n` = 唯一 junction 中 $k \ge t$ 的个数，
  `null_mean_n` = 置换均值，`enrichment = obs_n / null_mean_n`，
  $p_{\text{emp}} = \frac{1+\#\{\text{null}_n \ge \text{obs}_n\}}{1+D}$。

### 2.4 汇总图（`plot_eccdna_repeats.py`）

- 读 4 张表：`breakpoint_window_summary.tsv`、`breakpoint_family_composition.tsv`、
  `ecdna_repeat_enrichment_family.tsv`、`microhomology_summary.tsv`；
  四表全空（无 ecDNA 输入）时写占位图 "No ecDNA detected"。

## 3. 结果解读

### 3.1 表格列

- **breakpoint_window_summary.tsv**：`window_bp`、`key`（`any`/`class:<cls>`）、`obs_frac`、
  `n_loci_hit`、`null`（`local`/`circle_interior`/`genome`）、`null_mean_frac`、
  `enrichment`、`p_emp`（上尾）、`p_emp_low`（下尾）。
- **breakpoint_family_composition.tsv**：`family,class,obs_locus_frac,n_loci_hit,null,
  null_mean_frac,enrichment,p_emp,p_fdr`。
- **ecdna_repeat_enrichment_{class,family}.tsv**：`key,class,ecdna_bp,ecdna_frac,
  bg_frac_mean,enrichment,p_emp,p_emp_low,p_fdr,genome_frac,enrichment_vs_genome`。
- **junction_microhomology.tsv**：`sample,circ,up_chrom,up_pos,down_chrom,down_pos,
  mh_len,up_flank_tail,down_flank_head,unique_representative`（tail/head 各 12 bp 便于核验）。
- **microhomology_summary.tsv**：`threshold`（如 `mh>=2`）、`obs_n`、`null_mean_n`、
  `enrichment`、`p_emp`。

### 3.2 图像结构与元件含义（`eccdna_repeats_summary.<fmt>`）

四面板 2×2：

- **A 断点重复含量**：横轴 = 断点周围窗口（bp，symlog 刻度），纵轴 = 有重复的断点比例；
  实线 = 观察值（`obs_frac`，`any`），三条虚线 = 三个零模型均值
  （gold=local、slate=circle interior、teal=genome）；观察线高于零模型线 = 断点
  周围重复含量高于随机背景。
- **B 断点近邻家族组成**：横向条形，仅保留 `obs_locus_frac ≥ 0.10` 的 family，
  按 local 零模型 enrichment 排序取前 `top_n`；虚线 = 1；锈红条 = `p_fdr < 0.05`，
  深蓝条 = 未过；条旁标 `p_emp`，`*` = `p_emp<0.05`、`**` = `p_fdr<0.05`。
- **C 环体重复家族富集**：仅保留 `ecdna_bp ≥ min_family_bp` 且 enrichment>0 的 family，
  按 enrichment 降序取前 `top_n`；金色条 = `p_emp < 0.05`；虚线 = 1；
  标注同 B（`*`/`**`）。
- **D junction 微同源**：每个阈值 $t$ 两根柱：深蓝 = `obs_n`，金色 = `null_mean_n`；
  `p_emp < 0.05` 的阈值上方标 p 值；$\ge$ 阈值时观察柱明显高于零模型柱 =
  短同源介导（MMEJ 样）连接证据。
- **看图要点**：A 看「多窗口同向」而非单点；B/C 的星号只在 `p_fdr`（跨 family 校正）
  时才算稳健，`p_emp` 星为名义；D 只看低阈值（2–5 bp）差异，长同源缺失属正常。

## 4. 算法原理、统计口径与生物学意义

### 4.1 数据结构与查询正确性

- `RmskIndex` 把 rmsk GTF 解析为 `chrom -> [(start, end, fam_idx, cls_idx)]`
  （0-based half-open，按 start 排序），`family_bp(key)` 与 `overlap_bp` 都在
  **按键合并后的区间集合**上计算（`any`、每个 class、每个 family 独立合并）：
  嵌套/重叠元素对同一 key 只计一次覆盖，避免多个转录本/重复片段重复计数。
- `overlap_bp` 用 `bisect_right(ends, start)` 定位首个可能区间，逐区间累加
  $\min(end, e_i)-\max(start, s_i)$（$O(\log N + k)$）；`contains` 用 `bisect_left(ends, pos+1)`
  （$O(\log N)$）；`nearest_distance` 只检查相邻两个合并区间（$O(\log N)$），
  因为最近区间必在二分定位的左右邻位。
- `FastaReader` 只依赖 `.fai`（无需 pysam）：按 `offset + (pos//line_bases)*line_width`
  换算字节偏移后 `seek/read`，返回大写序列；`revcomp` 用于 `-` 链防御。
- 随机数全程单流 `random.Random(seed)`，所有置换在固定种子下可复现；
  rmsk 解析 pickle 缓存以 `rmsk 路径 + size + mtime` 作键（缓存失效自动重解析）。

### 4.2 统计口径（假设检验）

- **原假设 $H_0$（三类读数分别操作化）**：
  1) 断点重复含量：`断点位点的重复命中概率与随机位置（三个零模型之一）相同`
     ——单元是断点位点（$L$ 个），统计量是窗口命中比例或某 family 的位点占比；
  2) 环体重复富集：`eccDNA 区间的重复碱基覆盖比例与同染色体同长度随机区间相同`
     ——单元是 eccDNA 合并区间，统计量是覆盖比例之差（`enrichment`）；
  3) junction 微同源：`junction 两侧 flank 的微同源长度分布与同染色体随机断点对相同`
     ——单元是跨样本折叠后的唯一 junction，统计量是 $k \ge t$ 的个数。
- **设计推导**：观察单元的内部长度/序列结构受区域重复密度与染色体尺度混杂，
  因此零模型选择上分别设 local（同环邻域，控区域密度）、circle_interior（环上 DNA
  本身）、genome（同染色体）三层——三者一致才称稳健；环体富集用同染色体同长度
  随机重放控长度；微同源用同染色体随机断点对控 GC/序列组成。
- **多重性口径**：
  - 断点 family 组成：每个零模型内对 observed>0 的 family 做 BH-FDR（`p_fdr` 列），
    跨零模型不合并（三个零模型是同一主张的三种敏感度设计，不作 3 次检验展开）；
  - 环体富集：class 表（`any`+classes）与 family 表（所有 family）各自 BH-FDR（`p_fdr`）；
  - 微同源：6 个阈值 `mh>=1…10` 是同一统计量的累积曲线，`p_emp` 不做事后校正，
    阈值间显著性是探索性读数（结论以形状/量级为主，不按某个阈值一锤定音）；
  - 经验 p 下限 = $1/(n_{\text{draws}}+1)$（1000 次置换时 0.001），
    `enrichment=inf` 表示零模型均值为 0（见输出列）。
- **效应量与显著性分开**：`enrichment`（比值）给效应大小，`p_emp/p_fdr` 给证据强度；
  两者不互换——如 family 级富集 FDR 不过线时只能称候选。

### 4.3 生物学意义

- **断点重复含量**回答 ecDNA 断点是否偏好重复序列：断点精确落在重复内/
  落在重复近邻（如 ERV 家族）分别指向不同形成机制（非同源末端/微同源 vs
  重复介导的重组）；三层零模型用于区分「局部重复密度高」与「断点特异富集」。
- **环体重复富集**刻画环上 DNA 的重复组成（class/family），与背景比较得到哪些
  重复类型更容易被保留/扩增到环上（如 LTR 类富集）。
- **junction 微同源**检测跨连接点的短直接重复（MMEJ/alt-EJ 足迹）；只有
  2–5 bp 层级的富集提示短微同源参与，长同源缺失说明无长同源介导。
- 以上读数均为**序列组成/关联性**证据，不能单独证明某条修复通路因果参与；
  与 `family/` 的断点共享结构及表达证据交叉解读时应保持此边界。

## 5. 参考文献

- Giurgiu M, et al. Reconstructing extrachromosomal DNA structural heterogeneity
  from long-read sequencing data using Decoil. *Genome Research* 2024.
  doi:10.1101/gr.279123.124（ecDNA/links 结构来源）。
- UCSC RepeatMasker / rmsk TE GTF 注释（`genome.rmsk_gtf`），RepeatMasker
  Open-4.0（http://www.repeatmasker.org）；GENCODE vM38 注释配合使用。
- 微同源（microhomology）与 MMEJ/alt-EJ 的判定原理沿用本项目 `METHOD.md` 的
  序列级定义（本项目自建方法，无外部黑箱）。
