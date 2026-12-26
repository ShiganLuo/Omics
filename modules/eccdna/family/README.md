# eccdna/family — 跨样本断点共享家族、基因注释与家族结构图

C 形态子模块（父模块 `modules/eccdna`），三条规则：
`eccdna_family_cluster`（跨样本断点共享家族聚类）→
`eccdna_family_genes`（家族基因座注释）→
`eccdna_family_figure`（家族结构图）。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入 | 来源 / 配置键 | 说明 |
|---|---|---|
| `{ecdna_dir}/{sample_id}/decoil/reconstruct.ecDNA.filtered.bed` | `ecdna_dir`（= 上游 `decoil_config["outdir"]/sample`）；`samples` | Decoil 过滤后 ecDNA 片段 BED：`chr start end circ_id fragment_id strand coverage estimated_proportions`（0-based half-open） |
| `genome.gtf` | `genome.gtf`（流程从 `genome.references.<g>.gtf` 投影） | 基因注释（GENCODE；纯文本或 `.gz`） |
| `family/breakpoint_families.tsv` | 上游规则 `eccdna_family_cluster` 输出 | 与基因注释/图共享的家族定义（单一事实源） |

依赖关系：`family_genes` 与 `family_figure` 以 `breakpoint_families.tsv` 为
`input:`，保证三者使用同一份家族划分（图不再自行重聚类）。

### 1.2 输出

```
{outdir}/analysis/family/breakpoint_families.tsv                    # 每个家族一行（成员、断点明细）
{outdir}/analysis/family/breakpoint_family_genes.tsv                # 家族 × 重叠基因（full/partial）
{outdir}/analysis/family/breakpoint_family_genes_structures.tsv     # 家族 × 基因 × exon/UTR block
{outdir}/analysis/family/breakpoint_families.<fmt>                  # 家族结构图（fmt ∈ formats）
```

`<fmt>` 按 `Params.eccdna.family.formats` 展开（默认 `["png", "pdf"]`）。
回执 `*.sh` 落在各规则输出目录；日志
`{logdir_combine}/eccdna/eccdna_family_{cluster,genes,figure}.log`。

### 1.3 参数

| 参数 | CLI | 默认 | 说明 |
|---|---|---|---|
| `Params.eccdna.family.enabled` | —（node.py 闸门） | `true` | 是否在 PacVar 注册本子模块产物 |
| `Params.eccdna.family.tolerance` | `--tolerance` / `-t` | 200 | 断点匹配容差（bp） |
| `Params.eccdna.family.min_shared` | `--min-shared` / `-m` | 2 | 连接两环所需的最少共享断点数 |
| `Params.eccdna.family.formats` | `-f`（可重复） | `["png","pdf"]`（模块模板 `["png"]`） | 图输出格式（matplotlib savefig 全集） |
| `Params.eccdna.family.dpi` | `--dpi` | 300 | 栅格格式分辨率 |
| `ecdna_dir` | `--decoil-dir` / `-d` | = 模块 `outdir` | decoil 产物根目录（含 `<sample>/decoil/`） |
| `samples` | `--samples` / `-s`（可重复） | — | 样本列表（必须至少 1 个，且每个有 filtered BED） |
| `genome.gtf` | `--gtf` / `-g` | —（缺失即 `_require` 报错） | 基因注释 |
| — | `--out` | `{outdir}/analysis/family/breakpoint_families.tsv` | `breakpoint_families.py` 输出表 |
| — | `--families-tsv` | 规则传入 | 家族图优先使用该表定义的家族（不给则自行聚类，兼容手工调用） |
| — | `-o/--out-prefix` | `{outdir}/analysis/family/breakpoint_families` | 家族图输出前缀 |
| (resources) | — | cluster 1/4000；genes 1/8000；figure 1/4000 | `rule_res` 可覆盖（线程/内存） |
| (benchmark) | — | `{logdir_combine}/eccdna/<rule>.benchmark.tsv` | 资源标定 |

直接调用示例：

```bash
python modules/eccdna/bin/breakpoint_families.py \
  --decoil-dir results/45/PacVar/eccdna/sample \
  --samples DMSO_P6 --samples DMSO_P20 --samples PlaB_P6 --samples PlaB_P20 \
  --tolerance 200 --min-shared 2 --out out/family/breakpoint_families.tsv

python modules/eccdna/bin/annotate_family_genes.py \
  --families-tsv out/family/breakpoint_families.tsv \
  --ecdna-dir results/45/PacVar/eccdna/sample \
  --samples DMSO_P6 --samples DMSO_P20 --samples PlaB_P6 --samples PlaB_P20 \
  --gtf <gencode.gtf> --out out/family/breakpoint_family_genes.tsv

python modules/eccdna/bin/plot_breakpoint_families.py \
  -d results/45/PacVar/eccdna/sample -s DMSO_P6 -s DMSO_P20 -s PlaB_P6 -s PlaB_P20 \
  --families-tsv out/family/breakpoint_families.tsv \
  -g <gencode.gtf> -o out/family/breakpoint_families --dpi 300 -f png -f pdf
```

## 2. 核心口径

### 2.1 断点共享家族（`breakpoint_families.py`）

- **片段断点**：把 `reconstruct.ecDNA.filtered.bed` 的每个片段表示为环
  `(sample, circ_id)`；断点为片段的两端边界 $\{(chrom, start), (chrom, end)\}$。
- **环对共享断点数**：仅比较**不同样本**的两个环；对两个边界集合求匹配对
  （同染色体且 $|\Delta| \le \texttt{tolerance}$），返回匹配对数 $h$；
  $h \ge \texttt{min\_shared}$ 时两环在建图意义上连边。
- **家族**：并查集取连通分量（传递闭包：A~B、B~C $\Rightarrow$ A、B、C 同家族）。
  家族按 `(-成员数, 首成员)` 排序编号 `family=1..N`，成员按 `sample:circN` 排序。
- **断点明细**：对家族内全部边界按染色体/坐标排序，取 $\pm\text{tolerance}$
  内的连通簇；任一簇被 $\ge 2$ 个成员的边界命中则记为一个共享断点，
  代表坐标取簇内最小实际坐标 `canonical`，`n` = 命中成员数，`spread` = 成员坐标极差（bp）。
- **通路记号**：`locus` 列由家族成员起始坐标的 `<chrom>:<Mb>` 去重排序生成；
  `singletons` 列在成员数 = 1 时填该成员样本名。

单记录数值示例：环 A（s1,circ5）断点在 `chr4:145156000` 与 `145322000`，
环 B（s2,circ7）断点在 `chr4:145156120` 与 `145321900`，容差 200 →
两个边界各在 200 bp 内 → 共享断点数 $h=2 \ge \texttt{min\_shared}=2$，
两环同属一个 family；两个簇的 spread 分别为 120 bp 与 100 bp。

### 2.2 家族基因注释（`annotate_family_genes.py`）

- **家族跨度**：家族成员的 filtered BED 片段取 `chrom` = 首片段染色体、
  $lo = \min(start)$、$hi = \max(end)$（跨成员合并后的包围区间）。
- **基因命中**：GTF `gene` 行的 $[g_s, g_e]$ 与 $[lo, hi]$ 重叠即列出
  （$g_e \ge lo \land g_s \le hi$）；`containment` = `full` 当且仅当
  $g_s \ge lo \land g_e \le hi$，否则 `partial`。基因名取 `gene_name`，缺失时回退 `gene_id`。
- **结构块**：同一次 GTF 流式扫描收集重叠的 `exon`/`UTR` 行，
  每基因将 exon 区间排序合并（重叠或相接即并），UTR 原样保留；
  `*_structures.tsv` 每行一个 block。

### 2.3 家族图（`plot_breakpoint_families.py`）

- 家族定义来自 `--families-tsv`（规则传入）；若未给则用与 `eccdna_family_cluster`
  相同的并查集规则现场重聚类。
- 无家族/无环时写占位图 "No ecDNA detected"（`<prefix>.<fmt>`）。

## 3. 结果解读

### 3.1 表格列

| 文件 | 列 | 含义 |
|---|---|---|
| `breakpoint_families.tsv` | `family` | 家族编号（按成员数降序） |
| | `n_circles` / `n_samples` | 成员环数 / 覆盖样本数 |
| | `locus` | 成员坐标的 `chrom:floor(Mb)` 去重列表（`;` 分隔） |
| | `members` | `sample:circN` 成员列表（`;` 分隔） |
| | `n_shared_bps` | 被 ≥2 成员共享的断点簇数 |
| | `bp_detail` | 每簇 `chrom:pos(n=成员数,spread=极差bp)`，` \| ` 分隔 |
| | `singletons` | 单成员家族时填样本名，否则空 |
| `breakpoint_family_genes.tsv` | `family,locus,gene,gene_start,gene_end,containment` | 家族跨度内重叠基因及 full/partial |
| `..._structures.tsv` | `family,gene,block_type,start,end,strand` | 每基因合并 exon 与 UTR block（作图叠加基因模型用） |

### 3.2 图像结构与元件含义（`breakpoint_families.<fmt>`）

- **整体布局**：每个家族一行面板（自上而下按 TSV family 顺序），横轴为基因组坐标
  （家族跨度 $[lo, hi]$ 轴向），面板底部保留刻度数字、无刻度线、无网格；
  面板上方标题 `family i   chrom:lo-hi   (n circles, n samples)`。
- **环轨道（fragment tracks）**：每成员环一条横轨，灰条 = 该环的 filtered BED
  片段（横轴区间即片段坐标）；同一家族的样本用固定 `Set2` 调色板着色，
  颜色在样本间保持一致。纵向排列：轨道堆叠，成员按 `sample:circN` 排序。
- **断点线**：深色虚线（`#222222`，图例 `shared breakpoint (n circles)`）
  = 家族内被 ≥2 个成员共享的断点；浅灰细虚线（`#aaaaaa`，
  `private breakpoint (single circle)`）= 仅单环断点。
- **基因模型（有 GTF 时）**：位于轨道下方，按基因轮流分 lane；
  exon = 深蓝矩形（每基因一色），UTR = 浅灰蓝矩形（`#cfd8dc`），
  内含子 = 细线，末端 chevron 指向 3' 端；标签带 `*` 表示该基因只部分落在
  家族片段覆盖区（partial）。基因模型裁剪到家族片段覆盖区间，避免跨未覆盖间隙。
- **图例**：底部 6 项（shared breakpoint / private breakpoint / ecDNA fragment /
  exon（`*` = partial）/ UTR / intron（chevron = strand 3' end））。
- **看图要点**：同一家族内断点线是否「跨越多条样本轨道」= 跨样本保守；
  成员间断点线错位/私有化 = 结构分化（重排）；基因 exon 是否被整段包含
  = 家族是否完整携带该基因（看 full/partial 标签与 `*`）。

## 4. 算法原理与生物学意义

- **并查集传递闭包**：pairwise 比较 $\binom{C}{2}$ 对环（不同样本），
  以共享断点数阈值连边；`UnionFind` + 路径压缩得到连通分量。
  传递性意味着家族成员不必彼此直接共享定数断点，只要存在链式连接——
  这正对应「同一祖先环经传代/重排后在样本间保留部分断点」的生物学情形。
- **确定性**：排序均基于显式键（`(-len, min(member))`、坐标、成员名），
  不依赖输入遍历顺序中的哈希/并列垃圾，跨运行可复现。
- **家族是断点共享分类，不是表达单元**：家族成员可以结构相同（单片段、
  断点 0–1 bp 差）或结构分化（多片段、断点部分共享）；「同源环」指
  共享断点家族，不代表序列逐碱基一致，也不代表转录活性一致。
- **统计学设计**：本模块只做确定性阈值划分（`tolerance`、`min_shared`）
  及基因重叠判断，不产出 p 值/假设检验读数；阈值变更即改变家族划分，
  需在对比的样本集合内保持同一阈值（配置落表见 §1.3）。
- **生物学意义**：跨样本共享断点的环提示其在群体中稳定存在/遗传，
  基因注释把环内容对应到编码基因（例如携带癌基因或基因簇），
  家族结构分化则提示形成后发生二次重排；配合 `repeat/` 子模块可进一步
  检查断点序列特征。

## 5. 参考文献

- Giurgiu M, et al. Reconstructing extrachromosomal DNA structural heterogeneity
  from long-read sequencing data using Decoil. *Genome Research* 2024.
  doi:10.1101/gr.279123.124（ecDNA 重建与 fragment/link 输出定义）。
- GENCODE annotation（`genome.gtf`；vM38 等），https://www.gencodegenes.org 。
