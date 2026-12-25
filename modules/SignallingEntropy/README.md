# SignallingEntropy — 信号熵(signalling entropy rate)模块

把 bulk RNA-seq 的 featureCounts 计数矩阵换算成 TPM，逐样本整合进 STRING 蛋白
互作网络(表达子网的最大连通分量)，在网络上构建质量作用转移矩阵并计算信号熵率
(signalling entropy rate, SR)，输出归一化 SR 表与每样本柱状图。两个规则：
`signallingentropy_run`(按基因组出表出图)与收尾 `signallingentropy_result`
(只声明 input 的依赖聚合，供 subworkflow `use rule` 引用)。引擎
`bin/signalling_entropy.R` 自包含(无跨目录 source)。

运行环境为 R 4.3 + data.table / Matrix / igraph / future / ggplot2 / argparse /
digest / R.utils，镜像 `/data/16T/Database/env/SignallingEntropy/SignallingEntropy.sif`
(经模块 config 的 `env.SignallingEntropy` 显式映射)。

## 1. 模块输入输出与参数(怎么跑)

### 1.1 输入

| 输入(config 键) | 形态与要求 | 路径由谁给 |
|---|---|---|
| `counts_dir`(顶层键) | featureCounts 计数目录，引擎读 `<counts_dir>/<genome>/<genome>_featureCounts.tsv`。TSV 首行 `#` 注释跳过，须含 `Geneid`(带版本 Ensembl ID)、`Length`(bp) 与样本列(BAM 路径) | subworkflow 传上游 `featureCounts_config["outdir"]` |
| `Params.SignallingEntropy.networks.<genome>` | STRING 基因级边表 TSV(`.gz` 可直读)：`gene1	 gene2	[combined_score]`，基因 ID 为无版本 Ensembl gene ID | 配置 JSON 直接给绝对路径 |
| `genomes`(顶层键) | 参与聚合的基因组标签列表(= `counts_dir` 子目录名)，`signallingentropy_result` 的展开轴 | subworkflow 传 `sorted(genomes)` |
| `resources.signallingentropy_run` | `threads` / `mem_mb` | subworkflow 传上游 `resources` |
| `Procedure.Rscript` | R 可执行文件，缺省 `Rscript` | 可选 |

参考资源(见各自目录 README 的校验与重建脚本)：

- 小鼠：`/data/16T/Database/Reference/mouse/STRING/GRCm39/GRCm39_string_edges.tsv.gz`
  (STRING v12.0，GENCODE vM38 的 CDS `protein_id → gene_id` 映射，12,385,306 条边，
  21,118 个基因)
- 人类：`/data/16T/Database/Reference/human/STRING/GRCh38/GRCh38_string_edges.tsv.gz`
  (STRING v12.0，GENCODE v49 映射，13,227,204 条边，19,127 个基因)

**数据要求**：边表基因 ID 必须与 GTF `gene_id` 去版本后的 Ensembl ID 同空间；样本列名
须是可解析的 BAM 路径(见 §4.1)。流程接线：已接入 `subworkflow/RNAseq.smk`
(`function/signalling_entropy/{genome}/`)，`counts_dir` 取 featureCounts outdir，
`node.py` 在 `Params.SignallingEntropy.enabled` 且该 genome 配了 network 时注册
`{outdir}/function/signalling_entropy/{genome}/signalling_entropy.tsv` 与各格式图。

### 1.2 输出(均在模块 `outdir` 下)

```
{genome}/signalling_entropy.tsv             # 每样本一行: SampleID, SignallingEntropyRate
{genome}/signalling_entropy.<fmt>           # 每样本柱状图, formats 每项一个文件
{genome}/.signalling_entropy_cache.tsv      # 逐样本结果缓存(sample, fingerprint, value)
{genome}/signallingentropy_run.sh           # 无时间戳回执(每次覆盖);带时间戳备份在 {OUTDIR_ROOT}/log/cmd/
```

- 日志 `{logdir}/SignallingEntropy/signallingentropy_{genome}.log`；benchmark 在
  `{logdir}/SignallingEntropy/signallingentropy_{genome}.benchmark.tsv`(供资源校准)。
- 时间戳回执按「命令回执双写」落到 `{OUTDIR_ROOT}/log/cmd/`。
- 缓存文件不在规则 `output:` 声明内(与 `decontamination` 的 stamp 同例)，输入或
  参数变化时靠指纹失效。

### 1.3 参数表

| config 键 | 引擎 CLI | 默认值 | 说明 |
|---|---|---|---|
| `counts_dir`(拼 `{counts_dir}/{genome}/{genome}_featureCounts.tsv`) | `-c/--counts` | 必填 | featureCounts 计数矩阵 TSV |
| `Params.SignallingEntropy.networks.<genome>` | `-n/--network` | 必填(缺该 genome 建 DAG 期报 `_require` 错) | STRING 基因级边表 TSV(.gz) |
| `outdir`(规则拼 `{outdir}/{genome}`) | `-o/--outdir` | 必填 | 输出目录(规则传 `{outdir}/{genome}`) |
| `resources.signallingentropy_run.threads` | `-t/--threads` | 4 | 并行 worker 数(future multicore) |
| `resources.signallingentropy_run.mem_mb` | — | 16000 | 规则内存预算(按输入大小缩放，见 common `rule_res`) |
| `Procedure.Rscript` | — | `Rscript` | 容器/conda 内 Rscript 路径 |
| `Params.SignallingEntropy.score_cutoff` | `--score-cutoff` | 0 | STRING `combined_score` 最低阈值(0 = 不过滤) |
| `Params.SignallingEntropy.min_expression` | `--min-expression` | `1e-06` | 每样本表达下限(TPM)；低于此值的基因不进入子网 |
| `Params.SignallingEntropy.normalize_max_sr` | `--no-normalize-max-sr`(开关反向) | `true` | `true` 返回 $SR/\ln\lambda_{\max}$；`false` 返回未归一化 SR |
| `Params.SignallingEntropy.force_rerun` | `-F/--force-rerun` | `false` | 忽略逐样本缓存重新计算 |
| `Params.SignallingEntropy.formats` | `-f/--format`(可重复) | `["png"]`(流程配置为 `["png","pdf"]`) | 输出图格式，合法值 `png pdf svg ps eps tif tiff jpg jpeg`；不合法立即报错并列合法值 |
| `Params.SignallingEntropy.dpi` | `--dpi` | 300 | 位图分辨率(矢量格式忽略) |

### 1.4 直接调用引擎示例

```bash
apptainer exec --bind /data/16T \
  /data/16T/Database/env/SignallingEntropy/SignallingEntropy.sif \
  Rscript /data/16T/luosg/workflow/Omics/modules/SignallingEntropy/bin/signalling_entropy.R \
    -c /data/16T/luosg/output/PlaB_P6/RNAseq/counts/featureCounts/GRCm39/GRCm39_featureCounts.tsv \
    -n /data/16T/Database/Reference/mouse/STRING/GRCm39/GRCm39_string_edges.tsv.gz \
    -o /tmp/se_out -t 4 --score-cutoff 0 --min-expression 1e-6 \
    -f png -f pdf --dpi 300
```

实测(PlaB_P6 GRCm39 4 样本，4 线程)：全流程 39 s、峰值内存约 2.0 GB；产物
`SampleID` 为计数表列序。缓存命中时(参数与输入指纹一致)整个引擎数秒内返回，
只重画图、不重新计算。

## 2. 核心口径(量怎么算出来的)

记号：基因 $i$ 的原始计数 $C_i$，featureCounts 特征长度(单位 bp) $L_i$，样本
表达 $E_i = \mathrm{TPM}_i$，网络二值邻接 $A_{ij}\in\{0,1\}$(对称、无自环)，
$D_i = \sum_k A_{ik} E_k$ 为第 $i$ 节点的表达加权强度，$P_{ij}$ 为转移概率，
$S_i$ 为局部熵，$\pi_i$ 为平稳分布，$\lambda_{\max}$ 为邻接矩阵最大特征值。

1. **TPM(表内不再输出，只作计算中间量)**：
   $$\mathrm{TPM}_i = \frac{C_i / L_i}{\sum_j C_j / L_j} \times 10^6$$
   分母为该样本全部 feature 的 $(C_j/L_j)$ 之和(不做基因过滤)。

2. **每样本表达过滤**：保留 $E_i >$ `min_expression` 的基因(默认 $10^{-6}$ TPM)。

3. **网络整合**：边表取 `combined_score >= score_cutoff`，规范化端点(a<b)并去重，
   自环丢弃；表达基因与网络基因取交集后取诱导子网，保留最大连通分量(LCC)节点的
   二值子邻接阵 $A$ 与对应表达向量 $E$。

4. **转移矩阵**(质量作用随机游走)：
   $$P_{ij} = \frac{A_{ij} E_j}{\sum_k A_{ik} E_k} = \frac{A_{ij} E_j}{D_i}$$

5. **局部熵(自然对数，单位 nats)**：
   $$S_i = -\sum_j P_{ij} \ln P_{ij}$$

6. **平稳分布**：$P$ 在连通分量上满足细致平衡
   $$\pi_i P_{ij} = E_i A_{ij} E_j = \pi_j P_{ji},\qquad
   \pi_i = \frac{E_i D_i}{\sum_j E_j D_j}$$
   引擎用该闭式解(不再迭代求左特征向量，见 §4.3)。

7. **信号熵率与归一化**：
   $$\mathrm{SR} = \sum_i \pi_i S_i,\qquad
   \mathrm{SR}^* = \frac{\mathrm{SR}}{\ln \lambda_{\max}(A)}$$
   输出的 `SignallingEntropyRate` 列即 $\mathrm{SR}^*$(`normalize_max_sr=true` 时；
   否则为 $\mathrm{SR}$)。理论范围 $0 < \mathrm{SR}^* \le 1$。

**单样本走完全链的实测示例**(PlaB_P6_1，GRCm39，`score_cutoff=0`，
`min_expression=1e-6`)：featureCounts 78,334 基因 × 4 样本 → TPM → 该样本
32,837 个基因超过 $10^{-6}$ TPM → 与 STRING 网络(21,118 个基因)交集后 LCC 为
16,528 节点、4,954,381 条无向边 → $\ln\lambda_{\max} = 6.999543$ →
$\mathrm{SR} = 5.594911$ → `SignallingEntropyRate` $= 5.594911 / 6.999543 = 0.799325$。

**小网络自检示例**：3 节点路径网络 $1-2-3$，$E = (1,2,1)$，则
$D = (2,2,2)$，$P_{12}=1$，$P_{21}=P_{23}=0.5$，$P_{32}=1$；
$S = (0, \ln 2, 0)$；$\pi \propto E_i D_i = (2,4,2) \Rightarrow (\tfrac14,\tfrac12,\tfrac14)$；
$\mathrm{SR} = \tfrac12\ln 2$，$\ln\lambda_{\max} = \ln\sqrt{2} = \tfrac12\ln 2$，
$\mathrm{SR}^* = 1$。

## 3. 结果解读(怎么读)

### 3.1 表格列含义

| 列 | 含义 |
|---|---|
| `SampleID` | 样本名，取自计数矩阵列头(BAM 文件 basename 去扩展名；见 §4.1)，行序 = 计数表列序 |
| `SignallingEntropyRate` | 归一化信号熵率 $\mathrm{SR}^*$(`normalize_max_sr=true`，默认)；定义见 §2.7 |

### 3.2 图像结构与元件含义(单面板柱状图)

整体布局：单面板，横轴为样本、纵轴为信号熵率，无分面、无图例。

| 元件 | 呈现 | 含义 |
|---|---|---|
| 横轴 | 样本 `SampleID`，顺序与 `signalling_entropy.tsv` 完全一致；刻度文字旋转 90° | 与表逐行对应，不按数值排序 |
| 纵轴 | 标题 `Signalling Entropy Rate`，线性刻度 | 列 `SignallingEntropyRate` 的数值(见 §2.7)；归一化时取值范围 $(0,1]$ |
| 柱 | 每样本一根，钢蓝色(`steelblue`)实心柱，柱高 = 该样本 SR* | 数值即表值，无误差棒/无显著性标注(模块不做检验) |
| 标题 | `Signalling Entropy Rate per Sample` | 图题 |
| 画布 | 10 × 6 英寸，按 `dpi` 栅格化(vector 忽略 dpi) | 由 `formats` 各写一份 `signalling_entropy.<fmt>` |

看图要点：柱高差异反映样本间网络整合表达配置下信号流分布的相对高低；SR* 越大
表示随机游走在网络上越接近该网络的**最大熵率**(信号传递更分散、较少集中于少数
枢纽节点)。跨样本比较只在同一基因组、同一网络、同一 `score_cutoff` 与
`min_expression` 口径下有意义。图与表只统计描述，不作显著性推断(见 §2、§4)。

## 4. 算法原理与统计设计(怎么算)

### 4.1 输入解析

- **样本名**：featureCounts 列头为 BAM 路径；取 basename 后，若含 `.Aligned` 取其
  前段(featureCounts/STAR 旧布局)，否则去最后一级扩展名。去重后顺序保持不变。
- **基因 ID**：`Geneid` 去 Ensembl 版本后缀(`\.\d+$`)；去版本后若出现重复 ID，保留
  首行并告警。`Length` 以 bp 计，换算 kb 后再算 TPM。
- **边表**：`fread` 读 TSV(.gz 由 R.utils 支持)；无 `combined_score` 列而
  `score_cutoff > 0` 时告警并忽略阈值。端点去版本后规范化为 $a<b$，自环丢弃，
  有序对去重后展开为对称二值邻接阵($n\times n$ 稀疏 `dgCMatrix`)。

### 4.2 每样本网络整合

`integrate_pin`：取表达过滤后基因($E_i >$ `min_expression`)与网络基因的交集，
$<2$ 个基因直接返回 NA 并告警；在交集的诱导子网上用 igraph `components` 求连通
分量，取最大连通分量节点($<2$ 节点返回 NA)；返回对应子邻接阵与表达向量。
LCC 节点数与表达基因数写入日志(逐样本一行)。固定为确定性结果，无随机成分。

### 4.3 熵计算与数值修正

- 转移矩阵按 §2.4 构造：先 $W = A\,\mathrm{diag}(E)$，$D = W\mathbf{1}$，
  $P = \mathrm{diag}(D^{-1}) W$，零行分母按 1 处理(连通分量内不会出现零行)。
- 局部熵 $S_i = -\sum_j P_{ij}\ln P_{ij}$ 按稀疏非零元计算；$P$ 已 `drop0`。
- **平稳分布闭式解**：$\pi_i \propto E_i D_i$(细致平衡直接推出)。原脚本
  `CompSR.ne` 用 ARPACK 求左主特征向量(weight `which="LM"`)，实测在部分样本上
  收敛到伪特征对 $\lambda \approx -1$(本机 PlaB_P6 数据中 2/4 样本 SR 落到
  $\sim 10^{-13}$)；改用闭式解后与解析平稳分布逐元素一致(合成图验证最大绝对差
  $3.5\times 10^{-18}$，SR 差 $4.4\times 10^{-16}$)，且更快。
- **最大熵率** $\ln\lambda_{\max}(A)$：`igraph::arpack` 对称模式、`which="LA"`
  (最大代数特征值；原写法 `which="LM"` 理论上同值，改为 `LA` 更稳)。
- 归一化开关 `normalize_max_sr=false` 时输出未归一化 $\mathrm{SR}$。

### 4.4 并行与缓存

- 逐样本打分用 `future::multicore` + `future.apply::future_lapply`(线程数
  `-t/--threads`)；结果按样本列序回填，确定性输出。
- 逐样本缓存 `{outdir}/.signalling_entropy_cache.tsv`：指纹 =
  `digest::digest(list(计数矩阵 size+mtime, 网络 size+mtime, score_cutoff,
  min_expression, normalize_max_sr, 样本 ID, 该样本 TPM 列和与基因数))`；
  命中且 `!force_rerun` 即复用；只计算缺失/失效样本，结束时原子重写缓存；缓存
  列顺序跟随当前样本顺序。未命中指纹的旧行仍在缓存文件中，但同名列会被新指纹
  覆盖(`force_rerun=true` 时全部重算)。
- 输出 TSV 通过临时文件 + `file.rename` 原子落盘。

### 4.5 已知限制

- 边表依赖 GTF CDS 的 `protein_id` 映射，未映射蛋白(无 CDS 注释的蛋白)不进入
  网络；网络版本固定为 STRING v12.0。
- `min_expression` 与 `score_cutoff` 直接决定 LCC 大小与 SR 数值，跨配置不可比。
- 模块只产出描述性指标，不做组间假设检验与多重性校正。
- 与 `src/signallingEntropy` 原脚本的差别：平稳分布闭式解(§4.3)、`LA` 特征值、
  逐样本 $E_i >$ `min_expression` 过滤、每样本 maxSR 归一化(取自
  `genome-stability/index/signallingEntropy` commit `0e45457`)，其余公式一致。

**生物学意义**：信号熵率把样本表达量加权到蛋白互作网络上，度量的是信号在该网络
上的**信息流分散程度**——随机游走越接近最大熵率，说明高表达节点越均匀地分布在
网络各处，信号传递越不集中于少数枢纽；$\mathrm{SR}^*$ 较低说明信号流被少数
局部子网主导。跨样本比较可观察同一组织/细胞模型在不同处理或状态间网络整合表达
配置的差异；该读数是统计描述量，不能单独推出通路激活、因果机制或细胞命运结论。

## 5. 参考文献

- Teschendorff AE, Banerji CRS, Severini S, Kuehn R, Sollich P. "Increased
  signaling entropy in cancer requires the scale-free property of protein
  interaction networks." *Sci Rep* 2015;5:9646. DOI: 10.1038/srep09646
  (信号熵率定义与蛋白质互作网络整合框架)
- Banerji CRS, Miranda-Saavedra D, Severini S, Widschwendter M, Enver T,
  Zhou JX, Teschendorff AE. "Cellular network entropy as the energy potential
  in Waddington's differentiation landscape." *Nat Commun* 2013;4:3039.
  DOI: 10.1038/ncomms3039 (网络熵的局部熵/平稳分布公式)
- Szklarczyk D, et al. "The STRING database in 2023: protein-protein
  association networks and functional enrichment analyses for any sequenced
  genome of interest." *Nucleic Acids Res* 2023;51(D1):D638-D646.
  DOI: 10.1093/nar/gkac1000 (STRING v12.0)
- GENCODE: Frankish A, et al. *Nucleic Acids Res* 2023;51(D1):D942-D951.
  DOI: 10.1093/nar/gkac1071 (GRCm39 vM38 / GRCh38 v49 注释)
- R 包：Matrix、igraph(`arpack`, `components`)、future/future.apply、ggplot2、
  argparse、digest、data.table、R.utils(版本见 `SignallingEntropy.yaml`)
