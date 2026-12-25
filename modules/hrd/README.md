# hrd — 同源重组缺陷(HRD)基因组瘢痕评分

基于配对的 normal/tumor BAM,用 sequenza-utils 构建等位特异拷贝数谱(seqz),
再用 scarHRD 计算三个 HRD 基因组瘢痕指标(HRD-LOH、TAI、LST)及其总和
HRD-sum。适用于 WES/WGS 肿瘤样本(人 GRCh38/GRCh37 与小鼠 GRCm39)。

## 1. 模块输入输出与参数

### 1.1 输入

| 配置键 | 含义 |
|---|---|
| `pairs` | 样本映射 `{tumor_sample_id: normal_sample_id}`;每个 tumor 与一个配对的 normal 组成一个 HRD 任务,输出目录与文件以 tumor 命名 |
| `indir` + `bam_substring` | 上游 markdup BAM 目录与命名中缀;规则拼接 `{indir}/{sample}/{sample}.{bam_substring}.bam`(空则 `{sample}.bam`) |
| `genome.fasta` | 参考基因组 FASTA(单条染色体的命名须与 BAM 一致) |
| `genome.fai` | FASTA 的 `.fai` 索引(引擎据此推导默认染色体列表) |
| `Procedure.python3` | python3 可执行文件;null → `python3`(来自 SIF) |
| `Procedure.Rscript` | Rscript 可执行文件;null → `Rscript`(来自 SIF) |
| `Procedure.sequenza-utils` | sequenza-utils 可执行文件;null → `sequenza-utils`(来自 SIF) |
| `env` | `{"hrd": "/data/16T/Database/env/hrd/hrd.sif"}` |

输入文件要求:

- BAM 必须坐标排序且带同目录索引(`<bam>.bai` 或 `<stem>.bai`;规则按
  `<stem>.bai` 声明输入,缺失即建图期报错);
- normal/tumor 为同一参考基因组的配对样本;肿瘤纯度低或配对不一致会影响等位失衡判定;
- `Params.hrd.chroms` 为空时,引擎从 `genome.fai` 里取规范染色体(自动加/去 `chr` 前缀的
  1..22(人)/1..19(小鼠) 与 X;排除 Y、M/MT 与 alt/random 支架),顺序为自然序;
- `Params.hrd.reference` 为空时由 subworkflow 的 `node.py` 按 `genome.default` 填写
  (GRCh38→`grch38`,GRCh37→`grch37`,GRCm39→`mouse`),不靠模块猜测物种。

### 1.2 输出

全部输出位于 `outdir`(subworkflow 中为 `{outdir}/stability/hrd`):

| 路径 | 说明 |
|---|---|
| `gc/gc{window}.wig.gz` | 参考基因组 GC 含量 wiggle(genome 级共享,`sequenza-utils gc_wiggle` 产出,gzip 文本) |
| `{sample_id}/{sample_id}.seqz.gz` | 该肿瘤样本的等位特异拷贝数小表(binned seqz,window=50 bp),保留作溯源与后续复用(如 CHORD) |
| `{sample_id}/{sample_id}_hrd.tsv` | 该样本的 HRD 评分表(8 列,见下表) |
| `hrd_summary.tsv` | 跨样本汇总表(9 列:`sample`、`normal` + 8 个评分列,按样本名排序) |

`{sample_id}_hrd.tsv` 与 `hrd_summary.tsv` 的列:

| 列名 | 来源 | 含义(口径见 §2) |
|---|---|---|
| `sample` | 参数 | 肿瘤样本 ID |
| `normal` | `pairs` | 配对 normal 样本 ID(仅汇总表) |
| `hrd_loh` | scarHRD `HRD` | HRD-LOH:长度超过阈值的 LOH 段数 |
| `telomeric_ai` | scarHRD `Telomeric AI` | TAI:延伸至染色体端粒的等位失衡段数 |
| `lst` | scarHRD `LST` | LST:大尺度拷贝数转换数 |
| `hrd_sum` | scarHRD `HRD-sum` | 三项之和 `hrd_loh + telomeric_ai + lst` |
| `ploidy` | `_info_seg.txt` | sequenza 估计的样本倍性 |
| `cellularity` | `_info_seg.txt` | sequenza 估计的肿瘤细胞比例(1 - 正常细胞污染) |
| `avg_depth_ratio` | `_info_seg.txt` | GC 校正后平均深度比 |

### 1.3 参数表

| config 字段 | 引擎 CLI(`hrd.py`) | 默认 | 说明 |
|---|---|---|---|
| `Params.hrd.reference` | `score -R/--reference` | `grch38` | scarHRD 参考版本:`grch38` / `grch37` / `mouse` |
| `Params.hrd.window` | `gc -w/--window`、`score -w/--window` | `50` | gc_wiggle 与 seqz_binning 的窗口(bp);同时决定 gc 文件名 `gc{window}.wig.gz` |
| `Params.hrd.min_loh_mb` | `score -m/--min-loh-mb` | `15.0` | HRD-LOH 最小 LOH 段长度(Mb),传给 scarHRD `sizelimitLOH` |
| `Params.hrd.chroms` | `score -C/--chroms` | `[]` | 显式染色体列表;空则由 `--fai` 推导 |
| `pairs` | 由规则展开为 `--sample`/`--normal-bam`/`--tumor-bam` | 必填 | tumor → normal |
| `bam_substring` | 由规则拼输入路径 | `""` | BAM 命名中缀 |
| `Procedure.python3` | 规则 `params.python3` | `python3` | |
| `Procedure.Rscript` | `score -r/--rscript` | `Rscript` | 调 `bin/run_scarhrd.r` 的解释器 |
| `Procedure.sequenza-utils` | `gc -u`、`score -u` | `sequenza-utils` | |
| `hrd_score` 线程 | `score -T/--threads` | `4`(config `resources.hrd_score.threads`) | 传给 `bam2seqz --parallel` |

引擎 `bin/hrd.py` 自带选项:`gc -o/--out`、`score -f/--fasta`、`score -x/--fai`、
`score -g/--gc`、`score -s/--sample`、`score -o/--outdir`;三个子命令均支持
`-l/--log`(可选文件日志)。`bin/run_scarhrd.r` 支持 `--seqz`、`--reference`、
`--sample`、`--out`、`--min-loh-mb`、`--chr-in-names`、`--tmpdir`。

### 1.4 直接调用示例

```bash
# 1) GC wiggle(每个基因组一次)
python3 bin/hrd.py gc --fasta GRCm39.fa --window 50 \
    -o stability/hrd/gc/gc50.wig.gz

# 2) 每个 tumor-normal 对
python3 bin/hrd.py score \
    --normal-bam E14-1.sorted_markdup.bam --tumor-bam TLSCS-1.sorted_markdup.bam \
    --fasta GRCm39.fa --fai GRCm39.fa.fai --gc stability/hrd/gc/gc50.wig.gz \
    --reference mouse --sample TLSCS-1 -o stability/hrd/TLSCS-1 \
    --window 50 --min-loh-mb 15 --threads 8

# 3) 汇总
python3 bin/hrd.py summary --tables stability/hrd/*/*_hrd.tsv \
    --pairs '{"TLSCS-1": "E14-1"}' -o stability/hrd/hrd_summary.tsv
```

## 2. 核心口径

记某肿瘤样本的等位特异拷贝数分段为
$\{(A_k, B_k, s_k, e_k)\}$(A/B 为两条同源等位拷贝数, $s_k/e_k$ 为起止坐标),
三项评分都作用在 scarHRD 对分段做"等位失衡合并" (`shrink.seg.ai`) 之后的分段上:
相邻且等位状态相同的分段先合并,长度小于 1 Mb 的分段不参与 TAI 计数。

- **HRD-LOH** (`hrd_loh`):计数满足以下全部条件的分段数 ——
  ① 小等位拷贝数为 0 且另一等位 $>0$($B_k=0, A_k \neq 0$,即 LOH);
  ② 段长 $e_k - s_k$ 严格大于 `min_loh_mb`(默认 $15\,\text{Mb}$);
  ③ 不覆盖整条染色体(整条染色体都是 $B=0$ 的样本该染色体所有段被剔除)。

  $$N_{\mathrm{HRD\text{-}LOH}} = \#\{k : B_k = 0,\ A_k \neq 0,\ e_k - s_k > L_{\min},\ \text{not whole chrom}\}$$

- **TAI / Telomeric AI** (`telomeric_ai`):对每条染色体按倍性给每个分段标等位失衡(AI):
  偶数倍性(含 1x)下 $A_k \neq B_k$ 为 AI;奇数倍性下 $A_k + B_k = \text{ploidy}$ 且
  $A_k \neq \text{ploidy}$ 为平衡、其余为 AI。计数标签为"端粒 AI"的分段:位于染色体
  首段(起于 p 端粒)且越过着丝粒起点,或位于末段(止于 q 端粒)且越过着丝粒终点;
  若该染色体只有一个 AI 分段(整条染色体 AI),它单独标为 whole-chromosome AI,不计入 TAI。

  $$N_{\mathrm{TAI}} = \#\{\text{首/末段且 AI 且非整条染色体且延伸至端粒}\}$$

- **LST** (`lst`):对每条常染色体(排除 X/Y/23/24),以着丝粒(两侧坐标
  `centstart`/`centend`)切成 p/q 臂;各臂内先迭代剔除 $<3\,\text{Mb}$ 的段,再统计
  相邻两段**均** $\ge 10\,\text{Mb}$ 且两段间距 $<3\,\text{Mb}$ 的断点数并求和:

  $$N_{\mathrm{LST}} = \#\{\text{断点} : \ell_{k-1} \ge 10\,\text{Mb},\ \ell_k \ge 10\,\text{Mb},\ \text{gap} < 3\,\text{Mb}\}$$

- **HRD-sum** (`hrd_sum`):
  $$S_{\mathrm{HRD}} = N_{\mathrm{HRD\text{-}LOH}} + N_{\mathrm{TAI}} + N_{\mathrm{LST}}$$

- **`ploidy` / `cellularity` / `avg_depth_ratio`**:sequenza 最大似然估计
  (倍性网格 1–5.5 步长 0.1,详见 §4);它们只是 QC/解释变量,不参与上面的三项计数,
  也不做倍性校正。

**单样本走查**(scarHRD 官方 `test1.small.seqz.gz`,仅 chr1/chr2 的小例子):
预处理得到 chr1 12 段、chr2 5 段;按上式计得 HRD-LOH 2、TAI 2、LST 3,
HRD-sum $= 2+2+3=7$。同一输入的 `test2.txt`(人 24 条染色体的完整分段)得
$25+35+33=93$。

## 3. 结果解读

- `hrd_summary.tsv` 每行一个肿瘤样本;`hrd_loh`、`telomeric_ai`、`lst` 越高的样本,
  其拷贝数谱的"基因组瘢痕"越重,提示同源重组修复(HRR)通路缺陷越可能(见 §4 生物学意义)。
- 三个分量有各自的长处:HRD-LOH 更敏感于大片段 LOH,TAI 只看延伸至端粒的失衡,
  LST 只看大片段之间的断点密度;三者互为补充,故常合并成 HRD-sum。
- `ploidy` 接近 2 且 `cellularity` 接近 1 的样本,等位失衡/LOH 判定更可靠;若
  `cellularity` 很低(肿瘤纯度低),AI 信号会被正常细胞"稀释",评分可能偏低,
  应结合纯度/倍性先复核再解读。
- **小鼠特别注意**:scarHRD 的 `mouse` 参考(`chrominfo_mouse`)没有真实着丝粒坐标,
  21 条染色体的着丝粒被固定写成 1500–1600 bp(与 `genome-stability/index/HRD/README.md`
  "小鼠注释没有着丝粒"一致)。因此小鼠样本的 LST 实际上把整条染色体当作 q 臂处理、
  TAI 的"越过着丝粒"条件退化为"染色体末端段",与人类口径不完全等价;小鼠也没有
  临床验证过的 HRD-sum 阈值(人类 Myriad 用的 HRD-sum $\ge 42$ 只适用于人类检测平台,
  不能直接搬用到小鼠或 scarHRD 输出),小鼠结果建议只做组间比较,不套临床 cutoff。
- WES 的捕获区间/深度不均匀会降低等位失衡信噪比,建议 WES 深度 $\ge 30\text{x}$、
  配对的 normal 与 tumor 批次一致;测序深度过低或肿瘤纯度极低时慎用数值本身。

## 4. 算法原理与生物学意义

### 4.1 引擎流程(scarHRD 封装)

1. **GC wiggle**(`hrd_gc`):`sequenza-utils gc_wiggle -f fasta -w 50 -o gc50.wig.gz`,
   沿参考基因组每 50 bp 计算 GC 百分比,供所有样本共享。
2. **seqz 生成**(`hrd_score` 内):`sequenza-utils bam2seqz -gc gc.wig -F fasta
   -n normal.bam -t tumor.bam -C <chroms> --parallel N | sequenza-utils seqz_binning
   -w 50 -s - | gzip > sample.seqz.gz`。bam2seqz 用配对的 normal 判定胚系
   zygosity(默认 hom 阈值 0.9 / het 阈值 0.25),沿窗口汇总 normal/tumor 的深度比、
   B 等位频率与 GC;seqz_binning 按 50 bp 窗口合并成小 seqz 表。`--parallel` 只在
   线程 >1 且染色体个数 ≥2 时启用(该选项要求输出到真实文件、逐染色体分片落盘);
   引擎把分片按染色体序拼接(表头只写一次)喂给 `seqz_binning`,分片用后即删;
   临时文件全部放在样本输出目录下的 `hrd_*` 临时目录,成功/失败均在 finally 清理,
   启动时也会清掉上次中断残留的 `hrd_*` 目录。
3. **scarHRD 评分**(`bin/run_scarhrd.r` 调 `scarHRD::scar_score(..., seqz=TRUE)`):
   - `sequenza.extract(gamma=60, kmin=50)` 逐染色体读 seqz(缺失染色体自动跳过),
     按 GC 校正深度、对 B 等位频率做分段检测,得到拷贝数分段;
   - `sequenza.fit` 在倍性网格 1–5.5(步长 0.1)上搜索最佳 (cellularity, ploidy),
     再用 `baf.bayes` 推断每段等位特异拷贝数 `A_cn/B_cn`;
   - `scarHRD` 的 `calc.hrd` / `calc.ai_new` / `calc.lst` 按 §2 的规则在
     `shrink.seg.ai` 合并后的分段上计数,输出 HRD-LOH / TAI / LST / HRD-sum
     与 ploidy/cellularity/avg_depth_ratio。
4. **汇总**(`hrd_summary`):`bin/hrd.py summary` 把每个样本的 8 列表合并成
   含 `normal` 列的跨样本表。

### 4.2 实现与环境要点

- 依赖钉在专用镜像 `hrd.sif`:conda 提供 `python=3.10`、`sequenza-utils=3.0.0`、
  `samtools`、`r-base=4.2` 与 R 依赖;镜像内用源码 `R CMD INSTALL` 安装
  `aroneklund/copynumber`(hg38 chrominfo)、`buschlab/sequenza`
  (iotools `CH.PARALLEL` 修复与 assembly 参数)、`sztup/scarHRD` master
  (readr edition 兼容)。conda 上的 `r-scarhrd 0.1.1` + `r-sequenza 3.0.0`
  在 R 4.2 下会在 `gc.sample.stats` 报 `unused argument (parallel = 1)`,不可用。
- 小鼠路径兼容:`chrominfo_mouse` 在上游包里是 `data.table`,R 4.2 下
  `if (class(chrominfo) != "logical")` 会报 length > 1、`chrominfo["chr1", 2]`
  查表也会失败;`run_scarhrd.r` 在评分前把 `chrominfo_mouse` 转成带
  `chr` rownames 的普通 `data.frame`(就地替换 namespace 绑定),再调用
  `scar_score(reference="mouse")`。小鼠的着丝粒坐标退化见 §3。
- 默认参数是 scarHRD 的推荐值:窗口 50 bp、LOH 下限 15 Mb(Abkevich 2012 与
  Sztupinszki 2018 沿用人卵巢癌/乳腺癌的 SNP-array 阈值)、LST 10 Mb/3 Mb
  (Popova 2012)、TAI 最小段 1 Mb(计算内置)。
- 本模块不提供其它 HRD 引擎(如 CHORD、HRDetect、GIS);这些方法需要 SNV/突变
  签名或等位特异 CN 分段,若后续接入应作为独立模块/引擎接入同一 `seqz` 或 BAM
  产物,不在本模块内混用。

### 生物学意义

同源重组修复(HRR)缺陷的肿瘤细胞在 DNA 双链断裂修复时被迫使用易错的替代通路,
长期累积形成特征性的拷贝数"基因组瘢痕":大片段 LOH、端粒侧等位失衡增加、
大尺度拷贝数转换增多。HRD-LOH、TAI、LST 及其和 HRD-sum 就是这些瘢痕的量化读数,
在乳腺癌、卵巢癌等肿瘤中与 BRCA1/2 等 HRR 基因缺陷及铂类/PARP 抑制剂敏感性相关。
本流程把人源验证过的 scarHRD 口径迁移到 WES/WGS 肿瘤-正常配对样本;样本间
HRD-sum 的差异反映基因组瘢痕程度差异,可用于比较不同基因型/处理组样本的 HRR
功能状态(如全能性/基因组稳定性研究中的 HRR 缺陷组 vs 对照组),但不直接证明
某个具体基因的致病性,也不外推为临床用药指征。

## 5. 参考文献

- Sztupinszki Z, et al. Migrating the SNP array-based homologous recombination
  deficiency measures to next generation sequencing data of breast cancer.
  *npj Breast Cancer*. 2018;4:16. doi:10.1038/s41523-018-0066-6 (scarHRD)
- Abkevich V, et al. Patterns of genomic loss of heterozygosity predict
  homologous recombination repair defects in epithelial ovarian cancer.
  *Br J Cancer*. 2012;107(10):1776–1782. doi:10.1038/bjc.2012.451 (HRD-LOH, 15 Mb)
- Birkbak NJ, et al. Telomeric allelic imbalance indicates defective DNA repair
  and sensitivity to DNA-damaging agents. *Cancer Discov*. 2012;2(4):366–375.
  doi:10.1158/2159-8290.CD-11-0206 (TAI)
- Popova T, et al. Ploidy and large-scale genomic instability consistently
  identify basal-like breast carcinomas with BRCA1/2 inactivation.
  *Cancer Res*. 2012;72(21):5454–5462. doi:10.1158/0008-5472.CAN-12-1470 (LST)
- Favero F, et al. Sequenza: allele-specific copy number and mutation profiles
  from tumor sequencing data. *Ann Oncol*. 2015;26(1):64–70.
  doi:10.1093/annonc/mdu479 (sequenza-utils / sequenza)
- Timms KM, et al. Association of BRCA1/2 defects with genomic scores predictive
  of DNA damage repair deficiency among breast cancer subtypes.
  *Breast Cancer Res*. 2014;16(5):475. doi:10.1186/s13058-014-0475-x
  (LOH+TAI+LST 组合评分思路)
- Van Loo P, et al. Allele-specific copy number analysis of tumors.
  *PNAS*. 2010;107(39):16910–16915. doi:10.1073/pnas.1009843107 (ASCAT, 等位特异 CN 先行方法)
- 软件与文档:https://github.com/sztup/scarHRD ;
  https://github.com/buschlab/sequenza ; https://github.com/aroneklund/copynumber ;
  https://sequenza-utils.readthedocs.io
- 参考实现:仓库内 `workflow/genome-stability/index/HRD/HRD.r`(同一
  sequenza-utils → scarHRD 流程的原始写本)与 `index/HRD/README.md`(小鼠着丝粒注释说明)
- 未实现的备选引擎(供后续扩展参考):CHORD(Nguyen L, et al. *Nat Commun*.
  2020;11:5584. doi:10.1038/s41467-020-19406-4);HRDetect(Davies H, et al.
  *Nat Med*. 2017;23(4):517–525. doi:10.1038/nm.4292)
