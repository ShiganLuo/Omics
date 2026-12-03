# spectrum 说明

体细胞突变谱（SBS96）分析模块：VCF → 三核苷酸上下文计数 → 可视化 → 已知签名 refit → de novo NMF 签名提取。

原理、结果影响因素与设计依据见同目录《突变签名分析_原理与影响因素.md》。

## 规则链

```
somatic_spectrum ──> somatic_signature_refit     （NNLS 拟合 COSMIC 已知签名）
        │
        └──────> somatic_signature_nmf           （de novo NMF 提取 + COSMIC 注释）
```

三个规则各自独立；`spectrum_result` 聚合全部产出。

## 输入文件

| 文件 | 来源 | 说明 |
|---|---|---|
| 体细胞 VCF | `sample_somatic_vcf_dict`（node.py 从 tumor/normal 配对自动派生） | 每样本一个,读全行(按 `#CHROM` 列名定位肿瘤样本列以取 FORMAT AF/AD) |
| `genome.fasta` | `genome.references.<asm>.fasta` | 三核苷酸上下文提取 |
| `genome.signature_matrix` | `genome.references.<asm>.signature_matrix` | COSMIC 签名矩阵 TSV（SBS 96 通道） |

签名矩阵随 `SigProfilerAssignment` wheel 分发，已解包至
`/data/16T/Database/Reference/human/cosmic_signatures/{GRCh37,GRCh38}/`、
`/data/16T/Database/Reference/mouse/cosmic_signatures/{mm9,mm10,mm39}/`，
v3.6（与官网当前版本一致），按基因组 build 选对应文件：

- 人类 GRCh38：`/data/16T/Database/Reference/human/cosmic_signatures/GRCh38/COSMIC_v3.6_SBS_GRCh38.txt`
- 小鼠 mm39（GRCm39）：`/data/16T/Database/Reference/mouse/cosmic_signatures/mm39/COSMIC_v3.6_SBS_mm39.txt`

WES 数据用同目录 `_exome.txt` 变体（外显子机会数归一化版本）。

## 配置（config/Mutation.json）

```json
"Params": {
  "somatic_spectrum": {
    "plot": {
      "formats": ["png"]
    },
    "min_vaf": 0.05,
    "contig_scope": "autosome",
    "signature": {
      "enabled": true,
      "mode": "both",
      "min_mutations": 200,
      "min_exposure_frac": 0.02,
      "family_map": null,
      "nmf_min_samples": 20,
      "max_rank": 8,
      "restarts": 20,
      "seed": 42,
      "rank": null,
      "formats": ["png"]
    }
  }
},
"genome": {
  "references": {
    "GRCm39": { "signature_matrix": "/data/16T/Database/Reference/mouse/cosmic_signatures/mm39/COSMIC_v3.6_SBS_mm39.txt" }
  }
}
```

| 键 | 默认 | 说明 |
|---|---|---|
| `plot.formats` | `["png"]` | `somatic_spectrum` 组级谱图(`_stacked_bar`/`_heatmap`)的输出格式,可多种同时输出;合法值: png pdf svg ps eps tif tiff jpg jpeg pgf raw rgba(matplotlib 全集) |
| `min_vaf` | 0.05 | ALT 等位基因最低肿瘤分数(FORMAT `AF`,缺省时按 `AD` 推导),把谱计数口径与 burden 模块的规范 somatic 集(PASS + 常染色体 + VAF≥0.05)对齐,同节正文不再出现"谱表突变数 vs 负担表计数"两套分母;`0` 关闭下限。CLI 侧 `--min-vaf`/`-m` |
| `contig_scope` | `autosome` | 计数染色体范围:`autosome` 仅数常染色体(与 burden 计数宇宙一致,`_chrom_universe` 逐字同源),`all` 保留全部参考 contig。CLI 侧 `--contig-scope`/`-c` |
| `signature.formats` | `["png"]` | 签名图(refit 3 图 + NMF 3 图)的输出格式,同上;CLI 侧 refit 用 `--format`(可重复,`-f` 已被 `--family-map` 占用),nmf/spectrum 用 `-f/--format` |
| `enabled` | false | 签名分析总开关；false 时 node.py 不注册 refit/NMF 产出，规则不进 DAG |
| `mode` | `both` | `refit` / `nmf` / `both`，控制注册哪组产出 |
| `min_mutations` | 200 | 低于此 SNV 数的样本标记 unreliable（采样噪声不可忽略） |
| `min_exposure_frac` | 0.02 | refit 剪枝阈值，低于此曝光比例的签名逐轮剔除后重拟合 |
| `family_map` | null | 自定义家族映射 TSV（`family<TAB>SBS1,SBS2`）；null 用内置表（Clock-like/APOBEC/MMR/POLE_POLD1/HRD/UV 等） |
| `nmf_min_samples` | 20 | de novo NMF 样本数保护：体细胞样本数低于该值时 node.py 不注册 NMF 产出（`mode: "both"` 降级为只出 refit 并告警，`mode: "nmf"` 直接报错）；`<= 0` 关闭保护。依据见下文「de novo NMF 的样本量要求与保护」 |
| `max_rank` | 8 | NMF 扫描的最大秩 |
| `restarts` | 20 | 每个秩的随机重启次数 |
| `seed` | 42 | 随机种子（可复现） |
| `rank` | null | 强制指定秩；null 自动选择（KL 拐点 + cophenetic 下限） |

## 产出

`somatic_spectrum`（组级视图 + 数据基础）：

| 文件 | 内容 |
|---|---|
| `somatic_spectrum_per_sample.csv` | 96 通道 × 样本计数矩阵（refit/NMF 的输入契约） |
| `somatic_spectrum_sample_stats.csv` | 每样本 SNV 计数与丢弃账目（FILTER / contig 范围 / 非 SNV / 未知 contig / 无 AF / 低 AF / 无上下文） |
| `somatic_spectrum.csv` | 96 通道 × 分组计数 |
| `somatic_spectrum_stacked_bar.<fmt>` / `_heatmap.<fmt>` | 组级谱图;`<fmt>` 取自 `plot.formats`(默认 png,可多格式同时输出) |

`somatic_signature_refit`（P1，已知签名比较）：

| 文件 | 内容 |
|---|---|
| `signature_refit_exposures.csv` | 样本 × 签名曝光（突变数） |
| `signature_refit_exposure_fractions.csv` | 行归一化曝光比例 |
| `signature_refit_family_exposures.csv` | 签名家族级聚合比例 |
| `signature_refit_summary.csv` | 每样本拟合统计：n、reliable、用到的签名数、重构余弦、top 签名 |
| `signature_refit_exposure_stacked_bar.<fmt>` / `_exposure_heatmap.<fmt>` | 曝光图;`<fmt>` 取自 `signature.formats`(默认 png) |
| `signature_refit_signature_cosine.<fmt>` | 用到的签名两两余弦热图（简并证据：高余弦对之间的逐签名归属不可辨识，应读家族级） |

`somatic_signature_nmf`（P2，de novo 提取；体细胞样本数 ≥ `nmf_min_samples` 时才注册，见下文保护）：

| 文件 | 内容 |
|---|---|
| `signature_nmf_signatures.csv` | 提取的签名（96 通道 × K） |
| `signature_nmf_exposures.csv` | 样本 × K 曝光 |
| `signature_nmf_rank_diagnostics.csv` / `.<fmt>` | 每秩 KL / cophenetic / 稳定性 + 选中的秩 |
| `signature_nmf_cosmic_similarity.csv` / `_best_match.csv` | 与 COSMIC 的余弦矩阵 + 最佳匹配（跨物种时按"跨物种参考"解读） |
| `signature_nmf_cosmic_match.<fmt>` | 匹配证据图：提取签名剖面 + top-3 COSMIC 剖面 + top-5 余弦条（提取剖面即首列，不再单独出图；匹配结论必须可目检，不只留 CSV 数字） |

图类产出的 `<fmt>` 均取自 `signature.formats`(默认 `["png"]`),可配多格式同时输出(如 `["png","pdf"]`)。

## CLI 等价命令

```bash
# 1. 谱计数（somatic_spectrum 规则内部;每种 -f 格式各出一张 _stacked_bar 与 _heatmap）
python modules/spectrum/bin/spectrum.py \
    -v experiment_vcf_map.tsv -g experiment_group_map.tsv \
    -r GRCm39.primary_assembly.genome.fa -o somatic_spectrum \
    -m 0.05 -c autosome -f png -f pdf

# 2. refit（somatic_signature_refit 规则内部;--format 可重复,-f 已被 --family-map 占用）
python modules/spectrum/bin/signature_refit.py \
    -c somatic_spectrum_per_sample.csv \
    -s /data/16T/Database/Reference/mouse/cosmic_signatures/mm39/COSMIC_v3.6_SBS_mm39.txt \
    -o signature_refit -m 200 -e 0.02 --format png --format pdf

# 3. de novo NMF（somatic_signature_nmf 规则内部）
python modules/spectrum/bin/signature_nmf.py \
    -c somatic_spectrum_per_sample.csv \
    -s /data/16T/Database/Reference/mouse/cosmic_signatures/mm39/COSMIC_v3.6_SBS_mm39.txt \
    -o signature_nmf -k 8 -n 20 -d 42 -f png -f pdf
```

## 跨物种提示

人类 COSMIC 签名拟合小鼠数据（或反之）仅作**跨物种参考**，不构成同源赋值；
小鼠数据建议以 de novo NMF 为主、COSMIC 注释为辅（详见原理文档 §5.6）。

## de novo NMF 的样本量要求与保护

de novo 提取对样本量的要求远高于 refit，原理推导见
《突变签名分析_原理与影响因素.md》§3.4（可辨识性）：

- **经验下限**：NMF 分离 K 个过程要求各样本的混合比例有足够变化，约需
  ≥ 20–50 个样本、每样本数百到数千 SNV；文献中的 de novo 提取队列为
  30 例起（Maura et al., Nat Commun 2019 的最小队列，且已出现签名合并与
  伪影问题），大规模发现均在数百至数万样本（Alexandrov et al.,
  Nature 2020；SigProfilerExtractor 基准，Islam et al.,
  Cell Genomics 2022）。
- **样本过少时诊断指标失效**：秩扫描上限是 min(96, 样本数)；样本数 = N 时
  KL 散度在 K=N 平凡归零（是平凡饱和，不是拟合优度证据），cophenetic 与
  稳定性在所有秩上都接近 1、无跌点可判。此时提取出的成分退化为样本分组
  而非突变过程——实测 4 样本案例中，两个"签名"的曝光即按 KSR / TLSC
  分组分离。
- **结论**：样本量低于下限时只做 refit（按家族级解读），不报告 de novo
  签名。

对应保护由 node.py 在注册产出时执行（Mutation / DR 工作流一致）：

- `signature.nmf_min_samples`（默认 20）：体细胞样本数低于该值时不注册
  NMF 产出——`mode: "both"` 自动降级为只出 refit 并告警，`mode: "nmf"`
  直接报错（fail fast）；`<= 0` 关闭保护。
- NMF 被跳过时下游 Mutation_report 正常降级（"signature NMF not run"），
  refit 产出不受影响。
- CLI 直跑 `bin/signature_nmf.py` 不经过该保护，样本量是否足够由使用者
  自行判断。
