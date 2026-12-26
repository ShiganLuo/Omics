# variantmap 说明

体细胞变异的基因组定位图谱：同一规范 somatic 集上的转座子(TE)家族定位与
基因组稳定性程序基因后果注释。产出论文 3.2 节的「转座子内体细胞突变」
三面板与「稳定性基因突变类型热图」。

## 规则链

```
variantmap_te       TE 家族定位:最近 TE 距离分布 + 家族计数(热图/柱状图)
variantmap_program  程序基因后果:稳定性程序基因的 VEP 后果类型热图
        │
variantmap_result   聚合全部产出
```

两个规则各自独立、互为姊妹分析(共用同一规范 somatic 集与样本分组)。

## 输入文件

| 文件 | 来源 | 说明 |
|---|---|---|
| VEP 注释 VCF | `sample_vep_vcf_dict`(node.py 从 burden 产出自动派生) | 每样本一个,即 burden 模块 `<sample>.vep.vcf`(somatic VCF + VEP CSQ);te 不需要 CSQ 但与 program 共用同一文件,保证两分析同集 |
| `te_bed` | config(如 `GRCm39_GENCODE_rmsk_TE.bed`) | canonical TE 注释 BED(表头 `#chrom start end subfamily_id score strand family_id class_id`,按列名解析) |
| `gmt` | config(如 `GSI_mouse.gmt`) | 程序基因全集;`gene_sets` 选行,空则取内置 12 条基因组稳定性通路(与 TransEffect `DEFAULT_GENE_SETS` 逐字同源) |

## 配置(config/DR.json 的 Params.variantmap)

```json
"variantmap": {
  "te_bed": "/data/16T/Database/Reference/mouse/GENCODE/GRCm39/GRCm39_GENCODE_rmsk_TE.bed",
  "gmt": "/data/16T/Database/Reference/geneset/GSI_mouse.gmt",
  "gene_sets": [],
  "min_vaf": 0.05,
  "contig_scope": "autosome",
  "top_n": 10,
  "plot": { "formats": ["png"], "dpi": 300 }
}
```

| 键 | 默认 | 说明 |
|---|---|---|
| `sample_vep_vcf_dict` | 自动派生 | 样本 → burden `<sample>.vep.vcf`;节点构建时从 burden 产出推导,可显式覆盖 |
| `sample_group_dict` | 自动派生 | 样本 → 培养条件 |
| `te_bed` | (必填) | rmsk TE BED 路径 |
| `gmt` | (必填) | 程序基因 GMT 路径 |
| `gene_sets` | `[]` | GMT 内取用的基因集名列表;空 = 内置 12 条稳定性通路 |
| `min_vaf` | 0.05 | ALT 等位基因最低肿瘤分数(FORMAT `AF`,缺省按 `AD` 推导),与 burden 模块规范 somatic 口径(PASS + 常染色体 + VAF≥0.05)对齐;`0` 关闭下限 |
| `contig_scope` | `autosome` | 计数染色体范围:`autosome` 仅常染色体(burden 计数宇宙),`all` 保留全部参考 contig |
| `top_n` | 10 | TE 家族热图/柱状图展示的前 N 个家族 |
| `plot.formats` | `["png"]` | 图片输出格式,可多种同时输出(合法值同 matplotlib 全集) |
| `plot.dpi` | 300 | 图片分辨率 |

CLI 等价命令(规则内部即此两式):

```bash
python modules/variantmap/bin/variantmap.py te \
    -v variantmap_te_vcf_map.tsv -g variantmap_te_group_map.tsv \
    -t GRCm39_GENCODE_rmsk_TE.bed -o outdir/variantmap \
    -m 0.05 -c autosome -n 10 --dpi 300 --format png

python modules/variantmap/bin/variantmap.py program \
    -v variantmap_program_vcf_map.tsv -g variantmap_program_group_map.tsv \
    -G GSI_mouse.gmt -o outdir/variantmap \
    -m 0.05 -c autosome --dpi 300 --format png
```

## 产出

`variantmap_te`(转座子内体细胞突变三面板的数据基础):

| 文件 | 内容 |
|---|---|
| `variantmap_te_sample_stats.tsv` | 每样本规范集计数与丢弃账目(FILTER/contig/非 SNV/无 AF/低 AF)+ TE 内/外计数 |
| `variantmap_te_family_counts.tsv` | TE 家族 × 样本的 TE 内突变计数(按总计降序) |
| `variantmap_te_distance_bins.tsv` | 距离分箱(inside TE/1-9/.../>=100k)× 样本计数 |
| `variantmap_te_distance_hist.<fmt>` | 各培养条件下突变至最近 TE 碱基距离的分布(占规范集比例) |
| `variantmap_te_family_heatmap.<fmt>` | 前 N 家族 × 培养条件计数热图(log1p 色阶,格内标数) |
| `variantmap_te_family_bar.<fmt>` | 前 N 家族 TE 内突变总数柱状图(按 TE class 着色) |

`variantmap_program`(稳定性基因突变类型热图):

| 文件 | 内容 |
|---|---|
| `variantmap_program_variant.tsv` | 逐行:样本/基因/位点/VEP 后果/展示类别/所属基因集 |
| `variantmap_program_summary.tsv` | 每样本命中程序基因数、按展示类别(最重类别)的基因计数 |
| `variantmap_program_type_heatmap.<fmt>` | 命中基因 × 样本的突变类型热图(类别色块) |

## 算法原理与生物学意义

- **规范 somatic 集(canonical scope)**:两分析计数口径与 burden 模块一致——
  FILTER 为 PASS/. 的记录、仅常染色体、肿瘤 VAF≥`min_vaf`(FORMAT AF,
  缺省按 AD 推导)。谱/负担/定位各层共用同一集合定义,同节正文不再出现
  两套分母;负担层的 VEP 蛋白影响/核心剪接白名单计数是本集合的再过滤子集。
- **TE 家族定位**:
  - *最近距离*:体细胞 SNV 到 TE 区间并集(重叠区间先合并)边界的最短距离,
    位于 TE 内记 0;按 inside TE/1-9/10-99/.../>=100k 分箱,各组以占本组
    规范集比例作图。
  - *家族计数*:位于 TE 区间内的 SNV 记入每个覆盖它的 family_id(rmsk BED
    中层级,如 L1/B2/ERVK/MurSatRep1);同一 SNV 落在多家族重叠区间时在
    每个家族各计 1(族间计数不可加,解读看族内构成与组间一致性)。
  - *热图口径*:前 N 家族按全部样本 TE 内计数降序,列为培养条件(组内合并),
    色阶 log1p(计数),格内标原始计数。
- **程序基因后果**:SNV 等位基因按 CSQ Allele 字段匹配(与 burden 的
  `_allele_matches` 逐字同源),取 SYMBOL 属程序基因的转录本后果;每
  基因 × 样本取最重展示类别(无义 stop_gained > 剪接 splice_acceptor/
  donor/region > 错义 missense/protein_altering 等 > 同义 > UTR > 内含子/
  其它)。展示类别为论文图表层的粗分;逐变异的原始 VEP 后果在
  `variantmap_program_variant.tsv` 保留。
- **生物学意义**:TE 内突变的家族构成若在各培养条件间高度一致,说明热点由
  家族自身序列特征/易突变性决定而非培养环境;稳定性程序基因的错义负载与
  类型构成则给出「功能性变异落在何处」的定位层证据,与 TransEffect 的
  程序重叠(变异基因 ∩ 程序基因计数)互补——本模块补的是类型与基因名细节。
- **已知局限**:距离为到 TE 并集边界(不区分家族);家族重叠区间多重计数
  (见上);本模块不判 VEP 后果的致病性,错义的蛋白功能影响需实验验证;
  依赖 burden 模块的 VEP 注释(`annotate` 开启),burden 关闭注释时
  `sample_vep_vcf_dict` 无文件,规则在 DAG 构建期报缺失输入。

## 参考文献

1. Smit AFA, Hubley R, Green P. RepeatMasker. https://www.repeatmasker.org/
   (TE 注释的来源体系;本模块输入的 rmsk TE BED 由 GENCODE 注释配套产出)。
2. McLaren W et al. *The Ensembl Variant Effect Predictor*. Genome Biology
   17:122, 2016. DOI: 10.1186/s13059-016-0974-4(CSQ 后果术语体系)。
3. 规范 somatic 集与 `_chrom_universe`/`_sample_allele_fraction`/
   `_allele_matches` 的同源实现:modules/burden/bin/burden.py(见其 README)。
