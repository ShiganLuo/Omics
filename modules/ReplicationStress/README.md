# ReplicationStress — 复制压力/损伤响应模块评分出图模块

对一整个 TEtranscripts 计数队列(跨样本,单任务、无通配符)计算复制压力与
DNA 损伤响应基因集的模块评分,做 TE 读段占比与模块评分的秩相关及稳健性
检验,输出总览图与五张指标表;论文附图 figS5 即由本模块的引擎产出。
两个规则:`replicationstress_figure`(出图 + 表)与收尾
`replicationstress_result`(只声明 input 的依赖聚合,供 subworkflow
`use rule` 引用)。引擎 `bin/replication_stress_figure.py` 自包含。

运行环境为 python + numpy + pandas + scipy + matplotlib,复用镜像
`function.sif`(探针:四个依赖 import 全覆盖,引擎 `--help` 冒烟通过),
经模块 config 的 `env.ReplicationStress` 显式映射,并登记进
`config/RNAseq.json` 的 env。

## 1. 模块输入输出与参数

### 1.1 输入

| 输入(config 键) | 形态与要求 |
|---|---|
| `counts_dir`(顶层键) | TEtranscripts 计数目录(subworkflow 传上游 config 的 `outdir`);引擎按 `<counts_dir>/<species>/<species>_TEcount{name}.tsv` 读两表,行掩码区分基因行与 TE 行 |
| `sample_groups`(顶层键) | `group -> [samples]` 字典,即 `sample_params.sample_groups`(design 机制从 meta group 列派生);组键序 = 热图列序,经 `--group-samples` JSON 直传引擎 |
| `Params.ReplicationStress.geneset_mouse` / `geneset_human` | 复制压力模块 GMT(各 7 个模块);经 `--geneset-mouse` / `--geneset-human` 直接传给引擎,不依赖目录约定 |
| `Params.ReplicationStress.root` | 数据集根目录;计数、出图、分组都直给时引擎用不到(仅 legacy raw.json / TPM 布局需要) |

规则 `input:` 声明引擎实际消费的全部文件:每个 species 的两份计数表
(`{counts_dir}/{species}/{species}_TEcount_name.tsv` 与
`{counts_dir}/{species}/{species}_TEcount.tsv`)与两个 GMT,缺文件在建
DAG 期即报 MissingInputException,不会跑到一半才失败。

**数据要求(必须)**:sample_groups 必须覆盖计数矩阵的全部样本列——矩阵里
有而分组缺的样本,引擎直接报错;分组多出的样本只告警并忽略。species 标签必须
与 counts_dir 下的子目录名一致(`GRCm39` → `<counts_dir>/GRCm39/`);两份计数
表必须逐行对齐(引擎按行掩码重命名索引,行数不一致报 row-count mismatch)。

**流程接线**:已接入 `subworkflow/RNAseq.smk`(`function/replication_stress`)
与 `subworkflow/DR.smk` RNA 段(`RNA/function/replication_stress`),counts_dir
取 TEtranscripts 模块 outdir、sample_groups 取 `sample_params.sample_groups`,
node.py 在 `Params.ReplicationStress.enabled` 且 TEcount 门打开时注册产出。

### 1.2 输出

```
{outdir}/{basename}.{fmt}              # 总览图,formats 每项一个文件
{outdir}/module_scores.tsv             # 样本级模块评分 + TE% + 分组
{outdir}/robustness.tsv                # 留一/对半拆分稳健性
{outdir}/module_scores_group_mean.tsv  # 组均值宽表(heatmap_columns=groups)
{outdir}/module_scores_by_group.tsv    # 组级 z mean/sd 长表(同上)
{outdir}/te_reads_fraction.tsv         # TE 读段占比,sample/group 两级(同上)
{outdir}/replicationstress_figure.sh   # 无时间戳回执,每次覆盖
```

- 三张 group 级表只在 `heatmap_columns=groups` 时由引擎写出,规则 `output:`
  随配置展开;模板默认 `groups`(与论文附图一致),`samples` 模式下规则只声明
  前两张表。
- 日志 `{logdir}/ReplicationStress/replicationstress_figure.log`(纯多样本
  模块,subworkflow 把 `logdir` 指到 group 分段);
  时间戳回执按「命令回执双写」落到 `{OUTDIR_ROOT}/log/cmd/`。
- 回执为跨样本固定名 `replicationstress_figure.sh`,内容是五个线程环境变量
  + 一条引擎命令 + 完成 echo;`run_module.py --test shell` 只落回执不执行
  工具,产物占位由运行器事后清理。
- 其余 config 键(`outdir` / `logdir` / `ROOT_DIR` /
  `tmp_dir` / `outfiles` / `samples` / `indir`)是流程基础设施,按仓库 config
  契约填写,不参与引擎传参。

### 1.3 参数

config 位于 `Params.ReplicationStress`,与引擎 CLI 对应:

| config 键 | 引擎 CLI | 模板默认 | 说明 |
|---|---|---|---|
| `counts_dir` | `-c` | `path/to/...` | 必填(顶层键),path=dir |
| `sample_groups` | `--group-samples`(JSON) | `{}` | 顶层键,group→[samples] 字典;独立跑时也可用引擎 `-m <groups.tsv>` |
| `geneset_mouse` | `--geneset-mouse` | `path/to/...` | 必填,小鼠模块 GMT |
| `geneset_human` | `--geneset-human` | `path/to/...` | 必填,人类模块 GMT |
| `species` | `-s`(多值/逗号拼接) | `["GRCm39"]` | 选择集 `GRCm39` / `GRCh38`(schema 枚举) |
| `exclude` | `-e`(多值/逗号拼接) | `[]` | 剔除样本,`[]` = 全保留。引擎无内置剔除名单;复刻论文总览图需显式 `-e TLSC2`(降解假象样本,见图 S1),旧版内置名单中的成纤维细胞条目对当前数据集本就不匹配 |
| `column_order` | `-R`(多值/逗号拼接) | `[]` | 热图列序:groups 模式填组名、samples 模式填样本名,组内样本保持源序;跨物种全局生效(物种块先后也按本参数);列出的集合必须与实际列完全一致(多列/缺列都报错);`[]` = 源序 |
| `font_size` | `-z`(float) | `15.0` | 基准字号(pt,tick/标签角色);图例、轴标签、色条标签、热图 y 轴标签按固定比例联动缩放。分组色带标签固定旋转 45° 防碰撞 |
| `sample_source` | `-S`(JSON) | `{}` | 数据来源标记 `{label: [samples]}`:散点标记形状与图例按来源区分(如自测序/公共数据),键序即标记与图例顺序;必须恰好覆盖全部入图样本;`{}` = 按物种区分(原行为) |
| `heatmap_columns` | `-H` | `"groups"` | `samples` = 每样本 z 作列;`groups` = 组均值作列(才产出三张 group 级表) |
| `basename` | `-b` | `replication_stress_overview` | 图文件名前缀(不含扩展名) |
| `formats` | `-f`(逐项展开) | `["png"]` | 合法值 `png` `pdf` `svg` `eps`(引擎选择集,schema 枚举;dpi 只对位图生效) |
| `dpi` | `-d` | `300` | 位图分辨率 |
| `root` | `-r` | `path/to/...` | 可空;给了直接路径时引擎不读它 |
| `Procedure.python` | 命令首词 | `"python"` | 容器/conda 环境内 python;config 缺省时规则回退 `python3` |
| `env.ReplicationStress` | `container:` | `function.sif` | `sif()` 显式映射键(与 yaml `name:`、Params 键同名的命名耦合) |
| `resources.replicationstress_figure` | — | threads 4 / mem_mb 16000 | threads 回填到回执里 `OMP_NUM_THREADS` 等五个线程环境变量 |

引擎自带、未暴露为 config 的旗标:`-m/--groups`(sample<TAB>group TSV,
独立跑备用,与 `--group-samples` 互斥)、`-q/--quant`(默认 `cpm`;
`RS_QUANT=tpm` 可切 TPM 版,此时未给 `-o` 才落 `<out>/tpm_version`)、
`-O/--ordering`(组序单调性校验;未给时 robustness 的
`ordering_violations=NA`)、`-g/--geneset-dir`(目录约定,模块不走)、
`-G/--geneset TAG=PATH`(任意物种 tag 的 GMT)、`-C/--group-colors`
(配色 JSON 覆盖)、`-h`。

直接调用引擎(脱离流程):

```bash
python modules/ReplicationStress/bin/replication_stress_figure.py \
  -c <counts_dir> \
  --geneset-mouse <replication_stress_mouse.gmt> \
  --geneset-human <replication_stress_human.gmt> \
  -s GRCm39 --group-samples '{"E14": ["E14-1", "E14-2"], "KSR": ["KSR-1", "KSR-2"]}' \
  -o <outdir> -b replication_stress_overview -f png -d 300 -H groups
# 等价的 TSV 形态: -m <groups.tsv>(sample<TAB>group,行序=列序)
```

流程调用:

```bash
# 回执测试:生成回执、不执行工具
env -u PYTHONPATH python3 run_module.py --test shell -m ReplicationStress
# 真实运行(容器后端)
env -u PYTHONPATH python3 run_module.py -m ReplicationStress \
  --config my_replicationstress.json -o <run_dir> --sdm apptainer -t 4
```

## 2. 结果解读(图像结构与元件含义)

整体是「左大右小」两栏,自上而下:

- 左栏上部是模块评分热图:行 = 7 个模块,行名自上而下固定为 ATR activation →
  Fork protection / Fanconi anemia → Translesion synthesis → Fork restart / HRR →
  DNA double strand break response → p53 pathway → Proliferation load;列 =
  样本(`heatmap_columns=samples`)或组(`groups`)。单元格颜色 RdBu_r,蓝=低、
  红=高,数值超出 ±2 按 ±2 裁剪;右侧竖色条给出标度,标注
  "module score (z, per-species)"。热图上方标物种名(如 Mus musculus),
  多物种时列间以黑竖线分隔。
- 热图正下方是分组色带:每列一格,颜色查组色表,格下标组名(E14/KSR/TLSC
  等);组色表没有的组按首次出现顺序取调色板余色。
- 右栏上下面板都是散点图,共享 x 轴 "TE reads fraction (%)":上面板 y 轴为
  ATR 模块 z,下面板 y 轴为 p53 模块 z。面板**不设标题**,含义由 y 轴标签
  表达(标题会与轴标签挤叠,2026-12 移除)。点按组着色(与色带同色),物种
  标记见图例,点带白色描边;每个面板有一条 y=0 灰色虚线;Spearman r 以文本
  标在面板首个没有数据点的角落(常见左下或左上)。
- 图例在上面板右侧外,列出各组色块;单物种时不含物种标记图例。

看图要点:热图看哪个模块在哪一组整体偏红或偏蓝;上面板 r 为负说明复制压力
响应评分随 TE 负载升高而走低,下面板 r 反映 p53 通路与 TE 负载的同向程度;
点的横向位置即各样本 TE 读段占比(数值见 `te_reads_fraction.tsv`)。

各表怎么读:

| 表 | 列/结构 |
|---|---|
| `module_scores.tsv` | species, sample, 7 个模块列(z), te_reads_pct, group;一行一样本 |
| `module_scores_group_mean.tsv` | species + 7 个模块列,一行一组(组内样本 z 的均值) |
| `module_scores_by_group.tsv` | species, module, group, n_samples, z_mean, z_sd;长表 |
| `te_reads_fraction.tsv` | level(sample/group), name, group, n, te_reads_pct, te_reads_pct_sd;group 行 sd 为组内标准差,sample 行为 NA |
| `robustness.tsv` | species, module, n_genes, r_base, r_loo_min/max, r_half_p2.5/p97.5, loo_sign_flips, ordering_violations |

## 3. 算法原理

- **计数读取**:`<species>_TEcount_name.tsv` 按基因符号读入,再用同目录
  `<species>_TEcount.tsv` 第一列做行掩码——掩码行含 `:` 的保留原始 TE ID,
  否则保留基因符号;两表行数不一致直接报错。
- **模块评分**:每样本列和归一到 CPM → log2(x+1) → 逐基因
  z=(x−均值)/标准差(ddof=0),z 只在单个物种内部计算;模块评分 = 成员基因 z
  的均值。成员基因大小写不敏感地匹配基因行,命中数 < max(3, 60% × 集合大小)
  即报错。
- **TE 读段占比**:索引含 `:` 的 TE 行计数和 ÷ 全部行计数和 × 100,逐样本。
- **相关性**:每个物种内,TE 占比与模块评分做 Spearman 秩相关(面板标注与
  `robustness.tsv` 的 r_base 同源)。
- **稳健性**:对两个面板模块做逐基因留一(LOO)与种子 0 的 50 次随机对半拆分,
  汇总 r 的极值、2.5/97.5 分位与符号翻转数;`-O` 给出组序时统计打破组均值
  单调递增的重采样比例,否则记 NA(groups 模式未给 `-O` 即 NA)。
- **组级聚合**(`heatmap_columns=groups`):热图列 = 组内样本 z 的均值;组表
  z_mean / z_sd(ddof=1)与 TE% 均值/标准差四舍五入到 4 位。
- **输入解析**:counts-dir 由 `counts_name_tsv` 去掉两级目录名得到(引擎固定
  读 `<counts_dir>/<species>/<species>_TEcount*.tsv`);分组以 groups TSV 为
  准,未给时才回落 `<root>/raw.json` 的 legacy 布局。

## 4. 参考文献

1. Jin Y, Tam OH, Paniagua E, Hammell M. *TEtranscripts: a package for
   including transposable elements in differential expression analysis of
   RNA-seq datasets*. Bioinformatics, 2015.
   DOI: 10.1093/bioinformatics/btv422(计数矩阵来源工具)
2. Joshi-Tope G, et al. *Reactome: a knowledgebase of biological pathways*.
   Nucleic Acids Research 33:D428-D432, 2005. DOI: 10.1093/nar/gki113
   (五个 Reactome 模块)
3. Liberzon A, et al. *The Molecular Signatures Database (MSigDB) hallmark
   gene set collection*. Cell Systems 1:417-425, 2015.
   DOI: 10.1016/j.cels.2015.12.004(p53、E2F/G2M 模块)
4. 引擎 `modules/ReplicationStress/bin/replication_stress_figure.py`
   (原 `src/function/replication_stress_figure.py`,2026-11 迁入模块);
   秩相关经 pandas `DataFrame.corr(method="spearman")` 计算。
