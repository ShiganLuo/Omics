# 单细胞数据环境 RNA(ambient RNA)比例估计方法

适用范围:scTE 分析中判断某亚群的 TE 占比升高是真实转录变化还是组成/技术假象时,需要定量该亚群受环境 RNA 污染的程度。已用于 ovaries 颗粒细胞 C6/C7/C18 与 Uterus 腺上皮 C1/C2/C21 两组质控图。

## 计算公式

对每个细胞:

    ρ = tracer_UMI / (gene_UMI × soup_share)

    ρ       该细胞的环境 RNA 比例估计(0–1)
    tracer_UMI   该细胞中示踪基因的 UMI 总数
    gene_UMI     该细胞的基因总 UMI(TE 不计入)
    soup_share   示踪基因转录本占"汤"的比例,对整份数据全体细胞计算:
                 soup_share = Σ全体细胞 tracer_UMI / Σ全体细胞 gene_UMI

直觉解释:环境 RNA 来自悬浮液中裂解细胞释放的游离转录本,其组成近似于全体细胞转录本的混合(与 SoupX[1]、DecontX[2] 对"汤"的建模假设一致)。液滴被这种"汤"随机污染,若某细胞 ρ 比例的转录本来自汤,则示踪基因的期望检出量为 ρ × gene_UMI × soup_share。反解即得 ρ。同一管样本的所有亚群共享同一锅汤,所以各亚群的 ρ 应当接近;某亚群 ρ 显著偏高才提示该亚群质量差或液滴被环境背景主导。本示踪基因法是上述工具思路的简化自建版:不拟合全转录组混合模型,只用"目标细胞不表达的基因"作污染探针,换取在无空液滴矩阵时的可算性。

## 示踪基因的选择规则

前提:目标细胞自身不表达这些基因,检出即来自污染。因此只取目标细胞之外其它细胞类型的标记基因:

    内皮      PECAM1, VWF, CDH5
    免疫      PTPRC, CD68, AIF1, CD3D, CD2
    基质成纤维 COL1A1, COL1A2, DCN, LUM
    平滑肌    ACTA2, MYH11
    红细胞    HBA1, HBB(注释中存在才用)

关键排除规则:目标细胞类型自身表达的标记必须剔除。Uterus 腺上皮自身表达 KRT8/18/19、MUC1、MSLN、PAX8,这些在 Uterus 分析中已剔除,否则 ρ 全体虚高。ovaries 颗粒细胞不表达上述上皮标记,ovaries 分析中保留了它们(腺上皮在 ovaries 中是稀有群,可作示踪)。实际使用哪些基因以参考注释中存在为准:ovaries 用 19 个,Uterus 用 14 个(HBA1/HBB 在该注释缺失)。

## soup_share 必须在全体细胞上算

环境 RNA 是整管裂解细胞的混合物,所以汤的组成要用全部细胞的合计表达量估计。若在目标亚群子集上算 soup_share,分母骤缩(目标细胞不表达示踪基因),ρ 会虚高数倍。本方法第一版就踩过这个坑:在颗粒细胞子集上算出的 ρ 中位数为 0.59–0.93,改为全体细胞口径后为 0.14–0.21,后者才与其它评估一致。两个口径的数量级差异本身就是校验信号——ρ 大面积逼近 1 时先查分母口径。

## 算例(真实数字,ovaries)

soup_share = 472,485 / 90,610,930 = 0.00521(全体细胞,19 个示踪基因)。

C18 一个中位数细胞:tracer_UMI = 1,gene_UMI = 1,583:

    ρ = 1 / (1583 × 0.00521) = 0.121

C6 中位数细胞:tracer_UMI = 4,gene_UMI = 6,235:

    ρ = 4 / (6235 × 0.00521) = 0.123

注意这是用中位数近似的演示值;正式结果是逐细胞计算 ρ 后取中位数,得 C6 0.136、C7 0.213、C18 0.170(中位数之比与比值的中位数不相等,故演示值与发表值略有出入)。C18 的 ρ 落在 C6/C7 之间,同时其示踪基因绝对 UMI 中位数(1)随基因总量同步下降——两方面一致说明 C18 不是环境污染重,只是 RNA 总量低,TE 占比升高是分母收缩的组成效应。

## 聚合与呈现

逐细胞 ρ 取各亚群中位数与四分位数,以小提琴图呈现,与另外两个面板(TE UMIs per cell、Gene UMIs per cell + 双细胞预期线)组成三面板质控图。双细胞排除用 Gene UMI 的 ≈2× 合并中位数虚线:低 UMI 亚群在构造上不可能是双细胞。图规格遵循 scientific-figures 房规(无标题、median 标注不带底衬浮于小提琴上方、几何探针查文字重叠)。

## 局限

写入方法学时应如实注明以下四点。

1. 前提是目标细胞对示踪基因零表达。低水平真实表达会高估 ρ;示踪基因在汤中占比过小则估计噪声大。
2. 汤的真实组成受裂解偏好影响(脆弱细胞贡献更多),"全体细胞平均"只是近似。
3. ρ 是基因侧的污染比例,不直接给出 TE 的环境比例。
4. 没有空液滴矩阵时(本项目 cellranger raw_feature_bc_matrix 已清理)无法用 SoupX[1]、CellBender[3] 等工具做金标准校准;空液滴的统计判别方法见 EmptyDrops[4]。本方法数量级可信,适合亚群间比较;绝对值不宜精确到小数点后两位。若空液滴可用,应优先 SoupX[1](CellBender[3] 需原始矩阵);工具间取舍可参考系统基准比较[5]。

## 复现

数据导出脚本(逐细胞 te_umi / gene_umi / ambient_rho,含示踪基因清单):

    ovaries: .../ovaries_age_effect.luanchao_youth_vs_luanchao_middle_age/Granulosa_cell_C18/scripts/export_c18_te_qc_data.py
    Uterus:  .../Uterus_age_effect.zigong_youth_vs_zigong_middle_age/Glandular_epithelial_cell_C2/scripts/export_c2_te_qc_data.py

运行环境:

    apptainer exec --cleanenv --bind /data/16T /data/16T/Database/env/scanpy/scanpy.sif python <export脚本>

输出 TSV 与三面板出图脚本(plot_*_te_qc.py,含文字重叠几何探针)在各自单元目录及 scripts/ 下。出图用 /home/luosg/miniforge3/bin/python(env -u PYTHONPATH)。

## 文献参考

[1] Young MD, Behjati S. SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. GigaScience. 2020;9(12):giaa151. doi:10.1093/gigascience/giaa151. PMID:33367645.

[2] Yang S, Corbett SE, Koga Y, Wang Z, Johnson WE, Yajima M, Campbell JD. Decontamination of ambient RNA in single-cell RNA-seq with DecontX. Genome Biology. 2020;21(1):57. doi:10.1186/s13059-020-1950-6. PMID:32138770.

[3] Fleming SJ, Chaffin MD, Arduini A, Akkad AD, Banks E, Marioni JC, Philippakis AA, Ellinor PT, Babadi M. Unsupervised removal of systematic background noise from droplet-based single-cell experiments using CellBender. Nature Methods. 2023. doi:10.1038/s41592-023-01943-7. PMID:37550580.

[4] Lun ATL, Riesenfeld S, Andrews T, Dao TP, Gomes T, Marioni JC; Human Cell Atlas Jamboree participants. EmptyDrops: distinguishing cells from empty droplets in droplet-based single-cell RNA sequencing data. Genome Biology. 2019. doi:10.1186/s13059-019-1662-y. PMID:30902100.

[5] Cargnelli CB, Nielsen JV, Madsen JGS. Benchmarking computational decontamination of ambient RNA. Frontiers in Bioinformatics. 2026;6:1844838. doi:10.3389/fbinf.2026.1844838. PMID:42688285.

以上条目均经 PubMed 核对(2026-12-02)。本示踪基因法为自建简化方案,无直接方法学引文;其"汤=全体细胞转录本混合"假设与 [1][2] 一致。
