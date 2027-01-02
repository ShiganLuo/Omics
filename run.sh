#!/bin/bash
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# --conda-prefix  /home/luosg/Database/env \
# --use-conda
# --snakemake-args \
# --sdm apptainer \
# --singularity-args '--bind /home/luosg/Database,/home/luosg/Data/genomeStability,/tmp'

python ${SCRIPT_DIR}/run.py \
    -m /data/16T/luosg/data/meta_RNAseq_GSI.tsv \
    -w RNAseq \
    -o /data/16T/luosg/output/GSI \
    --log /data/16T/luosg/log/RNAseq_GSI_mouse.log \
    --sdm \
    --forcerun featureCounts_merge

# python ${SCRIPT_DIR}/run.py \
#     -m /data/16T/luosg/data/meta_ATACseq_mESC.tsv \
#     -w RNAseq \
#     -o /data/16T/luosg/output/PlaB_P6 \
#     --log /data/16T/luosg/log/RNAseq_PlaB_P6.log \
#     --sdm \
#     --rerun-triggers mtime \
#     --Params.function.GRCm39.function_gsea.gmt /data/16T/luosg/data/liukai/mouse.gmt \
#     --forcerun rnaseq_ora_gsea_result \
    # --dry-run

# python ${SCRIPT_DIR}/run.py \
#     -m /home/luosg/Data/genomeStability/data/Rn7sk/meta_input.tsv \
#     -w ncRNAseq \
#     -o /home/luosg/Data/genomeStability/output/Rn7sk \
#     -t 48 \
#     --log /home/luosg/Data/genomeStability/log/ncRNAseq_Rn7sk.log \
#     --Params.workflow.aligner star \
#     --sdm

# python ${SCRIPT_DIR}/run.py \
#     -m /data/16T/luosg/data/meta_Exome_Totipotency.tsv \
#     -w Mutation \
#     -o /data/16T/luosg/output/Totipotency \
#     --log /data/16T/luosg/log/Exome_Totipotency.log \
#     --sdm \
#     --rerun-triggers mtime \
#     --forcerun somatic_spectrum somatic_signature_refit somatic_signature_nmf

# python ${SCRIPT_DIR}/run.py \
#     -m /data/16T/luosg/data/meta_DR_Totipotency.tsv \
#     -w DR \
#     -o /data/16T/luosg/output/Totipotency \
#     --log /data/16T/luosg/log/DR_Totipotency.log \
#     --sdm \
#     --rerun-triggers mtime \
#     --forcerun function_gsea

# python ${SCRIPT_DIR}/run.py \
#     -m /data/16T/luosg/data/meta_DR_mESC.tsv \
#     -w DR \
#     -o /data/16T/luosg/results/22 \
#     --log /data/16T/luosg/log/DR_mESC.log \
#     --sdm \
#     --rerun-triggers mtime \
#     --dry-run

# python ${SCRIPT_DIR}/run.py \
#     -m /data/pub/zhousha/20260207_Exome/data/tRNA/meta.tsv \
#     -w tRNAseq \
#     -o /data/pub/zhousha/20260207_Exome/output \
#     -t 48 \
#     --log /data/pub/zhousha/20260207_Exome/log/tRNAseq.log \
#     --conda-prefix /data/pub/zhousha/env/mutation_0.1 \
#     --genome.fasta /data/pub/zhousha/Reference/mouse/GENCODE/GRCm39/GRCm39.primary_assembly.genome.fa \
#     --rerun-triggers mtime \
#     --Params.cutadapt.match_read_wildcards True \
#     --Params.cutadapt.cut 16 \
#     --Params.cutadapt.trimmed_only True \
#     --Params.cutadapt.adapter_r1 AAAAAAAACAAAAAAAAAA AAAA$ AAA$ AA$ A$ \
#     --Params.cutadapt.minimum_length 50 \
#     --Params.cutadapt.maximum_length 110 \


# python ${SCRIPT_DIR}/run.py \
#     -m /data/16T/luosg/data/meta_PacVar_iteration_totipotency.tsv \
#     -w PacVar \
#     -o /data/16T/luosg/results/45 \
#     --log /data/16T/luosg/log/PacVar.log \
#     --rerun-trigger mtime \
#     --sdm apptainer
    # --dry-run

# python ${SCRIPT_DIR}/run.py \
#     -m /data/16T/luosg/data/meta_PXDO53575.tsv \
#     -w QuantMS \
#     -o /data/16T/luosg/output/PXDO53575 \
#     -t 48 \
#     --log /data/16T/luosg/log/PXDO53575.log \
#     --sdm \
#     --rerun-triggers mtime \
#     --Params.workflow.quantification_method tmt \
#     --genome.default GRCh38 \
#     --dry-run

# python ${SCRIPT_DIR}/run.py \
#     -m /home/luosg/Data/genomeStability/data/Rnp/meta_input.tsv \
#     -w PeakCalling \
#     -o /home/luosg/Data/genomeStability/output/Rnp \
#     -t 48 \
#     --log /home/luosg/Data/genomeStability/log/PeakCalling.log \
#     --sdm \
#     --dry-run

# python ${SCRIPT_DIR}/run.py \
#     -m /data/16T/luosg/data/meta_scRNAseq_luancao.tsv \
#     -w scRNAseq \
#     -o /data/16T/luosg/output/luanchao_mulatta \
#     --log /data/16T/luosg/log/mulatta_scRNAseq.log \
#     --sdm \
#     --Params.workflow.counters scTE cellranger \
    # --Params.workflow.aligner cellranger \
#     --design /data/16T/luosg/data/json/design_scRNAseq_luancao.json \
#     --touch
    # --forcerun sccoda_result \
    # --dry-run
        #         scanpy_auto:tissue=Uterus,counter=scTE \
        # scanpy_auto:tissue=Uterus,counter=cellranger

# python ${SCRIPT_DIR}/run.py \
#     -m /data/16T/luosg/data/meta_scRNAseq_mouse.tsv \
#     -w scRNAseq \
#     -o /data/16T/luosg/output/luancao_mouse \
#     --log /data/16T/luosg/log/mouse_scRNAseq.log \
#     --sdm \
#     --Params.workflow.counters scTE cellranger \
#     --Params.workflow.aligner cellranger \
#     --rerun-triggers mtime \
#     --design /data/16T/luosg/data/json/design_scRNAseq_mouse.json \
#     --forcerun pseudobulk_ora_gsea_cross_cell
    # --dry-run \

# python ${SCRIPT_DIR}/run.py \
#   -m /data/16T/luosg/data/meta_Fiberseq_Totipotency.tsv \
#   -w Fiberseq \
#   -o /data/16T/luosg/output/Totipotency \
#   --log /data/16T/luosg/log/Totipotency_Fiberseq.log \
#   --sdm apptainer \
#   --rerun-triggers mtime \
#   --genome.default T2T_mhaESC_v1.5
#   --dry-run

# python ${SCRIPT_DIR}/run.py \
#   -m /data/16T/luosg/data/meta_Fiberseq_luanchao.tsv \
#   -w Fiberseq \
#   -o /data/16T/luosg/output/luanchao_mulatta \
#   --log /data/16T/luosg/log/luanchao_Fiberseq.log \
#   --sdm apptainer \
#   --rerun-triggers mtime \
#   --genome.default Mmul_T2T \
#   --forcerun repeatome_result \
#   --dry-run

python ${SCRIPT_DIR}/run.py \
    -m /data/16T/luosg/data/meta_CLIP_HepG2_K562.tsv \
    -w CLIP \
    -o /data/16T/luosg/output/NCBP2 \
    --log /data/16T/luosg/log/CLIP_HepG2_K562.log \
    --sdm apptainer \
    --rerun-triggers mtime \
    --dry-run
##########################
