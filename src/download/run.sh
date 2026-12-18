#!/bin/bash
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
# source /disk5/luosg/RNAseq_DicerDHEL120260105/workflow/RNA-SNP/scripts/download/metadata.sh
# meta=/disk5/luosg/RNAseq_DicerDHEL120260105/data/README.md
# html_outdir=/disk5/luosg/RNAseq_DicerDHEL120260105/data/html
# html_log=/disk5/luosg/RNAseq_DicerDHEL120260105/log/download/GetGSMHtml.log
# awk -F'\t' '{print $1}' ${meta} | while read -r GSM;do
#     GetGSMHtml ${GSM} ${html_outdir} ${html_log}
# done
GEO_soft=${SCRIPT_DIR}/GEO_soft.py
GSE_parser=${SCRIPT_DIR}/GSE_metadata.py
GSM_parser=${SCRIPT_DIR}/GSM_metadata.py

ASCP_downloader=${SCRIPT_DIR}/sra_download.py
meta_input_generator=${SCRIPT_DIR}/generate_meta_input.py
ENA_ascp_key=${SCRIPT_DIR}/assests/asperaweb_id_dsa.openssh
CNGB_ascp_key=${SCRIPT_DIR}/assests/aspera01.openssh
function download_pipeline(){
    meta=$1
    outdir=$2
    log=$3
    echo $log
    python ${GSM_parser} \
        --phase both \
        --gsm-file ${meta} \
        --outdir ${outdir} \
        --log ${log}

    python ${ASCP_downloader} \
        --meta ${outdir}/sra_metadata.csv \
        --srr-col-name Data_id \
        --outdir ${outdir}/fastq \
        -m aria2c \
        --log ${log} \
        --jobs 3

    python ${meta_input_generator} \
        -i ${outdir}/sra_metadata.csv \
        -g ${outdir}/gsm_metadata.csv \
        -d ${outdir}/fastq \
        -o ${outdir}/meta_input.tsv
}
meta=/home/luosg/Data/genomeStability/data/Srp54/GSM.tsv
outdir=/home/luosg/Data/genomeStability/data/Srp54
log=/home/luosg/Data/genomeStability/log/GSM_metadata_Srp54.log
# download_pipeline ${meta} ${outdir} ${log}
function cngb_download(){
    ip=$1
    outdir=$2
    echo "ascp \
        -P 33001 \
        -v \
        -i ${CNGB_ascp_key} \
        -T \
        -D \
        -l 100m \
        -k1 \
        -d ${ip} \
        ${outdir}"
}
ip=aspera01@download.cncb.ac.cn:gsa6/CRA024880
outdir=/data/pub/zhousha/20260207_Exome/data/tRNA/fastq

python ${ASCP_downloader} \
    --meta /data/16T/luosg/data/meta_ATACseq_mESC.tsv \
    --srr-col-name srr \
    --outdir /data/Data1/Data/Genome_Stability_20261217/mESC_condition_ATACseq \
    -m aria2c \
    --log /data/16T/luosg/log/mESC_condition_ATACseq_download.log \
    --jobs 5 \
    -t PAIRED

python ${ASCP_downloader} \
    --meta /data/16T/luosg/data/meta_RRBS_mESC.tsv \
    --srr-col-name srr \
    --outdir /data/Data1/Data/Genome_Stability_20261217/mESC_condition_RRBS \
    -m aria2c \
    --log /data/16T/luosg/log/mESC_condition_RRBS.log \
    --jobs 5 \
    -t PAIRED
