from snakemake.logging import logger
ROOT_DIR = config.get("ROOT_DIR") or "."
outfiles = config.get("outfiles") or []
indir = config.get("Params", {}).get("workflow", {}).get("indir") or "input"
outdir = config.get("Params", {}).get("workflow", {}).get("outdir") or "output"
logdir = config.get("Params", {}).get("workflow", {}).get("logdir") or "log"
paired_samples = config.get("sample_params", {}).get("paired_samples") or []
single_samples = config.get("sample_params", {}).get("single_samples") or []
aligner = config.get("Params", {}).get("workflow", {}).get("aligner") or "cellranger"

counters = config.get("Params", {}).get("workflow", {}).get("counters") or ["scTE", "cellranger"]
input_mode = config.get("Params", {}).get("workflow", {}).get("input_mode") or "fastq"
rule all:
    input:
        outfiles
genome = config.get("genome", {}).get("default")
raw_bam_outdir = f"{outdir}/common/2_raw_bam"
h5ad_outdir = f"{outdir}/common/3_raw_h5ad"
combine_dir = f"{outdir}/common/5_combine_h5ad"
pseudobulk_dir = f"{outdir}/diff/pseudobulk"
if aligner == "star":
    logger.info("Using STAR aligner for scRNA-seq workflow. only scTE counter is supported for STAR aligner.")
    star_config = {
        "tmp_dir": config.get("tmp_dir") or "/tmp",
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "resources": config.get("resources", {}),
        "indir": indir,
        "outdir": raw_bam_outdir,
        "logdir": f"{logdir}/sample",
        "logdir_index": f"{logdir}/group",
        "paired_samples": paired_samples,
        "single_samples": single_samples,
        "omics_type": "scRNAseq",
        "Params": {
            "star": {
            "keep_intermediates": config.get('Params', {}).get('star', {}).get('keep_intermediates', True),
            "star_align": {
            "outSAMattributes": config.get('Params', {}).get('star', {}).get('star_align', {}).get('outSAMattributes'),
            "outFilterMultimapNmax": config.get('Params', {}).get('star', {}).get('star_align', {}).get('outFilterMultimapNmax'),
            "winAnchorMultimapNmax": config.get('Params', {}).get('star', {}).get('star_align', {}).get('winAnchorMultimapNmax'),
            "outMultimapperOrder": config.get('Params', {}).get('star', {}).get('star_align', {}).get('outMultimapperOrder'),
            "runRNGseed": config.get('Params', {}).get('star', {}).get('star_align', {}).get('runRNGseed'),
            "outSAMmultNmax": config.get('Params', {}).get('star', {}).get('star_align', {}).get('outSAMmultNmax'),
            "soloType": config.get('Params', {}).get('star', {}).get('star_align', {}).get('soloType'),
            "soloCBwhitelist": config.get('Params', {}).get('star', {}).get('star_align', {}).get('soloCBwhitelist'),
            "soloBarcodeReadLength": config.get('Params', {}).get('star', {}).get('star_align', {}).get('soloBarcodeReadLength'),
            "limitSjdbInsertNsj": config.get('Params', {}).get('star', {}).get('star_align', {}).get('limitSjdbInsertNsj')
            }
            }
        },
        "genome": {
            "index_dir": config.get("genome", {}).get("references",{}).get(genome, {}).get("index_dir"),
            "gtf": config.get("genome", {}).get("references",{}).get(genome, {}).get("gtf"),
            "fasta": config.get("genome",{}).get("references",{}).get(genome, {}).get("fasta")
        }
    }
    if input_mode == "fastq":
        logger.info("Input mode is set to 'fastq'. Running STAR aligner to generate BAM files.")

        module star:
            snakefile: "../modules/star/star.smk"
            config: star_config
        logger.debug(f"Using STAR aligner with scTE counter for scRNA-seq workflow. STAR config: {star_config}")
        use rule * from star as scRNAseq_*
    elif input_mode == "bam":
        logger.info("Input mode is set to 'bam'. Skipping STAR aligner and using provided BAM files.")
        scTE_config = {
            "ROOT_DIR": ROOT_DIR,
            "OUTDIR_ROOT": outdir,
            "env": config.get("env", {}),
            "resources": config.get("resources", {}),
            "indir": star_config["outdir"],
            "outdir": h5ad_outdir,
            "logdir": f"{logdir}/sample",
            "logdir_index": f"{logdir}/group",
            "Params": {
                "scTE": config.get("Params", {}).get("scTE", {}),
            },
            "genome": {
                "scTE_index": config.get("genome", {}).get("references", {}).get(genome, {}).get("scTE_index"),
                "gtf": config.get("genome", {}).get("references", {}).get(genome, {}).get("gtf"),
                "te_bed": config.get("genome", {}).get("references", {}).get(genome, {}).get("te_bed")
            },
            "Procedure": {
                "scTE": config.get("Procedure", {}).get("scTE") or "scTE"
            }
        }
        module scTE:
            snakefile: "../modules/scTE/scTE.smk"
            config: scTE_config
        logger.debug(f"Using scTE counter for scRNA-seq workflow. scTE config: {scTE_config}")
        use rule * from scTE as scRNAseq_*
    else:
        raise ValueError(f"Unsupported input mode: {input_mode}. Please choose either 'fastq' or 'bam' for input mode.")

elif aligner == "cellranger":
    if input_mode == "fastq":
        logger.info("Input mode is set to 'fastq'. Running Cell Ranger aligner to generate BAM files.")
        cellranger_config = {
            "ROOT_DIR": ROOT_DIR,
            "OUTDIR_ROOT": outdir,
            "env": config.get("env", {}),
            "resources": config.get("resources", {}),
            "indir": indir,
            "outdir": raw_bam_outdir,
            "logdir": f"{logdir}/sample",
            "logdir_ref": f"{logdir}/group",
            "h5ad_outdir": h5ad_outdir,
            "cellranger_input_dict": config.get("sample_params", {}).get("cellranger_input_dict", {}),
            "Params": {
                "cellranger": config.get("Params", {}).get("cellranger", {}),
            },
            "genome": {
                "cellranger_ref_dir": config.get("genome", {}).get("references",{}).get(genome,{}).get("cellranger_ref_dir"),
                "fasta": config.get("genome", {}).get("references",{}).get(genome,{}).get("fasta"),
                "gtf": config.get("genome", {}).get("references",{}).get(genome,{}).get("gtf")
            },
            "Procedure": {
                "cellranger": config.get("Procedure", {}).get("cellranger") or "cellranger"
            }
        }
        module cellranger:
            snakefile: "../modules/cellranger/cellranger.smk"
            config: cellranger_config
        logger.debug(f"Using Cell Ranger aligner for scRNA-seq workflow. Cell Ranger config: {cellranger_config}")
        use rule * from cellranger as scRNAseq_*
        if "scTE" in counters:
            logger.info("Using scTE counter for scRNA-seq workflow (cellranger/fastq path)")
            scTE_config = {
                "ROOT_DIR": ROOT_DIR,
                "OUTDIR_ROOT": outdir,
                "env": config.get("env", {}),
                "resources": config.get("resources", {}),
                "input_mode": "bam",
                "indir": raw_bam_outdir,
                "outdir": h5ad_outdir,
                "logdir": f"{logdir}/sample",
                "logdir_index": f"{logdir}/group",
                "Params": {
                    "scTE": config.get("Params", {}).get("scTE", {}),
                },
                "genome": {
                    "scTE_index": config.get("genome", {}).get("references", {}).get(genome, {}).get("scTE_index"),
                    "gtf": config.get("genome", {}).get("references", {}).get(genome, {}).get("gtf"),
                    "te_bed": config.get("genome", {}).get("references", {}).get(genome, {}).get("te_bed")
                },
                "Procedure": {
                    "scTE": config.get("Procedure", {}).get("scTE") or "scTE"
                }
            }
            module scTE:
                snakefile: "../modules/scTE/scTE.smk"
                config: scTE_config
            logger.debug(f"Using scTE counter for scRNA-seq workflow. scTE config: {scTE_config}")
            use rule * from scTE as scRNAseq_*
    elif input_mode == "cellranger_dir":
        logger.info("Input mode is set to 'cellranger_dir'. Skipping Cell Ranger aligner and using provided Cell Ranger directories.")
        cellranger_config = {
            "ROOT_DIR": ROOT_DIR,
            "OUTDIR_ROOT": outdir,
            "env": config.get("env", {}),
            "resources": config.get("resources", {}),
            "indir": indir,
            "outdir": raw_bam_outdir,
            "logdir": f"{logdir}/sample",
            "logdir_ref": f"{logdir}/group",
            "ctd_input_mode": "cellranger_dir",
            "h5ad_outdir": h5ad_outdir,
            "cellranger_input_dict": config.get("sample_params", {}).get("cellranger_input_dict", {}),
            "Params": {
                "cellranger": config.get("Params", {}).get("cellranger", {}),
            },
            "genome": {
                "cellranger_ref_dir": config.get("genome", {}).get("references",{}).get(genome,{}).get("cellranger_ref_dir"),
                "fasta": config.get("genome", {}).get("references",{}).get(genome,{}).get("fasta"),
                "gtf": config.get("genome", {}).get("references",{}).get(genome,{}).get("gtf")
            },
            "Procedure": {
                "cellranger": config.get("Procedure", {}).get("cellranger") or "cellranger"
            }
        }
        module cellranger:
            snakefile: "../modules/cellranger/cellranger.smk"
            config: cellranger_config
        logger.debug(f"Using Cell Ranger aligner for scRNA-seq workflow. Cell Ranger config: {cellranger_config}")
        use rule cellranger_to_h5ad from cellranger as scRNAseq_cellranger_to_h5ad
        if "scTE" in counters:
            logger.info("Using scTE counter for scRNA-seq workflow")
            scTE_config = {
                "ROOT_DIR": ROOT_DIR,
                "OUTDIR_ROOT": outdir,
                "env": config.get("env", {}),
                "resources": config.get("resources", {}),
                "input_mode": "cellranger_dir",
                "indir": raw_bam_outdir,
                "outdir": h5ad_outdir,
                "logdir": f"{logdir}/sample",
                "logdir_index": f"{logdir}/group",
                "Params": {
                    "scTE": config.get("Params", {}).get("scTE", {}),
                },
                "genome": {
                    "scTE_index": config.get("genome", {}).get("references", {}).get(genome, {}).get("scTE_index"),
                    "gtf": config.get("genome", {}).get("references", {}).get(genome, {}).get("gtf"),
                    "te_bed": config.get("genome", {}).get("references", {}).get(genome, {}).get("te_bed")
                },
                "Procedure": {
                    "scTE": config.get("Procedure", {}).get("scTE") or "scTE"
                }
            }
            module scTE:
                snakefile: "../modules/scTE/scTE.smk"
                config: scTE_config
            logger.debug(f"Using scTE counter for scRNA-seq workflow. scTE config: {scTE_config}")
            use rule * from scTE as scRNAseq_*
        if "cellranger" in counters:
            logger.info("Using Cell Ranger counter for scRNA-seq workflow.")

    else:
        raise ValueError(f"Unsupported input mode: {input_mode}. Please choose either 'fastq' or 'cellranger_dir' for input mode if you want to use cellranger counters.")

else:
    raise ValueError(f"Unsupported aligner or counter: {aligner}, {counters}. Please choose either 'star' or 'cellranger' for aligner and 'scTE' or 'cellranger' for counter.")

scanpy_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "resources": config.get("resources", {}),
    "indir": h5ad_outdir,
    "outdir": f"{outdir}/common/4_qc_h5ad",
    "outdir_combine": combine_dir,
    "outdir_pseudobulk": pseudobulk_dir,
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "te_bed": config.get("genome", {}).get("references", {}).get(genome, {}).get("te_bed", ""),
    "gene_tsv": config.get("genome", {}).get("references", {}).get(genome, {}).get("geneIDAnno", ""),
    "species": genome,
    "tissue_samples": config.get("sample_params", {}).get("tissue_samples", {}),
    "design": config.get("sample_params", {}).get("design", {}) or {},
    "Params": {
        "scanpy": config.get("Params", {}).get("scanpy", {}),
    },
    "Procedure": {
        "python": config.get("Procedure", {}).get("python") or "python",
    },
}
module scanpy:
    snakefile: "../modules/scanpy/scanpy.smk"
    config: scanpy_config
logger.debug(f"Using scanpy for scRNA-seq downstream analysis. scanpy config: {scanpy_config}")

use rule * from scanpy as scRNAseq_*

scanpy_params_all = config.get("Params", {}).get("scanpy", {}) or {}

def _scanpy_cluster_annotations(counter):
    """scanpy's per-counter cluster_annotations map ({tissue: override_json}).

    Test-path injection can leave a placeholder STRING here; anything that
    is not a tissue-keyed dict forwards as an empty map."""
    ca = ((scanpy_params_all.get(counter, {}) or {}).get("scanpy_reannotate", {})
          or {}).get("cluster_annotations", {}) or {}
    return ca if isinstance(ca, dict) else {}

sccoda_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "resources": config.get("resources", {}),
    "indir": combine_dir,
    "outdir": f"{outdir}/diff/abundance",
    "logdir": f"{logdir}/group",
    "reannotate": {
        c: _scanpy_cluster_annotations(c)
        for c in counters
    },
    "tissue_samples": config.get("sample_params", {}).get("tissue_samples", {}),
    "design": config.get("sample_params", {}).get("design", {}) or {},
    "Params": {
        "sccoda": config.get("Params", {}).get("sccoda", {}),
    },
    "Procedure": {
        "python": config.get("Procedure", {}).get("python") or "python",
    },
}
module sccoda:
    snakefile: "../modules/sccoda/sccoda.smk"
    config: sccoda_config
logger.debug(f"Using scCODA for cell-type differential abundance. sccoda config: {sccoda_config}")

use rule * from sccoda as scRNAseq_*

def _pbgo_prerequisites():
    """Pseudobulk report htmls of every (tissue, counter) whose pseudobulk runs."""
    reqs = []
    design = config.get("sample_params", {}).get("design", {}) or {}
    # design v2:comparisons 按组织嵌套(groups 平铺全局)
    _cmp_by_tissue = (design.get("comparisons")
                      if isinstance(design, dict) else None) or {}
    for tissue in (config.get("sample_params", {}).get("tissue_samples", {}) or {}):
        if not _cmp_by_tissue.get(tissue):
            continue
        for counter in counters:
            pb = ((config.get("Params", {}).get("scanpy", {}).get(counter, {}) or {})
                  .get("scanpy_pseudobulk", {}) or {})
            if pb.get("enabled"):
                reqs.append(
                    f"{outdir}/diff/pseudobulk/{tissue}/{counter}/pseudobulk_report.html")
    return reqs

pseudobulk_ora_gsea_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "resources": config.get("resources", {}),
    "indir": f"{outdir}/diff/pseudobulk",
    "outdir": outdir,
    "logdir": f"{logdir}/group",
    "prerequisites": _pbgo_prerequisites(),
    "Params": {
        "function": config.get("Params", {}).get("function", {}),
    },
    "Procedure": {
        "python": config.get("Procedure", {}).get("python") or "python",
    },
}
module pseudobulk_ora_gsea:
    snakefile: "../modules/function/pseudobulk_ora_gsea/pseudobulk_ora_gsea.smk"
    config: pseudobulk_ora_gsea_config
logger.debug(f"Using function/pseudobulk_ora_gsea for pseudobulk GO/KEGG enrichment. config: {pseudobulk_ora_gsea_config}")

use rule * from pseudobulk_ora_gsea as scRNAseq_*

_cc_params = dict(config.get("Params", {}).get("cell_communication", {}) or {})
if _cc_params.get("enabled"):
    _cc_params["design_root"] = (
        _cc_params.get("design_root") or f"{outdir}/diff/pseudobulk")
    _cc_params["tissues"] = (_cc_params.get("tissues")
        or list(config.get("sample_params", {}).get("tissue_samples", {}) or {}))
    _cc_params["counters"] = _cc_params.get("counters") or list(counters)

cell_communication_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "resources": config.get("resources", {}),
    "indir": combine_dir,
    "outdir": outdir,
    "logdir": f"{logdir}/group",
    "prerequisites": _pbgo_prerequisites(),
    "Params": {
        "cell_communication": _cc_params,
    },
    "Procedure": {
        "python": config.get("Procedure", {}).get("python") or "python",
    },
}
module cell_communication:
    snakefile: "../modules/cell_communication/cell_communication.smk"
    config: cell_communication_config
logger.debug(f"Using cell_communication for ligand-receptor analysis. config: {cell_communication_config}")

use rule * from cell_communication as scRNAseq_*

def _tedom_tissues():
    ts = config.get("sample_params", {}).get("tissue_samples", {}) or {}
    return list(ts.keys()) if isinstance(ts, dict) else []

tedominant_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "resources": config.get("resources", {}),
    "indir": combine_dir,
    "outdir": f"{outdir}/diff/figures_te",
    "logdir": f"{logdir}/group",
    "tissues": _tedom_tissues(),
    "Params": {
        "tedominant": config.get("Params", {}).get("tedominant", {}),
    },
    "Procedure": {
        "python": config.get("Procedure", {}).get("python") or "python",
    },
}
module tedominant:
    snakefile: "../modules/tedominant/tedominant.smk"
    config: tedominant_config
logger.debug(f"Using tedominant for TE-dominant cluster identification. config: {tedominant_config}")

use rule * from tedominant as scRNAseq_*

markerexpr_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "resources": config.get("resources", {}),
    "outdir": f"{outdir}/diff/markerexpr",
    "logdir": f"{logdir}/group",
    "Params": {
        "markerexpr": config.get("Params", {}).get("markerexpr", {}),
    },
    "Procedure": {
        "python": config.get("Procedure", {}).get("python") or "python",
    },
}
module markerexpr:
    snakefile: "../modules/markerexpr/markerexpr.smk"
    config: markerexpr_config
logger.debug(f"Using markerexpr for marker-expression dotplots. config: {markerexpr_config}")

use rule * from markerexpr as scRNAseq_*

teprofile_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "resources": config.get("resources", {}),
    "indir": combine_dir,
    "outdir": f"{outdir}/diff/te_profile",
    "outdir_pseudobulk": pseudobulk_dir,
    "logdir": f"{logdir}/group",
    "tissues": _tedom_tissues(),
    "design": config.get("sample_params", {}).get("design", {}) or {},
    "tissue_samples": config.get("sample_params", {}).get("tissue_samples", {}) or {},
    "Params": {
        "teprofile": config.get("Params", {}).get("teprofile", {}),
    },
    "Procedure": {
        "python": config.get("Procedure", {}).get("python") or "python",
    },
}
module teprofile:
    snakefile: "../modules/teprofile/teprofile.smk"
    config: teprofile_config
logger.debug(f"Using teprofile for TE expression profiling. config: {teprofile_config}")

use rule * from teprofile as scRNAseq_*

renewal_baseline_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "resources": config.get("resources", {}),
    "indir": combine_dir,
    "outdir": f"{outdir}/stability",
    "logdir": f"{logdir}/group",
    "tissues": _tedom_tissues(),
    "sample_groups": config.get("sample_params", {}).get("sample_groups", {}) or {},
    "Params": {
        "RenewalBaseline": config.get("Params", {}).get("RenewalBaseline", {}),
    },
    "Procedure": {
        "python": config.get("Procedure", {}).get("python") or "python",
    },
}
module renewal_baseline:
    snakefile: "../modules/RenewalBaseline/RenewalBaseline.smk"
    config: renewal_baseline_config
logger.debug(f"Using RenewalBaseline for renewing-compartment / baseline proliferation figure. config: {renewal_baseline_config}")

use rule * from renewal_baseline as scRNAseq_*

_scnv_params = dict(config.get("Params", {}).get("scCNV", {}) or {})
if _scnv_params.get("enabled"):
    _scnv_params["tissues"] = _scnv_params.get("tissues") or list(
        (config.get("sample_params", {}).get("tissue_samples", {}) or {}).keys())
    _scnv_params["counters"] = _scnv_params.get("counters") or list(counters)
_scnv_genome = (
    config.get("genome", {}).get("references", {}) or {}).get(genome, {}) or {}
_scnv_organism = {"GRCm39": "mouse", "GRCh38": "human"}.get(genome, "")
scCNV_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "resources": config.get("resources", {}),
    "indir": combine_dir,
    "outdir": f"{outdir}/stability/scCNV",
    "logdir": f"{logdir}/group",
    "tissue_samples": config.get("sample_params", {}).get("tissue_samples", {}) or {},
    "genome": {
        "gtf": _scnv_genome.get("gtf") or "",
        "sex_chroms": _scnv_genome.get("sex_chroms") or [],
        "organism": _scnv_organism,
    },
    "Params": {
        "scCNV": _scnv_params,
    },
    "Procedure": {
        "python": config.get("Procedure", {}).get("python") or "python",
    },
}
module scCNV:
    snakefile: "../modules/scCNV/scCNV.smk"
    config: scCNV_config
logger.debug(f"Using scCNV for copy-number variation inference. config: {scCNV_config}")

use rule * from scCNV as scRNAseq_*

# pseudobulk DEG 集合重叠(overlap/pseudobulk_overlap 子模块)。overlap_analyses /
# deg_inputs 由 node.py runscRNAseq 解析(design overlap 块 + 各成员的 pseudobulk
# DEG 表路径)并挂 sample_params;deg_inputs 为空 = 节点层判定不接入(enabled、
# design overlap 块、pseudobulk DEG 表源三者之一未满足,node.py 有逐项 warning)。
_pbo_deg_inputs = config.get("sample_params", {}).get("deg_inputs", {}) or {}

pseudobulk_overlap_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "resources": config.get("resources", {}),
    "indir": f"{outdir}/diff/pseudobulk",
    "outdir": f"{outdir}/diff/overlap",
    "logdir": f"{logdir}/group",
    "prerequisites": _pbgo_prerequisites(),
    "overlap_analyses": config.get("sample_params", {}).get("overlap_analyses", {}) or {},
    "deg_inputs": _pbo_deg_inputs,
    "Params": {
        "pseudobulk_overlap": config.get("Params", {}).get("pseudobulk_overlap", {}),
    },
    "Procedure": {
        "python": config.get("Procedure", {}).get("python") or "python",
    },
}
module pseudobulk_overlap:
    snakefile: "../modules/overlap/pseudobulk_overlap/pseudobulk_overlap.smk"
    config: pseudobulk_overlap_config
logger.debug(f"Using overlap/pseudobulk_overlap for pseudobulk DEG-set overlap. config: {pseudobulk_overlap_config}")

if _pbo_deg_inputs:
    use rule * from pseudobulk_overlap as scRNAseq_*

else:
    logger.warning(
        "pseudobulk_overlap skipped: set Params.pseudobulk_overlap.enabled=true "
        "and register an 'overlap' block in the design JSON; each member also "
        "needs a pseudobulk DEG table source (Params.scanpy.<counter>."
        "scanpy_pseudobulk.enabled with the unit's deg_mode). See node.py "
        "warnings for the failing member.")

teposition_params = config.get("Params", {}).get("teposition", {})
teposition_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "resources": config.get("resources", {}),
    "outdir": f"{outdir}/te/auto_trans",
    "logdir": f"{logdir}/group",
    "sample_bams": {
        s: f"{raw_bam_outdir}/{s}/{s}.bam"
        for s in (list(paired_samples) + list(single_samples))
    },
    "rmsk_gtf": teposition_params.get("rmsk_gtf"),
    "gene_gtf": (config.get("genome", {}).get("references", {}) or {}).get(genome, {}).get("gtf"),
    "Params": {
        "teposition": teposition_params
    },
    "Procedure": {
        "python": config.get("Procedure", {}).get("python") or "python",
    },
}
module teposition:
    snakefile: "../modules/teposition/teposition.smk"
    config: teposition_config
logger.debug(f"teposition_config: {teposition_config}")
use rule * from teposition as scRNAseq_*
