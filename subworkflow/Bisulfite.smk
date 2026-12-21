shell.prefix("set -x; set -e;")
from snakemake.logging import logger

indir = config.get("Params", {}).get("workflow", {}).get("indir") or "data/fastq"
outdir = config.get("Params", {}).get("workflow", {}).get("outdir") or "output"
logdir = config.get("Params", {}).get("workflow", {}).get("logdir") or "logs"
ROOT_DIR = config.get("ROOT_DIR") or "."
outfiles = config.get("outfiles", [])
paired_samples = config.get("sample_params", {}).get("paired_samples", [])
single_samples = config.get("sample_params", {}).get("single_samples", [])
samples = config.get("sample_params", {}).get("samples", [])
comparisons = config.get("sample_params", {}).get("comparisons", {}) or {}
assay = config.get("Params", {}).get("workflow", {}).get("assay") or "WGBS"
if assay not in ("WGBS", "RRBS"):
    raise ValueError(f"Unsupported Bisulfite assay: {assay} (expected WGBS or RRBS)")
logger.info(f"Bisulfite assay: {assay}")

genome = config.get("genome", {}).get("default")
genome_ref = config.get("genome", {}).get("references", {}).get(genome, {})
logger.debug(f"Bisulfite genome: {genome}, ref keys: {list(genome_ref.keys())}")

rule all:
    input:
        outfiles

fastqc_raw_config = {
        "resources": config.get("resources", {}),
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "indir": indir,
        "outdir":  f"{outdir}/QC/1_raw_fastqc",
        "logdir": f"{logdir}/sample",
        "log_suffix": "raw.txt",
        "paired_samples": paired_samples,
        "single_samples": single_samples,
        "Procedure": {
            "fastqc": config.get("Procedure", {}).get("fastqc") or "fastqc"
        }
    }
module fastqc_raw:
    snakefile: "../modules/fastqc/fastqc.smk"
    config: fastqc_raw_config
logger.debug(f"fastqc_raw_config: {fastqc_raw_config}")
use rule fastqc from fastqc_raw as Bisulfite_fastqc_raw

trim_galore_config = {
        "resources": config.get("resources", {}),
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "indir": indir,
        "outdir": f"{outdir}/common/2_trimmed_fastq",
        "logdir": f"{logdir}/sample",
        "Procedure": {
            "trim_galore": config.get('Procedure',{}).get('trim_galore')
        },
        "Params": {
            "trim_galore": config.get('Params',{}).get("trim_galore", {})
        },
    }
module trim_galore:
    snakefile: "../modules/trim-galore/trim-galore.smk"
    config: trim_galore_config
logger.debug(f"TrimGalore parameters: {trim_galore_config}")
use rule trimming_Paired from trim_galore as Bisulfite_trimming_Paired
use rule trimming_Single from trim_galore as Bisulfite_trimming_Single

fastqc_trimmed_config = {
        "resources": config.get("resources", {}),
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "indir": trim_galore_config["outdir"],
        "outdir":  f"{outdir}/QC/2_trimmed_fastqc",
        "logdir": f"{logdir}/sample",
        "paired_samples": paired_samples,
        "single_samples": single_samples,
        "log_suffix": "trimmed.txt",
        "Procedure": {
            "fastqc": config.get("Procedure", {}).get("fastqc")
        }
    }
module fastqc_trimmed:
    snakefile: "../modules/fastqc/fastqc.smk"
    config: fastqc_trimmed_config
logger.debug(f"fastqc_trimmed_config: {fastqc_trimmed_config}")
use rule fastqc from fastqc_trimmed as Bisulfite_fastqc_trimmed

bwameth_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": trim_galore_config["outdir"],
    "outdir": f"{outdir}/common/4_bam",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "paired_samples": paired_samples,
    "single_samples": single_samples,
    "Procedure": {
        "bwameth": config.get("Procedure", {}).get("bwameth") or "bwameth.py",
        "samtools": config.get("Procedure", {}).get("samtools") or "samtools"
    },
    "Params": {
        "bwameth": config.get("Params", {}).get("bwameth", {})
    },
    "genome": {
        "fasta": genome_ref.get("fasta")
    }
}
module bwameth:
    snakefile: "../modules/bwameth/bwameth.smk"
    config: bwameth_config
logger.debug(f"bwameth_config: {bwameth_config}")
use rule bwameth_index from bwameth as Bisulfite_bwameth_index
use rule bwameth_align from bwameth as Bisulfite_bwameth_align

bwameth_dedup_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "bam_dir": bwameth_config["outdir"],
    "bam_suffix": "",
    "outdir": f"{outdir}/common/5_dedup_bam",
    "logdir": f"{logdir}/sample",
    "samples": samples,
    "Procedure": {
        "samtools": config.get("Procedure", {}).get("samtools") or "samtools"
    },
}
module bwameth_dedup:
    snakefile: "../modules/bwameth/bwameth_dedup/bwameth_dedup.smk"
    config: bwameth_dedup_config
logger.debug(f"bwameth_dedup_config: {bwameth_dedup_config}")
use rule bwameth_dedup from bwameth_dedup as Bisulfite_bwameth_dedup

if assay == "WGBS":
    extract_bam_dir = bwameth_dedup_config["outdir"]
    extract_bam_suffix = ".dedup"
    cov_suffix = ".dedup.bismark.cov.gz"
else:
    extract_bam_dir = bwameth_config["outdir"]
    extract_bam_suffix = ""
    cov_suffix = ".bismark.cov.gz"

_extract_cfg_contexts = config.get("Params", {}).get("bwameth_extract", {}).get("contexts")
if _extract_cfg_contexts:
    extract_contexts = _extract_cfg_contexts
elif assay == "WGBS":
    extract_contexts = ["CpG", "CHG", "CHH"]
else:
    extract_contexts = ["CpG"]

bwameth_extract_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "bam_dir": extract_bam_dir,
    "bam_suffix": extract_bam_suffix,
    "outdir": f"{outdir}/results/methylation_call",
    "logdir": f"{logdir}/sample",
    "samples": samples,
    "Procedure": {
        "methyldackel": config.get("Procedure", {}).get("methyldackel") or "MethylDackel"
    },
    "Params": {
        "bwameth_extract": {
            "contexts": extract_contexts,
            "ignore": (config.get("Params", {}).get("bwameth_extract", {}) or {}).get("ignore"),
            "extra_args": (config.get("Params", {}).get("bwameth_extract", {}) or {}).get("extra_args"),
        }
    },
    "genome": {
        "fasta": genome_ref.get("fasta")
    }
}
module bwameth_extract:
    snakefile: "../modules/bwameth/bwameth_extract/bwameth_extract.smk"
    config: bwameth_extract_config
logger.debug(f"bwameth_extract_config: {bwameth_extract_config}")
use rule bwameth_extract from bwameth_extract as Bisulfite_bwameth_extract

methyl_qc_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/QC/methyl_qc",
    "logdir": f"{logdir}/group",
    "cov_dir": bwameth_extract_config["outdir"],
    "cov_suffix": cov_suffix,
    "chh_suffix": "",
    "samples": samples,
    "Procedure": {
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "Params": {
        "methyl_qc": config.get("Params", {}).get("methyl_qc", {})
    },
}
module methyl_qc:
    snakefile: "../modules/methyl_qc/methyl_qc.smk"
    config: methyl_qc_config
logger.debug(f"methyl_qc_config: {methyl_qc_config}")
use rule methyl_qc from methyl_qc as Bisulfite_methyl_qc

dmr_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/results/dmr",
    "logdir": f"{logdir}/group",
    "cov_dir": bwameth_extract_config["outdir"],
    "cov_suffix": cov_suffix,
    "samples": samples,
    "comparisons": comparisons,
    "Params": {
        "dmr": config.get("Params", {}).get("dmr", {})
    },
}
module dmr:
    snakefile: "../modules/dmr/dmr.smk"
    config: dmr_config
logger.debug(f"dmr_config: {dmr_config}")
use rule dmr from dmr as Bisulfite_dmr

sexcheck_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/QC/sexcheck",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "samples": samples,
    "sample_bams": {
        s: f"{bwameth_config['outdir']}/{s}/{s}.bam"
        for s in samples
    },
    "sample_bais": {
        s: f"{bwameth_config['outdir']}/{s}/{s}.bam.bai"
        for s in samples
    },
    "Procedure": {
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "genome": {
        "sex_chroms": (config.get("genome", {}) or {}).get("references", {})
            .get(config.get("genome", {}).get("default"), {})
            .get("sex_chroms")
    },
    "Params": {
        "sexcheck": config.get("Params", {}).get("sexcheck", {})
    },
}
module sexcheck:
    snakefile: "../modules/sexcheck/sexcheck.smk"
    config: sexcheck_config
logger.info(f"sexcheck_config: {sexcheck_config}")
use rule sexcheck_idxstats from sexcheck as Bisulfite_sexcheck_idxstats
use rule sexcheck from sexcheck as Bisulfite_sexcheck

qc_summary_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/QC/qc_summary",
    "logdir": f"{logdir}/group",
    "samples": samples,
    "qc_dirs": {
        "fastqc_raw": fastqc_raw_config["outdir"],
        "fastqc_trimmed": fastqc_trimmed_config["outdir"],
        "cutadapt": trim_galore_config["outdir"],
        "bwameth_align": bwameth_config["outdir"],
        "methylation_call": bwameth_extract_config["outdir"],
        "methyl_qc": methyl_qc_config["outdir"],
        "sexcheck": sexcheck_config["outdir"],
    },
    "qc_anchors": {
        "bwameth_align": "{sample}/{sample}_alignment_report.txt",
        "methyl_qc": "methyl_qc.tsv",
        "sexcheck": "sexcheck.tsv",
    },
}
module qc_summary:
    snakefile: "../modules/qc_summary/qc_summary.smk"
    config: qc_summary_config
logger.info(f"qc_summary_config: {qc_summary_config}")
use rule qc_summary from qc_summary as Bisulfite_qc_summary

Bisulfite_report_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": outdir,
    "logdir": f"{logdir}/sample",
    "samples": samples,
    "outfiles": outfiles,
    "methyl_qc_dir": f"{outdir}/QC/methyl_qc",
    "sexcheck_dir": f"{outdir}/QC/sexcheck",
    "qc_summary_dir": f"{outdir}/QC/qc_summary",
    "dmr_dir": f"{outdir}/results/dmr",
    "methylation_call_dir": f"{outdir}/results/methylation_call",
    "log_sample_dir": f"{logdir}/sample",
    "Params": {
        "report": config.get("Params", {}).get("report", {}),
    }
}
module Bisulfite_report:
    snakefile: "../modules/Bisulfite_report/Bisulfite_report.smk"
    config: Bisulfite_report_config
logger.debug(f"report_config: {Bisulfite_report_config}")
use rule generate_report from Bisulfite_report as Bisulfite_generate_report
