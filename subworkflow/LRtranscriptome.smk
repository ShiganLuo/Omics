shell.prefix("set -x; set -e;")
from snakemake.logging import logger

ROOT_DIR = config.get("ROOT_DIR") or "."
indir = config.get("Params", {}).get("workflow", {}).get("indir") or "data/fastq"
outdir = config.get("Params", {}).get("workflow", {}).get("outdir") or "output"
logdir = config.get("Params", {}).get("workflow", {}).get("logdir") or "logs"
outfiles = config.get("outfiles", [])
samples = config.get("sample_params", {}).get("samples", [])
skip_quant = config.get("Params", {}).get("skip_quant", False)

genome = config.get("genome", {}).get("default")
genome_ref = config.get("genome", {}).get("references", {}).get(genome, {})

rule all:
    input:
        outfiles

minimap2_config = {
    "resources": config.get("resources", {}),
    "indir": indir,
    "outdir": f"{outdir}/alignment",
    "logdir": logdir,
    "samples": samples,
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "Procedure": {
        "minimap2": config.get("Procedure", {}).get("minimap2"),
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "Params": {
        "minimap2": config.get("Params", {}).get("minimap2", {})
    },
    "genome": {
        "fasta": genome_ref.get("fasta")
    }
}
module minimap2:
    snakefile: "../modules/minimap2/minimap2.smk"
    config: minimap2_config
logger.info(f"minimap2_config: {minimap2_config}")
use rule minimap2_align from minimap2 as LRtranscriptome_minimap2_align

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
        s: f"{minimap2_config['outdir']}/{s}/{s}.sorted.bam"
        for s in samples
    },
    "sample_bais": {
        s: f"{minimap2_config['outdir']}/{s}/{s}.sorted.bam.bai"
        for s in samples
    },
    "Procedure": {
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "genome": {
        "sex_chroms": (config.get("genome", {}) or {}).get("references", {})
            .get(config.get("genome", {}).get("default"), {})
            .get("sex_chroms"),
        "gtf": genome_ref.get("gtf")
    },
    "Params": {
        "sexcheck": config.get("Params", {}).get("sexcheck", {})
    },
}
module sexcheck:
    snakefile: "../modules/sexcheck/sexcheck.smk"
    config: sexcheck_config
logger.info(f"sexcheck_config: {sexcheck_config}")
use rule sexcheck_idxstats from sexcheck as LRtranscriptome_sexcheck_idxstats
use rule sexcheck from sexcheck as LRtranscriptome_sexcheck

qc_summary_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/QC/qc_summary",
    "logdir": f"{logdir}/group",
    "samples": samples,
    "qc_dirs": {
        "sexcheck": sexcheck_config["outdir"],
    },
    "qc_anchors": {
        "sexcheck": "sexcheck.tsv",
    },
}
module qc_summary:
    snakefile: "../modules/qc_summary/qc_summary.smk"
    config: qc_summary_config
logger.info(f"qc_summary_config: {qc_summary_config}")
use rule qc_summary from qc_summary as LRtranscriptome_qc_summary

longread_config = {
    "resources": config.get("resources", {}),
    "indir": minimap2_config["outdir"],
    "upstream_indir": minimap2_config["outdir"],
    "outdir": f"{outdir}/stringtie",
    "logdir": logdir,
    "samples": samples,
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "merged_gtf": f"{outdir}/stringtie/stringtie_merged.gtf",
    "Procedure": {
        "stringtie": config.get("Procedure", {}).get("stringtie") or "stringtie"
    },
    "genome": {
        "gtf": genome_ref.get("gtf")
    }
}
module longread:
    snakefile: "../modules/StringTie/longread/longread.smk"
    config: longread_config
logger.info(f"longread_config: {longread_config}")
use rule stringtie_lr_assemble from longread as LRtranscriptome_stringtie_lr_assemble
use rule stringtie_lr_merge from longread as LRtranscriptome_stringtie_lr_merge
use rule stringtie_lr_result from longread as LRtranscriptome_stringtie_lr_result

if not skip_quant:
    longread_quant_config = {
        "resources": config.get("resources", {}),
        "indir": minimap2_config["outdir"],
        "upstream_indir": minimap2_config["outdir"],
        "outdir": f"{outdir}/quantification",
        "logdir": logdir,
        "samples": samples,
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "merged_gtf": f"{outdir}/stringtie/stringtie_merged.gtf",
        "Procedure": {
            "stringtie": config.get("Procedure", {}).get("stringtie") or "stringtie"
        },
        "genome": {
            "gtf": genome_ref.get("gtf")
        }
    }
    module longread_quant:
        snakefile: "../modules/StringTie/longread/longread.smk"
        config: longread_quant_config
    logger.info(f"longread_quant_config: {longread_quant_config}")
    use rule stringtie_lr_quant from longread_quant as LRtranscriptome_stringtie_quant
    use rule stringtie_lr_result from longread_quant as LRtranscriptome_quant_result

enable_isoquant = config.get("Params", {}).get("isoquant", {}).get("enabled", True)
if enable_isoquant:
    isoquant_config = {
        "resources": config.get("resources", {}),
        "indir": minimap2_config["outdir"],
        "upstream_indir": minimap2_config["outdir"],
        "outdir": f"{outdir}/isoquant",
        "logdir": logdir,
        "samples": samples,
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "Procedure": {
            "isoquant": config.get("Procedure", {}).get("isoquant") or "isoquant"
        },
        "Params": {
            "isoquant": config.get("Params", {}).get("isoquant", {})
        },
        "genome": {
            "fasta": genome_ref.get("fasta"),
            "gtf": genome_ref.get("gtf")
        },
    }
    module isoquant:
        snakefile: "../modules/isoquant/isoquant.smk"
        config: isoquant_config
    logger.info(f"isoquant_config: {isoquant_config}")
    use rule isoquant_run from isoquant as LRtranscriptome_isoquant_run
    use rule isoquant_result from isoquant as LRtranscriptome_isoquant_result

enable_sqanti3 = config.get("Params", {}).get("sqanti3", {}).get("enabled", True)
if enable_sqanti3:
    iso_prefix = config.get("Params", {}).get("isoquant", {}).get("prefix") or "isoquant"
    sq3_params = dict(config.get("Params", {}).get("sqanti3", {}) or {})
    sq3_transcripts = sq3_params.get("transcripts_gtf") or \
        f"{outdir}/isoquant/{iso_prefix}/{iso_prefix}.transcript_models.gtf"
    sqanti3_config = {
        "resources": config.get("resources", {}),
        "outdir": f"{outdir}/sqanti3",
        "logdir": logdir,
        "transcripts_gtf": sq3_transcripts,
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "Procedure": {
            "sqanti3": config.get("Procedure", {}).get("sqanti3") or "sqanti3_qc.py"
        },
        "Params": {"sqanti3": sq3_params},
        "genome": {
            "fasta": genome_ref.get("fasta"),
            "gtf": genome_ref.get("gtf")
        },
    }
    module sqanti3:
        snakefile: "../modules/sqanti3/sqanti3.smk"
        config: sqanti3_config
    logger.info(f"sqanti3_config: {sqanti3_config}")
    use rule sqanti3_qc from sqanti3 as LRtranscriptome_sqanti3_qc
    use rule sqanti3_result from sqanti3 as LRtranscriptome_sqanti3_result
