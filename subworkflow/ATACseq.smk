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

genome = config.get("genome", {}).get("default")
genome_ref = config.get("genome", {}).get("references", {}).get(genome, {})
logger.debug(f"ATACseq genome: {genome}, ref keys: {list(genome_ref.keys())}")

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
use rule fastqc from fastqc_raw as ATACseq_fastqc_raw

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
use rule trimming_Paired from trim_galore as ATACseq_trimming_Paired
use rule trimming_Single from trim_galore as ATACseq_trimming_Single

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
use rule fastqc from fastqc_trimmed as ATACseq_fastqc_trimmed

bowtie2_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": trim_galore_config["outdir"],
    "outdir": f"{outdir}/common/3_raw_bam",
    "logdir": f"{logdir}/sample",
    "Procedure": {
        "bowtie2-build": config.get("Procedure", {}).get("bowtie2-build"),
        "bowtie2": config.get("Procedure", {}).get("bowtie2")
    },
    "Params": {
        "bowtie2": config.get("Params", {}).get("bowtie2", {})
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "index_prefix": genome_ref.get("bowtie2_index_prefix")
    }
}
module bowtie2:
    snakefile: "../modules/bowtie2/bowtie2.smk"
    config: bowtie2_config
logger.debug(f"bowtie2_config: {bowtie2_config}")
use rule bowtie2_index from bowtie2 as ATACseq_bowtie2_index
use rule bowtie2_align_paired from bowtie2 as ATACseq_bowtie2_align_paired
use rule bowtie2_align_single from bowtie2 as ATACseq_bowtie2_align_single

gatk_prepare_config = {
    "tmp_dir": config.get("tmp_dir") or "/tmp",
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": bowtie2_config["outdir"],
    "outdir": f"{outdir}/common/4_markdup_bam",
    "logdir": f"{logdir}/sample",
    "input_bam_substring": "",
    "Procedure": {
        "gatk": config.get("Procedure", {}).get("gatk") or "gatk",
        "samtools": config.get("Procedure", {}).get("samtools") or "samtools"
    },
    "Params": {
        "gatk": config.get("Params", {}).get("gatk", {}),
        "gatk_prepare": {
            "keep_intermediates": config.get("Params", {}).get("gatk_prepare", {}).get("keep_intermediates", True)
        }
    },
    "genome": {
        "fasta": genome_ref.get("fasta")
    }
}
module gatk_prepare:
    snakefile: "../modules/gatk/gatk_prepare.smk"
    config: gatk_prepare_config
logger.debug(f"gatk_prepare_config: {gatk_prepare_config}")
use rule addReadsGroup from gatk_prepare as ATACseq_addReadsGroup
use rule MarkDuplicates from gatk_prepare as ATACseq_MarkDuplicates

bam_filter_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/common/5_filtered_bam",
    "logdir": f"{logdir}/sample",
    "samples": samples,
    "bam_suffix": ".sorted_markdup",
    "Procedure": {
        "samtools": config.get("Procedure", {}).get("samtools") or "samtools"
    },
    "Params": {
        "bam_filter": config.get("Params", {}).get("bam_filter", {})
    },
}
module bam_filter:
    snakefile: "../modules/bam_filter/bam_filter.smk"
    config: bam_filter_config
logger.debug(f"bam_filter_config: {bam_filter_config}")
use rule bam_filter from bam_filter as ATACseq_bam_filter
use rule bam_filter_result from bam_filter as ATACseq_bam_filter_result

igv_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": bowtie2_config["outdir"],
    "outdir": f"{outdir}/results/tracks",
    "logdir": f"{logdir}/sample",
    "Procedure": {
        "samtools": config.get("Procedure", {}).get("samtools") or "samtools",
        "bamCoverage": config.get("Procedure", {}).get("bamCoverage") or "bamCoverage"
    },
    "Params": {
        "bamCoverage": config.get("Params", {}).get("bamCoverage", {})
    }
}
module igv:
    snakefile: "../modules/igv/igv.smk"
    config: igv_config
logger.debug(f"igv_config: {igv_config}")
use rule samtools_dedup from igv as ATACseq_samtools_dedup
use rule wig from igv as ATACseq_wig

track_config = {
        "resources": config.get("resources", {}),
        "indir": igv_config["outdir"],
        "outdir":  igv_config["outdir"],
        "logdir": f"{logdir}/group",
        "samples": single_samples + paired_samples,
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "igv": config.get('Params', {}).get('igv', {}),
    }

module track:
    snakefile: "../modules/track/track.smk"
    config: track_config
logger.debug(f"track_config: {track_config}")
use rule * from track as ATACseq_*

macs3_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": bam_filter_config["outdir"],
    "outdir": f"{outdir}/results/peaks",
    "logdir": f"{logdir}/sample",
    "ip_samples": samples,
    "input_samples": [],
    "sample_ip_input_map": {},
    "bam_substring": "filtered.bam",
    "Procedure": {
        "macs3": config.get("Procedure", {}).get("macs3")
    },
    "Params": {
        "macs3": config.get("Params", {}).get("macs3", {})
    },
    "genome": {
        "fasta": genome_ref.get("fasta")
    }
}
module macs3:
    snakefile: "../modules/macs3/macs3.smk"
    config: macs3_config
logger.debug(f"macs3_config: {macs3_config}")
use rule macs3_callpeak from macs3 as ATACseq_macs3_callpeak
use rule macs3_cutoff_plot from macs3 as ATACseq_macs3_cutoff_plot

frip_score_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": bam_filter_config["outdir"],
    "outdir": f"{outdir}/QC/3_frip_score",
    "logdir": f"{logdir}/sample",
    "peaks_indir": macs3_config["outdir"],
    "samples": samples,
    "Procedure": {
        "samtools": config.get("Procedure", {}).get("samtools") or "samtools",
        "bedtools": config.get("Procedure", {}).get("bedtools") or "bedtools"
    },
    "Params": {
        "frip_score": config.get("Params", {}).get("frip_score", {})
    },
}
module frip_score:
    snakefile: "../modules/frip_score/frip_score.smk"
    config: frip_score_config
logger.debug(f"frip_score_config: {frip_score_config}")
use rule frip_score from frip_score as ATACseq_frip_score

fragment_size_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": bam_filter_config["outdir"],
    "outdir": f"{outdir}/QC/fragment_size",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "samples": samples,
    "bam_suffix": ".filtered",
    "Procedure": {
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "Params": {
        "fragment_size": config.get("Params", {}).get("fragment_size", {})
    },
}
module fragment_size:
    snakefile: "../modules/fragment_size/fragment_size.smk"
    config: fragment_size_config
logger.debug(f"fragment_size_config: {fragment_size_config}")
use rule samtools_stats from fragment_size as ATACseq_samtools_stats
use rule getFragmentSize from fragment_size as ATACseq_getFragmentSize
use rule plotFragmentSize from fragment_size as ATACseq_plotFragmentSize

tssenrich_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": bam_filter_config["outdir"],
    "outdir": f"{outdir}/QC/tssenrich",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "samples": samples,
    "genome": {
        "tss_bed": genome_ref.get("tss_bed")
    },
    "Params": {
        "tssenrich": config.get("Params", {}).get("tssenrich", {})
    },
}
module tssenrich:
    snakefile: "../modules/tssenrich/tssenrich.smk"
    config: tssenrich_config
logger.debug(f"tssenrich_config: {tssenrich_config}")
use rule tss_matrix from tssenrich as ATACseq_tss_matrix
use rule tss_score from tssenrich as ATACseq_tss_score

deeptools_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": macs3_config["outdir"],
    "outdir": f"{outdir}/results/heatmap",
    "logdir": f"{logdir}/sample",
    "bigwig_dir": igv_config["outdir"],
    "samples": samples,
    "sample_ip_input_map": {},
    "Procedure": {
        "computeMatrix": config.get("Procedure", {}).get("computeMatrix") or "computeMatrix",
        "plotHeatmap": config.get("Procedure", {}).get("plotHeatmap") or "plotHeatmap",
    },
    "Params": {
        "computeMatrix": config.get("Params", {}).get("computeMatrix", {}),
        "plotHeatmap": config.get("Params", {}).get("plotHeatmap", {}),
    },
    "genome": {
        "gtf": genome_ref.get("gtf"),
        "te_gtf": genome_ref.get("te_gtf"),
        "tss_bed": genome_ref.get("tss_bed"),
    },
}
module deeptools:
    snakefile: "../modules/deeptools/heatmap.smk"
    config: deeptools_config
logger.debug(f"deeptools_config: {deeptools_config}")
use rule heatmap from deeptools as ATACseq_heatmap
use rule heatmap_gene from deeptools as ATACseq_heatmap_gene

homer_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": macs3_config["outdir"],
    "outdir": f"{outdir}/results/annotation",
    "logdir": f"{logdir}/sample",
    "samples": samples,
    "Procedure": {
        "annotatePeaks": config.get("Procedure", {}).get("annotatePeaks") or "annotatePeaks.pl"
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "gtf": genome_ref.get("gtf")
    }
}
module homer:
    snakefile: "../modules/homer/homer.smk"
    config: homer_config
logger.debug(f"homer_config: {homer_config}")
use rule homer_annotatepeaks from homer as ATACseq_homer_annotatepeaks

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
        s: f"{bam_filter_config['outdir']}/{s}/{s}.filtered.bam"
        for s in samples
    },
    "sample_bais": {
        s: f"{bam_filter_config['outdir']}/{s}/{s}.filtered.bam.bai"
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
use rule sexcheck_idxstats from sexcheck as ATACseq_sexcheck_idxstats
use rule sexcheck from sexcheck as ATACseq_sexcheck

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
        "markdup": gatk_prepare_config["outdir"],
        "bam_filter": bam_filter_config["outdir"],
        "frip_score": frip_score_config["outdir"],
        "tssenrich": tssenrich_config["outdir"],
        "fragment_size": fragment_size_config["outdir"],
        "sexcheck": sexcheck_config["outdir"],
    },
    "qc_anchors": {
        "markdup": "{sample}/{sample}.Markdup-metrics.txt",
        "bam_filter": "{sample}/{sample}.filtered.bam",
        "sexcheck": "sexcheck.tsv",
    },
}
module qc_summary:
    snakefile: "../modules/qc_summary/qc_summary.smk"
    config: qc_summary_config
logger.info(f"qc_summary_config: {qc_summary_config}")
use rule qc_summary from qc_summary as ATACseq_qc_summary

ATACseq_report_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": outdir,
    "logdir": f"{logdir}/sample",
    "samples": samples,
    "outfiles": outfiles,
    "peaks_dir": f"{outdir}/results/peaks",
    "annotation_dir": f"{outdir}/results/annotation",
    "qc_dir": f"{outdir}/QC/3_frip_score",
    "tssenrich_dir": f"{outdir}/QC/tssenrich",
    "fragment_dir": f"{outdir}/QC/fragment_size",
    "sexcheck_dir": f"{outdir}/QC/sexcheck",
    "qc_summary_dir": f"{outdir}/QC/qc_summary",
    "log_sample_dir": f"{logdir}/sample",
    "Params": {
        "report": config.get("Params", {}).get("report", {}),
    }
}
module ATACseq_report:
    snakefile: "../modules/ATACseq_report/ATACseq_report.smk"
    config: ATACseq_report_config
logger.debug(f"report_config: {ATACseq_report_config}")
use rule generate_report from ATACseq_report as ATACseq_generate_report
