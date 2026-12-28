shell.prefix("set -x; set -e;")
include: "../modules/common/common.smk"
comparisons_view = design_comparisons(
    config.get("sample_params", {}).get("design") or {},
    config.get("sample_params", {}).get("organism_samples") or {})
comparisons_flat = {n: c for _oc in comparisons_view.values() for n, c in _oc.items()}
from snakemake.logging import logger
indir = config.get("Params", {}).get("workflow", {}).get("indir") or "data/fastq"
outdir = config.get("Params", {}).get("workflow", {}).get("outdir") or "output"
logdir = config.get("Params", {}).get("workflow", {}).get("logdir") or "logs"
outfiles = config.get("outfiles", [])
paired_samples = config.get("sample_params", {}).get("paired_samples", [])
single_samples = config.get("sample_params", {}).get("single_samples", [])
trimmer = config.get('Params', {}).get('workflow', {}).get('trimmer') or "trim_galore"
default_genome = config.get("genome", {}).get("default")
genome_ref = config.get("genome", {}).get("references", {}).get(default_genome, {}) if default_genome else {}
ROOT_DIR = config.get("ROOT_DIR") or "."
rule all:
    input:
        outfiles

fastqc_raw_config = {
        "resources": config.get("resources", {}),
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "indir": indir,
        "outdir":  f"{outdir}/quality/fastqc/raw",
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
logger.info(f"fastqc_raw_config: {fastqc_raw_config}")
use rule fastqc from fastqc_raw as Mutation_fastqc_raw

trimmed_dir = f"{outdir}/common/2_trimmed_fastq"
if trimmer == "cutadapt":
    cutadapt_config = {
        "resources": config.get("resources", {}),
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "indir": indir,
        "outdir": trimmed_dir,
        "logdir": f"{logdir}/sample",
        "Procedure": {
            "cutadapt": config.get('Procedure',{}).get('cutadapt')
        },
        "Params": {
            "cutadapt": config.get('Params',{}).get("cutadapt", {}),
        },
    }
    module cutadapt:
        snakefile: "../modules/cutadapt/cutadapt.smk"
        config: cutadapt_config
    logger.info(f"Cutadapt parameters: {cutadapt_config}")
    use rule trimming_Paired from cutadapt as Mutation_cutadapt_Paired
    use rule trimming_Single from cutadapt as Mutation_cutadapt_Single
elif trimmer == "trimmomatic":
    trimmomatic_config = {
        "resources": config.get("resources", {}),
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "indir": indir,
        "outdir": trimmed_dir,
        "logdir": f"{logdir}/sample",
        "Procedure": {
            "trimmomatic": config.get('Procedure',{}).get('trimmomatic')
        },
        "Params": {
            "trimmomatic": config.get('Params',{}).get("trimmomatic", {}),
        },
    }
    module trimmomatic:
        snakefile: "../modules/trimmomatic/trimmomatic.smk"
        config: trimmomatic_config
    logger.info(f"Trimmomatic parameters: {trimmomatic_config}")
    use rule trimmomatic_Paired from trimmomatic as Mutation_trimmomatic_Paired
    use rule trimmomatic_Single from trimmomatic as Mutation_trimmomatic_Single
else:
    logger.info("use default trimmer: trim_galore")
    trim_galore_config = {
        "resources": config.get("resources", {}),
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "indir": indir,
        "outdir": trimmed_dir,
        "logdir": f"{logdir}/sample",
        "Procedure": {
            "trim_galore": config.get('Procedure',{}).get('trim_galore')
        },
        "Params": {
            "trim_galore": config.get('Params',{}).get("trim_galore", {}),
        },
    }
    module trim_galore:
        snakefile: "../modules/trim-galore/trim-galore.smk"
        config: trim_galore_config
    logger.info(f"Trim_galore parameters: {trim_galore_config}")
    use rule trimming_Paired from trim_galore as Mutation_trim_galore_Paired
    use rule trimming_Single from trim_galore as Mutation_trim_galore_Single

fastqc_trimmed_config = {
        "resources": config.get("resources", {}),
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "indir": trimmed_dir,
        "outdir":  f"{outdir}/quality/fastqc/trimmed",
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
logger.info(f"fastqc_trimmed_config: {fastqc_trimmed_config}")
use rule fastqc from fastqc_trimmed as Mutation_fastqc_trimmed

bwa_mem2_confg = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": trimmed_dir,
    "outdir":  f"{outdir}/common/3_sorted_bam",
    "logdir": f"{logdir}/sample",
    "paired_samples": paired_samples,
    "single_samples": single_samples,
    "Procedure": {
        "bwaMem2": config.get("Procedure",{}).get("bwaMem2"),
        "samtools": config.get("Procedure",{}).get("samtools")
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "index_prefix": genome_ref.get("bwaMem2_index_prefix")
    },
    "Params": {
        "bwa-mem2": {
            "keep_intermediates": config.get("Params", {}).get("bwa-mem2", {}).get("keep_intermediates", True)
        }
    }
}

module bwa_mem2:
    snakefile: "../modules/bwa-mem2/bwa-mem2.smk"
    config: bwa_mem2_confg
logger.info(f"BWA-MEM2 parameters: {bwa_mem2_confg}")
use rule bwaMem2_index from bwa_mem2 as Mutation_bwaMem2_index
use rule bwaMem2_alignment from bwa_mem2 as Mutation_bwaMem2_alignment

samtools_config = {
    "tmp_dir": config.get("tmp_dir") or "/tmp",
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": bwa_mem2_confg["outdir"],
    "outdir": bwa_mem2_confg["outdir"],
    "logdir": f"{logdir}/sample",
    "Procedure": {
        "samtools": config.get("Procedure",{}).get("samtools")
    },
    "Params": {
        "samtools": {
            "onlykeep_properpair": config.get("Params",{}).get("samtools",{}).get("onlykeep_properpair")
        }
    }
}

module samtools:
    snakefile: "../modules/samtools/samtools.smk"
    config: samtools_config
logger.info(f"samtools parameters: {samtools_config}")
use rule bam_flagstat from samtools as Mutation_bam_flagstat

_targets_bed = genome_ref.get("targets") or None
gatk_prepare_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "tmp_dir": config.get("tmp_dir") or "/tmp",
    "env": config.get("env", {}),
    "indir": bwa_mem2_confg["outdir"],
    "outdir": f"{outdir}/common/4_markdup_bam",
    "logdir": f"{logdir}/sample",
    "Procedure": {
        "gatk": config.get("Procedure", {}).get("gatk"),
        "samtools": config.get("Procedure", {}).get("samtools"),
    },
    "Params": {
        "gatk": {
            "addReadsGroup": {
                "RGLB": config.get("addReadsGroup", {}).get("RGLB"),
                "RGPL": config.get("addReadsGroup", {}).get("RGPL"),
                "RGPU": config.get("addReadsGroup", {}).get("RGPU")
            }
        },
        "gatk_prepare": {
            "keep_intermediates": config.get("Params", {}).get("gatk_prepare", {}).get("keep_intermediates", True)
        }
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "fai_index": genome_ref.get("fai_index"),
        "dict_index": genome_ref.get("dict_index"),
        "targets": _targets_bed,
    },
    "resources": config.get("resources", {}),
}
module gatk_prepare:
    snakefile: "../modules/gatk/gatk_prepare.smk"
    config: gatk_prepare_config
logger.info(f"gatk_prepare parameters: {gatk_prepare_config}")
use rule gatk_index from gatk_prepare as Mutation_gatk_index
use rule addReadsGroup from gatk_prepare as Mutation_addReadsGroup
use rule MarkDuplicates from gatk_prepare as Mutation_MarkDuplicates
use rule collectHsMetrics from gatk_prepare as Mutation_collectHsMetrics

targets_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/common/5_targets_bed",
    "logdir": f"{logdir}/group",
    "bam_suffix": ".sorted_markdup",
    "samples": paired_samples + single_samples,
    "Params": {
        "derive": config.get("Params", {}).get("derive_targets", {})
    },
}
module targets:
    snakefile: "../modules/targets/targets.smk"
    config: targets_config
logger.info(f"targets parameters: {targets_config}")
use rule derive_targets from targets as Mutation_derive_targets

gatk_somatic_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "tmp_dir": config.get("tmp_dir") or "/tmp",
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/variation/somatic_snv_indel",
    "logdir": f"{logdir}/group",
    "Procedure": {
        "gatk": config.get("Procedure", {}).get("gatk"),
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "targets": _targets_bed,
        "germline_resource": genome_ref.get("germline_resource"),
        "strain_resource": genome_ref.get("strain_resource")
    },
    "pair_strains": config.get("sample_params", {}).get("pair_strains", {}),
    "design_pairs": config.get("sample_params", {}).get("paired_design", []),
    "Params": {
        "gatk": {
            "Mutect2": {
                "panel_of_normals": config.get("Params", {}).get("gatk", {}).get("Mutect2", {}).get("panel_of_normals")
            }
        },
        "gatk_somatic": {
            "keep_intermediates": config.get("Params", {}).get("gatk_somatic", {}).get("keep_intermediates", True)
        }
    },
}
module gatk_somatic:
    snakefile: "../modules/gatk/gatk_somatic/gatk_somatic.smk"
    config: gatk_somatic_config
logger.info(f"gatk_somatic parameters: {gatk_somatic_config}")
use rule somaticMutect2 from gatk_somatic as Mutation_somaticMutect2
use rule germline_resource_strain from gatk_somatic as Mutation_germline_resource_strain
use rule filterMutectCalls from gatk_somatic as Mutation_filterMutectCalls

msi_pairs = {
    rec["experimental"]: rec["control"]
    for rec in config.get("sample_params", {}).get("paired_design", [])
    if rec.get("experimental") and rec.get("control")
}
msi_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/stability/msi",
    "logdir": f"{logdir}/group",
    "bam_substring": "sorted_markdup",
    "pairs": msi_pairs,
    "Procedure": {
        "msisensorpro": config.get("Procedure", {}).get("msisensorpro"),
    },
    "Params": {
        "msi": config.get("Params", {}).get("msi", {}),
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "fai": genome_ref.get("fai_index"),
    },
}
module msi:
    snakefile: "../modules/msi/msi.smk"
    config: msi_config
logger.debug(f"msi_config: {msi_config}")
use rule msi_scan from msi as Mutation_msi_scan
use rule msi_call from msi as Mutation_msi_call
use rule msi_plot from msi as Mutation_msi_plot
use rule msi_result from msi as Mutation_msi_result

hrd_pairs = {
    rec["experimental"]: rec["control"]
    for rec in config.get("sample_params", {}).get("paired_design", [])
    if rec.get("experimental") and rec.get("control")
}
hrd_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/stability/hrd",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "bam_substring": "sorted_markdup",
    "pairs": hrd_pairs,
    "Procedure": {
        "python3": config.get("Procedure", {}).get("python3"),
        "Rscript": config.get("Procedure", {}).get("Rscript"),
        "sequenza-utils": config.get("Procedure", {}).get("sequenza-utils"),
    },
    "Params": {
        "hrd": config.get("Params", {}).get("hrd", {}),
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "fai": genome_ref.get("fai_index"),
    },
}
module hrd:
    snakefile: "../modules/hrd/hrd.smk"
    config: hrd_config
logger.debug(f"hrd_config: {hrd_config}")
use rule hrd_gc from hrd as Mutation_hrd_gc
use rule hrd_score from hrd as Mutation_hrd_score
use rule hrd_summary from hrd as Mutation_hrd_summary
use rule hrd_result from hrd as Mutation_hrd_result

gatk_germline_config = {
    "tmp_dir": config.get("tmp_dir") or "/tmp",
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/variation/germline_snv_indel",
    "logdir": f"{logdir}/sample",
    "Procedure": {
        "gatk": config.get("Procedure", {}).get("gatk"),
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "fai_index": genome_ref.get("fai_index"),
        "dict_index": genome_ref.get("dict_index"),
        "targets": _targets_bed
    },
    "Params": {
        "gatk_germline": {
            "keep_intermediates": config.get("Params", {}).get("gatk_germline", {}).get("keep_intermediates", True)
        }
    }
}
module gatk_germline:
    snakefile: "../modules/gatk/gatk_germline/gatk_germline.smk"
    config: gatk_germline_config
logger.info(f"gatk_germline parameters: {gatk_germline_config}")
use rule * from  gatk_germline as Mutation_*

somatic_spectrum_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_somatic_config["outdir"],
    "outdir": f"{outdir}/stability/spectrum",
    "logdir": f"{logdir}/group",
    "sample_somatic_vcf_dict": config.get("Params", {}).get("somatic_spectrum", {}).get("sample_somatic_vcf_dict", {}),
    "sample_group_dict": config.get("Params", {}).get("somatic_spectrum", {}).get("sample_group_dict", {}),
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "signature_matrix": genome_ref.get("signature_matrix"),
    },
    "signature": config.get("Params", {}).get("somatic_spectrum", {}).get("signature", {}),
    "plot": config.get("Params", {}).get("somatic_spectrum", {}).get("plot", {}),
    "min_vaf": config.get("Params", {}).get("somatic_spectrum", {}).get("min_vaf", 0.05),
    "contig_scope": config.get("Params", {}).get("somatic_spectrum", {}).get("contig_scope", "autosome"),
}
module somatic_spectrum:
    snakefile: "../modules/spectrum/spectrum.smk"
    config: somatic_spectrum_config
logger.info(f"somatic_spectrum parameters: {somatic_spectrum_config}")
use rule somatic_spectrum from somatic_spectrum as Mutation_somatic_spectrum
use rule somatic_signature_refit from somatic_spectrum as Mutation_somatic_signature_refit
use rule somatic_signature_nmf from somatic_spectrum as Mutation_somatic_signature_nmf
use rule spectrum_result from somatic_spectrum as Mutation_spectrum_result

fragment_size_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "bam_suffix": ".sorted_markdup",
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/results/fragment_size",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "samples": paired_samples + single_samples,
    "Procedure": {
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "Params": {
        "fragment_size": config.get("Params", {}).get("fragment_size", {}),
    }
}
module fragment_size:
    snakefile: "../modules/fragment_size/fragment_size.smk"
    config: fragment_size_config
logger.info(f"fragment_size_config: {fragment_size_config}")
use rule samtools_stats from fragment_size as Mutation_samtools_stats
use rule getFragmentSize from fragment_size as Mutation_getFragmentSize
use rule plotFragmentSize from fragment_size as Mutation_plotFragmentSize

manta_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "bam_suffix": ".sorted_markdup",
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/variation/germline_sv",
    "logdir": f"{logdir}/sample",
    "samples": paired_samples + single_samples,
    "Procedure": {
        "manta": config.get("Procedure", {}).get("manta"),
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "Params": {
        "manta": config.get("Params", {}).get("manta", {})
    },
    "genome": {
        "fasta": genome_ref.get("fasta")
    }
}
module manta:
    snakefile: "../modules/manta/manta.smk"
    config: manta_config
logger.info(f"manta_config: {manta_config}")
use rule manta_config_germline from manta as Mutation_manta_config_germline
use rule manta_run_germline from manta as Mutation_manta_run_germline

manta_somatic_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "bam_suffix": ".sorted_markdup",
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/variation/somatic_sv",
    "logdir": f"{logdir}/group",
    "samples": paired_samples + single_samples,
    "Procedure": {
        "manta": config.get("Procedure", {}).get("manta"),
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "Params": {
        "manta": config.get("Params", {}).get("manta", {})
    },
    "genome": {
        "fasta": genome_ref.get("fasta")
    }
}
module manta_somatic:
    snakefile: "../modules/manta/manta.smk"
    config: manta_somatic_config
logger.info(f"manta_somatic_config: {manta_somatic_config}")
use rule manta_config_somatic from manta_somatic as Mutation_manta_config_somatic
use rule manta_run_somatic from manta_somatic as Mutation_manta_run_somatic

sv_params = config.get("Params", {}).get("sv", {})
sv_outdir = f"{outdir}/variation/germline_sv_analysis"
sv_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": manta_config["outdir"],
    "outdir": sv_outdir,
    "vep_outdir": f"{outdir}/stability/vep",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "comparisons": comparisons_flat,
    "vcf_dir": manta_config["outdir"],
    "vcf_suffix": ".sv.vcf.gz",
    "vcf_pattern": "{sample_id}/results/variants/candidateSV.vcf.gz",
    "Params": {
        "sv": sv_params
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "gtf": genome_ref.get("gtf"),
        "fai": genome_ref.get("fai_index"),
        "custom_gtf": genome_ref.get("custom_gtf"),
        "custom_fasta": genome_ref.get("custom_fasta"),
        "te_lib": genome_ref.get("te_lib"),
        "repeat_bed": genome_ref.get("repeat_bed"),
        "telocen_bed": genome_ref.get("telocen_bed")
    }
}
module sv:
    snakefile: "../modules/sv/sv.smk"
    config: sv_config
logger.debug(f"Mutation sv_config: {sv_config}")
use rule sv_exp_specific_prepare from sv as Mutation_sv_exp_specific_prepare
use rule sv_exp_specific from sv as Mutation_sv_exp_specific
use rule sv_tra_te from sv as Mutation_sv_tra_te
use rule sv_tra_event_checkpoint from sv as Mutation_sv_tra_event_checkpoint
use rule sv_tra_bp_motif from sv as Mutation_sv_tra_bp_motif
use rule sv_tra_bp_motif_strata from sv as Mutation_sv_tra_bp_motif_strata
use rule sv_tra_bp_motif_homer from sv as Mutation_sv_tra_bp_motif_homer
use rule sv_tra_bp_motif_figures from sv as Mutation_sv_tra_bp_motif_figures

control_samples = config.get("sample_params", {}).get("control_samples", [])
cnvkit_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "bam_suffix": ".sorted_markdup",
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/variation/cnv",
    "logdir": f"{logdir}/group",
    "samples": paired_samples + single_samples,
    "control_samples": control_samples,
    "paired_design": config.get("sample_params", {}).get("paired_design", []),
    "Procedure": {
        "cnvkit": config.get("Procedure", {}).get("cnvkit"),
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "Params": {
        "cnvkit": config.get("Params", {}).get("cnvkit", {})
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "access": genome_ref.get("access"),
        "targets": _targets_bed
    }
}
module cnvkit:
    snakefile: "../modules/cnvkit/cnvkit.smk"
    config: cnvkit_config
logger.info(f"cnvkit_config: {cnvkit_config}")
use rule cnvkit_targets from cnvkit as Mutation_cnvkit_targets
use rule cnvkit_reference from cnvkit as Mutation_cnvkit_reference
use rule cnvkit_batch from cnvkit as Mutation_cnvkit_batch
use rule cnvkit_paired from cnvkit as Mutation_cnvkit_paired

vep_outdir = f"{outdir}/stability/vep"
_vep_user_params = dict(config.get("Params", {}).get("vep", {}))
_vep_unit_vcf_dict = _vep_user_params.pop("unit_vcf_dict", {})
vep_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": vep_outdir,
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "unit_vcf_dict": _vep_unit_vcf_dict,
    "Params": {
        "vep": _vep_user_params
    },
}
module vep:
    snakefile: "../modules/vep/vep.smk"
    config: vep_config
logger.debug(f"Mutation vep_config: {vep_config}")
use rule vep_annotate from vep as Mutation_vep_annotate

burden_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/stability/burden",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "sample_snv_vcf_dict": config.get("Params", {}).get("burden", {}).get("sample_snv_vcf_dict", {}),
    "sample_sv_vcf_dict": config.get("Params", {}).get("burden", {}).get("sample_sv_vcf_dict", {}),
    "sample_cnv_dict": config.get("Params", {}).get("burden", {}).get("sample_cnv_dict", {}),
    "Params": {
        "burden": config.get("Params", {}).get("burden", {})
    },
    "genome": {
        "targets": _targets_bed,
        "gtf": genome_ref.get("gtf"),
        "custom_gtf": genome_ref.get("custom_gtf"),
        "custom_fasta": genome_ref.get("custom_fasta")
    }
}
module burden:
    snakefile: "../modules/burden/burden.smk"
    config: burden_config
logger.info(f"burden_config: {burden_config}")
use rule burden_snv_indel from burden as Mutation_burden_snv_indel
use rule burden_sv from burden as Mutation_burden_sv
use rule burden_cnv from burden as Mutation_burden_cnv
use rule burden_aggregate from burden as Mutation_burden_aggregate

variantmap_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/stability/variantmap",
    "logdir": f"{logdir}/group",
    "sample_vep_vcf_dict": config.get("Params", {}).get("variantmap", {}).get("sample_vep_vcf_dict", {}),
    "sample_group_dict": config.get("Params", {}).get("variantmap", {}).get("sample_group_dict", {}),
    "te_bed": config.get("Params", {}).get("variantmap", {}).get("te_bed"),
    "gmt": config.get("Params", {}).get("variantmap", {}).get("gmt"),
    "gene_sets": config.get("Params", {}).get("variantmap", {}).get("gene_sets", []),
    "min_vaf": config.get("Params", {}).get("variantmap", {}).get("min_vaf", 0.05),
    "contig_scope": config.get("Params", {}).get("variantmap", {}).get("contig_scope", "autosome"),
    "top_n": config.get("Params", {}).get("variantmap", {}).get("top_n", 10),
    "plot": config.get("Params", {}).get("variantmap", {}).get("plot", {}),
    "Procedure": {
        "python3": config.get("Procedure", {}).get("python3") or "python3",
    },
}
module variantmap:
    snakefile: "../modules/variantmap/variantmap.smk"
    config: variantmap_config
use rule * from variantmap as Mutation_variantmap_*
logger.debug(f"variantmap parameters: {variantmap_config}")

proteinconsequence_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/stability/ProteinConsequence",
    "logdir": f"{logdir}/group",
    "program_variant": f"{outdir}/stability/variantmap/variantmap_program_variant.tsv",
    "sample_vep_vcf_dict": config.get("Params", {}).get("ProteinConsequence", {}).get("sample_vep_vcf_dict")
        or config.get("Params", {}).get("variantmap", {}).get("sample_vep_vcf_dict", {}),
    "gtf": config.get("Params", {}).get("ProteinConsequence", {}).get("gtf")
        or genome_ref.get("gtf"),
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "fai_index": genome_ref.get("fai_index"),
    },
    "structures_dir": config.get("Params", {}).get("ProteinConsequence", {}).get("structures_dir") or "",
    "Procedure": {
        "python3": config.get("Procedure", {}).get("python3") or "python3",
    },
    "Params": {
        "ProteinConsequence": config.get("Params", {}).get("ProteinConsequence", {}),
    },
}
module ProteinConsequence:
    snakefile: "../modules/ProteinConsequence/ProteinConsequence.smk"
    config: proteinconsequence_config
use rule * from ProteinConsequence as Mutation_proteinconsequence_*
logger.debug(f"proteinconsequence parameters: {proteinconsequence_config}")

sexcheck_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/QC/sexcheck",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "samples": paired_samples + single_samples,
    "sample_bams": {
        s: f"{gatk_prepare_config['outdir']}/{s}/{s}.sorted_markdup.bam"
        for s in paired_samples + single_samples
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
use rule sexcheck_idxstats from sexcheck as Mutation_sexcheck_idxstats
use rule sexcheck from sexcheck as Mutation_sexcheck

telomere_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/telomere/length",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "samples": paired_samples + single_samples,
    "comparisons": comparisons_flat,
    "bam_substring": "sorted_markdup",
    "genome": {"fasta": genome_ref.get("fasta")},
    "inputs": {
        "telseq": {
            "bam": {s: f"{gatk_prepare_config['outdir']}/{s}/{s}.sorted_markdup.bam"
                    for s in paired_samples + single_samples},
        },
    },
    "Procedure": {},
    "Params": {"telomere": config.get("Params", {}).get("telomere", {})},
}
module telomere:
    snakefile: "../modules/telomere/length/length.smk"
    config: telomere_config
logger.info(f"telomere_config: {telomere_config}")
use rule telomere_ref_annot from telomere as Mutation_telomere_ref_annot
use rule telseq_telomere from telomere as Mutation_telseq_telomere
use rule telseq_combined from telomere as Mutation_telseq_combined

qc_summary_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/QC/qc_summary",
    "logdir": f"{logdir}/group",
    "samples": paired_samples + single_samples,
    "qc_dirs": {
        "fastqc_raw": fastqc_raw_config["outdir"],
        "fastqc_trimmed": fastqc_trimmed_config["outdir"],
        "flagstat": samtools_config["outdir"],
        "bwa_mem2": f"{logdir}/sample",
        "markdup": gatk_prepare_config["outdir"],
        "hs_metrics": gatk_prepare_config["outdir"],
        "msi": msi_config["outdir"],
        "sexcheck": sexcheck_config["outdir"],
    },
    "qc_anchors": {
        "flagstat": "{sample}/{sample}_flagstat.txt",
        "bwa_mem2": "{sample}/bwa_mem2-alignment.txt",
        "markdup": "{sample}/{sample}.Markdup-metrics.txt",
        "msi": "{sample}/{sample}_msi_pro.tsv",
        "sexcheck": "sexcheck.tsv",
    },
    "qc_anchor_samples": {
        "msi": [rec["experimental"] for rec in config.get("sample_params", {}).get("paired_design", []) if rec.get("experimental")],
    },
}
if _targets_bed:
    qc_summary_config["qc_anchors"]["hs_metrics"] = "{sample}/{sample}.hs_metrics.txt"
if trimmer == "cutadapt":
    qc_summary_config["qc_dirs"]["cutadapt"] = trimmed_dir
    if paired_samples:
        qc_summary_config["qc_anchors"]["cutadapt"] = "{sample}/{sample}.cutadapt_report.txt"
        qc_summary_config["qc_anchor_samples"]["cutadapt"] = paired_samples
    if single_samples:
        qc_summary_config["qc_dirs"]["cutadapt_single"] = trimmed_dir
        qc_summary_config["qc_anchors"]["cutadapt_single"] = "{sample}/{sample}.single.cutadapt_report.txt"
        qc_summary_config["qc_anchor_samples"]["cutadapt_single"] = single_samples
elif trimmer == "trimmomatic":
    qc_summary_config["qc_dirs"]["trimmomatic"] = trimmed_dir
    qc_summary_config["qc_anchors"]["trimmomatic"] = "{sample}/trimmomatic_report.txt"
else:
    qc_summary_config["qc_dirs"]["trim_galore"] = trimmed_dir
    if paired_samples:
        qc_summary_config["qc_anchors"]["trim_galore"] = "{sample}/trimming_statistics_1.txt"
        qc_summary_config["qc_anchor_samples"]["trim_galore"] = paired_samples
    if single_samples:
        qc_summary_config["qc_dirs"]["trim_galore_single"] = trimmed_dir
        qc_summary_config["qc_anchors"]["trim_galore_single"] = "{sample}/trimming_statistics.txt"
        qc_summary_config["qc_anchor_samples"]["trim_galore_single"] = single_samples
module qc_summary:
    snakefile: "../modules/qc_summary/qc_summary.smk"
    config: qc_summary_config
logger.info(f"qc_summary_config: {qc_summary_config}")
use rule qc_summary from qc_summary as Mutation_qc_summary

Mutation_report_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": outdir,
    "logdir": f"{logdir}/group",
    "samples": paired_samples + single_samples,
    "paired_design": config.get("sample_params", {}).get("paired_design", []),
    "qc_summary": qc_summary_config["outdir"],
    "somatic_dir": gatk_somatic_config["outdir"],
    "spectrum_dir": somatic_spectrum_config["outdir"],
    "burden_dir": burden_config["outdir"],
    "msi_dir": msi_config["outdir"],
    "fragment_dir": f"{fragment_size_config['outdir']}/fragment",
    "outfiles": outfiles,
    "Params": {
        "report": config.get("Params", {}).get("report", {}),
        "somatic_spectrum": config.get("Params", {}).get("somatic_spectrum", {}),
        "fragment_size": config.get("Params", {}).get("fragment_size", {}),
        "msi": config.get("Params", {}).get("msi", {}),
    }
}
module Mutation_report:
    snakefile: "../modules/Mutation_report/Mutation_report.smk"
    config: Mutation_report_config
logger.info(f"Mutation_report_config: {Mutation_report_config}")
use rule generate_report from Mutation_report as Mutation_generate_report

