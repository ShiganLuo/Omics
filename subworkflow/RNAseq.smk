shell.prefix("set -x; set -e;")
config.setdefault("OUTDIR_ROOT", config.get("Params", {}).get("workflow", {}).get("outdir") or "output")
include: "../modules/common/common.smk"
comparisons_view = design_comparisons(
    config.get("sample_params", {}).get("design") or {},
    config.get("sample_params", {}).get("organism_samples") or {})
from snakemake.logging import logger
import os
ROOT_DIR = config.get("ROOT_DIR") or "."
indir = config.get("Params", {}).get("workflow", {}).get("indir") or "data/fastq"
outdir = config.get("Params", {}).get("workflow", {}).get("outdir") or "output"
logdir = config.get("Params", {}).get("workflow", {}).get("logdir") or "logs"
genome_paired_samples = config.get("sample_params", {}).get("genome_paired_samples", {})
genome_single_samples = config.get("sample_params", {}).get("genome_single_samples", {})
aligner_TEtranscripts = config.get('Params',{}).get('workflow', {}).get('aligner_TEtranscripts') or "star"
trimmer = config.get('Params',{}).get('workflow', {}).get('trimmer') or "trim_galore"

outfiles = config.get("outfiles", [])
genomes = set(genome_paired_samples.keys()).union(set(genome_single_samples.keys()))
logger.info(f"indir: {indir}, outdir: {outdir}, logdir: {logdir}, genomes: {genomes}, aligner_TEtranscripts: {aligner_TEtranscripts}, trimmer: {trimmer}")
genome_samples = {}
for genome, samples in genome_paired_samples.items():
    genome_samples[genome] = list(samples)
for genome, samples in genome_single_samples.items():
    if genome in genome_samples:
        genome_samples[genome].extend(samples)
    else:
        genome_samples[genome] = list(samples)
genome_paired_samples_mixed = {}
genome_single_samples_mixed = {}
paired_samples = {sample for samples in genome_paired_samples.values() for sample in samples}
singles_samples = {sample for samples in genome_single_samples.values() for sample in samples}
for genome,_ in genome_paired_samples.items():
    genome_paired_samples_mixed[genome] = paired_samples
for genome,_ in genome_single_samples.items():
    genome_single_samples_mixed[genome] = singles_samples
    
rule all:
    input:
        outfiles
trimmed_fastq_dir = f"{outdir}/common/2_trimmed_fastq"

star_config_for_index = {
        "tmp_dir": config.get("tmp_dir") or "/tmp",
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "outdir":  f"{outdir}/genome",
        "logdir_index": os.path.join(logdir,"group"),
        "env": config.get("env", {}),
        "Procedure": {
            "star": config.get('Procedure',{}).get('star')
        },
        "genome": config.get('genome',{}),
        "resources": config.get("resources", {}),
    }
module star_for_index:
    snakefile: "../modules/star/polygenomes/star.smk"
    config: star_config_for_index
logger.debug(f"star_config: {star_config_for_index}")
use rule star_index from star_for_index as RNAseq_star_index

if trimmer == "cutadapt":
    trimmed_fastq_dir = f"{outdir}/common/2_trimmed_fastq"
    cutadapt_config = {
            "ROOT_DIR": ROOT_DIR,
            "OUTDIR_ROOT": outdir,
            "env": config.get("env", {}),
            "indir": indir,
            "outdir":  trimmed_fastq_dir,
            "logdir": os.path.join(logdir,"sample"),
            "Procedure": {
                "cutadapt": config.get('Procedure',{}).get('cutadapt')
            },
            "Params": {
                "cutadapt": config.get('Params',{}).get("cutadapt", {}),
            },
            "resources": config.get("resources", {}),
        }
    module cutadapt:
        snakefile: "../modules/cutadapt/cutadapt.smk"
        config: cutadapt_config
    logger.debug(f"cutadapt_config: {cutadapt_config}")
    use rule trimming_Paired from cutadapt as RNAseq_cutadapt_Paired
    use rule trimming_Single from cutadapt as RNAseq_cutadapt_Single
elif trimmer == "trimmomatic":
    trimmed_fastq_dir = f"{outdir}/common/2_trimmed_fastq"
    trimmomatic_config = {
            "ROOT_DIR": ROOT_DIR,
            "OUTDIR_ROOT": outdir,
            "env": config.get("env", {}),
            "indir": indir,
            "outdir":  trimmed_fastq_dir,
            "logdir": os.path.join(logdir,"sample"),
            "Procedure": {
                "trimmomatic": config.get('Procedure',{}).get('trimmomatic')
            },
            "Params": {
                "trimmomatic": config.get('Params',{}).get("trimmomatic", {}),
            },
            "resources": config.get("resources", {}),
        }
    module trimmomatic:
        snakefile: "../modules/trimmomatic/trimmomatic.smk"
        config: trimmomatic_config
    logger.debug(f"trimmomatic_config: {trimmomatic_config}")
    use rule trimmomatic_Paired from trimmomatic as RNAseq_trimmomatic_Paired
    use rule trimmomatic_Single from trimmomatic as RNAseq_trimmomatic_Single
else:
    trimmed_fastq_dir = f"{outdir}/common/2_trimmed_fastq"
    logger.info("use default trimmer: trim_galore")
    trim_galore_config = {
            "ROOT_DIR": ROOT_DIR,
            "OUTDIR_ROOT": outdir,
            "env": config.get("env", {}),
            "indir": indir,
            "outdir":  trimmed_fastq_dir,
            "logdir": os.path.join(logdir,"sample"),
            "Procedure": {
                "trim_galore": config.get('Procedure',{}).get('trim_galore')
            },
            "Params": {
                "trim_galore": config.get('Params',{}).get("trim_galore", {}),
            },
            "resources": config.get("resources", {}),
        }
    module trim_galore:
        snakefile: "../modules/trim-galore/trim-galore.smk"
        config: trim_galore_config
    logger.debug(f"trim_galore_config: {trim_galore_config}")
    use rule trimming_Paired from trim_galore as RNAseq_trim_galore_Paired
    use rule trimming_Single from trim_galore as RNAseq_trim_galore_Single

if aligner_TEtranscripts == 'hisat2':
    hisat2_config_for_TEtranscripts = {
            "ROOT_DIR": ROOT_DIR,
            "OUTDIR_ROOT": outdir,
            "indir": trimmed_fastq_dir,
            "outdir":  f"{outdir}/common/3_TEtranscripts_bam",
            "env": config.get("env", {}),
            "logdir": os.path.join(logdir,"sample"),
            "logdir_combine": os.path.join(logdir,"group"),
            "genome_paired_samples": genome_paired_samples,
            "genome_single_samples": genome_single_samples,
            "Procedure": {
                "hisat2": config.get('Procedure',{}).get('hisat2')
            },
            "Params": {
                "hisat2": {
                    "keep_intermediates": config.get('Params',{}).get('hisat2_TEtranscripts', {}).get('keep_intermediates', True),
                    "score_min": config.get('Params',{}).get('hisat2_TEtranscripts', {}).get('score_min') or "L,0,-0.2",
                    "flag_params": config.get('Params',{}).get('hisat2_TEtranscripts', {}).get('flag_params') or "--no-mixed --no-discordant",
                    "k": config.get('Params',{}).get('hisat2_TEtranscripts', {}).get('k') or 100
                }
            },
            "genome": config.get('genome',{}),
            "resources": config.get("resources", {}),
        }
    module hisat2_for_TEtranscripts:
        snakefile: "../modules/hisat2/polygenomes/hisat2.smk"
        config: hisat2_config_for_TEtranscripts
    logger.debug(f"hisat2_config: {hisat2_config_for_TEtranscripts}")
    use rule hisat2_align from hisat2_for_TEtranscripts as RNAseq_hisat2_align_for_TEtranscripts
    use rule hisat2_index from hisat2_for_TEtranscripts as RNAseq_hisat2_index_for_TEtranscripts

elif aligner_TEtranscripts == 'star':
    star_config_for_TEtranscripts = {
            "tmp_dir": config.get("tmp_dir") or "/tmp",
            "ROOT_DIR": ROOT_DIR,
            "OUTDIR_ROOT": outdir,
            "indir": trimmed_fastq_dir,
            "outdir":  f"{outdir}/common/3_TEtranscripts_bam",
            "logdir": os.path.join(logdir,"sample"),
            "logdir_index": os.path.join(logdir,"group"),
            "isGenomeSubdir": False,
            "index_dir": star_config_for_index["outdir"],
            "genome_paired_samples": genome_paired_samples,
            "genome_single_samples": genome_single_samples,
            "env": config.get("env", {}),
            "Procedure": {
                "star": config.get('Procedure',{}).get('star')
            },
            "Params": {
                "star": {
                    "keep_intermediates": config.get('Params', {}).get('STAR_TEtranscripts', {}).get('keep_intermediates', True),
                    "star_align": {
                        "alignEndsType": config.get('Params', {}).get('STAR_TEtranscripts', {}).get('star_align', {}).get('alignEndsType') or "Local",
                        "outFilterMultimapNmax": config.get('Params', {}).get('STAR_TEtranscripts', {}).get('star_align', {}).get('outFilterMultimapNmax') or 100,
                        "winAnchorMultimapNmax": config.get('Params', {}).get('STAR_TEtranscripts', {}).get('star_align', {}).get('winAnchorMultimapNmax') or 100,
                    }
                }
            },
            "genome": config.get('genome',{}),
            "resources": config.get("resources", {}),
        }
    module star_for_TEtranscripts:
        snakefile: "../modules/star/polygenomes/star.smk"
        config: star_config_for_TEtranscripts
    logger.debug(f"star_config: {star_config_for_TEtranscripts}")
    use rule star_align from star_for_TEtranscripts as RNAseq_star_align_for_TEtranscripts
else:
    raise ValueError(f"Unsupported aligner_TEtranscripts: {aligner_TEtranscripts}")

TEtranscripts_config = {
        "indir": star_config_for_TEtranscripts["outdir"] if aligner_TEtranscripts == 'star' else hisat2_config_for_TEtranscripts["outdir"],
        "Params": {
            "TEtranscripts": {
                "keep_intermediates": config.get('Params',{}).get('TEtranscripts',{}).get('keep_intermediates', True)
            }
        },
        "outdir":  f"{outdir}/counts/TEtranscripts",
        "logdir": os.path.join(logdir,"sample"),
        "logdir_combine": os.path.join(logdir,"group"),
        "genome_samples": genome_samples,
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "Procedure": {
            "TEcount": config.get('Procedure',{}).get('TEcount') or 'TEcount',
            "TElocal": config.get('Procedure',{}).get('TElocal') or 'TElocal'
        },
        "genome": config.get('genome',{}),
        "resources": config.get("resources", {}),
    }

module TEtranscripts:
    snakefile: "../modules/TEtranscripts/polygenomes/TEtranscripts.smk"
    config: TEtranscripts_config
logger.debug(f"TEtranscripts_config: {TEtranscripts_config}")
use rule * from TEtranscripts as RNAseq_*

star_config_for_featureCounts = {
        "tmp_dir": config.get("tmp_dir") or "/tmp",
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "indir": trimmed_fastq_dir,
        "outdir":  f"{outdir}/common/11_featureCounts_bam",
        "logdir": os.path.join(logdir,"sample"),
        "logdir_index": os.path.join(logdir,"group"),
        "isGenomeSubdir": False,
        "index_dir": star_config_for_index["outdir"],
        "genome_paired_samples": genome_paired_samples,
        "genome_single_samples": genome_single_samples,
        "env": config.get("env", {}),
        "Procedure": {
            "star": config.get('Procedure',{}).get('star')
        },
        "Params": {
            "star": config.get("Params",{}).get("STAR_featureCounts", {})
        },
        "genome": config.get('genome',{}),
        "resources": config.get("resources", {}),
    }
module star_for_featureCounts:
    snakefile: "../modules/star/polygenomes/star.smk"
    config: star_config_for_featureCounts
logger.debug(f"star_config: {star_config_for_featureCounts}")
use rule star_align from star_for_featureCounts as RNAseq_star_align_for_featureCounts

featureCounts_config = {
    "indir": star_config_for_featureCounts["outdir"],
    "Params": {
        "featureCounts": {
            "keep_intermediates": config.get('Params',{}).get('featureCounts',{}).get('keep_intermediates', True)
        }
    },
    "outdir": f"{outdir}/counts/featureCounts",
    "logdir": os.path.join(logdir, "group"),
    "genome_paired_samples": genome_paired_samples,
    "genome_single_samples": genome_single_samples,
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "Procedure": {
        "featureCounts": config.get('Procedure', {}).get('featureCounts') or 'featureCounts'
    },
    "genome": config.get('genome', {}),
    "resources": config.get("resources", {}),
}
module featureCounts:
    snakefile: "../modules/featureCounts/polygenomes/featureCounts.smk"
    config: featureCounts_config
logger.debug(f"featureCounts_config: {featureCounts_config}")
use rule featureCounts_paired_noMultiple from featureCounts as RNAseq_featureCounts_paired_noMultiple
use rule featureCounts_single_noMultiple from featureCounts as RNAseq_featureCounts_single_noMultiple
use rule featureCounts_merge from featureCounts as RNAseq_featureCounts_merge
use rule featureCounts_result from featureCounts as RNAseq_featureCounts_result

DESeq2_config = {
        "indir": TEtranscripts_config["outdir"],
        "outdir":  f"{outdir}/diff_expression",
        "logdir": os.path.join(logdir,"group"),
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "comparisons": comparisons_view,
        "Params": {
            "DESeq2": config.get("Params", {}).get("DESeq2", {})
        },
        "genome": config.get('genome',{}),
        "Procedure": {
            "DESeq2": config.get('Procedure',{}).get('DESeq2') or 'DESeq2'
        },
        "resources": config.get("resources", {}),
    }
module DESeq2:
    snakefile: "../modules/DESeq2/polygenomes/DESeq2.smk"
    config: DESeq2_config
logger.debug(f"DESeq2_config: {DESeq2_config}")
use rule DESeq2_TEcount from DESeq2 as RNAseq_DESeq2_TEcount
use rule DESeq2_TElocal from DESeq2 as RNAseq_DESeq2_TElocal
use rule DESeq2_TElocal_manhattan from DESeq2 as RNAseq_DESeq2_TElocal_manhattan
use rule DESeq2_TElocal_locus_boxplot from DESeq2 as RNAseq_DESeq2_TElocal_locus_boxplot
use rule DESeq2_TElocal_subfamily_bar from DESeq2 as RNAseq_DESeq2_TElocal_subfamily_bar

_rs_params = dict(config.get("Params", {}).get("ReplicationStress", {}))
_rs_params["species"] = _rs_params.get("species") or sorted(genomes)
ReplicationStress_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/function/replication_stress",
    "logdir": os.path.join(logdir, "group"),
    "counts_dir": TEtranscripts_config["outdir"],
    "sample_groups": config.get("sample_params", {}).get("sample_groups"),
    "Params": {
        "ReplicationStress": _rs_params
    },
    "genome": config.get("genome", {}),
    "resources": config.get("resources", {}),
}
module ReplicationStress:
    snakefile: "../modules/ReplicationStress/ReplicationStress.smk"
    config: ReplicationStress_config
logger.debug(f"ReplicationStress_config: {ReplicationStress_config}")
use rule replicationstress_figure from ReplicationStress as RNAseq_replicationstress_figure
use rule replicationstress_result from ReplicationStress as RNAseq_replicationstress_result

normalization_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/normalization",
    "logdir": os.path.join(logdir, "group"),
    "counts_dir": featureCounts_config["outdir"],
    "genomes": sorted(genomes),
    "genome": config.get('genome', {}),
    "Params": {
        "normalization": config.get("Params", {}).get("normalization", {})
    },
    "resources": config.get("resources", {}),
}

signalling_entropy_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/function/signalling_entropy",
    "logdir": os.path.join(logdir, "group"),
    "normalization_dir": normalization_config["outdir"],
    "genomes": sorted(genomes),
    "Procedure": {
        "Rscript": config.get("Procedure", {}).get("Rscript") or "Rscript"
    },
    "Params": {
        "SignallingEntropy": config.get("Params", {}).get("SignallingEntropy", {})
    },
    "resources": config.get("resources", {}),
}
module SignallingEntropy:
    snakefile: "../modules/SignallingEntropy/SignallingEntropy.smk"
    config: signalling_entropy_config
logger.debug(f"signalling_entropy_config: {signalling_entropy_config}")
use rule signallingentropy_run from SignallingEntropy as RNAseq_signallingentropy_run
use rule signallingentropy_result from SignallingEntropy as RNAseq_signallingentropy_result

husi_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/function/husi",
    "logdir": os.path.join(logdir, "group"),
    "normalization_dir": normalization_config["outdir"],
    "genomes": sorted(genomes),
    "Procedure": {
        "Rscript": config.get("Procedure", {}).get("Rscript") or "Rscript"
    },
    "Params": {
        "hUSI": config.get("Params", {}).get("hUSI", {})
    },
    "resources": config.get("resources", {}),
}
module hUSI:
    snakefile: "../modules/hUSI/hUSI.smk"
    config: husi_config
logger.debug(f"husi_config: {husi_config}")
use rule husi_run from hUSI as RNAseq_husi_run
use rule husi_result from hUSI as RNAseq_husi_result

module normalization:
    snakefile: "../modules/normalization/normalization.smk"
    config: normalization_config
logger.debug(f"normalization_config: {normalization_config}")
use rule normalization_run from normalization as RNAseq_normalization_run
use rule normalization_result from normalization as RNAseq_normalization_result

function_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": DESeq2_config["outdir"],
    "normalization_dir": normalization_config["outdir"],
    "outdir": f"{outdir}/function",
    "logdir": os.path.join(logdir,"group"),
    "comparisons": comparisons_view,
    "genome": config.get('genome',{}),
    "Params": {
        "function": config.get("Params", {}).get("function", {})
    },
    "resources": config.get("resources", {}),
}
module function:
    snakefile: "../modules/function/polygenomes/function.smk"
    config: function_config
logger.debug(f"function_config: {function_config}")
use rule function_go_kegg from function as RNAseq_function_go_kegg
use rule function_gsea from function as RNAseq_function_gsea
use rule function_gsva from function as RNAseq_function_gsva

rnaseq_ora_gsea_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": DESeq2_config["outdir"],
    "outdir": outdir,
    "logdir": os.path.join(logdir, "group"),
    "comparisons": comparisons_view,
    "prerequisites": [
        f"{DESeq2_config['outdir']}/{genome}/{contrast}/TEcount/DESeq2.done"
        for genome, contrasts in comparisons_view.items()
        for contrast in contrasts
    ],
    "Params": {
        "function": config.get("Params", {}).get("function", {})
    },
    "resources": config.get("resources", {}),
}
module rnaseq_ora_gsea:
    snakefile: "../modules/function/rnaseq_ora_gsea/rnaseq_ora_gsea.smk"
    config: rnaseq_ora_gsea_config
logger.debug(f"rnaseq_ora_gsea_config: {rnaseq_ora_gsea_config}")
use rule * from rnaseq_ora_gsea as RNAseq_*


# 跨比较集合交集(Venn/UpSet)。venn_outdir 是多消费方目录,只在此处定义一次。
venn_outdir = f"{outdir}/venn"
overlap_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": DESeq2_config["outdir"],
    "outdir": venn_outdir,
    "logdir": os.path.join(logdir, "group"),
    "comparisons": comparisons_view,
    "Params": {
        "overlap": config.get("Params", {}).get("overlap", {})
    },
    "resources": config.get("resources", {}),
}
module overlap:
    snakefile: "../modules/overlap/polygenomes/overlap.smk"
    config: overlap_config
logger.debug(f"overlap_config: {overlap_config}")
use rule overlap_run from overlap as RNAseq_overlap_run
use rule overlap_result from overlap as RNAseq_overlap_result


hisat2_config_for_StringTie = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "indir": trimmed_fastq_dir,
    "outdir":  f"{outdir}/common/4_stringtie_bam",
    "env": config.get("env", {}),
    "logdir": os.path.join(logdir,"sample"),
    "logdir_combine": os.path.join(logdir,"group"),
    "genome_paired_samples": genome_paired_samples,
    "genome_single_samples": genome_single_samples,
    "Procedure": {
        "hisat2": config.get('Procedure',{}).get('hisat2')
    },
    "Params": {
        "hisat2": {
            "keep_intermediates": config.get('Params',{}).get('hisat2_stringtie', {}).get('keep_intermediates', True),
            "k": config.get('Params',{}).get('hisat2_stringtie', {}).get('k') or 1,
            "flag_params": config.get('Params',{}).get('hisat2_stringtie', {}).get('flag_params') or "-q --no-unal --dta",
        }
    },
    "genome": config.get('genome',{}),
    "resources": config.get("resources", {}),
}
module hisat2_for_StringTie:
    snakefile: "../modules/hisat2/polygenomes/hisat2.smk"
    config: hisat2_config_for_StringTie
logger.debug(f"hisat2_config_for_StringTie: {hisat2_config_for_StringTie}")
use rule hisat2_align from hisat2_for_StringTie as RNAseq_hisat2_align
use rule hisat2_index from hisat2_for_StringTie as RNAseq_hisat2_index

StringTie_config = {
        "indir": hisat2_config_for_StringTie["outdir"],
        "outdir":  f"{outdir}/transcripts",
        "env": config.get("env", {}),
        "logdir": os.path.join(logdir,"sample"),
        "logdir_combine": os.path.join(logdir,"group"),
        "genome_samples": genome_samples,
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "sample_groups": config.get("sample_params", {}).get("sample_groups"),
        "Params": {
            "StringTie": config.get("Params", {}).get("StringTie", {}),
        },
        "genome": config.get('genome',{}),
        "Procedure": {
            "stringtie": config.get("Procedure", {}).get("stringtie") or "stringtie"
        },
        "resources": config.get("resources", {}),
    }
module StringTie:
    snakefile: "../modules/StringTie/polygenomes/StringTie.smk"
    config: StringTie_config
use rule * from StringTie as RNAseq_*
logger.debug(f"StringTie_config: {StringTie_config}")

rmrRNA_config = {
    "indir": trimmed_fastq_dir,
    "outdir":  f"{outdir}/genome",
    "logdir": os.path.join(logdir,"group"),
    "env": config.get("env", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "genome": config.get('genome',{}),
    "Params": {
        "RmrRNA": {
            "sam-append-comment": config.get('Params',{}).get('RmrRNA_rRNA', {}).get('sam-append-comment')
        }
    },
    "resources": config.get("resources", {}),
}

module RmrRNA:
    snakefile: "../modules/RmrRNA/polygenomes/RmrRNA.smk"
    config: rmrRNA_config
use rule * from RmrRNA as RNAseq_rRNA_*

logger.debug(f"rmrRNA_config: {rmrRNA_config}")
bowtie2_rRNA_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": trimmed_fastq_dir,
    "outdir":  f"{outdir}/common/5_rRNA_fastq",
    "logdir": os.path.join(logdir,"sample"),
    "logdir_combine": os.path.join(logdir, "group"),
    "genome_paired_samples": genome_paired_samples,
    "genome_single_samples": genome_single_samples,
    "Procedure": {
        "bowtie2": config.get('Procedure',{}).get('bowtie2'),
        "bowtie2-build": config.get('Procedure',{}).get('bowtie2-build')
    },
    "genome": config.get('genome',{}),
    "Params": {
        "bowtie2": {
            "keep_intermediates": config.get('Params',{}).get('bowtie2_rRNA', {}).get('keep_intermediates', True),
            "sam-append-comment": config.get('Params',{}).get('bowtie2_rRNA', {}).get('sam-append-comment')
        }
    },
    "resources": config.get("resources", {}),
}
module bowtie2_for_rRNA:
    snakefile: "../modules/bowtie2/polygenomes/bowtie2.smk"
    config: bowtie2_rRNA_config
use rule * from bowtie2_for_rRNA as RNAseq_rRNA_*

star_config_for_fusion = {
    "tmp_dir": config.get("tmp_dir") or "/tmp",
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "indir": bowtie2_rRNA_config["outdir"],
    "outdir":  f"{outdir}/common/6_fusion_bam",
    "logdir": os.path.join(logdir,"sample"),
    "env": config.get("env", {}),
    "isGenomeSubdir": True,
    "index_dir": star_config_for_index["outdir"],
    "genome_paired_samples": genome_paired_samples,
    "genome_single_samples": genome_single_samples,
    "fastq_sample_suffix": "unmapped",
    "Procedure": {
        "STAR": config.get('Procedure',{}).get('STAR')
    },
    "Params": {
        "star": {
            "keep_intermediates": config.get('Params', {}).get('STAR_fusion', {}).get('keep_intermediates', True),
            "star_align": {
                "outFilterMultimapNmax": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('outFilterMultimapNmax') or 1,
                "outFilterMismatchNmax": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('outFilterMismatchNmax') or 3,
                "chimSegmentMin": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('chimSegmentMin') or 10,
                "chimOutType": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('chimOutType') or "Junctions WithinBAM SoftClip SeparateSAMold",
                "chimJunctionOverhangMin": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('chimJunctionOverhangMin') or 10,
                "outSAMstrandField": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('outSAMstrandField') or "intronMotif",
                "chimScoreMin": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('chimScoreMin') or 1,
                "chimScoreDropMax": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('chimScoreDropMax') or 30,
                "chimScoreJunctionNonGTAG": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('chimScoreJunctionNonGTAG') or 0,
                "chimScoreSeparation": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('chimScoreSeparation') or 1,
                "alignSJstitchMismatchNmax": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('alignSJstitchMismatchNmax') or "5 -1 5 5",
                "chimSegmentReadGapMax": config.get('Params', {}).get('STAR_fusion', {}).get('star_align', {}).get('chimSegmentReadGapMax') or 3,
            }
        }
    },
    "genome": config.get('genome',{}),
    "resources": config.get("resources", {}),
}
module star_for_fusion:
    snakefile: "../modules/star/polygenomes/star.smk"
    config: star_config_for_fusion
use rule * from star_for_fusion as RNAseq_fusion_*
logger.debug(f"star_config_for_fusion: {star_config_for_fusion}")

gatk_prepare_config = {
    "tmp_dir": config.get("tmp_dir") or "/tmp",
    "Params": {
        "gatk_prepare": {
            "keep_intermediates": config.get('Params',{}).get('gatk_prepare',{}).get('keep_intermediates', True)
        }
    },
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": star_config_for_fusion["outdir"],
    "outdir":  f"{outdir}/common/7_markdup_bam",
    "logdir": os.path.join(logdir,"sample"),
    "logdir_combine": os.path.join(logdir,"group"),
    "Procedure": {
        "gatk": config.get("Procedure", {}).get("gatk"),
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "genome": config.get('genome',{}),
    "resources": config.get("resources", {}),
}

module gatk_prepare:
    snakefile: "../modules/gatk/polygenomes/gatk_prepare.smk"
    config: gatk_prepare_config
use rule * from gatk_prepare as RNAseq_fusion_*
logger.debug(f"gatk_prepare_config: {gatk_prepare_config}")

arriba_config = {
        "indir": gatk_prepare_config['outdir'],
        "outdir":  f"{outdir}/fusion",
        "logdir": os.path.join(logdir,"sample"),
        "logdir_combine": os.path.join(logdir,"group"),
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "bam_substring": "sorted_markdup",
        "genome_samples": genome_samples,
        "genome": config.get('genome',{}),
        "Params": {
            "arriba": {
                "blacklist": config.get('Params',{}).get('arriba',{}).get('blacklist'),
                "known_fusions": config.get('Params',{}).get('arriba',{}).get('known_fusions'),
                "t": config.get('Params',{}).get('arriba',{}).get('t'),
                "d": config.get('Params',{}).get('arriba',{}).get('d'),
                "E": config.get('Params',{}).get('arriba',{}).get('E'),
                "p": config.get('Params',{}).get('arriba',{}).get('p'),
                "formats": config.get('Params',{}).get('arriba',{}).get('formats'),
                "dpi": config.get('Params',{}).get('arriba',{}).get('dpi')
            }
        },
        "Procedure": {
            "arriba": config.get('Procedure',{}).get('arriba') or 'arriba'
        },
        "resources": config.get("resources", {}),
    }
module arriba:
    snakefile: "../modules/arriba/polygenomes/arriba.smk"
    config: arriba_config
use rule * from arriba as RNAseq_fusion_*
logger.debug(f"arriba_config: {arriba_config}")

star_config_for_SNP = {
        "tmp_dir": config.get("tmp_dir") or "/tmp",
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "indir": trimmed_fastq_dir,
        "outdir":  f"{outdir}/common/8_SNP_bam",
        "logdir": os.path.join(logdir,"sample"),
        "logdir_index": os.path.join(logdir,"group"),
        "isGenomeSubdir": False,
        "index_dir": star_config_for_index["outdir"],
        "genome_paired_samples": genome_paired_samples_mixed,
        "genome_single_samples": genome_single_samples_mixed,
        "env": config.get("env", {}),
        "Procedure": {
            "star": config.get('Procedure',{}).get('STAR_SNP')
        },
        "Params": {**(config.get('Params') or {}),
                   "star": {**((config.get('Params') or {}).get('star') or {}),
                            "keep_intermediates": (config.get('Params') or {}).get('STAR_SNP', {}).get('keep_intermediates', True)}},
        "genome": config.get('genome',{}),
        "resources": config.get("resources", {}),
    }
module star_for_SNP:
    snakefile: "../modules/star/polygenomes/star.smk"
    config: star_config_for_SNP
logger.debug(f"star_config: {star_config_for_SNP}")
use rule star_align from star_for_SNP as RNAseq_star_align_for_SNP

XenofilteR_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": star_config_for_SNP["outdir"],
    "outdir": f"{outdir}/common/9_xenofilteR_bam",
    "logdir": os.path.join(logdir,"sample"),
    "Params": {
        "XenofilteR": config.get('Params',{}).get('XenofilteR', {})
    },
    "Procedure": {
        "XenofilteR": config.get('Procedure',{}).get('XenofilteR') or 'XenofilteR'
    },
    "resources": config.get("resources", {}),
}
module XenofilteR:
    snakefile: "../modules/XenofilteR/XenofilteR.smk"
    config: XenofilteR_config
use rule * from XenofilteR as RNAseq_*
logger.debug(f"XenofilteR_config: {XenofilteR_config}")

gatk_prepare_SNP_config = {
    "tmp_dir": config.get("tmp_dir") or "/tmp",
    "Params": {
        "gatk_prepare": {
            "keep_intermediates": config.get('Params',{}).get('gatk_prepare',{}).get('keep_intermediates', True)
        }
    },
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": XenofilteR_config["outdir"],
    "outdir":  f"{outdir}/common/10_markdup_deContaimation_bam",
    "logdir": os.path.join(logdir,"sample"),
    "logdir_combine": os.path.join(logdir,"group"),
    "Procedure": {
        "gatk": config.get("Procedure", {}).get("gatk"),
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "genome": config.get('genome',{}),
    "resources": config.get("resources", {}),
}

module gatk_prepare_SNP:
    snakefile: "../modules/gatk/polygenomes/gatk_prepare.smk"
    config: gatk_prepare_SNP_config
use rule * from gatk_prepare_SNP as RNAseq_SNP_*
logger.debug(f"gatk_prepare_SNP_config: {gatk_prepare_SNP_config}")

gatk_RNAseq_config = {
    "tmp_dir": config.get("tmp_dir") or "/tmp",
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_SNP_config['outdir'],
    "Params": {
        "gatk_RNAseq": {
            "keep_intermediates": config.get('Params',{}).get('gatk_RNAseq',{}).get('keep_intermediates', True)
        }
    },
    "outdir":  f"{outdir}/variation/germline_snv_indel_RNAseq",
    "logdir": os.path.join(logdir,"sample"),
    "logdir_combine": os.path.join(logdir,"group"),
    "Procedure": {
        "gatk": config.get("Procedure", {}).get("gatk"),
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "genome": config.get('genome',{}),
    "resources": config.get("resources", {}),
}
module gatk_RNAseq:
    snakefile: "../modules/gatk/polygenomes/gatk_RNAseq/gatk_RNAseq.smk"
    config: gatk_RNAseq_config
use rule * from gatk_RNAseq as RNAseq_SNP_*
logger.debug(f"gatk_RNAseq_config: {gatk_RNAseq_config}")


RNAseq_report_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": outdir,
    "outdir": os.path.join(outdir, "results"),
    "venn_dir": venn_outdir,
    "logdir": logdir,
    "genome_samples": genome_samples,
    "genome_paired_samples": genome_paired_samples,
    "genome_single_samples": genome_single_samples,
    "comparisons": comparisons_view,
    "Params": {
        "report": config.get("Params", {}).get("report", {}),
        "DESeq2": config.get("Params", {}).get("DESeq2", {}),
        "StringTie": config.get("Params", {}).get("StringTie", {}),
        "arriba": config.get("Params", {}).get("arriba", {}),
        "function": config.get("Params", {}).get("function", {}),
        "overlap": config.get("Params", {}).get("overlap", {}),
    },
    "resources": config.get("resources", {}),
}
module RNAseq_report:
    snakefile: "../modules/RNAseq_report/polygenomes/RNAseq_report.smk"
    config: RNAseq_report_config
logger.debug(f"RNAseq_report_config: {RNAseq_report_config}")
use rule generate_report from RNAseq_report as RNAseq_generate_report

sexcheck_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/QC/sexcheck",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "samples": [
        s
        for g in list(genome_paired_samples) + list(genome_single_samples)
        for s in genome_paired_samples.get(g, []) + genome_single_samples.get(g, [])
    ],
    "sample_bams": {
        s: f"{gatk_prepare_config['outdir']}/{g}/{s}/{s}.sorted_markdup.bam"
        for g in list(genome_paired_samples) + list(genome_single_samples)
        for s in genome_paired_samples.get(g, []) + genome_single_samples.get(g, [])
    },
    "Procedure": {
        "samtools": config.get("Procedure", {}).get("samtools")
    },
    "genome": {
        "sex_chroms_map": {
            g: (refs.get("sex_chroms") or [None, None])[:2]
            for g, refs in (config.get("genome", {}) or {}).get("references", {}).items()
        },
        "gtf_map": {
            g: refs.get("gtf")
            for g, refs in (config.get("genome", {}) or {}).get("references", {}).items()
            if refs.get("gtf")
        },
        "samples": {
            s: g
            for g in list(genome_paired_samples) + list(genome_single_samples)
            for s in genome_paired_samples.get(g, []) + genome_single_samples.get(g, [])
        },
    },
    "Params": {
        "sexcheck": config.get("Params", {}).get("sexcheck", {})
    },
}
module sexcheck:
    snakefile: "../modules/sexcheck/sexcheck.smk"
    config: sexcheck_config
logger.info(f"sexcheck_config: {sexcheck_config}")
use rule sexcheck_idxstats from sexcheck as RNAseq_sexcheck_idxstats
use rule sexcheck from sexcheck as RNAseq_sexcheck

qc_summary_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/QC/qc_summary",
    "logdir": f"{logdir}/group",
    "samples": [s for g in list(genome_paired_samples) + list(genome_single_samples) for s in genome_paired_samples.get(g, []) + genome_single_samples.get(g, [])],
    "qc_dirs": {
        "markdup": gatk_prepare_config["outdir"],
        "sexcheck": sexcheck_config["outdir"],
    },
    "qc_anchors": {
        "sexcheck": "sexcheck.tsv",
    },
}
if trimmer == "cutadapt":
    qc_summary_config["qc_dirs"]["cutadapt"] = trimmed_fastq_dir
elif trimmer == "trimmomatic":
    qc_summary_config["qc_dirs"]["trimmomatic"] = trimmed_fastq_dir
else:
    qc_summary_config["qc_dirs"]["trim_galore"] = trimmed_fastq_dir
module qc_summary:
    snakefile: "../modules/qc_summary/qc_summary.smk"
    config: qc_summary_config
logger.info(f"qc_summary_config: {qc_summary_config}")
use rule qc_summary from qc_summary as RNAseq_qc_summary


# --- telomere/terra: CHM13 TERRA transcription quantification (RNA-seq BAMs) ---
_terra_refs = {
    _g: (_refs or {}).get("terra_annotation")
    for _g, _refs in (config.get("genome", {}).get("references", {}) or {}).items()
    if (_refs or {}).get("terra_annotation")
}
_terra_samples = []
_terra_bams = {}
for _g in list(genome_paired_samples) + list(genome_single_samples):
    if _g not in _terra_refs:
        continue
    for _s in (genome_paired_samples.get(_g, []) or []) + (genome_single_samples.get(_g, []) or []):
        if _s in _terra_bams:
            continue
        _terra_samples.append(_s)
        _terra_bams[_s] = f"{star_config_for_featureCounts['outdir']}/{_g}/{_s}/{_s}.bam"
_terra_anns = sorted({
    _terra_refs[_g] for _g in list(genome_paired_samples) + list(genome_single_samples)
    if _g in _terra_refs and ((genome_paired_samples.get(_g) or []) or (genome_single_samples.get(_g) or []))
})
if len(_terra_anns) > 1:
    raise ValueError(
        f"telomere terra: multiple genome terra_annotation in one run {_terra_anns}; "
        "one CHM13 TERRA annotation per run is supported")
_tel_params = dict(config.get("Params", {}).get("telomere", {}) or {})
_terra_params = dict(_tel_params.get("terra", {}) or {})
_terra_params["annotation"] = _terra_anns[0] if _terra_anns else ""
_tel_params["terra"] = _terra_params
telomere_terra_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": star_config_for_featureCounts["outdir"],
    "outdir": f"{outdir}/telomere/terra",
    "logdir": f"{logdir}/group",
    "samples": _terra_samples,
    "comparisons": {n: c for _oc in comparisons_view.values() for n, c in (_oc or {}).items()},
    "inputs": {"terra": {"bam": _terra_bams,
                         "bai": {s: f"{_terra_bams[s]}.bai" for s in _terra_bams}}},
    "Procedure": {},
    "Params": {"telomere": _tel_params},
}
module telomere_terra:
    snakefile: "../modules/telomere/terra/terra.smk"
    config: telomere_terra_config
logger.debug(f"telomere_terra_config: {telomere_terra_config}")
use rule terra_run from telomere_terra as RNAseq_terra_run
use rule terra_result from telomere_terra as RNAseq_terra_result
