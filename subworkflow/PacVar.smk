shell.prefix("set -x; set -e;")
config.setdefault("OUTDIR_ROOT", config.get("Params", {}).get("workflow", {}).get("outdir") or "output")
include: "../modules/common/common.smk"
comparisons_view = design_comparisons(
    config.get("sample_params", {}).get("design") or {},
    config.get("sample_params", {}).get("organism_samples") or {})
comparisons_flat = {n: c for _oc in comparisons_view.values() for n, c in _oc.items()}
from snakemake.logging import logger
ROOT_DIR = config.get("ROOT_DIR") or "."
indir = config.get("Params", {}).get("workflow").get("indir") or "data/fastq"
outdir = config.get("Params", {}).get("workflow").get("outdir") or "output"
logdir = config.get("Params", {}).get("workflow").get("logdir") or "logs"
samples = config.get("sample_params", {}).get("samples", [])
snv_caller = config.get("Params", {}).get("workflow").get("snv_caller", "deepvariant")
outfiles = config.get("outfiles", [])
default_genome = config.get("genome", {}).get("default")
genome_ref = config.get("genome", {}).get("references", {}).get(default_genome, {}) if default_genome else {}

rule all:
    input:
        outfiles

genome_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "genome": {
        "fasta": genome_ref.get("fasta"),
    }
}
module genome:
    snakefile: "../modules/genome/genome.smk"
    config: genome_config
use rule genome_index from genome as PacVar_genome_index

pbmm2_config = {
    "resources": config.get("resources", {}),
    "indir": indir,
    "outdir": f"{outdir}/common/2_sorted_bam",
    "logdir": logdir,
    "samples": samples,
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "Procedure": {
        "pbmm2": config.get("Procedure", {}).get("pbmm2")
    },
    "genome": {
        "fasta": genome_ref.get("fasta")
    }
}
module pbmm2:
    snakefile: "../modules/pbmm2/pbmm2.smk"
    config: pbmm2_config
logger.debug(f"pbmm2_config: {pbmm2_config}")
use rule pbmm2_align from pbmm2 as PacVar_pbmm2_align

gatk_prepare_config = {
    "tmp_dir": config.get("tmp_dir") or "/tmp",
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": pbmm2_config["outdir"],
    "outdir": f"{outdir}/common/3_markdup_bam",
    "logdir": logdir,
    "input_bam_substring": "sorted",
    "Procedure": {
        "gatk": config.get("Procedure", {}).get("gatk"),
        "samtools": config.get("Procedure", {}).get("samtools"),
    },
    "Params": {
        "gatk": config.get("Params", {}).get("gatk", {}),
        "gatk_prepare": {
            "keep_intermediates": config.get("Params", {}).get("gatk_prepare", {}).get("keep_intermediates", True)
        },
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "fai_index": genome_ref.get("fai_index"),
        "dict_index": genome_ref.get("dict_index")
    }
}

module gatk_prepare:
    snakefile: "../modules/gatk/gatk_prepare.smk"
    config: gatk_prepare_config
logger.debug(f"gatk_prepare parameters: {gatk_prepare_config}")
use rule gatk_index from gatk_prepare as PacVar_gatk_index
use rule addReadsGroup from gatk_prepare as PacVar_addReadsGroup
use rule MarkDuplicates from gatk_prepare as PacVar_MarkDuplicates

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
        s: f"{pbmm2_config['outdir']}/{s}/{s}.sorted.bam"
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
logger.debug(f"sexcheck_config: {sexcheck_config}")
use rule sexcheck_idxstats from sexcheck as PacVar_sexcheck_idxstats
use rule sexcheck from sexcheck as PacVar_sexcheck

qc_summary_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/QC/qc_summary",
    "logdir": f"{logdir}/group",
    "samples": samples,
    "qc_dirs": {
        "markdup": gatk_prepare_config["outdir"],
        "sexcheck": sexcheck_config["outdir"],
    },
    "qc_anchors": {
        "sexcheck": "sexcheck.tsv",
    },
}
module qc_summary:
    snakefile: "../modules/qc_summary/qc_summary.smk"
    config: qc_summary_config
logger.debug(f"qc_summary_config: {qc_summary_config}")
use rule qc_summary from qc_summary as PacVar_qc_summary

if snv_caller == "deepvariant":
    deepvariant_config = {
        "tmp_dir": config.get("tmp_dir") or "/tmp",
        "resources": config.get("resources", {}),
        "ROOT_DIR": ROOT_DIR,
        "OUTDIR_ROOT": outdir,
        "env": config.get("env", {}),
        "indir": gatk_prepare_config["outdir"],
        "outdir": f"{outdir}/variation/germline_snv_indel",
        "logdir": logdir,
        "samples": samples,
        "bam_substring": "sorted_markdup",
        "Procedure": {
            "deepvariant": config.get("Procedure", {}).get("deepvariant")
        },
        "Params": {
            "deepvariant": config.get("Params", {}).get("deepvariant", {})
        },
        "genome": {
            "fasta": genome_ref.get("fasta"),
            "fai": genome_ref.get("fai_index")
        }
    }
    module deepvariant:
        snakefile: "../modules/deepvariant/deepvariant.smk"
        config: deepvariant_config
    logger.debug(f"deepvariant_config: {deepvariant_config}")
    use rule deepvariant_run from deepvariant as PacVar_deepvariant_run
elif snv_caller == "gatk4":
    pass

pbsv_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/variation/germline_sv",
    "logdir": logdir,
    "samples": samples,
    "bam_substring": "sorted_markdup",
    "Procedure": {
        "pbsv": config.get("Procedure", {}).get("pbsv")
    },
    "genome": {
        "fasta": genome_ref.get("fasta")
    }
}
module pbsv:
    snakefile: "../modules/pbsv/pbsv.smk"
    config: pbsv_config
logger.debug(f"pbsv_config: {pbsv_config}")
use rule pbsv_discover from pbsv as PacVar_pbsv_discover
use rule pbsv_call from pbsv as PacVar_pbsv_call

sawfish_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/variation/germline_cnv",
    "logdir": logdir,
    "samples": samples,
    "bam_substring": "sorted_markdup",
    "Procedure": {
        "sawfish": config.get("Procedure", {}).get("sawfish"),
        "bgzip": config.get("Procedure", {}).get("bgzip"),
        "bcftools": config.get("Procedure", {}).get("bcftools"),
        "python": config.get("Procedure", {}).get("python")
    },
    "Params": {
        "sawfish": config.get("Params", {}).get("sawfish", {})
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "fai_index": genome_ref.get("fai_index")
    }
}
module sawfish:
    snakefile: "../modules/sawfish/sawfish.smk"
    config: sawfish_config
logger.debug(f"sawfish_config: {sawfish_config}")
use rule sawfish_discover from sawfish as PacVar_sawfish_discover
use rule sawfish_joint_call from sawfish as PacVar_sawfish_joint_call
use rule sawfish_cnv_filter from sawfish as PacVar_sawfish_cnv_filter

hiphase_snp_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/variation/germline_snv_indel",
    "logdir": logdir,
    "samples": samples,
    "bam_dir": gatk_prepare_config["outdir"],
    "input_bam_substring": "sorted_markdup",
    "input_vcf_substring": "",
    "output_substring": "",
    "vcf_dir": f"{outdir}/variation/germline_snv_indel",
    "Procedure": {
        "hiphase": config.get("Procedure", {}).get("hiphase")
    },
    "genome": {
        "fasta": genome_ref.get("fasta")
    }
}
module hiphase_snp:
    snakefile: "../modules/hiphase/hiphase.smk"
    config: hiphase_snp_config
logger.debug(f"hiphase_snp_config: {hiphase_snp_config}")
use rule hiphase_phase from hiphase_snp as PacVar_hiphase_snp

hiphase_sv_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/variation/germline_sv",
    "logdir": logdir,
    "samples": samples,
    "bam_dir": gatk_prepare_config["outdir"],
    "vcf_dir": f"{outdir}/variation/germline_sv",
    "input_bam_substring": "sorted_markdup",
    "input_vcf_substring": "sv",
    "output_substring": "sv",
    "Procedure": {
        "hiphase": config.get("Procedure", {}).get("hiphase")
    },
    "genome": {
        "fasta": genome_ref.get("fasta")
    }
}
module hiphase_sv:
    snakefile: "../modules/hiphase/hiphase.smk"
    config: hiphase_sv_config
logger.debug(f"hiphase_sv_config: {hiphase_sv_config}")
use rule hiphase_phase from hiphase_sv as PacVar_hiphase_sv

trgt_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/repeat/trgt",
    "logdir": logdir,
    "samples": samples,
    "bam_substring": "sorted_markdup",
    "Procedure": {
        "trgt": config.get("Procedure", {}).get("trgt")
    },
    "Params": {
        "trgt": config.get("Params", {}).get("trgt", {})
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "fai": genome_ref.get("fai_index"),
        "repeat_bed": genome_ref.get("repeat_bed")
    }
}
module trgt:
    snakefile: "../modules/trgt/trgt.smk"
    config: trgt_config
logger.debug(f"trgt_config: {trgt_config}")
use rule trgt_genotype from trgt as PacVar_trgt_genotype
use rule trgt_plot from trgt as PacVar_trgt_plot

centromere_outdir = f"{outdir}/repeat/centromere"

telomere_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/telomere/length",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "samples": samples,
    "comparisons": comparisons_flat,
    "bam_substring": "sorted_markdup",
    "assembly_dir": centromere_outdir,
    "genome": {"fasta": genome_ref.get("fasta"),
               "subtel_ref": genome_ref.get("subtel_ref")},
    "inputs": {
        "telseq": {
            "bam": {s: f"{outdir}/common/1_raw_data/{s}/{s}.bam" for s in samples},
        },
    },
    "Procedure": {
        "telogator2": config.get("Procedure", {}).get("telogator2"),
        "tidk": config.get("Procedure", {}).get("tidk")
    },
    "Params": {
        "telomere": config.get("Params", {}).get("telomere", {})
    },
}
module telomere:
    snakefile: "../modules/telomere/length/length.smk"
    config: telomere_config
logger.debug(f"telomere_config: {telomere_config}")
use rule telogator2_run from telomere as PacVar_telogator2_run
use rule assembly_telomere_scan from telomere as PacVar_assembly_telomere_scan
use rule read_density_telomere from telomere as PacVar_read_density_telomere
use rule tidk_init from telomere as PacVar_tidk_init
use rule tidk_scan from telomere as PacVar_tidk_scan
use rule read_density_combined from telomere as PacVar_read_density_combined
use rule telseq_telomere from telomere as PacVar_telseq_telomere
use rule telseq_combined from telomere as PacVar_telseq_combined
use rule telomere_ref_annot from telomere as PacVar_telomere_ref_annot
use rule telomere_depth_qc from telomere as PacVar_telomere_depth_qc

telomere_composition_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/telomere/composition",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "samples": samples,
    "inputs": {
        "composition": {
            "bam": {s: f"{gatk_prepare_config['outdir']}/{s}/{s}.sorted_markdup.bam" for s in samples},
        },
    },
    "Procedure": {},
    "Params": {"telomere": config.get("Params", {}).get("telomere", {})},
}
module telomere_composition:
    snakefile: "../modules/telomere/composition/composition.smk"
    config: telomere_composition_config
use rule composition_run from telomere_composition as PacVar_composition_run

telomere_regions_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/telomere/regions",
    "logdir": f"{logdir}/sample",
    "samples": samples,
    "inputs": {
        "regions": {
            "scan_tsv": {s: f"{outdir}/telomere/length/assembly_scan/{s}/{s}_assembly_telomere.tsv"
                         for s in samples},
        },
    },
    "Procedure": {},
    "Params": {"telomere": config.get("Params", {}).get("telomere", {})},
}
module telomere_regions:
    snakefile: "../modules/telomere/regions/regions.smk"
    config: telomere_regions_config
use rule regions_telomere from telomere_regions as PacVar_regions_telomere

hifiasm_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": "",
    "outdir": centromere_outdir,
    "logdir": logdir,
    "samples": samples,
    "inputs": {
        "hifiasm": {
            "bam": {s: f"{outdir}/common/1_raw_data/{s}/{s}.bam" for s in samples},
            "pbi": {s: f"{outdir}/common/1_raw_data/{s}/{s}.bam.pbi" for s in samples},
        },
    },
    "Params": {
        "hifiasm": config.get("Params", {}).get("hifiasm", {}),
    },
}
module hifiasm:
    snakefile: "../modules/hifiasm/hifiasm.smk"
    config: hifiasm_config
logger.debug(f"hifiasm_config: {hifiasm_config}")
use rule hifiasm_assemble from hifiasm as PacVar_hifiasm_assemble
use rule hifiasm_result from hifiasm as PacVar_hifiasm_result
use rule hifiasm_qc from hifiasm as PacVar_hifiasm_qc
use rule hifiasm_qc_result from hifiasm as PacVar_hifiasm_qc_result

centromere_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": centromere_outdir,
    "assembly_dir": hifiasm_config["outdir"],
    "logdir": logdir,
    "logdir_combine": f"{logdir}/group",
    "samples": samples,
    "Params": {
        "RepeatMasker": config.get("Params", {}).get("RepeatMasker", {}),
    },
}
module centromere:
    snakefile: "../modules/centromere/centromere.smk"
    config: centromere_config
logger.debug(f"centromere_config: {centromere_config}")
use rule * from centromere as PacVar_*

DECOIL_COV_DIR = f"{outdir}/coverage"

bamCoverage_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": DECOIL_COV_DIR,
    "logdir": logdir,
    "samples": samples,
    "bam_substring": "sorted_markdup",
    "bw_suffix": ".coverage.bw",
    "Procedure": {
        "bamCoverage": config.get("Procedure", {}).get("bamCoverage")
    },
    "Params": {
        "bamCoverage": config.get("Params", {}).get("bamCoverage", {})
    }
}
module bamCoverage:
    snakefile: "../modules/deeptools/bamCoverage.smk"
    config: bamCoverage_config
logger.debug(f"bamCoverage_config: {bamCoverage_config}")
use rule bamCoverage from bamCoverage as PacVar_bamCoverage

regionplot_params = config.get("Params", {}).get("regionplot", {})
regionplot_config = {
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/regionplot",
    "logdir": f"{logdir}/group",
    "samples": samples,
    "tracks": [{"label": "coverage", "dir": DECOIL_COV_DIR, "suffix": ".coverage.bw"}],
    "Params": {
        "regionplot": regionplot_params
    },
    "genome": {
        "gtf": genome_ref.get("gtf"),
    },
    "resources": config.get("resources", {}),
}
module regionplot:
    snakefile: "../modules/regionplot/regionplot.smk"
    config: regionplot_config
logger.debug(f"regionplot_config: {regionplot_config}")
use rule regionplot from regionplot as PacVar_regionplot
use rule regionplot_result from regionplot as PacVar_regionplot_result

decoil_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": gatk_prepare_config["outdir"],
    "outdir": f"{outdir}/eccdna",
    "logdir": logdir,
    "samples": samples,
    "bam_substring": "sorted_markdup",
    "vcf_dir": f"{outdir}/variation/germline_sv",
    "vcf_suffix": ".sv.vcf.gz",
    "bw_dir": DECOIL_COV_DIR,
    "bw_suffix": ".coverage.bw",
    "Procedure": {
        "decoil": config.get("Procedure", {}).get("decoil")
    },
    "Params": {
        "decoil": config.get("Params", {}).get("decoil", {}),
        "igv": config.get("Params", {}).get("igv", {})
    },
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "gtf": genome_ref.get("gtf")
    }
}
module decoil:
    snakefile: "../modules/decoil/decoil.smk"
    config: decoil_config
logger.debug(f"decoil_config: {decoil_config}")
use rule decoil_reconstruct from decoil as PacVar_decoil_reconstruct
use rule decoil_result from decoil as PacVar_decoil_result
use rule decoil_plot from decoil as PacVar_decoil_plot
use rule decoil_structure from decoil as PacVar_decoil_structure
use rule decoil_compare from decoil as PacVar_decoil_compare
use rule decoil_igv from decoil as PacVar_decoil_igv
use rule decoil_ucsc from decoil as PacVar_decoil_ucsc

eccdna_family_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/eccdna/analysis",
    "logdir": f"{logdir}/group",
    "logdir_combine": f"{logdir}/group",
    "samples": samples,
    "ecdna_dir": f"{decoil_config['outdir']}/sample",
    "genome": {
        "gtf": genome_ref.get("gtf"),
    },
    "Params": {
        "eccdna": {
            "family": config.get("Params", {}).get("eccdna", {}).get("family", {}),
        },
    },
}
module eccdna_family:
    snakefile: "../modules/eccdna/family/family.smk"
    config: eccdna_family_config
logger.debug(f"eccdna_family_config: {eccdna_family_config}")
use rule eccdna_family_cluster from eccdna_family as PacVar_eccdna_family_cluster
use rule eccdna_family_genes from eccdna_family as PacVar_eccdna_family_genes
use rule eccdna_family_figure from eccdna_family as PacVar_eccdna_family_figure

eccdna_repeat_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "outdir": f"{outdir}/eccdna/analysis",
    "logdir": f"{logdir}/group",
    "logdir_combine": f"{logdir}/group",
    "samples": samples,
    "ecdna_dir": f"{decoil_config['outdir']}/sample",
    "genome": {
        "fasta": genome_ref.get("fasta"),
        "rmsk_gtf": genome_ref.get("rmsk_gtf"),
        "fai": genome_ref.get("fai_index"),
    },
    "Params": {
        "eccdna": {
            "repeat": config.get("Params", {}).get("eccdna", {}).get("repeat", {}),
        },
    },
}
module eccdna_repeat:
    snakefile: "../modules/eccdna/repeat/repeat.smk"
    config: eccdna_repeat_config
logger.debug(f"eccdna_repeat_config: {eccdna_repeat_config}")
use rule eccdna_repeat_breakpoint from eccdna_repeat as PacVar_eccdna_repeat_breakpoint
use rule eccdna_repeat_body from eccdna_repeat as PacVar_eccdna_repeat_body
use rule eccdna_repeat_microhomology from eccdna_repeat as PacVar_eccdna_repeat_microhomology
use rule eccdna_repeat_figure from eccdna_repeat as PacVar_eccdna_repeat_figure

sv_params = config.get("Params", {}).get("sv", {})
_mei = sv_params.get("mei", {})
if isinstance(_mei.get("te_buckets"), dict):
    sv_params = {**sv_params, "mei": {**_mei,
                 "te_buckets": _mei["te_buckets"].get(default_genome, [])}}
sv_outdir = f"{outdir}/variation/germline_sv_analysis"

vep_outdir = f"{sv_outdir}/vep"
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
logger.debug(f"PacVar vep_config: {vep_config}")
use rule vep_annotate from vep as PacVar_vep_annotate

sv_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": pbsv_config["outdir"],
    "outdir": sv_outdir,
    "vep_outdir": f"{sv_outdir}/vep",
    "logdir": f"{logdir}/sample",
    "logdir_combine": f"{logdir}/group",
    "comparisons": comparisons_flat,
    "vcf_dir": pbsv_config["outdir"],
    "vcf_suffix": ".sv.vcf.gz",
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
logger.debug(f"sv_config: {sv_config}")
use rule sv_exp_specific_prepare from sv as PacVar_sv_exp_specific_prepare
use rule sv_exp_specific from sv as PacVar_sv_exp_specific
use rule sv_mei from sv as PacVar_sv_mei
use rule sv_tra_te from sv as PacVar_sv_tra_te
use rule sv_tra_bp_motif from sv as PacVar_sv_tra_bp_motif
use rule sv_tra_event_checkpoint from sv as PacVar_sv_tra_event_checkpoint
use rule sv_tra_bp_motif_strata from sv as PacVar_sv_tra_bp_motif_strata
use rule sv_tra_bp_motif_homer from sv as PacVar_sv_tra_bp_motif_homer
use rule sv_tra_bp_motif_figures from sv as PacVar_sv_tra_bp_motif_figures
use rule sv_exp_circos from sv as PacVar_sv_exp_circos
use rule sv_gene_model from sv as PacVar_sv_gene_model
use rule sv_diff_analysis from sv as PacVar_sv_diff_analysis
use rule sv_oncoprint from sv as PacVar_sv_oncoprint
use rule sv_result from sv as PacVar_sv_result

svgokegg_params = config.get("Params", {}).get("function", {}).get("sv_go_kegg", {})
sv_go_kegg_config = {
    "resources": config.get("resources", {}),
    "ROOT_DIR": ROOT_DIR,
    "OUTDIR_ROOT": outdir,
    "env": config.get("env", {}),
    "indir": f"{sv_outdir}/vep",
    "outdir": sv_outdir,
    "logdir": f"{logdir}/group",
    "comparisons": sv_config.get("comparisons", {}),
    "Params": {
        "function": {
            "sv_go_kegg": svgokegg_params,
        }
    },
}
module sv_go_kegg:
    snakefile: "../modules/function/sv_go_kegg/sv_go_kegg.smk"
    config: sv_go_kegg_config
logger.debug(f"PacVar sv_go_kegg config: {sv_go_kegg_config}")
use rule sv_go_kegg from sv_go_kegg as PacVar_sv_go_kegg
