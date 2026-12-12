"""KARRseq chimeric STAR alignment (Kethoxal-Assisted RNA-RNA interaction).

Sub-module of modules/star: single-end STAR run tuned for chimeric (ligation)
junction recovery. Unlike star_align (modules/star/star.smk) the output contract
keeps STAR's raw names — the downstream karrseq module consumes
``<sid>_Chimeric.out.sam`` directly — and forces ``--chimOutType SeparateSAMold``
so that SAM is actually produced (STAR's default Junctions writes
``Chimeric.out.junctions`` instead).
"""

include: "../../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
star_index_dir = config.get("genome", {}).get("star_index_dir")
sample_fastqs = config.get("sample_fastqs") or {}



def star_fastq(wildcards):
    """Per-sample preprocessed FASTQ (seqprep-merged PE or raw SE, 形态三:
    subworkflow 传 sample_id → 完整路径字典,布局差异不进模块)。"""
    return sample_fastqs[wildcards.sample_id]


def star_genome_index(wildcards):
    """Prebuilt STAR index dir; _require runs at DAG build, not module parse."""
    return _require(star_index_dir, "genome.references.<genome>.star_index_dir", "star_chimeric")


rule star_chimeric_align:
    input:
        fastq = star_fastq,
        genome_index = star_genome_index,
    output:
        aligned = maybe_temp(outdir + "/{sample_id}/{sample_id}_Aligned.sortedByCoord.out.bam", "star"),
        chimeric = maybe_temp(outdir + "/{sample_id}/{sample_id}_Chimeric.out.sam", "star"),
        bai = maybe_temp(outdir + "/{sample_id}/{sample_id}_Aligned.sortedByCoord.out.bai", "star"),
    log:
        logdir + "/{sample_id}/STAR.log"
    threads: rule_res("star_chimeric_align").get("threads", 15)
    resources:
        mem_mb = rule_res("star_chimeric_align").get("mem_mb", 8000),
    conda:
        "../star.yaml"
    container:
        sif("../star.yaml", "star_chimeric_align")
    params:
        STAR = config.get("Procedure", {}).get("STAR") or "STAR",
        samtools = config.get("Procedure", {}).get("samtools") or "samtools",
        prefix = outdir + "/{sample_id}/{sample_id}",
        outFilterMultimapNmax = config.get("Params", {}).get("star", {}).get("star_chimeric_align", {}).get("outFilterMultimapNmax", 100),
        outSAMattributes = config.get("Params", {}).get("star", {}).get("star_chimeric_align", {}).get("outSAMattributes", "All"),
        alignIntronMin = config.get("Params", {}).get("star", {}).get("star_chimeric_align", {}).get("alignIntronMin", 1),
        scoreGapNoncan = config.get("Params", {}).get("star", {}).get("star_chimeric_align", {}).get("scoreGapNoncan", -4),
        scoreGapATAC = config.get("Params", {}).get("star", {}).get("star_chimeric_align", {}).get("scoreGapATAC", -4),
        chimSegmentMin = config.get("Params", {}).get("star", {}).get("star_chimeric_align", {}).get("chimSegmentMin", 15),
        chimJunctionOverhangMin = config.get("Params", {}).get("star", {}).get("star_chimeric_align", {}).get("chimJunctionOverhangMin", 15),
        limitOutSJcollapsed = config.get("Params", {}).get("star", {}).get("star_chimeric_align", {}).get("limitOutSJcollapsed", 10000000),
        limitIObufferSize = config.get("Params", {}).get("star", {}).get("star_chimeric_align", {}).get("limitIObufferSize", 1500000000),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("star_chimeric_align", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start STAR alignment for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.aligned))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"star_chimeric_align_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, "star_chimeric_align.sh")
            cmd = [
                params.STAR,
                "--runMode", "alignReads",
                "--runThreadN", str(threads),
                "--genomeDir", str(input.genome_index),
                "--readFilesIn", str(input.fastq),
                "--readFilesCommand", "zcat",
                "--outFileNamePrefix", f"{params.prefix}_",
                "--outFilterMultimapNmax", str(params.outFilterMultimapNmax),
                "--outSAMtype", "BAM", "SortedByCoordinate",
                "--outSAMattributes", params.outSAMattributes,
                "--alignIntronMin", str(params.alignIntronMin),
                "--scoreGapNoncan", str(params.scoreGapNoncan),
                "--scoreGapATAC", str(params.scoreGapATAC),
                "--chimSegmentMin", str(params.chimSegmentMin),
                "--chimJunctionOverhangMin", str(params.chimJunctionOverhangMin),
                "--chimOutType", "SeparateSAMold",
                "--outReadsUnmapped", "Fastq",
                "--limitOutSJcollapsed", str(params.limitOutSJcollapsed),
                "--limitIObufferSize", str(params.limitIObufferSize),
            ]
            cmd_index = [params.samtools, "index", "-@", str(threads), "-o", str(output.bai), str(output.aligned)]
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd_index) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during STAR alignment for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(
                f"Error during STAR alignment for sample {wildcards.sample_id}: {e}, "
                f"you can check the log file {log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"STAR alignment for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule star_chimeric_result:
    input:
        aligned = expand(outdir + "/{sample_id}/{sample_id}_Aligned.sortedByCoord.out.bam",
                         sample_id=sample_fastqs.keys()),
        chimeric = expand(outdir + "/{sample_id}/{sample_id}_Chimeric.out.sam",
                          sample_id=sample_fastqs.keys()),
