include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
fasta = config.get('genome',{}).get('fasta')
paired_samples = config.get('paired_samples', [])
single_samples = config.get('single_samples', [])
rule hisat2_index:
    input:
        fasta = fasta
    output:
        index = expand(
            outdir + "/index/genome.{idx}.ht2",
            idx = [1, 2, 3, 4, 5, 6, 7, 8]
        )
    threads: rule_res("hisat2_index").get("threads", 8)
    benchmark: logdir + "/index/hisat2_build.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "hisat2_index", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        prefix = outdir + "/index/genome",
        HISAT2_BUILD = config.get('Procedure',{}).get('hisat2-build') or 'hisat2-build'
    log:
        logdir + "/index/hisat2_build.log"
    conda:
        "hisat2.yaml"
    container:
        sif("hisat2.yaml", "hisat2_index")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="hisat2_index", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start hisat2 index at {current_time}")
            script = receipt_script(f"hisat2_index_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"index/hisat2_index.sh")
            cmd = [
                "mkdir", "-p", os.path.dirname(str(params.prefix))
            ]
            cmd_str = " ".join(cmd) + "\n"
            cmd2 = [
                str(params.HISAT2_BUILD),
                "-p", str(threads),
                str(input.fasta),
                str(params.prefix)
            ]
            cmd_str += " ".join(cmd2) + "\n"
            with open(script, 'w') as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(cmd_str)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"hisat2_index failed: {e}")
            raise RuntimeError(f"hisat2_index failed: {e}")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"hisat2 index finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_hisat2_index(wildcards):
    logger.debug(f"[get_hisat2_index] called with wildcards: {wildcards}")
    config_index_prefix = config.get('genome',{}).get('index_prefix') or None
    if config_index_prefix:
        first_file = f"{config_index_prefix}.1.ht2"
        if os.path.exists(first_file):
            return [f"{config_index_prefix}.{idx}.ht2" for idx in [1, 2, 3, 4, 5, 6, 7, 8]]
    return [outdir + f"/index/genome.{idx}.ht2" for idx in [1, 2, 3, 4, 5, 6, 7, 8]]

def get_alignment_input(wildcards):
    """
    function: Dynamically determines the input file type: paired-end or single-end sequencing.
    Based on the paired_samples and single_samples lists.This function is called in the star_align rule.

    param: 
        wildcards: Snakemake wildcards object containing the sample_id.
        paired_samples = ['sample1', 'sample2', ...]
        single_samples = ['sample3', 'sample4', ...]
    These lists must be defined in the Snakefile or config file.

    return: A list of input file paths for the STAR alignment step. 
    """
    logger.debug(f"[get_alignment_input] called with wildcards: {wildcards}")
    paired_r1 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_1.fq.gz"
    paired_r2 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_2.fq.gz"
    single = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}.single.fq.gz"

    if wildcards.sample_id in paired_samples:
        logger.info(f"双端测序：{[paired_r1, paired_r2]}")
        logger.info(f"双端测序：{[paired_r1, paired_r2]}")
        return [paired_r1, paired_r2]
    elif wildcards.sample_id in single_samples:
        logger.info(f"单端测序：{[single]}")
        logger.info(f"单端测序：{[single]}")
        return [single]
    else:
        logger.error(f"样本 {wildcards.sample_id} 未在 paired_samples 或 single_samples 中定义")
        raise ValueError(f"Sample {wildcards.sample_id} not defined in paired_samples or single_samples")

rule hisat2_align:
    input:
        fastq = get_alignment_input,
        index = get_hisat2_index
    output:
        outfile = maybe_temp(outdir + "/{sample_id}/{sample_id}.bam", "hisat2"),
        bai = maybe_temp(outdir + "/{sample_id}/{sample_id}.bam.bai", "hisat2"),
        splice = maybe_temp(outdir + "/{sample_id}/{sample_id}.splice.txt", "hisat2")
    log:
        logdir + "/{sample_id}/hisat2_align.log"
    threads: rule_res("hisat2_align").get("threads", 12)
    benchmark: logdir + "/{sample_id}/hisat2_align.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "hisat2_align", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 32000),
        io_bandwidth_mb_s = rule_res("hisat2_align").get("io_bandwidth_mb_s", 6),
    params:
        hisat2 = config.get('Procedure',{}).get('hisat2') or 'hisat2',
        samtools = config.get('Procedure',{}).get('samtools') or 'samtools',
        score_min = config.get('Params',{}).get('hisat2', {}).get('score_min') or "L,0,-0.2",
        no_spliced_alignment = config.get('Params',{}).get('hisat2', {}).get('no-spliced-alignment') or False,
        flag_params = config.get('Params',{}).get('hisat2', {}).get('flag_params') or "",
        k = config.get('Params',{}).get('hisat2', {}).get('k') or 5,
        unmapped_prefix = lambda wildcards: f"{outdir}/{wildcards.sample_id}/unmapped",
        index_prefix = lambda wildcards, input: input.index[0].rsplit('.', 2)[0],
        input_params = lambda wildcards, input: \
            f"-1 {input.fastq[0]} -2 {input.fastq[1]}" if len(input.fastq) == 2 else f"-U {input.fastq[0]}"
    conda:
        "hisat2.yaml"
    container:
        sif("hisat2.yaml", "hisat2_align")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("hisat2_align", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d.%H:%M:%S", time.localtime())
            sample_outdir = os.path.dirname(output.outfile)
            script = receipt_script(f"hisat2_align_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = f"{sample_outdir}/hisat2_align.sh"
            cmd1 = [
                f"{params.hisat2}",
                "-x", params.index_prefix,
                "--score-min", params.score_min,
                "-k", str(params.k),
                "--novel-splicesite-outfile", output.splice,
                "--un-conc-gz", params.unmapped_prefix,
                params.flag_params,
                params.input_params,
                "-p", str(threads),
            ]
            if params.no_spliced_alignment:
                cmd1.append("--no-spliced-alignment")
            cmd2 = [
                "|", f"{params.samtools}", "sort", "-@", str(threads), "-o", output.outfile
            ]
            cmd = cmd1 + cmd2
            with open(script, 'w') as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) +"\n")
                f.write(f"{params.samtools} index {output.outfile}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"hisat_align failed for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"histat_align failed: {e}")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"hisat2_align finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule hisat2_result:
    input:
        bam = outdir + "/{sample_id}/{sample_id}.bam"
