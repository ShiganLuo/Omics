include: "../common/common.smk"

indir = config.get("indir") or "output/raw_fastq"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
paired_samples = config.get("paired_samples", [])
single_samples = config.get("single_samples", [])
log_suffix = config.get("log_suffix", "txt")
# need test
def get_fastqc_input(wildcards):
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
    logger.debug(f"[get_fastqc_input] called with wildcards: {wildcards}")
    paired_r1 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_1.fq.gz"
    paired_r2 = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}_2.fq.gz"
    single = f"{indir}/{wildcards.sample_id}/{wildcards.sample_id}.single.fq.gz"

    if wildcards.sample_id in paired_samples:
        logger.debug(f"双端测序：{[paired_r1, paired_r2]}")
        logger.debug(f"双端测序：{[paired_r1, paired_r2]}")
        return [paired_r1, paired_r2]
    elif wildcards.sample_id in single_samples:
        logger.debug(f"单端测序：{[single]}")
        logger.debug(f"单端测序：{[single]}")
        return [single]
    else:
        logger.error(f"样本 {wildcards.sample_id} 未在 paired_samples 或 single_samples 中定义")
        raise ValueError(f"Sample {wildcards.sample_id} not defined in paired_samples or single_samples")

wildcard_constraints:
    sample_id = "[^/]+"

rule fastqc:
    input:
        get_fastqc_input
    output:
        outdir = directory(outdir + "/{sample_id}"),
        flag = outdir + "/{sample_id}/{sample_id}.fastqc." + log_suffix
    params:
        fastqc = config.get("Procedure", {}).get("fastqc") or "fastqc"
    threads: rule_res("fastqc").get("threads", 2)
    benchmark: logdir + "/{sample_id}/fastqc.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fastqc", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    log:
        log = logdir + "/{sample_id}/fastqc." + log_suffix
    conda:
        "fastqc.yaml"
    container:
        sif("fastqc.yaml", "fastqc")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fastqc", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start fastqc for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.join(outdir, wildcards.sample_id)
            os.makedirs(sample_outdir, exist_ok=True)

            cmd = [
                params.fastqc,
                "--threads", str(threads),
                "-o", output.outdir,
                "-t", str(threads),
            ] + list(input)

            script = receipt_script(f"fastqc_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"fastqc.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
                f.write(f"touch {output.flag}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"fastqc for sample {wildcards.sample_id} completed")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"fastqc for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
