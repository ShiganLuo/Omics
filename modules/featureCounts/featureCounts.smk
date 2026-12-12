include: "../common/common.smk"

indir = config.get("indir") or "output"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "./"
single_samples = config.get("single_samples", [])
paired_samples = config.get("paired_samples", [])

# need test
def get_bams_for_featureCounts_single(wildcards):
    logger.debug(f"[get_bams_for_featureCounts_single] called with wildcards: {wildcards}")
    bams = []
    suffix = config.get("bam_substring", "")
    suffix_str = f".{suffix}" if suffix else ""
    for sample_id in single_samples:
        bams.append(f"{indir}/{sample_id}/{sample_id}{suffix_str}.bam")
    if len(bams) == 0:
        raise ValueError(f"rule featureCounts_single_noMultiple didn't get any input bams")
    return bams

rule featureCounts_single_noMultiple:
    input:
        bams = get_bams_for_featureCounts_single
    output:
        outfile = outdir + "/all_single_featureCounts.tsv"
    log:
        logdir + "/featureCounts/featureCounts_single_noMultiple.log"
    conda:
        "featureCounts.yaml"
    container:
        sif("featureCounts.yaml", "featureCounts_single_noMultiple")
    threads: rule_res("featureCounts_single_noMultiple").get("threads", 10)
    benchmark: logdir + "/all/featureCounts/featureCounts_single_noMultiple.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "featureCounts_single_noMultiple", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        featureCounts = config.get('Procedure',{}).get('featureCounts') or 'featureCounts',
        gtf = config["genome"]["gtf"]
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("featureCounts_single_noMultiple", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start featureCounts_single_noMultiple at {current_time}")
            script = receipt_script(f"featureCounts_single_noMultiple_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(os.path.dirname(output.outfile), f"featureCounts_single_noMultiple.sh")
            os.makedirs(os.path.dirname(output.outfile), exist_ok=True)
            bams_str = " ".join(input.bams)
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"{params.featureCounts} -T {threads} -t exon -g gene_id -a {params.gtf} -o {output.outfile} {bams_str}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"featureCounts_single_noMultiple completed")
        except Exception as e:
            rule_logger.error(f"featureCounts_single_noMultiple failed: {e}\n")
            raise RuntimeError(f"featureCounts_single_noMultiple failed: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"featureCounts_single_noMultiple finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_bams_for_featureCounts_paired(wildcards):
    logger.debug(f"[get_bams_for_featureCounts_paired] called with wildcards: {wildcards}")
    bams = []
    suffix = config.get("bam_substring", "")
    suffix_str = f".{suffix}" if suffix else ""
    for sample_id in paired_samples:
        bams.append(f"{indir}/{sample_id}/{sample_id}{suffix_str}.bam")
    if len(bams) == 0:
        raise ValueError(f"rule featureCounts_paired_noMultiple didn't get any input bams")
    return bams

rule featureCounts_paired_noMultiple:
    input:
        bams = get_bams_for_featureCounts_paired
    output:
        outfile = outdir + "/all_paired_featureCounts.tsv",
    log:
        logdir + "/featureCounts/featureCounts_paired_noMultiple.log"
    conda:
        "featureCounts.yaml"
    container:
        sif("featureCounts.yaml", "featureCounts_paired_noMultiple")
    threads: rule_res("featureCounts_paired_noMultiple").get("threads", 10)
    benchmark: logdir + "/all/featureCounts/featureCounts_paired_noMultiple.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "featureCounts_paired_noMultiple", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        featureCounts = config.get('Procedure',{}).get('featureCounts') or 'featureCounts',
        gtf = config["genome"]["gtf"]
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("featureCounts_paired_noMultiple", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start featureCounts_paired_noMultiple at {current_time}")
            script = receipt_script(f"featureCounts_paired_noMultiple_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(os.path.dirname(output.outfile), f"featureCounts_paired_noMultiple.sh")
            os.makedirs(os.path.dirname(output.outfile), exist_ok=True)
            bams_str = " ".join(input.bams)
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write("/bin/bash\nset -euo pipefail\n")
                f.write(f"{params.featureCounts} -T {threads} -B -p --countReadPairs -t exon -g gene_id -a {params.gtf} -o {output.outfile} {bams_str}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"featureCounts_paired_noMultiple completed")
        except Exception as e:
            rule_logger.error(f"featureCounts_paired_noMultiple failed: {e}\n")
            raise RuntimeError(f"featureCounts_paired_noMultiple failed: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"featureCounts_paired_noMultiple finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule featureCounts_result:
    input:
        paired = outdir + "/all_paired_featureCounts.tsv",
        single = outdir + "/all_single_featureCounts.tsv"
    output:
        touch(outdir + "/featureCounts.done")
