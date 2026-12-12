include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
fasta = config.get("genome", {}).get("fasta")
fai = config.get("genome", {}).get("fai")
karyotype = config.get("Params", {}).get("trgt", {}).get("karyotype") or "XX"
repeat_bed = config.get("reference", {}).get("repeat_bed")
bam_substring = config.get("bam_substring") or ""

_formats_trgt_plot = config.get("Params", {}).get("trgt", {}).get("trgt_plot", {}).get("formats") or ["png"]
if isinstance(_formats_trgt_plot, str):
    _formats_trgt_plot = [_formats_trgt_plot]
_formats_trgt_result = config.get("Params", {}).get("trgt", {}).get("trgt_plot", {}).get("formats") or ["png"]
if isinstance(_formats_trgt_result, str):
    _formats_trgt_result = [_formats_trgt_result]

def get_input_for_trgt_genotype(wildcards):
    logger.info(f"trgt_genotype called with {wildcards}")
    in_dict = {}
    if bam_substring != "":
        in_dict["bam"] = os.path.join(indir, f"{wildcards.sample_id}/{wildcards.sample_id}." + bam_substring + ".bam")
        in_dict["bai"] = os.path.join(indir, f"{wildcards.sample_id}/{wildcards.sample_id}." + bam_substring + ".bam.bai")
    else:
        in_dict["bam"] = os.path.join(indir, f"{wildcards.sample_id}/{wildcards.sample_id}.bam")
        in_dict["bai"] = os.path.join(indir, f"{wildcards.sample_id}/{wildcards.sample_id}.bam.bai")
    in_dict["fasta"] = fasta
    in_dict["fai"] = fai
    in_dict["bed"] = repeat_bed
    return in_dict
rule trgt_genotype:
    input:
        unpack(get_input_for_trgt_genotype)
    output:
        vcf = outdir + "/genotype/{sample_id}/{sample_id}.trgt.vcf.gz",
        bam = outdir + "/genotype/{sample_id}/{sample_id}.trgt.spanning.sorted.bam"
    log:
        logdir + "/{sample_id}/trgt_genotype.log"
    threads: rule_res("trgt_genotype").get("threads", 4)
    benchmark: logdir + "/{sample_id}/trgt_genotype.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "trgt_genotype", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 32000),
    params:
        trgt = config.get("Procedure", {}).get("trgt") or "trgt",
        karyotype = karyotype,
        prefix = outdir + "/genotype/{sample_id}/{sample_id}.trgt"
    conda:
        "trgt.yaml"
    container:
        sif("trgt.yaml", "trgt_genotype")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("trgt_genotype", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start trgt_genotype at {current_time}")
            logger.info(f"Start trgt genotype for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"trgt_genotype_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/trgt_genotype.sh")
            cmd = [params.trgt, "genotype",
                "--num-threads", str(threads),
                "--genome", input.fasta,
                "--repeats", input.bed,
                "--karyotype", params.karyotype,
                "--reads", input.bam,
                "--output-prefix", params.prefix
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during trgt_genotype: {e}\n")
            raise RuntimeError(f"Error occurred during trgt_genotype: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"trgt_genotype finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_input_for_trgt_plot(wildcards):
    logger.debug(f"trgt_plot called with {wildcards}")
    in_dict = {}
    in_dict["vcf"] = os.path.join(outdir, f"genotype/{wildcards.sample_id}/{wildcards.sample_id}.trgt.vcf.gz")
    in_dict["bam"] = os.path.join(outdir, f"genotype/{wildcards.sample_id}/{wildcards.sample_id}.trgt.spanning.sorted.bam")
    if not fasta or not os.path.exists(fasta):
        raise ValueError(f"Fasta file {fasta} does not exist. Please check the configuration.")
    in_dict["fasta"] = fasta
    if not fai or not os.path.exists(fai):
        raise ValueError(f"FAI file {fai} does not exist. Please check the configuration.")
    in_dict["fai"] = fai
    if not repeat_bed or not os.path.exists(repeat_bed):
        raise ValueError(f"Repeat BED file {repeat_bed} does not exist. Please check the configuration.")
    in_dict["bed"] = repeat_bed
    return in_dict

rule trgt_plot:
    input:
        unpack(get_input_for_trgt_plot)
    output:
        plots = [outdir + "/plot/{sample_id}/{sample_id}.trgt.repeat." + fmt for fmt in _formats_trgt_plot],
    log:
        logdir + "/{sample_id}/trgt_plot.log"
    benchmark: logdir + "/{sample_id}/trgt_plot.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "trgt_plot", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    params:
        trgt = config.get("Procedure", {}).get("trgt") or "trgt",
        repeat_id = config.get("Params", {}).get("trgt", {}).get("repeat_id") or "HTT",
        formats = _formats_trgt_plot,
        out_base = outdir + "/plot/{sample_id}/{sample_id}.trgt.repeat",
    conda:
        "trgt.yaml"
    container:
        sif("trgt.yaml", "trgt_plot")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("trgt_plot", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start trgt_plot at {current_time}")
            logger.info(f"Start trgt plot for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"trgt_plot_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/trgt_plot.sh")
            cmd = [
                params.trgt, "plot",
                "--genome", input.fasta,
                "--repeats", input.bed,
                "--vcf", input.vcf,
                "--spanning-reads", input.bam,
                "--repeat-id", params.repeat_id,
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                for fmt in params.formats:
                    f.write(" ".join(cmd + ["--image", params.out_base + "." + str(fmt)]) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during trgt_plot: {e}\n")
            raise RuntimeError(f"Error occurred during trgt_plot: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"trgt_plot finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule trgt_result:
    input:
        vcf = outdir + "/genotype/{sample_id}/{sample_id}.trgt.vcf.gz",
        plots = [outdir + "/plot/{sample_id}/{sample_id}.trgt.repeat." + fmt for fmt in _formats_trgt_result],
