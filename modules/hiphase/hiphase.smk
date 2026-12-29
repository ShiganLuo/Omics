include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
fasta = config.get("genome", {}).get("fasta")
bam_dir = config.get("bam_dir", indir)
vcf_dir = config.get("vcf_dir", indir)
input_vcf_substring = config.get("input_vcf_substring") or ""
input_bam_substring = config.get("input_bam_substring") or ""
output_substring = config.get("output_substring") or ""
def get_input_for_hiphase_phase(wildcards):
    logger.info(f"hiphase_phase called with {wildcards}")
    in_dict = {}
    if input_bam_substring != "":
        in_dict["bam"] = os.path.join(bam_dir, f"{wildcards.sample_id}/{wildcards.sample_id}.{input_bam_substring}.bam")
        in_dict["bai"] = os.path.join(bam_dir, f"{wildcards.sample_id}/{wildcards.sample_id}.{input_bam_substring}.bai")
    else:
        in_dict["bam"] = os.path.join(bam_dir, f"{wildcards.sample_id}/{wildcards.sample_id}.bam")
        in_dict["bai"] = os.path.join(bam_dir, f"{wildcards.sample_id}/{wildcards.sample_id}.bam.bai")
    if input_vcf_substring != "":
        in_dict["vcf"] = os.path.join(vcf_dir, f"{wildcards.sample_id}/{wildcards.sample_id}.{input_vcf_substring}.vcf.gz")
        in_dict["csi"] = os.path.join(vcf_dir, f"{wildcards.sample_id}/{wildcards.sample_id}.{input_vcf_substring}.vcf.gz.csi")
    else:
        in_dict["vcf"] = os.path.join(vcf_dir, f"{wildcards.sample_id}/{wildcards.sample_id}.vcf.gz")
        in_dict["csi"] = os.path.join(vcf_dir, f"{wildcards.sample_id}/{wildcards.sample_id}.vcf.gz.csi")
    in_dict["fasta"] = fasta
    logger.info(f"hiphase_phase input for sample {wildcards.sample_id}: {in_dict}")
    return in_dict

rule hiphase_phase:
    input:
        unpack(get_input_for_hiphase_phase)
    output:
        vcf = outdir + "/{sample_id}/{sample_id}.phased.vcf.gz" if output_substring == "" else outdir + "/{sample_id}/{sample_id}." + output_substring + ".phased.vcf.gz",
        vcf_tbi = outdir + "/{sample_id}/{sample_id}.phased.vcf.gz.tbi" if output_substring == "" else outdir + "/{sample_id}/{sample_id}." + output_substring + ".phased.vcf.gz.tbi",
        bam = maybe_temp(
            outdir + "/{sample_id}/{sample_id}.phased.bam" if output_substring == ""
            else outdir + "/{sample_id}/{sample_id}." + output_substring + ".phased.bam",
            "hiphase"),
    log:
        logdir + "/{sample_id}/hiphase.log"
    threads: rule_res("hiphase_phase").get("threads", 8)
    benchmark: logdir + "/{sample_id}/hiphase.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "hiphase_phase", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 16000),
    params:
        hiphase = config.get("Procedure", {}).get("hiphase") or "hiphase",
    conda:
        "hiphase.yaml"
    container:
        sif("hiphase.yaml", "hiphase_phase")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("hiphase_phase", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start hiphase_phase at {current_time}")
            logger.info(f"Start hiphase for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"hiphase_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/hiphase.sh")
            cmd1 = [
                params.hiphase,
                "--threads", str(threads),
                "--reference", input.fasta,
                "--bam", input.bam,
                "--output-bam", output.bam,
                "--vcf", input.vcf,
                "--output-vcf", output.vcf
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd1) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell("bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during hiphase_phase: {e}\n")
            raise RuntimeError(f"Error occurred during hiphase_phase: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"hiphase_phase finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule hiphase_result:
    input:
        vcf = outdir + "/{sample_id}/{sample_id}.phased.vcf.gz" if output_substring == "" else outdir + "/{sample_id}/{sample_id}." + output_substring + ".phased.vcf.gz",
        vcf_tbi = outdir + "/{sample_id}/{sample_id}.phased.vcf.gz.tbi" if output_substring == "" else outdir + "/{sample_id}/{sample_id}." + output_substring + ".phased.vcf.gz.tbi",
        bam = outdir + "/{sample_id}/{sample_id}.phased.bam" if output_substring == "" else outdir + "/{sample_id}/{sample_id}." + output_substring + ".phased.bam"
