include: "../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
bam_substring = config.get("bam_substring") or ""
def get_input_for_pbsv_discover(wildcards):
    logger.info(f"pbsv_discover called with {wildcards}")
    in_dict = {}
    if bam_substring != "":
        in_dict["bam"] = os.path.join(indir, f"{wildcards.sample_id}/{wildcards.sample_id}." + bam_substring + ".bam")
        in_dict["bai"] = os.path.join(indir, f"{wildcards.sample_id}/{wildcards.sample_id}." + bam_substring + ".bai")
    else:
        in_dict["bam"] = os.path.join(indir, f"{wildcards.sample_id}/{wildcards.sample_id}.bam")
        in_dict["bai"] = os.path.join(indir, f"{wildcards.sample_id}/{wildcards.sample_id}.bai")
    return in_dict

rule pbsv_discover:
    input:
        unpack(get_input_for_pbsv_discover)
    output:
        svsig = outdir + "/{genome}/{sample_id}/{sample_id}.svsig.gz"
    log:
        logdir + "/{genome}/{sample_id}/pbsv_discover.log"
    threads: rule_res("pbsv_discover").get("threads", 4)
    benchmark: logdir + "/{genome}/{sample_id}/pbsv_discover.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "pbsv_discover", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    params:
        pbsv = config.get("Procedure", {}).get("pbsv") or "pbsv"
    conda:
        "../pbsv.yaml"
    container:
        sif("../pbsv.yaml", "pbsv_discover")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("pbsv_discover", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start pbsv_discover at {current_time}")
            logger.info(f"Start pbsv discover for sample {wildcards.sample_id} genome {wildcards.genome} at {current_time}")
            script = receipt_script(f"pbsv_discover_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.genome}/{wildcards.sample_id}/pbsv_discover.sh")
            cmd = [
                params.pbsv, "discover",
                "--num-threads", str(threads),
                input.bam,
                output.svsig
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell("bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during pbsv_discover: {e}\n")
            raise RuntimeError(f"Error occurred during pbsv_discover: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pbsv_discover finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule pbsv_call:
    input:
        svsig = outdir + "/{genome}/{sample_id}/{sample_id}.svsig.gz",
        fasta = lambda wildcards: config["genome"][wildcards.genome]["fasta"]
    output:
        vcf_gz = outdir + "/{genome}/{sample_id}/{sample_id}.sv.vcf.gz",
        tbi = outdir + "/{genome}/{sample_id}/{sample_id}.sv.vcf.gz.csi"
    log:
        logdir + "/{genome}/{sample_id}/pbsv_call.log"
    threads: rule_res("pbsv_call").get("threads", 8)
    benchmark: logdir + "/{genome}/{sample_id}/pbsv_call.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "pbsv_call", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    params:
        pbsv = config.get("Procedure", {}).get("pbsv") or "pbsv",
        bgzip = config.get("Procedure", {}).get("bgzip") or "bgzip",
        bcftools = config.get("Procedure", {}).get("bcftools") or "bcftools",
        vcf = lambda wildcards: outdir + f"/{wildcards.genome}/{wildcards.sample_id}/{wildcards.sample_id}.sv.vcf"
    conda:
        "../pbsv.yaml"
    container:
        sif("../pbsv.yaml", "pbsv_call")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("pbsv_call", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start pbsv_call at {current_time}")
            logger.info(f"Start pbsv call for sample {wildcards.sample_id} genome {wildcards.genome} at {current_time}")
            script = receipt_script(f"pbsv_call_{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.genome}/{wildcards.sample_id}/pbsv_call.sh")
            cmd1 = [
                params.pbsv, "call",
                "--num-threads", str(threads),
                input.fasta,
                input.svsig,
                params.vcf
            ]
            cmd2 = [
                params.bgzip, params.vcf,
                "-o", output.vcf_gz
            ]
            cmd3 = [
                params.bcftools, "index", output.vcf_gz
            ]
            cmd4 = [
                "rm", params.vcf
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd1) + "\n")
                f.write(" ".join(cmd2) + "\n")
                f.write(" ".join(cmd3) + "\n")
                f.write(" ".join(cmd4) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell("bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during pbsv_call: {e}\n")
            raise RuntimeError(f"Error occurred during pbsv_call: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pbsv_call finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule pbsv_result:
    input:
        vcf = outdir + "/{genome}/{sample_id}/{sample_id}.sv.vcf.gz",
        tbi = outdir + "/{genome}/{sample_id}/{sample_id}.sv.vcf.gz.csi"
