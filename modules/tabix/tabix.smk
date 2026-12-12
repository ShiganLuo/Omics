include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

rule tabix_bgzip:
    input:
        vcf = indir + "/{sample_id}/{sample_id}.vcf"
    output:
        vcf_gz = outdir + "/{sample_id}/{sample_id}.vcf.gz",
        tbi = outdir + "/{sample_id}/{sample_id}.vcf.gz.tbi"
    log:
        logdir + "/{sample_id}/bgzip.log"
    benchmark: logdir + "/{sample_id}/bgzip.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "tabix_bgzip", input_size=input_size_named(input, 'vcf'),
            attempt=attempt).get("mem_mb", 8000),
    params:
        bgzip = config.get("Procedure", {}).get("bgzip") or "bgzip",
        tabix = config.get("Procedure", {}).get("tabix") or "tabix"
    conda:
        "tabix.yaml"
    container:
        sif("tabix.yaml", "tabix_bgzip")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("tabix_bgzip", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tabix_bgzip at {current_time}")
            logger.info(f"Start bgzip for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"bgzip_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"bgzip.sh")
            cmd1 = [
                params.bgzip, input.vcf,
                "-o", output.vcf_gz
            ]
            cmd2 = [
                params.tabix, "-p", "vcf", output.vcf_gz
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd1) + "\n")
                f.write(" ".join(cmd2) + "\n")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell("bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during tabix_bgzip: {e}\n")
            raise RuntimeError(f"Error occurred during tabix_bgzip: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tabix_bgzip finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule tabix_result:
    input:
        vcf_gz = outdir + "/{sample_id}/{sample_id}.vcf.gz",
        tbi = outdir + "/{sample_id}/{sample_id}.vcf.gz.tbi"
