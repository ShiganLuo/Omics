include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
indir = config.get("indir") or "output/raw_fastq"

rule soapnuke_filter_paired:
    input:
        fastq1 = indir + "/{sample_id}/{sample_id}_1.fq.gz",
        fastq2 = indir + "/{sample_id}/{sample_id}_2.fq.gz"
    output:
        clean_fastq1 = outdir + "/{sample_id}/{sample_id}_1.fq.gz",
        clean_fastq2 = outdir + "/{sample_id}/{sample_id}_2.fq.gz"
    log:
        logdir + "/{sample_id}/soapnuke_filter_paired.log"
    params:
        min_len = 15,
        low_qual = 0.2,
        max_n = 0.05,
        qual_type = 2,
        SOAPnuke = config.get('Procedure', {}).get('SOAPnuke') or 'SOAPnuke',
        workdir = lambda wildcards: f"{outdir}/{wildcards.sample_id}",
        clean_fastq1 = lambda wildcards: f"{wildcards.sample_id}_1.fq.gz",
        clean_fastq2 = lambda wildcards: f"{wildcards.sample_id}_2.fq.gz",
    conda:
        "SOAPnuke.yaml"
    container:
        sif("SOAPnuke.yaml", "soapnuke_filter_paired")
    threads: rule_res("soapnuke_filter_paired").get("threads", 8)
    benchmark: logdir + "/{sample_id}/soapnuke_filter_paired.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "soapnuke_filter_paired", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("soapnuke_filter_paired", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start soapnuke_filter_paired for sample {wildcards.sample_id} at {current_time}")

            sample_outdir = params.workdir
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"soapnuke_filter_paired_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"soapnuke_filter_paired.sh")

            cmd = [
                params.SOAPnuke, "filter",
                "-l", str(params.min_len),
                "-q", str(params.low_qual),
                "-n", str(params.max_n),
                "-1", input.fastq1,
                "-2", input.fastq2,
                "-C", params.clean_fastq1,
                "-D", params.clean_fastq2,
                "-Q", str(params.qual_type),
                "-o", sample_outdir,
                "-T", str(threads),
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
                f.write(f"mv {sample_outdir}/{params.clean_fastq1} {output.clean_fastq1}\n")
                f.write(f"mv {sample_outdir}/{params.clean_fastq2} {output.clean_fastq2}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"soapnuke_filter_paired for sample {wildcards.sample_id} completed")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"soapnuke_filter_paired for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule soapnuke_filter_single:
    input:
        fastq = indir + "/{sample_id}/{sample_id}.single.fq.gz"
    output:
        clean_fastq = outdir + "/{sample_id}/{sample_id}.single.fq.gz"
    log:
        logdir + "/{sample_id}/soapnuke_filter_single.log"
    params:
        min_len = 15,
        low_qual = 0.2,
        max_n = 0.05,
        qual_type = 2,
        SOAPnuke = config.get('Procedure', {}).get('SOAPnuke') or 'SOAPnuke',
        workdir = lambda wildcards: f"{outdir}/{wildcards.sample_id}",
        clean_fastq = lambda wildcards: f"{wildcards.sample_id}.single.fq.gz"
    conda:
        "SOAPnuke.yaml"
    container:
        sif("SOAPnuke.yaml", "soapnuke_filter_single")
    threads: rule_res("soapnuke_filter_single").get("threads", 8)
    benchmark: logdir + "/{sample_id}/soapnuke_filter_single.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "soapnuke_filter_single", input_size=input_size_named(input, 'fastq'),
            attempt=attempt).get("mem_mb", 8000),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("soapnuke_filter_single", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start soapnuke_filter_single for sample {wildcards.sample_id} at {current_time}")

            sample_outdir = params.workdir
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"soapnuke_filter_single_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"soapnuke_filter_single.sh")

            cmd = [
                params.SOAPnuke, "filter",
                "-l", str(params.min_len),
                "-q", str(params.low_qual),
                "-n", str(params.max_n),
                "-Q", str(params.qual_type),
                "-1", input.fastq,
                "-C", params.clean_fastq,
                "-o", sample_outdir,
                "-T", str(threads),
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
                f.write(f"mv {sample_outdir}/{params.clean_fastq} {output.clean_fastq}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"soapnuke_filter_single for sample {wildcards.sample_id} completed")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"soapnuke_filter_single for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule soapnuke_filter_paired_result:
    input:
        clean_fastq1 = outdir + "/{sample_id}/{sample_id}_1.fq.gz",
        clean_fastq2 = outdir + "/{sample_id}/{sample_id}_2.fq.gz",
rule soapnuke_filter_single_result:
    input:
        clean_fastq = outdir + "/{sample_id}/{sample_id}.single.fq.gz",
