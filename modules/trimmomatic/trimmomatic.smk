include: "../common/common.smk"

outdir = config.get("outdir") or "output"
indir = config.get("indir") or "output/raw_fastq"
logdir = config.get("logdir") or "log"


# neet for test
rule trimmomatic_Paired:
    input:
        fastq1 = indir + "/{sample_id}_1.fq.gz",
        fastq2 = indir + "/{sample_id}_2.fq.gz"
    output:
        fastq1 = outdir + "/{sample_id}/{sample_id}_1.fq.gz",
        fastq2 = outdir + "/{sample_id}/{sample_id}_2.fq.gz",
        report = outdir + "/{sample_id}/trimmomatic_report.txt"
    params:
        outdir = outdir,
        trimmomatic = config.get('Procedure',{}).get('trimmomatic') or 'trimmomatic',
        adapter = config.get("Params", {}).get("trimmomatic", {}).get("trimmomatic_Paired", {}).get("adapter_pe", None),
        cmd = lambda wildcards: (
            f"java -jar {config.get('Procedure',{}).get('trimmomatic')}"
            if str(config.get('Procedure',{}).get('trimmomatic')).endswith(".jar")
            else config.get('Procedure',{}).get('trimmomatic') or "trimmomatic"
        )
    threads: rule_res("trimmomatic_Paired").get("threads", 6)
    benchmark: logdir + "/{sample_id}/trimmomatic.benchmark.tsv",
    resources:
        mem_mb=rule_res("trimmomatic_Paired").get("mem_mb", 8000),
    conda:
        "trimmomatic.yaml"
    container:
        sif("trimmomatic.yaml", "trimmomatic_Paired")
    log:
        log = logdir + "/{sample_id}/trimmomatic.txt"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("trimmomatic_Paired", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start trimmomatic_Paired for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.join(params.outdir, wildcards.sample_id)
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"trimmomatic_Paired_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"trimmomatic_Paired.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"{params.cmd} PE -threads {threads} \\\n")
                f.write(f"    {input.fastq1} {input.fastq2} \\\n")
                f.write(f"    -summary {output.report} \\\n")
                f.write(f"    {output.fastq1} {params.outdir}/{wildcards.sample_id}/{wildcards.sample_id}_1.unpaired.fq.gz \\\n")
                f.write(f"    {output.fastq2} {params.outdir}/{wildcards.sample_id}/{wildcards.sample_id}_2.unpaired.fq.gz \\\n")
                f.write(f"    ILLUMINACLIP:{params.adapter}:2:30:10 \\\n")
                f.write(f"    LEADING:3 TRAILING:3 \\\n")
                f.write(f"    SLIDINGWINDOW:4:15 \\\n")
                f.write(f"    MINLEN:80 \\\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"trimmomatic_Paired for sample {wildcards.sample_id} completed")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"trimmomatic_Paired for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule trimmomatic_Single:
    input:
        fastq = indir + "/{sample_id}.single.fq.gz"
    output:
        fastq = outdir + "/{sample_id}/{sample_id}.single.fq.gz",
        report = outdir + "/{sample_id}/trimmomatic_report.txt"
    params:
        outdir = outdir,
        trimmomatic = config.get('Procedure',{}).get('trimmomatic') or 'trimmomatic',
        adapter = config.get("Params", {}).get("trimmomatic", {}).get("trimmomatic_Single", {}).get("adapter_se", None),
        cmd = lambda wildcards: (
            f"java -jar {config.get('Procedure',{}).get('trimmomatic')}"
            if str(config.get('Procedure',{}).get('trimmomatic')).endswith(".jar")
            else config.get('Procedure',{}).get('trimmomatic') or "trimmomatic"
        )
    threads: rule_res("trimmomatic_Single").get("threads", 6)
    benchmark: logdir + "/{sample_id}/trimmomatic.benchmark.tsv",
    resources:
        mem_mb=rule_res("trimmomatic_Single").get("mem_mb", 4000),
    conda:
        "trimmomatic.yaml"
    container:
        sif("trimmomatic.yaml", "trimmomatic_Single")
    log:
        log = logdir + "/{sample_id}/trimmomatic.txt"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("trimmomatic_Single", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start trimmomatic_Single for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.join(params.outdir, wildcards.sample_id)
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"trimmomatic_Single_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"trimmomatic_Single.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"{params.cmd} SE -threads {threads} \\\n")
                f.write(f"    {input.fastq} {output.fastq} \\\n")
                f.write(f"    -summary {output.report} \\\n")
                f.write(f"    ILLUMINACLIP:{params.adapter}:2:30:10 \\\n")
                f.write(f"    LEADING:3 TRAILING:3 \\\n")
                f.write(f"    SLIDINGWINDOW:4:15 \\\n")
                f.write(f"    MINLEN:80 \\\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"trimmomatic_Single for sample {wildcards.sample_id} completed")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"trimmomatic_Single for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
