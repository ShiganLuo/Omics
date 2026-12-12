include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
indir= config.get("indir") or "output/raw_fastq"
ROOT_DIR = config.get("ROOT_DIR") or "./"
samples = config.get("samples", [])

rule TEcount:
    input:
        bam = indir + "/{sample_id}/{sample_id}.bam"
    output:
        project = outdir + "/TEcount/{sample_id}.TEcount.cntTable"
    threads: rule_res("TEcount").get("threads", 2)
    benchmark: logdir + "/{sample_id}/TEcount.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "TEcount", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 32000),
    params:
        project = "{sample_id}.TEcount",
        outdir = outdir + "/TEcount",
        TE_gtf = lambda wildcards: config['genome']['TE_gtf'],
        gtf = lambda wildcards: config['genome']['gtf'],
        TEcount = config.get('Procedure',{}).get('TEcount') or 'TEcount'
    log:
        logdir + "/{sample_id}/TEcount.log"
    conda:
        "TEtranscripts.yaml"
    container:
        sif("TEtranscripts.yaml", "TEcount")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("TEcount", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start TEcount for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"TEcount_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(params.outdir, f"TEcount_{wildcards.sample_id}.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"{params.TEcount} --sortByPos --format BAM --mode multi \\\n")
                f.write(f"    -b {input.bam} --GTF {params.gtf} --TE {params.TE_gtf} \\\n")
                f.write(f"    --project {params.project} --outdir {params.outdir}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during TEcount for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred during TEcount for sample {wildcards.sample_id}: {e}")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"TEcount for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_cntTable_for_TEcount(wildcards):
    logger.debug(f"[get_cntTable_for_TEcount] called with wildcards: {wildcards}")
    cntTable = []
    for sample_id in samples:
        cntTable.append(f"{outdir}/TEcount/{sample_id}.TEcount.cntTable")

    if len(cntTable) == 0:
        raise ValueError(f"rule combine_TEcount didn't get any input files,samples:{samples}")
    return cntTable

rule combine_TEcount:
    input:
        fileList = get_cntTable_for_TEcount
    output:
        outfile = outdir + "/TEcount/all_TEcount.tsv"
    threads: rule_res("combine_TEcount").get("threads", 1)
    benchmark: logdir + "/TEtranscripts/combine_TEcount.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "combine_TEcount", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "TEtranscripts.yaml"
    container:
        sif("TEtranscripts.yaml", "combine_TEcount")
    params:
        combineTE = ROOT_DIR + "/modules/TEtranscripts/bin/combineTE.py",
        indir = outdir + "/TEcount"
    log:
        logdir + "/TEtranscripts/combine_TEcount.log"
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("combine_TEcount", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start combine_TEcount at {current_time}")
            script = receipt_script(f"combine_TEcount_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(params.indir, f"combine_TEcount.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"python {params.combineTE} -p TEcount -i {params.indir} -o {output.outfile}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during combine_TEcount: {e}")
            raise RuntimeError(f"Error occurred during combine_TEcount: {e}")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"combine_TEcount finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule TElocal:
    input:
        bam = indir + "/{sample_id}/{sample_id}.bam"
    output:
        project = outdir + "/TElocal/{sample_id}.TElocal.cntTable"
    log:
        logdir + "/{sample_id}/TElocal.log"
    params:
        project = "{sample_id}.TElocal",
        TE = lambda wildcards: config['genome']['TEind'],
        GTF = lambda wildcards: config['genome']['gtf'],
        TElocal = config.get('Procedure',{}).get('TElocal') or 'TElocal'
    threads: rule_res("TElocal").get("threads", 2)
    benchmark: logdir + "/{sample_id}/TElocal.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "TElocal", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "TEtranscripts.yaml"
    container:
        sif("TEtranscripts.yaml", "TElocal")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("TElocal", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start TElocal for sample {wildcards.sample_id} at {current_time}")
            outdir_local = os.path.dirname(str(output.project))
            script = receipt_script(f"TElocal_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir_local, f"TElocal_{wildcards.sample_id}.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"{params.TElocal} --sortByPos -b {input.bam} \\\n")
                f.write(f"    --GTF {params.GTF} --TE {params.TE} \\\n")
                f.write(f"    --project {params.project}\n")
                f.write(f"mv {params.project}.cntTable {output.project}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during TElocal for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred during TElocal for sample {wildcards.sample_id}: {e}")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"TElocal for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_cntTable_for_TElocal(wildcards):
    logger.debug(f"[get_cntTable_for_TElocal] called with wildcards: {wildcards}")
    cntTable = []
    for sample_id in samples:
        cntTable.append(f"{outdir}/TElocal/{sample_id}.TElocal.cntTable")

    if len(cntTable) == 0:
        raise ValueError(f"rule combine_TElocal didn't get any input files,samples:{samples}")
    return cntTable

rule combine_TElocal:
    input:
        fileList = get_cntTable_for_TElocal
    output:
        outfile = outdir + "/TElocal/all_TElocal.tsv"
    threads: rule_res("combine_TElocal").get("threads", 1)
    benchmark: logdir + "/TEtranscripts/combine_TElocal.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "combine_TElocal", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "TEtranscripts.yaml"
    container:
        sif("TEtranscripts.yaml", "combine_TElocal")
    params:
        combineTE = ROOT_DIR + "/modules/TEtranscripts/bin/combineTE.py",
        indir = outdir + "/TElocal"
    log:
        logdir + "/TEtranscripts/combine_TElocal.log"
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("combine_TElocal", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start combine_TElocal at {current_time}")
            script = receipt_script(f"combine_TElocal_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(params.indir, f"combine_TElocal.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"python {params.combineTE} -p TElocal -i {params.indir} -o {output.outfile}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during combine_TElocal: {e}")
            raise RuntimeError(f"Error occurred during combine_TElocal: {e}")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"combine_TElocal finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule TEtranscripts_result:
    input:
        TEcount = outdir + "/TEcount/all_TEcount.tsv",
        TElocal = outdir + "/TElocal/all_TElocal.tsv"
