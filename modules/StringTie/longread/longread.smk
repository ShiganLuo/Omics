include: "../../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
upstream_indir = config.get("upstream_indir") or config.get("indir") or "input"
merged_gtf = config.get("merged_gtf", outdir + "/stringtie_merged.gtf")

rule stringtie_lr_assemble:
    input:
        bam = upstream_indir + "/{sample_id}/{sample_id}.sorted.bam",
        gtf = config.get("genome", {}).get("gtf") or "/dev/null"
    output:
        gtf = outdir + "/raw/{sample_id}/{sample_id}.gtf"
    log:
        logdir + "/{sample_id}/stringtie_lr_assemble.log"
    threads: rule_res("stringtie_lr_assemble").get("threads", 8)
    benchmark: logdir + "/{sample_id}/stringtie_lr_assemble.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "stringtie_lr_assemble", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "../StringTie.yaml"
    container:
        sif("../StringTie.yaml", "stringtie_lr_assemble")
    params:
        stringtie = config.get("Procedure", {}).get("stringtie") or "stringtie"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("stringtie_lr_assemble", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start StringTie long-read assembly for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.gtf))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"stringtie_lr_assemble_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"stringtie_lr_assemble_{wildcards.sample_id}.sh")
            cmd = [
                params.stringtie, "-L",
                "-p", str(threads),
                "-G", input.gtf,
                "-o", output.gtf,
                input.bam
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during StringTie LR assembly for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error during StringTie LR assembly for sample {wildcards.sample_id}: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"StringTie long-read assembly for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule stringtie_lr_merge:
    input:
        gtfs = expand(outdir + "/raw/{sample_id}/{sample_id}.gtf", sample_id=samples)
    output:
        gtf = outdir + "/stringtie_merged.gtf"
    log:
        logdir + "/stringtie_lr_merge.log"
    benchmark: logdir + "/stringtie_lr_merge.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "stringtie_lr_merge", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../StringTie.yaml"
    container:
        sif("../StringTie.yaml", "stringtie_lr_merge")
    params:
        gtf = config.get("genome", {}).get("gtf") or "/dev/null",
        stringtie = config.get("Procedure", {}).get("stringtie") or "stringtie"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("stringtie_lr_merge", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start StringTie merge at {current_time}")
            script = receipt_script(f"stringtie_lr_merge_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"stringtie_lr_merge.sh")
            cmd = [params.stringtie, "--merge"] + list(input.gtfs) + ["-o", output.gtf, "-G", params.gtf]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during StringTie merge: {e}")
            raise RuntimeError(f"Error during StringTie merge: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"StringTie merge finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule stringtie_lr_quant:
    input:
        bam = upstream_indir + "/{sample_id}/{sample_id}.sorted.bam",
        gtf = config.get("genome", {}).get("gtf") or "/dev/null",
        merged_gtf = merged_gtf
    output:
        abund = outdir + "/{sample_id}/{sample_id}.gene_abund.tab",
        gtf = outdir + "/{sample_id}/{sample_id}.quant.gtf"
    log:
        logdir + "/{sample_id}/stringtie_lr_quant.log"
    threads: rule_res("stringtie_lr_quant").get("threads", 4)
    benchmark: logdir + "/{sample_id}/stringtie_lr_quant.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "stringtie_lr_quant", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../StringTie.yaml"
    container:
        sif("../StringTie.yaml", "stringtie_lr_quant")
    params:
        stringtie = config.get("Procedure", {}).get("stringtie") or "stringtie"
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("stringtie_lr_quant", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start StringTie quantification for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.gtf))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"stringtie_lr_quant_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"stringtie_lr_quant_{wildcards.sample_id}.sh")
            cmd = [
                params.stringtie, "-e", "-B", "-L",
                "-p", str(threads),
                "-G", input.merged_gtf,
                "-o", output.gtf,
                "-A", output.abund,
                input.bam
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during StringTie quantification for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error during StringTie quantification for sample {wildcards.sample_id}: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"StringTie quantification for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule stringtie_lr_result:
    input:
        merged_gtf = outdir + "/stringtie_merged.gtf",
        abund = expand(outdir + "/{sid}/{sid}.gene_abund.tab", sid=samples),
        quant_gtf = expand(outdir + "/{sid}/{sid}.quant.gtf", sid=samples)
