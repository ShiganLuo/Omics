include: "../common/common.smk"


_fumitools_bin_dir = os.path.join(ROOT_DIR, "modules", "fumitools", "bin")
if _fumitools_bin_dir not in sys.path:
    sys.path.insert(0, _fumitools_bin_dir)
from detect_umi import has_umi_in_header
indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
paired_samples = config.get("paired_samples", [])


rule fumitools_copy_umi_paired:
    """Copy UMI from read sequence into FASTQ header."""
    input:
        r1 = indir + "/{sample_id}_1.fq.gz",
        r2 = indir + "/{sample_id}_2.fq.gz",
    output:
        r1 = maybe_temp(outdir + "/{sample_id}/{sample_id}_1.umi.fq.gz", "fumitools"),
        r2 = maybe_temp(outdir + "/{sample_id}/{sample_id}_2.umi.fq.gz", "fumitools"),
    log:
        logdir + "/{sample_id}/fumitools_copy_umi.log"
    params:
        fumi_tools = config.get("Procedure", {}).get("fumitools") or "fumi_tools",
        umi_length = config.get("Params", {}).get("fumitools", {}).get("fumitools_copy_umi_paired", {}).get("umi_length", None),
        tag_umi = config.get("Params", {}).get("fumitools", {}).get("fumitools_copy_umi_paired", {}).get("tag_umi", False),
    threads: rule_res("fumitools_copy_umi_paired").get("threads", 4)
    benchmark: logdir + "/{sample_id}/fumitools_copy_umi.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fumitools_copy_umi_paired", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "fumitools.yaml"
    container:
        sif("fumitools.yaml", "fumitools_copy_umi_paired")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger = setup_logger(logger_name="fumitools_copy_umi_paired", log_file=log_path)
            if has_umi_in_header(input.r1):
                rule_logger.info(f"UMI already detected in header for {wildcards.sample_id}, symlinking inputs to outputs.")
                os.makedirs(os.path.dirname(output.r1), exist_ok=True)
                for src, dst in [(input.r1, output.r1), (input.r2, output.r2)]:
                    if os.path.exists(dst) or os.path.islink(dst):
                        os.remove(dst)
                    os.symlink(os.path.abspath(src), dst)
                rule_logger.info(f"Symlinked {input.r1} -> {output.r1}")
                rule_logger.info(f"Symlinked {input.r2} -> {output.r2}")
            else:
                script_path = receipt_script(f"fumitools_copy_umi_{wildcards.sample_id}_{current_time}.sh")
                plain_script = os.path.join(outdir, f"{wildcards.sample_id}/fumitools_copy_umi.sh")
                cmd = [
                    params.fumi_tools, "copy_umi",
                    "-i", input.r1,
                    "-I", input.r2,
                    "-o", output.r1,
                    "-O", output.r2,
                    "--threads", str(threads),
                ]
                if params.umi_length:
                    cmd += ["--umi-length", str(params.umi_length)]
                else:
                    rule_logger.error(f"UMI length must be specified for fumitools_copy_umi_paired for sample {wildcards.sample_id}.")
                    raise ValueError(f"UMI length must be specified for fumitools_copy_umi_paired for sample {wildcards.sample_id}.")
                if params.tag_umi:
                    cmd += ["--tag-umi"]

                with open(script_path, "w") as f:
                    f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                    f.write(" ".join(cmd) + "\n")
                shutil.copyfile(script_path, plain_script)
                if SCRIPT_ONLY:
                    script_only_touch(output)
                else:
                    shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            raise

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"fumitools_copy_umi_paired finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule fumitools_copy_umi_single:
    input:
        r1 = indir + "/{sample_id}.single.fq.gz",
    output:
        r1 = maybe_temp(outdir + "/{sample_id}/{sample_id}.umi.single.fq.gz", "fumitools"),
    log:
        logdir + "/{sample_id}/fumitools_copy_umi.log"
    params:
        fumi_tools = config.get("Procedure", {}).get("fumitools") or "fumi_tools",
        umi_length = config.get("Params", {}).get("fumitools", {}).get("fumitools_copy_umi_single", {}).get("umi_length", None),
        tag_umi = config.get("Params", {}).get("fumitools", {}).get("fumitools_copy_umi_single", {}).get("tag_umi", False),
    threads: rule_res("fumitools_copy_umi_single").get("threads", 4)
    benchmark: logdir + "/{sample_id}/fumitools_copy_umi.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fumitools_copy_umi_single", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "fumitools.yaml"
    container:
        sif("fumitools.yaml", "fumitools_copy_umi_single")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger = setup_logger(logger_name="fumitools_copy_umi_single", log_file=log_path)
            if has_umi_in_header(input.r1):
                rule_logger.info(f"UMI already detected in header for {wildcards.sample_id}, symlinking input to output.")
                os.makedirs(os.path.dirname(output.r1), exist_ok=True)
                if os.path.exists(output.r1) or os.path.islink(output.r1):
                    os.remove(output.r1)
                os.symlink(os.path.abspath(input.r1), output.r1)
                rule_logger.info(f"Symlinked {input.r1} -> {output.r1}")
            else:
                script_path = receipt_script(f"fumitools_copy_umi_{wildcards.sample_id}_{current_time}.sh")
                plain_script = os.path.join(outdir, f"{wildcards.sample_id}/fumitools_copy_umi.sh")
                cmd = [
                    params.fumi_tools, "copy_umi",
                    "-i", input.r1,
                    "-o", output.r1,
                    "--threads", str(threads),
                ]
                if params.umi_length:
                    cmd += ["--umi-length", str(params.umi_length)]
                else:
                    rule_logger.error(f"UMI length must be specified for fumitools_copy_umi_single for sample {wildcards.sample_id}.")
                    raise ValueError(f"UMI length must be specified for fumitools_copy_umi_single for sample {wildcards.sample_id}.")
                if params.tag_umi:
                    cmd += ["--tag-umi"]
                with open(script_path, "w") as f:
                    f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                    f.write(" ".join(cmd) + "\n")
                shutil.copyfile(script_path, plain_script)
                if SCRIPT_ONLY:
                    script_only_touch(output)
                else:
                    shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            raise

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"fumitools_copy_umi_single finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule fumitools_dedup:
    """Deduplicate BAM reads based on UMI and mapping position."""
    input:
        bam = outdir + "/{sample_id}/{sample_id}.sorted.bam",
    output:
        bam = maybe_temp(outdir + "/{sample_id}/{sample_id}.dedup.bam", "fumitools"),
    log:
        logdir + "/{sample_id}/fumitools_dedup.log"
    params:
        fumi_tools = config.get("Procedure", {}).get("fumitools") or "fumi_tools",
        memory = config.get("Params", {}).get("fumitools", {}).get("fumitools_dedup", {}).get("memory") or "3G",
        start_only = config.get("Params", {}).get("fumitools", {}).get("fumitools_dedup", {}).get("start_only", False),
    threads: rule_res("fumitools_dedup").get("threads", 4)
    benchmark: logdir + "/{sample_id}/fumitools_dedup.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fumitools_dedup", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "fumitools.yaml"
    container:
        sif("fumitools.yaml", "fumitools_dedup")
    run:
        log_path = str(log)
        rule_logger = setup_logger("fumitools_dedup", log_file=log_path)
        open(log_path, "a").close()
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            script_path = receipt_script(f"fumitools_dedup_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/fumitools_dedup.sh")

            cmd = [
                params.fumi_tools, "dedup",
                "-i", input.bam,
                "-o", output.bam,
                "--threads", str(threads),
                "--memory", params.memory,
            ]
            if wildcards.sample_id in paired_samples:
                cmd += ["--paired"]
            if params.start_only:
                cmd += ["--start-only"]

            with open(script_path, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            raise


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"fumitools_dedup finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule fumitools_copy_umi_result:
    input:
        r1 = outdir + "/{sample_id}/{sample_id}_1.umi.fq.gz",
rule fumitools_dedup_result:
    input:
        bam = outdir + "/{sample_id}/{sample_id}.dedup.bam",
