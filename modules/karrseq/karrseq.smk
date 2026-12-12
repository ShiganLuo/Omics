include: "../common/common.smk"


indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."


rule karrseq_chimeric_to_pairs:
    input:
        aligned = indir + "/{sample_id}/{sample_id}_Aligned.sortedByCoord.out.bam",
        chimeric = indir + "/{sample_id}/{sample_id}_Chimeric.out.sam"
    output:
        pairs = maybe_temp(outdir + "/{sample_id}/{sample_id}.txt.gz", "karrseq")
    log:
        logdir + "/{sample_id}/karrseq_chimeric_to_pairs.log"
    params:
        mapq = config.get("Params", {}).get("karrseq", {}).get("karrseq_chimeric_to_pairs", {}).get("mapq", 1),
        span = config.get("Params", {}).get("karrseq", {}).get("karrseq_chimeric_to_pairs", {}).get("span") or 0,
        script = os.path.join(ROOT_DIR, "modules/karrseq/bin/get_STAR_reads.py"),
        tmp1 = outdir + "/{sample_id}/{sample_id}.tmp1",
        tmp2 = outdir + "/{sample_id}/{sample_id}.tmp2"
    threads: rule_res("karrseq_chimeric_to_pairs").get("threads", 4)
    benchmark: logdir + "/{sample_id}/karrseq_chimeric_to_pairs.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "karrseq_chimeric_to_pairs", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "karrseq.yaml"
    container:
        sif("karrseq.yaml", "karrseq_chimeric_to_pairs")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("karrseq_chimeric_to_pairs", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start karrseq_chimeric_to_pairs at {current_time}")
            logger.info(f"Start KARRseq chimeric to pairs for sample {wildcards.sample_id} at {current_time}")
            script_file = receipt_script(f"karrseq_chimeric_to_pairs_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/karrseq_chimeric_to_pairs.sh")
            cmd_view = [
                "samtools", "view", input.aligned,
                "|", "python", params.script, "Aligned", str(params.mapq), str(params.span),
                ">", params.tmp1
            ]
            cmd_chimeric = [
                "cat", input.chimeric,
                "|", "python", params.script, "Chimeric", str(params.mapq), str(params.span),
                ">", params.tmp2
            ]
            cmd_merge = [
                "cat", params.tmp1, params.tmp2,
                "|", "sort", "-k2,2", "-k4,4", "-k3,3n", "-k5,5n", "-k10,10n", "-k11,11n",
                f"--parallel={threads}",
                "|", "gzip", "-c", ">", output.pairs
            ]
            cmd_cleanup = ["rm", params.tmp1, params.tmp2]
            with open(script_file, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd_view) + "\n")
                f.write(" ".join(cmd_chimeric) + "\n")
                f.write(" ".join(cmd_merge) + "\n")
                f.write(" ".join(cmd_cleanup) + "\n")
            shutil.copyfile(script_file, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell("bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during karrseq_chimeric_to_pairs: {e}\n")
            raise RuntimeError(f"Error occurred during karrseq_chimeric_to_pairs: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"karrseq_chimeric_to_pairs finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule karrseq_remove_duplicates:
    input:
        pairs = outdir + "/{sample_id}/{sample_id}.txt.gz"
    output:
        dedup = maybe_temp(outdir + "/{sample_id}/{sample_id}.dedup.txt.gz", "karrseq"),
        bed = outdir + "/{sample_id}/{sample_id}.dedup.bed",
        pairs_gz = outdir + "/{sample_id}/{sample_id}.dedup.pairs.gz"
    log:
        logdir + "/{sample_id}/karrseq_remove_duplicates.log"
    benchmark: logdir + "/{sample_id}/karrseq_remove_duplicates.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "karrseq_remove_duplicates", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        mapq = config.get("Params", {}).get("karrseq", {}).get("karrseq_remove_duplicates", {}).get("mapq", 1),
        dedup_script = os.path.join(ROOT_DIR, "modules/karrseq/bin/remove_duplicates.py"),
        bed_script = os.path.join(ROOT_DIR, "modules/karrseq/bin/pairs_to_bed.py"),
        todedup = "dedup"
    conda:
        "karrseq.yaml"
    container:
        sif("karrseq.yaml", "karrseq_remove_duplicates")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("karrseq_remove_duplicates", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start karrseq_remove_duplicates at {current_time}")
            logger.info(f"Start KARRseq dedup for sample {wildcards.sample_id} at {current_time}")
            script_file = receipt_script(f"karrseq_dedup_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/karrseq_dedup.sh")
            cmd_dedup = [
                "zcat", input.pairs,
                "|", "python", params.dedup_script, params.todedup,
                "|", "gzip", "-c", ">", output.dedup
            ]
            cmd_bed = [
                "zcat", output.dedup,
                "|", "python", params.bed_script, str(params.mapq),
                ">", output.bed
            ]
            cmd_pairs = [
                "zcat", output.dedup,
                "|", "cut", "-f1-7",
                "|", "bgzip", "-c", ">", output.pairs_gz
            ]
            cmd_index = ["pairix", output.pairs_gz]
            with open(script_file, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd_dedup) + "\n")
                f.write(" ".join(cmd_bed) + "\n")
                f.write(" ".join(cmd_pairs) + "\n")
                f.write("sleep 120\n")
                f.write(" ".join(cmd_index) + "\n")
            shutil.copyfile(script_file, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell("bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during karrseq_remove_duplicates: {e}\n")
            raise RuntimeError(f"Error occurred during karrseq_remove_duplicates: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"karrseq_remove_duplicates finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule karrseq_ligation:
    input:
        dedup = outdir + "/{sample_id}/{sample_id}.dedup.txt.gz"
    output:
        pairs_gz = outdir + "/{sample_id}/{sample_id}.dedup.ligation.pairs.gz"
    log:
        logdir + "/{sample_id}/karrseq_ligation.log"
    threads: rule_res("karrseq_ligation").get("threads", 4)
    benchmark: logdir + "/{sample_id}/karrseq_ligation.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "karrseq_ligation", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "karrseq.yaml"
    container:
        sif("karrseq.yaml", "karrseq_ligation")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("karrseq_ligation", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start karrseq_ligation at {current_time}")
            logger.info(f"Start KARRseq ligation for sample {wildcards.sample_id} at {current_time}")
            script_file = receipt_script(f"karrseq_ligation_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/karrseq_ligation.sh")
            cmd_awk1 = [
                "zcat", input.dedup,
                "|", "awk", "'{print $1\"\\t\"$2\"\\t\"$3+$10\"\\t\"$4\"\\t\"$5\"\\t\"$6\"\\t\"$7}'"
            ]
            cmd_awk2 = [
                "|", "awk", "'{if($2==$4){if($3>$5){print $1\"\\t\"$4\"\\t\"$5\"\\t\"$2\"\\t\"$3\"\\t\"$7\"\\t\"$6}else{print $0}}else{print $0}}'"
            ]
            cmd_sort = [
                "|", "sort", "-k2,2", "-k4,4", "-k3,3n", "-k5,5n", f"--parallel={threads}"
            ]
            cmd_bgzip = ["|", "bgzip", "-c", ">", output.pairs_gz]
            cmd_index = ["pairix", output.pairs_gz]
            with open(script_file, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd_awk1 + cmd_awk2 + cmd_sort + cmd_bgzip) + "\n")
                f.write("sleep 60\n")
                f.write(" ".join(cmd_index) + "\n")
            shutil.copyfile(script_file, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell("bash {plain_script} >> {log} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during karrseq_ligation: {e}\n")
            raise RuntimeError(f"Error occurred during karrseq_ligation: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"karrseq_ligation finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule karrseq_result:
    input:
        pairs_gz = outdir + "/{sample_id}/{sample_id}.dedup.ligation.pairs.gz"
