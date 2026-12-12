"""Fiber-seq module for single-molecule chromatin accessibility analysis.

Provides rules for:
  - ft_predict_m6a: Predict m6A modifications from PacBio HiFi kinetics
  - ft_add_nucleosomes: Add nucleosome calls to Fiber-seq BAM
  - ft_fire: Call Fiber-seq Inferred Regulatory Elements (FIREs)
  - ft_extract: Extract Fiber-seq data to BED/bigBed format

Requires fibertools-rs (ft) CLI tool.
See: https://fiberseq.github.io/
"""
include: "../../common/common.smk"

ROOT_DIR = config.get("ROOT_DIR") or "."
indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])

rule ft_predict_m6a:
    """Predict m6A positions from PacBio HiFi CCS BAM with kinetics.

    Input: PacBio CCS BAM with polymerase kinetics (IPD/PL) tags.
    Output: Fiber-seq BAM with m6A calls in MM/ML tags.
    """
    input:
        bam = indir + "/{sample_id}/{sample_id}.bam"
    output:
        bam = outdir + "/{sample_id}/{sample_id}.fiberseq.bam"
    log:
        logdir + "/{genome}/{sample_id}/ft_predict_m6a.log"
    threads: rule_res("ft_predict_m6a").get("threads", 16)
    benchmark: logdir + "/{genome}/{sample_id}/ft_predict_m6a.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "ft_predict_m6a", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "../fibertools.yaml"
    container:
        sif("../fibertools.yaml", "ft_predict_m6a")
    params:
        ft = config.get("Procedure", {}).get("fibertools") or "ft"
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("ft_predict_m6a", log_file=log_path)
        start_ts = time.time()
        try:
            rule_logger.info(f"Predicting m6A for sample {wildcards.sample_id}")
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            sample_outdir = os.path.join(outdir, wildcards.sample_id)
            os.makedirs(sample_outdir, exist_ok=True)
            command_script = receipt_script(f"ft_predict_m6a_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"ft_predict_m6a.sh")
            cmd = [
                params.ft, "predict-m6a",
                "-t", str(threads),
                input.bam,
                output.bam,
            ]
            with open(command_script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(command_script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"ft_predict_m6a finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule ft_add_nucleosomes:
    """Add nucleosome calls to Fiber-seq BAM with m6A predictions.

    Input: Fiber-seq BAM with m6A calls (from ft_predict_m6a or dorado).
    Output: Fiber-seq BAM with nucleosome and MSP calls added.
    """
    input:
        bam = outdir + "/{sample_id}/{sample_id}.fiberseq.bam"
    output:
        bam = outdir + "/{sample_id}/{sample_id}.fiberseq.nuc.bam"
    log:
        logdir + "/{genome}/{sample_id}/ft_add_nucleosomes.log"
    threads: rule_res("ft_add_nucleosomes").get("threads", 16)
    benchmark: logdir + "/{genome}/{sample_id}/ft_add_nucleosomes.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "ft_add_nucleosomes", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fibertools.yaml"
    container:
        sif("../fibertools.yaml", "ft_add_nucleosomes")
    params:
        ft = config.get("Procedure", {}).get("fibertools") or "ft"
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("ft_add_nucleosomes", log_file=log_path)
        start_ts = time.time()
        try:
            rule_logger.info(f"Adding nucleosomes for sample {wildcards.sample_id}")
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            sample_outdir = os.path.join(outdir, wildcards.sample_id)
            os.makedirs(sample_outdir, exist_ok=True)
            command_script = receipt_script(f"ft_add_nucleosomes_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"ft_add_nucleosomes.sh")
            cmd = [
                params.ft, "add-nucleosomes",
                "-t", str(threads),
                input.bam,
                output.bam,
            ]
            with open(command_script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(command_script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"ft_add_nucleosomes finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule ft_fire:
    """Call Fiber-seq Inferred Regulatory Elements (FIREs).

    Input: Fiber-seq BAM with m6A and nucleosome calls.
    Output: Fiber-seq BAM with FIRE calls in aq tags.
    """
    input:
        bam = outdir + "/{sample_id}/{sample_id}.fiberseq.nuc.bam"
    output:
        bam = outdir + "/{sample_id}/{sample_id}.fiberseq.fire.bam"
    log:
        logdir + "/{genome}/{sample_id}/ft_fire.log"
    threads: rule_res("ft_fire").get("threads", 8)
    benchmark: logdir + "/{genome}/{sample_id}/ft_fire.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "ft_fire", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fibertools.yaml"
    container:
        sif("../fibertools.yaml", "ft_fire")
    params:
        ft = config.get("Procedure", {}).get("fibertools") or "ft",
        is_ont = config.get("Params", {}).get("fibertools", {}).get("ft_fire", {}).get("ont", False)
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("ft_fire", log_file=log_path)
        start_ts = time.time()
        try:
            rule_logger.info(f"Calling FIREs for sample {wildcards.sample_id}")
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            sample_outdir = os.path.join(outdir, wildcards.sample_id)
            os.makedirs(sample_outdir, exist_ok=True)
            command_script = receipt_script(f"ft_fire_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"ft_fire.sh")
            cmd = [
                params.ft, "fire",
                input.bam,
                output.bam,
            ]
            if params.is_ont:
                cmd.extend(["--ont"])
            with open(command_script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(command_script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"ft_fire finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule ft_extract:
    """Extract Fiber-seq data to BED format.

    Input: Fiber-seq BAM with m6A, nucleosome, and optionally FIRE calls.
    Output: Compressed BED12 files for m6A, nucleosomes, MSPs, and FIREs.
    """
    input:
        bam = outdir + "/{sample_id}/{sample_id}.fiberseq.fire.bam"
    output:
        m6a = outdir + "/{sample_id}/{sample_id}.m6a.bed.gz",
        nuc = outdir + "/{sample_id}/{sample_id}.nuc.bed.gz",
        msp = outdir + "/{sample_id}/{sample_id}.msp.bed.gz",
        fire = outdir + "/{sample_id}/{sample_id}.fire.bed.gz",
    log:
        logdir + "/{genome}/{sample_id}/ft_extract.log"
    threads: rule_res("ft_extract").get("threads", 8)
    benchmark: logdir + "/{genome}/{sample_id}/ft_extract.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "ft_extract", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fibertools.yaml"
    container:
        sif("../fibertools.yaml", "ft_extract")
    params:
        ft = config.get("Procedure", {}).get("fibertools") or "ft"
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("ft_extract", log_file=log_path)
        start_ts = time.time()
        try:
            rule_logger.info(f"Extracting Fiber-seq data for sample {wildcards.sample_id}")
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            sample_outdir = os.path.join(outdir, wildcards.sample_id)
            os.makedirs(sample_outdir, exist_ok=True)
            command_script = receipt_script(f"ft_extract_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"ft_extract.sh")
            cmd = [
                params.ft, "extract",
                "-t", str(threads),
                "--m6a", output.m6a,
                "--nuc", output.nuc,
                "--msp", output.msp,
                "--fire", output.fire,
                input.bam,
            ]
            with open(command_script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(command_script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred: {e}")
            raise RuntimeError(f"Error occurred: {e}, you can check the log file {log_path} for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"ft_extract finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
