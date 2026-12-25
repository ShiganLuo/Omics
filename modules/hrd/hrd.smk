include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir", "log")
logdir_combine = config.get("logdir_combine", logdir)
pairs = config.get("pairs", {})
samples = list(pairs)
bam_substring = config.get("bam_substring") or ""
fasta = config.get("genome", {}).get("fasta")
fai = config.get("genome", {}).get("fai")
reference = config.get("Params", {}).get("hrd", {}).get("reference") or "grch38"
window = int(config.get("Params", {}).get("hrd", {}).get("window") or 50)
min_loh_mb = float(config.get("Params", {}).get("hrd", {}).get("min_loh_mb") or 15.0)
chroms = config.get("Params", {}).get("hrd", {}).get("chroms") or []
gc_wig = outdir + "/gc/gc" + str(window) + ".wig.gz"


def _bam(sample_id):
    if bam_substring != "":
        return os.path.join(indir, f"{sample_id}/{sample_id}." + bam_substring + ".bam")
    return os.path.join(indir, f"{sample_id}/{sample_id}.bam")


rule hrd_gc:
    """Reference GC-content wiggle (sequenza-utils gc_wiggle), run once per
    genome; every hrd_score shares the same wiggle."""
    input:
        fasta = fasta,
        fai = fai,
    output:
        gc = gc_wig,
    log:
        logdir_combine + "/hrd/hrd_gc.log"
    threads: rule_res("hrd_gc").get("threads", 1)
    benchmark: logdir_combine + "/hrd/hrd_gc.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "hrd_gc", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        script = os.path.join(ROOT_DIR, "modules", "hrd", "bin", "hrd.py"),
        python3 = config.get("Procedure", {}).get("python3") or "python3",
        sequenza_utils = config.get("Procedure", {}).get("sequenza-utils") or "sequenza-utils",
        window = window,
    conda:
        "hrd.yaml"
    container:
        sif("hrd.yaml", "hrd_gc")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("hrd_gc", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start hrd gc at {current_time}")
            gc_dir = os.path.dirname(str(output.gc))
            os.makedirs(gc_dir, exist_ok=True)
            script = receipt_script(f"hrd_gc_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(gc_dir, "hrd_gc.sh")
            cmd = [
                params.python3, params.script, "gc",
                "--fasta", str(input.fasta),
                "--window", str(params.window),
                "--out", str(output.gc),
                "--sequenza-utils", params.sequenza_utils,
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during hrd gc: {e}\n")
            raise RuntimeError(f"Error occurred during hrd gc: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"hrd gc finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule hrd_score:
    """HRD genomic-scar scores for one tumor sample against its matched normal
    (sequenza-utils bam2seqz + seqz_binning -> scarHRD)."""
    input:
        gc = gc_wig,
        tumor_bam = lambda wildcards: _bam(wildcards.sample_id),
        tumor_bai = lambda wildcards: _bam(wildcards.sample_id)[:-4] + ".bai",
        normal_bam = lambda wildcards: _bam(pairs[wildcards.sample_id]),
        normal_bai = lambda wildcards: _bam(pairs[wildcards.sample_id])[:-4] + ".bai",
        fasta = fasta,
        fai = fai,
    output:
        seqz = outdir + "/{sample_id}/{sample_id}.seqz.gz",
        hrd = outdir + "/{sample_id}/{sample_id}_hrd.tsv",
    log:
        logdir + "/{sample_id}/hrd_score.log"
    threads: rule_res("hrd_score").get("threads", 4)
    benchmark: logdir + "/{sample_id}/hrd_score.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "hrd_score", input_size=input_size_named(input, "tumor_bam"),
            attempt=attempt).get("mem_mb", 32000),
    params:
        script = os.path.join(ROOT_DIR, "modules", "hrd", "bin", "hrd.py"),
        python3 = config.get("Procedure", {}).get("python3") or "python3",
        rscript = config.get("Procedure", {}).get("Rscript") or "Rscript",
        sequenza_utils = config.get("Procedure", {}).get("sequenza-utils") or "sequenza-utils",
        reference = reference,
        window = window,
        min_loh_mb = min_loh_mb,
        chroms = chroms,
    conda:
        "hrd.yaml"
    container:
        sif("hrd.yaml", "hrd_score")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("hrd_score", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start hrd score for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.hrd))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"hrd_score_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"hrd_score_{wildcards.sample_id}.sh")
            cmd = [
                params.python3, params.script, "score",
                "--normal-bam", str(input.normal_bam),
                "--tumor-bam", str(input.tumor_bam),
                "--fasta", str(input.fasta),
                "--fai", str(input.fai),
                "--gc", str(input.gc),
                "--reference", str(params.reference),
                "--sample", str(wildcards.sample_id),
                "--outdir", sample_outdir,
                "--window", str(params.window),
                "--min-loh-mb", str(params.min_loh_mb),
                "--threads", str(threads),
                "--sequenza-utils", params.sequenza_utils,
                "--rscript", params.rscript,
            ]
            if params.chroms:
                cmd += ["--chroms", *[str(c) for c in params.chroms]]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during hrd score for sample {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during hrd score for sample {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"hrd score for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule hrd_summary:
    """Merge per-sample HRD tables into the cross-sample summary TSV."""
    input:
        hrd = expand(outdir + "/{sample_id}/{sample_id}_hrd.tsv", sample_id=samples),
    output:
        summary = outdir + "/hrd_summary.tsv",
    log:
        logdir_combine + "/hrd/hrd_summary.log"
    threads: rule_res("hrd_summary").get("threads", 1)
    benchmark: logdir_combine + "/hrd/hrd_summary.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "hrd_summary", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    params:
        script = os.path.join(ROOT_DIR, "modules", "hrd", "bin", "hrd.py"),
        python3 = config.get("Procedure", {}).get("python3") or "python3",
        pairs_json = json.dumps(pairs, ensure_ascii=False),
    conda:
        "hrd.yaml"
    container:
        sif("hrd.yaml", "hrd_summary")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("hrd_summary", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start hrd summary at {current_time}")
            summary_outdir = os.path.dirname(str(output.summary))
            os.makedirs(summary_outdir, exist_ok=True)
            script = receipt_script(f"hrd_summary_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(summary_outdir, "hrd_summary.sh")
            cmd = [
                params.python3, params.script, "summary",
                "--tables", *[str(t) for t in input.hrd],
                "--pairs", params.pairs_json,
                "--out", str(output.summary),
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during hrd summary: {e}\n")
            raise RuntimeError(f"Error occurred during hrd summary: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"hrd summary finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule hrd_result:
    input:
        gc = gc_wig,
        seqz = expand(outdir + "/{sample_id}/{sample_id}.seqz.gz", sample_id=samples),
        hrd = expand(outdir + "/{sample_id}/{sample_id}_hrd.tsv", sample_id=samples),
        summary = outdir + "/hrd_summary.tsv",
