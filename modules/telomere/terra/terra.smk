include: "../../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir_combine", config.get("logdir") or "log")
samples = config.get("samples", [])
_inputs = config.get("inputs", {}) or {}
_tel = config.get("Params", {}).get("telomere", {}) or {}
_terra = _tel.get("terra", {}) or {}
_tel_formats = _tel.get("formats") or ["png"]
if isinstance(_tel_formats, str):
    _tel_formats = [_tel_formats]


def get_terra_bams(wildcards=None):
    """All samples' RNA-seq BAMs (dict mode: inputs.terra.bam[sample]).

    Every configured sample must have an entry — never silently drop a
    sample; missing entries fail fast naming the config key and sample(s).
    """
    per = (_inputs.get("terra", {}) or {}).get("bam", {}) or {}
    missing = [s for s in samples if s not in per]
    if missing:
        raise ValueError(
            f"Missing reference file for telomere terra: set "
            f"'inputs.terra.bam' for sample(s) {missing} in the workflow "
            f"config JSON, then rerun.")
    return [per[s] for s in samples]


def get_terra_bais(wildcards=None):
    """Optional per-sample BAM index inputs (inputs.terra.bai[sample]).

    Declaring them keeps the alignment rule's .bai from being cleaned up as a
    temporary output before terra_run reads the BAM; missing entries are
    skipped (the engine still requires an index and will say so).
    """
    per = (_inputs.get("terra", {}) or {}).get("bai", {}) or {}
    return [per[s] for s in samples if s in per]


def get_terra_annotation(wildcards=None):
    """TERRA regions TSV built from the published CHM13 TERRA annotation."""
    return _require(_terra.get("annotation"),
                    "Params.telomere.terra.annotation", "telomere terra")


rule terra_run:
    """Quantify TERRA reads from RNA-seq BAMs on T2T-CHM13."""
    input:
        bams = get_terra_bams,
        bais = get_terra_bais,
        annotation = get_terra_annotation,
    output:
        regions = os.path.join(outdir, "terra_region_counts.tsv"),
        by_end = os.path.join(outdir, "terra_by_end.tsv"),
        summary = os.path.join(outdir, "terra_summary.tsv"),
        figure = [os.path.join(outdir, "terra_summary." + fmt)
                  for fmt in _tel_formats],
    log:
        logdir + "/telomere/terra_run.log"
    benchmark:
        logdir + "/telomere/terra_run.benchmark.tsv"
    params:
        script = os.path.join(ROOT_DIR, "modules/telomere/terra/bin/terra_quant.py"),
        outdir = outdir,
        samples = samples,
        stranded = _terra.get("stranded") or "no",
        min_mapq = 1 if _terra.get("min_mapq") is None else _terra.get("min_mapq"),
        per_end_mapq = (-1 if _terra.get("per_end_mapq") is None
                        else _terra.get("per_end_mapq")),
        comparisons = config.get("comparisons", {}) or {},
        formats = _tel_formats,
        dpi = _tel.get("dpi") or 300,
    threads: rule_res("terra_run").get("threads", 1)
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "terra_run", input_size=input_size_named(input, "bams"),
            attempt=attempt).get("mem_mb", 4000),
    conda: "../telomere.yaml"
    container:
        sif("../telomere.yaml", "terra_run")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("terra_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start telomere terra_run at {current_time}")
            os.makedirs(os.path.dirname(log_path), exist_ok=True)
            script = receipt_script(f"terra_run_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, "terra_run.sh")
            cmd = ["python", params.script,
                   "-o", params.outdir,
                   "-a", input.annotation,
                   "--stranded", params.stranded,
                   "--min-mapq", str(params.min_mapq),
                   "--per-end-mapq", str(params.per_end_mapq),
                   "--dpi", str(params.dpi)]
            for s, bam in zip(params.samples, input.bams):
                cmd += ["-s", f"{s}={bam}"]
            if params.comparisons:
                cmd += ["--design", json.dumps(params.comparisons, ensure_ascii=False)]
            for fmt in params.formats:
                cmd += ["-f", fmt]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during terra_run: {e}\n")
            raise RuntimeError(f"Error occurred during terra_run: {e}, check {log_path}\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"telomere terra_run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule terra_result:
    input:
        regions = os.path.join(outdir, "terra_region_counts.tsv"),
        by_end = os.path.join(outdir, "terra_by_end.tsv"),
        summary = os.path.join(outdir, "terra_summary.tsv"),
        figure = [os.path.join(outdir, "terra_summary." + fmt)
                  for fmt in _tel_formats],
