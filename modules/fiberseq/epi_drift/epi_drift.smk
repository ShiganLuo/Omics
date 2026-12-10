include: "../../common/common.smk"

import json  # noqa: E402  (not in common.smk; groups/bams -> engine CLI JSON)


outdir = config.get("outdir", "fiberseq_analysis/epi_drift")
logdir = config.get("logdir", "log")
ROOT_DIR = config.get("ROOT_DIR", ".")
env = config.get("env", {})
formats = config.get("Params", {}).get("epi_drift", {}).get("formats") or ["png"]


def _group_bam_list(wildcards):
    """BAM paths of all samples in the two comparison groups (deduped)."""
    groups = config.get("Params", {}).get("epi_drift", {}).get("groups") or {}
    bams = config.get("inputs", {}).get("epi_drift", {}).get("bam") or {}
    out = []
    for samples in groups.values():
        for s in samples:
            bam = bams.get(s)
            if bam and bam not in out:
                out.append(bam)
    return out


rule epi_drift:
    """Per-fiber m5CpG fraction variance over random windows for two groups
    (fig9 data + plot): epigenetic_drift_windows.tsv + epigenetic_drift.json +
    epigenetic_drift.<fmt>."""
    input:
        fai = lambda wildcards: _require(config.get("genome", {}).get("fai_index"),
                                         "genome.fai_index",
                                         "fiberseq_epi_drift"),
        bams = _group_bam_list,
    output:
        windows_tsv = outdir + "/epigenetic_drift_windows.tsv",
        summary_json = outdir + "/epigenetic_drift.json",
        plots = [outdir + "/epigenetic_drift." + fmt for fmt in formats],
    log:
        logdir + "/epi_drift/fiberseq_epi_drift_run.log"
    threads: rule_res("epi_drift").get("threads", 4)
    benchmark: logdir + "/epi_drift/fiberseq_epi_drift_run.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "epi_drift", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "epi_drift")
    params:
        script = ROOT_DIR + "/modules/fiberseq/epi_drift/bin/epi_drift.py",
        groups = config.get("Params", {}).get("epi_drift", {}).get("groups") or {},
        bams = config.get("inputs", {}).get("epi_drift", {}).get("bam") or {},
        win = config.get("Params", {}).get("epi_drift", {}).get("win", 5000),
        min_fibers = config.get("Params", {}).get("epi_drift", {}).get("min_fibers", 20),
        subsample = config.get("Params", {}).get("epi_drift", {}).get("subsample", 20),
        n_windows = config.get("Params", {}).get("epi_drift", {}).get("n_windows", 600),
        seed = config.get("Params", {}).get("epi_drift", {}).get("seed", 42),
        min_chrom_len = config.get("Params", {}).get("epi_drift", {}).get("min_chrom_len", 30000000),
        chrom_prefix = config.get("Params", {}).get("epi_drift", {}).get("chrom_prefix", ""),
        formats = formats,
        dpi = config.get("Params", {}).get("epi_drift", {}).get("dpi", 300),
        force_rerun = config.get("Params", {}).get("epi_drift", {}).get("force_rerun", False),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_epi_drift_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start fiberseq_epi_drift_run at {current_time}")
            sample_outdir = os.path.dirname(str(output.windows_tsv))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"fiberseq_epi_drift_run_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, "fiberseq_epi_drift_run.sh")
            cmd = [
                "python", str(params.script),
                "--fai", str(input.fai),
                "--windows-out", str(output.windows_tsv),
                "--summary-out", str(output.summary_json),
                "--out-base", outdir + "/epigenetic_drift",
                "--win", str(params.win),
                "--min-fibers", str(params.min_fibers),
                "--subsample", str(params.subsample),
                "--n-windows", str(params.n_windows),
                "--seed", str(params.seed),
                "--min-chrom-len", str(params.min_chrom_len),
                "--chrom-prefix", str(params.chrom_prefix),
                "--dpi", str(params.dpi),
                "--groups", json.dumps(params.groups),
                "--bams", json.dumps(params.bams),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            if params.force_rerun:
                cmd += ["--force-rerun"]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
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
            rule_logger.error(f"Error occurred during fiberseq_epi_drift_run: {e}\n")
            raise RuntimeError(f"Error occurred during fiberseq_epi_drift_run: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"fiberseq_epi_drift_run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule epi_drift_result:
    input:
        windows_tsv = outdir + "/epigenetic_drift_windows.tsv",
        summary_json = outdir + "/epigenetic_drift.json",
        plots = [outdir + "/epigenetic_drift." + fmt for fmt in formats],
