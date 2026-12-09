include: "../../common/common.smk"

import json  # noqa: E402  (not in common.smk; groups/bams -> engine CLI JSON)


outdir = config.get("outdir", "fiberseq_analysis/telocen_norm")
logdir = config.get("logdir", "log")
ROOT_DIR = config.get("ROOT_DIR", ".")
env = config.get("env", {})

formats = config.get("Params", {}).get("fiberseq_telocen_norm", {}).get("fiberseq_telocen_norm_fig", {}).get("formats") or ["png"]
formats = [formats] if isinstance(formats, str) else formats


def _group_bam_list(wildcards):
    """BAM paths of all samples in the two comparison groups (deduped)."""
    groups = config.get("Params", {}).get("fiberseq_telocen_norm", {}).get("groups") or {}
    bams = config.get("inputs", {}).get("telocen_norm", {}).get("bam") or {}
    out = []
    for samples in groups.values():
        for s in samples:
            bam = bams.get(s)
            if bam and bam not in out:
                out.append(bam)
    return out


rule fiberseq_telocen_norm_run:
    """Depth-normalized telomere/centromere region metrics for two groups
    (fig2 data): region_normalized.tsv + class_diff_normalized.tsv."""
    input:
        regions = lambda wildcards: _require(config.get("genome", {}).get("telocen_bed"),
                                             "genome.telocen_bed",
                                             "fiberseq_telocen_norm"),
        bams = _group_bam_list,
    output:
        region_tsv = outdir + "/region_normalized.tsv",
        class_diff = outdir + "/class_diff_normalized.tsv",
    log:
        logdir + "/telocen_norm/fiberseq_telocen_norm_run.log"
    threads: rule_res("fiberseq_telocen_norm").get("threads", 16)
    benchmark: logdir + "/telocen_norm/fiberseq_telocen_norm_run.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_telocen_norm", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "fiberseq_telocen_norm_run")
    params:
        script = ROOT_DIR + "/modules/fiberseq/telocen_norm/bin/telocen_normalized.py",
        outdir = outdir,
        groups = config.get("Params", {}).get("fiberseq_telocen_norm", {}).get("groups") or {},
        bams = config.get("inputs", {}).get("telocen_norm", {}).get("bam") or {},
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_telocen_norm_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start fiberseq_telocen_norm_run at {current_time}")
            sample_outdir = os.path.dirname(str(output.region_tsv))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"fiberseq_telocen_norm_run_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, "fiberseq_telocen_norm_run.sh")
            cmd = [
                "python", str(params.script),
                "--regions", str(input.regions),
                "--outdir", params.outdir,
                "--threads", str(threads),
                "--groups", json.dumps(params.groups),
                "--bams", json.dumps(params.bams),
            ]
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
            rule_logger.error(f"Error occurred during fiberseq_telocen_norm_run: {e}\n")
            raise RuntimeError(f"Error occurred during fiberseq_telocen_norm_run: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"fiberseq_telocen_norm_run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule fiberseq_telocen_norm_fig:
    """fig2-style paired plot over region classes (depth-normalized)."""
    input:
        region_tsv = outdir + "/region_normalized.tsv",
    output:
        plots = [outdir + "/telocen_normalized." + fmt for fmt in formats],
    log:
        logdir + "/telocen_norm/fiberseq_telocen_norm_fig.log"
    threads: rule_res("fiberseq_telocen_norm").get("threads", 2)
    benchmark: logdir + "/telocen_norm/fiberseq_telocen_norm_fig.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_telocen_norm", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "fiberseq_telocen_norm_fig")
    params:
        script = ROOT_DIR + "/modules/fiberseq/telocen_norm/bin/plot_telocen_norm.py",
        out_base = outdir + "/telocen_normalized",
        groups = config.get("Params", {}).get("fiberseq_telocen_norm", {}).get("groups") or {},
        formats = formats,
        dpi = config.get("Params", {}).get("fiberseq_telocen_norm", {}).get("fiberseq_telocen_norm_fig", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_telocen_norm_fig", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start fiberseq_telocen_norm_fig at {current_time}")
            sample_outdir = os.path.dirname(str(output.plots[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"fiberseq_telocen_norm_fig_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, "fiberseq_telocen_norm_fig.sh")
            cmd = [
                "python", str(params.script),
                "--input", str(input.region_tsv),
                "--out-base", params.out_base,
                "--dpi", str(params.dpi),
                "--groups", json.dumps(params.groups),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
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
            rule_logger.error(f"Error occurred during fiberseq_telocen_norm_fig: {e}\n")
            raise RuntimeError(f"Error occurred during fiberseq_telocen_norm_fig: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"fiberseq_telocen_norm_fig finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule fiberseq_telocen_norm_result:
    input:
        region_tsv = outdir + "/region_normalized.tsv",
        class_diff = outdir + "/class_diff_normalized.tsv",
        plots = [outdir + "/telocen_normalized." + fmt for fmt in formats],
