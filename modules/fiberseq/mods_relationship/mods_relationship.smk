include: "../../common/common.smk"



outdir = config.get("outdir") or "fiberseq_analysis/mods_relationship"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
env = config.get("env", {})
formats = config.get("Params", {}).get("mods_relationship", {}).get("formats") or ["png"]
have_context = bool(config.get("genome", {}).get("tss_bed")) and bool(config.get("genome", {}).get("repeat_bed"))


def _group_bam_list(wildcards):
    """BAM paths of all samples in the two comparison groups (deduped)."""
    groups = config.get("Params", {}).get("mods_relationship", {}).get("groups") or {}
    bams = config.get("inputs", {}).get("mods_relationship", {}).get("bam") or {}
    out = []
    for samples_ in groups.values():
        for s in samples_:
            bam = bams.get(s)
            if bam and bam not in out:
                out.append(bam)
    return out


def _annotation_inputs(wildcards):
    """Optional context annotation BEDs (skipped features when absent)."""
    out = {}
    if config.get("genome", {}).get("tss_bed"):
        out["tss_bed"] = config.get("genome", {}).get("tss_bed")
    if config.get("genome", {}).get("repeat_bed"):
        out["te_bed"] = config.get("genome", {}).get("repeat_bed")
    return out


rule mods_relationship_run:
    """Per-CpG-dyad 5mC/5hmC extraction from jasmine MM/ML calls plus the
    relationship summary tables (global / window / context)."""
    input:
        unpack(_annotation_inputs),
        fasta = lambda wildcards: _require(config.get("genome", {}).get("fasta"),
                                           "genome.fasta", "mods_relationship"),
        fai = lambda wildcards: _require(config.get("genome", {}).get("fai_index"),
                                         "genome.fai_index", "mods_relationship"),
        bams = _group_bam_list,
    output:
        global_tsv = outdir + "/summary/global_stats.tsv",
        windows_tsv = outdir + "/summary/window_rates.tsv",
        context_tsv = outdir + "/summary/context_stats_long.tsv",
        manifest = outdir + "/data_manifest.tsv",
    log:
        logdir + "/mods_relationship/mods_relationship_run.log"
    threads: rule_res("mods_relationship_run").get("threads", 4)
    benchmark: logdir + "/mods_relationship/mods_relationship_run.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "mods_relationship_run", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "mods_relationship_run")
    params:
        script = ROOT_DIR + "/modules/fiberseq/mods_relationship/bin/mods_relationship_run.py",
        groups = config.get("Params", {}).get("mods_relationship", {}).get("groups") or {},
        bams = config.get("inputs", {}).get("mods_relationship", {}).get("bam") or {},
        tau = config.get("Params", {}).get("mods_relationship", {}).get("tau", 0.5),
        min_mapq = config.get("Params", {}).get("mods_relationship", {}).get("min_mapq", 20),
        win = config.get("Params", {}).get("mods_relationship", {}).get("win", 10000),
        min_obs = config.get("Params", {}).get("mods_relationship", {}).get("min_obs", 50),
        min_fibers = config.get("Params", {}).get("mods_relationship", {}).get("min_fibers", 20),
        force_rerun = config.get("Params", {}).get("mods_relationship", {}).get("force_rerun", False),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("mods_relationship_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start mods_relationship_run at {current_time}")
            out_dir = os.path.dirname(str(output.global_tsv))
            os.makedirs(out_dir, exist_ok=True)
            script = receipt_script(f"mods_relationship_run_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, "mods_relationship_run.sh")
            cmd = [
                "python", str(params.script),
                "--groups", json.dumps(params.groups),
                "--bams", json.dumps(params.bams),
                "--fasta", str(input.fasta),
                "--out", outdir,
                "--tau", str(params.tau),
                "--min-mapq", str(params.min_mapq),
                "--win", str(params.win),
                "--min-obs", str(params.min_obs),
                "--min-fibers", str(params.min_fibers),
                "--threads", str(threads),
                "--log", log_path,
            ]
            if getattr(input, "tss_bed", ""):
                cmd += ["--tss-bed", str(input.tss_bed)]
            if getattr(input, "te_bed", ""):
                cmd += ["--te-bed", str(input.te_bed)]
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
            rule_logger.error(f"Error occurred during mods_relationship_run: {e}\n")
            raise RuntimeError(f"Error occurred during mods_relationship_run: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info("mods_relationship_run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule mods_relationship_fig:
    """Relationship statistics and the six conclusion figures (ink-gated)."""
    input:
        global_tsv = outdir + "/summary/global_stats.tsv",
        windows_tsv = outdir + "/summary/window_rates.tsv",
        context_tsv = outdir + "/summary/context_stats_long.tsv",
    output:
        stats = outdir + "/summary/stats_summary.tsv",
        plots = [outdir + "/conclusion_figures/" + stem + "." + fmt
                 for stem in (["fig1_global_composition",
                               "fig2_m5c_5hmc_relationship",
                               "fig3_aging_delta",
                               "fig6_single_molecule"]
                              + (["fig4_context_5mc", "fig5_context_5hmc"] if have_context else []))
                 for fmt in formats],
    log:
        logdir + "/mods_relationship/mods_relationship_fig.log"
    threads: rule_res("mods_relationship_fig").get("threads", 2)
    benchmark: logdir + "/mods_relationship/mods_relationship_fig.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "mods_relationship_fig", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "mods_relationship_fig")
    params:
        script = ROOT_DIR + "/modules/fiberseq/mods_relationship/bin/mods_relationship_fig.py",
        groups = config.get("Params", {}).get("mods_relationship", {}).get("groups") or {},
        dpi = config.get("Params", {}).get("mods_relationship", {}).get("dpi", 200),
        win = config.get("Params", {}).get("mods_relationship", {}).get("win", 10000),
        min_obs = config.get("Params", {}).get("mods_relationship", {}).get("min_obs", 50),
        min_fibers = config.get("Params", {}).get("mods_relationship", {}).get("min_fibers", 20),
        min_cond_fibers = config.get("Params", {}).get("mods_relationship", {}).get("min_cond_fibers", 10),
        formats = formats,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("mods_relationship_fig", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start mods_relationship_fig at {current_time}")
            fig_dir = os.path.dirname(str(output.stats))
            os.makedirs(fig_dir, exist_ok=True)
            script = receipt_script(f"mods_relationship_fig_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, "mods_relationship_fig.sh")
            cmd = [
                "python", str(params.script),
                "--groups", json.dumps(params.groups),
                "--datadir", outdir,
                "--dpi", str(params.dpi),
                "--win", str(params.win),
                "--min-obs", str(params.min_obs),
                "--min-fibers", str(params.min_fibers),
                "--min-cond-fibers", str(params.min_cond_fibers),
                "--log", log_path,
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            if not have_context:
                cmd += ["--skip-context-figs"]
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
            rule_logger.error(f"Error occurred during mods_relationship_fig: {e}\n")
            raise RuntimeError(f"Error occurred during mods_relationship_fig: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info("mods_relationship_fig finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule mods_relationship_result:
    input:
        global_tsv = outdir + "/summary/global_stats.tsv",
        windows_tsv = outdir + "/summary/window_rates.tsv",
        context_tsv = outdir + "/summary/context_stats_long.tsv",
        manifest = outdir + "/data_manifest.tsv",
        stats = outdir + "/summary/stats_summary.tsv",
        plots = [outdir + "/conclusion_figures/" + stem + "." + fmt
                 for stem in (["fig1_global_composition",
                               "fig2_m5c_5hmc_relationship",
                               "fig3_aging_delta",
                               "fig6_single_molecule"]
                              + (["fig4_context_5mc", "fig5_context_5hmc"] if have_context else []))
                 for fmt in formats],
