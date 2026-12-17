include: "../../common/common.smk"



outdir = config.get("outdir") or "fiberseq_analysis/epi_drift"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
env = config.get("env", {})
formats = config.get("Params", {}).get("epi_drift", {}).get("formats") or ["png"]
mods = config.get("Params", {}).get("epi_drift", {}).get("mod") or ["5mC"]
if isinstance(mods, str):
    mods = [mods]
MOD_TAGS = {"5mC": "_5mC", "5hmC": "_5hmC", "5mC+5hmC": "_5mC_5hmC"}
mod_tags = [MOD_TAGS.get(m, "_" + m) for m in mods]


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
    """Per-fiber CpG-modification fraction variance over random windows for
    two groups (fig9 data + plot), one result set per entry of
    Params.epi_drift.mod (5mC default / 5hmC / 5mC+5hmC):
    epigenetic_drift{tag}_windows.tsv + epigenetic_drift{tag}.json +
    epigenetic_drift{tag}.<fmt> (tag _5mC / _5hmC / _5mC_5hmC — every
    mod is labelled in the output basenames)."""
    input:
        fai = lambda wildcards: _require(config.get("genome", {}).get("fai_index"),
                                         "genome.fai_index",
                                         "epi_drift"),
        bams = _group_bam_list,
    output:
        windows_tsv = [outdir + f"/epigenetic_drift{t}_windows.tsv" for t in mod_tags],
        summary_json = [outdir + f"/epigenetic_drift{t}.json" for t in mod_tags],
        plots = [outdir + f"/epigenetic_drift{t}.{fmt}" for t in mod_tags for fmt in formats],
    log:
        logdir + "/epi_drift/epi_drift.log"
    threads: rule_res("epi_drift").get("threads", 4)
    benchmark: logdir + "/epi_drift/epi_drift.benchmark.tsv"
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
        mods = mods,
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
        rule_logger = setup_logger("epi_drift", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start epi_drift at {current_time}")
            sample_outdir = os.path.dirname(str(output.windows_tsv[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"epi_drift_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, "epi_drift.sh")
            cmds = []
            for mod, windows_out, summary_out in zip(
                    params.mods, output.windows_tsv, output.summary_json):
                tag = MOD_TAGS.get(mod, "_" + mod)
                cmd = [
                    "python", str(params.script),
                    "--fai", str(input.fai),
                    "--windows-out", str(windows_out),
                    "--summary-out", str(summary_out),
                    "--out-base", outdir + "/epigenetic_drift" + tag,
                    "--mod", str(mod),
                    "--win", str(params.win),
                    "--min-fibers", str(params.min_fibers),
                    "--subsample", str(params.subsample),
                    "--n-windows", str(params.n_windows),
                    "--seed", str(params.seed),
                    "--min-chrom-len", str(params.min_chrom_len),
                    "--chrom-prefix", str(params.chrom_prefix),
                    "--dpi", str(params.dpi),
                    "--log", log_path,
                    "--groups", json.dumps(params.groups),
                    "--bams", json.dumps(params.bams),
                ]
                for fmt in params.formats:
                    cmd += ["--format", str(fmt)]
                if params.force_rerun:
                    cmd += ["--force-rerun"]
                cmds.append(cmd)
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                for cmd in cmds:
                    f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " && ".join(" ".join(c) for c in cmds))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during epi_drift: {e}\n")
            raise RuntimeError(f"Error occurred during epi_drift: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"epi_drift finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule epi_drift_result:
    input:
        windows_tsv = [outdir + f"/epigenetic_drift{t}_windows.tsv" for t in mod_tags],
        summary_json = [outdir + f"/epigenetic_drift{t}.json" for t in mod_tags],
        plots = [outdir + f"/epigenetic_drift{t}.{fmt}" for t in mod_tags for fmt in formats],
