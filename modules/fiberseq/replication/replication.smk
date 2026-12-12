include: "../../common/common.smk"


outdir = config.get("outdir") or "fiberseq_analysis/replication"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."
env = config.get("env", {})
formats = config.get("Params", {}).get("fiberseq_replication", {}).get(
    "replication_run", {}).get("formats") or ["png"]


def _replication_inputs(wildcards):
    """Every configured channel file (MSP / nuc / labelled) + optional motifs."""
    files = []
    channels = config.get("inputs", {}).get("replication", {})
    for channel in (channels.get("msp"), channels.get("nuc"), channels.get("labeled")):
        for path in (channel or {}).values():
            if path and path not in files:
                files.append(path)
    motifs = config.get("Params", {}).get(
        "fiberseq_replication", {}).get("motifs_bed")
    if motifs:
        files.append(motifs)
    return files


rule replication_run:
    """Newly-replicated chromatin accessibility maturation (Ostrowski et al.
    Cell 2025, statistical layer), group level."""
    input:
        files = _replication_inputs,
    output:
        accessibility = outdir + "/accessibility_foldchange.tsv",
        footprint_sizes = outdir + "/footprint_sizes.tsv",
        type_enrichment = outdir + "/type_enrichment.tsv",
        tf_windows = outdir + "/tf_windows.tsv",
        tf_profile = outdir + "/tf_profile.tsv",
        plots = [outdir + "/replicating." + fmt
                 for fmt in formats],
    log:
        logdir + "/replication/replication_run.log"
    threads: rule_res("replication_run").get("threads", 4)
    benchmark: logdir + "/replication/replication_run.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "replication_run", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "replication.yaml"
    container:
        sif("replication.yaml", "replication_run")
    params:
        script = ROOT_DIR + "/modules/fiberseq/replication/bin/replicating.py",
        msp = config.get("inputs", {}).get("replication", {}).get("msp") or {},
        nuc = config.get("inputs", {}).get("replication", {}).get("nuc") or {},
        labeled = config.get("inputs", {}).get("replication", {}).get("labeled") or {},
        motifs_bed = config.get("Params", {}).get(
            "fiberseq_replication", {}).get("motifs_bed"),
        groups = config.get("Params", {}).get(
            "fiberseq_replication", {}).get("groups") or {},
        formats = formats,
        p = config.get("Params", {}).get("fiberseq_replication", {}).get(
            "replication_run", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("replication_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start replication_run at {current_time}")
            sample_outdir = os.path.dirname(str(output.accessibility))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"replication_run_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, "replication_run.sh")
            cmd = [
                "python", params.script,
                "-o", sample_outdir,
                "--n-draws", str(params.p.get("n_draws", 100)),
                "--motif-flank", str(params.p.get("motif_flank", 750)),
                "--tf-window", str(params.p.get("tf_window", 150)),
                "--n-perm", str(params.p.get("n_perm", 1000)),
                "--motif-min-reads", str(params.p.get("motif_min_reads", 10)),
                "--typing-window", str(params.p.get("typing_window", 1000)),
                "--typing-max-lag", str(params.p.get("typing_max_lag", 300)),
                "--typing-min-nuc", str(params.p.get("typing_min_nuc", 6)),
                "--typing-resolution", str(params.p.get("typing_resolution", 0.4)),
                "--max-unlabeled", str(params.p.get("max_unlabeled", 10000)),
                "--min-typed", str(params.p.get("min_typed", 200)),
                "--profile-step", str(params.p.get("profile_step", 10)),
                "--seed", str(params.p.get("seed", 42)),
                "--dpi", str(params.p.get("dpi", 300)),
            ]
            for sample, path in params.msp.items():
                cmd += ["--msp", f"{sample}={path}"]
            for sample, path in params.nuc.items():
                cmd += ["--nuc", f"{sample}={path}"]
            for group, slist in params.groups.items():
                if isinstance(slist, str):
                    slist = [slist]
                cmd += ["--groups", f"{group}={','.join(slist)}"]
            for sample, path in params.labeled.items():
                cmd += ["--labeled", f"{sample}={path}"]
            if params.motifs_bed:
                cmd += ["-M", str(params.motifs_bed)]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["-l", log_path]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during replication_run: {e}\n")
            raise RuntimeError(f"Error occurred during replication_run: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"replication_run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule replication_result:
    input:
        accessibility = outdir + "/accessibility_foldchange.tsv",
        footprint_sizes = outdir + "/footprint_sizes.tsv",
        type_enrichment = outdir + "/type_enrichment.tsv",
        tf_windows = outdir + "/tf_windows.tsv",
        tf_profile = outdir + "/tf_profile.tsv",
        plots = [outdir + "/replicating." + fmt
                 for fmt in formats],
