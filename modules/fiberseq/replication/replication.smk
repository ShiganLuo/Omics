include: "../../common/common.smk"


outdir = config.get("outdir", "fiberseq_analysis/replication")
logdir = config.get("logdir", "log")
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR", ".")
env = config.get("env", {})
_inputs = config.get("inputs", {}).get("replication", {})
_msp = _inputs.get("msp") or {}
_nuc = _inputs.get("nuc") or {}
_labeled = _inputs.get("labeled") or {}
_formats_replication = config.get("Params", {}).get("fiberseq_replication", {}).get(
    "fiberseq_replication_run", {}).get("formats") or ["png"]
if isinstance(_formats_replication, str):
    _formats_replication = [_formats_replication]


def _replication_inputs(wildcards):
    """Every configured channel file (MSP / nuc / labelled) + optional motifs."""
    files = []
    for channel in (_msp, _nuc, _labeled):
        for path in channel.values():
            if path and path not in files:
                files.append(path)
    motifs = config.get("Params", {}).get(
        "fiberseq_replication", {}).get("motifs_bed")
    if motifs:
        files.append(motifs)
    return files


rule fiberseq_replication_run:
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
                 for fmt in _formats_replication],
    log:
        logdir + "/replication_run.log"
    threads: rule_res("fiberseq_replication").get("threads", 4)
    benchmark: logdir + "/replication_run.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_replication", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "replication.yaml"
    container:
        sif("replication.yaml", "fiberseq_replication_run")
    params:
        script = ROOT_DIR + "/modules/fiberseq/replication/bin/replicating.py",
        msp = _msp,
        nuc = _nuc,
        labeled = _labeled,
        motifs_bed = config.get("Params", {}).get(
            "fiberseq_replication", {}).get("motifs_bed"),
        formats = _formats_replication,
        p = config.get("Params", {}).get("fiberseq_replication", {}).get(
            "fiberseq_replication_run", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_replication_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start replication analysis at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"fiberseq_replication_run_{current_time}.sh")
            plain_script = os.path.join(outdir, "fiberseq_replication_run.sh")
            cmd = [
                "python", params.script,
                "-o", outdir,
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
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during fiberseq_replication_run: {e}\n")
            raise RuntimeError(f"Error occurred during fiberseq_replication_run: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"replication analysis finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule fiberseq_replication_result:
    input:
        accessibility = outdir + "/accessibility_foldchange.tsv",
        footprint_sizes = outdir + "/footprint_sizes.tsv",
        type_enrichment = outdir + "/type_enrichment.tsv",
        tf_windows = outdir + "/tf_windows.tsv",
        tf_profile = outdir + "/tf_profile.tsv",
        plots = [outdir + "/replicating." + fmt
                 for fmt in _formats_replication],
