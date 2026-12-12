include: "../common/common.smk"


outdir = config.get("outdir") or "chainet_analysis"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."
env = config.get("env", {})
_inputs = config.get("inputs", {}).get("chainet", {})
_msp = _inputs.get("msp") or {}
fold = config.get("Params", {}).get("chainet", {}).get(
    "chainet_predict", {}).get("fold") or "test"


def _chainet_data_inputs(wildcards):
    """MSP channels + genome FASTA (+ .fai) + window BED."""
    files = {
        "msp": [path for path in _msp.values() if path],
        "windows": _require(
            config.get("Params", {}).get("chainet", {}).get("windows_bed"),
            "Params.chainet.windows_bed",
            tool="chainet"),
    }
    fasta = _require(config.get("genome", {}).get("fasta"),
                     "genome.fasta", tool="chainet")
    files["fasta"] = fasta
    files["fai"] = fasta + ".fai"
    return files


rule chainet_data:
    """Build ChAI-Net train/val/test tensors from MSP channels + window BED."""
    input:
        unpack(_chainet_data_inputs),
    output:
        train_npz = outdir + "/chainet.train.npz",
        val_npz = outdir + "/chainet.val.npz",
        test_npz = outdir + "/chainet.test.npz",
        summary = outdir + "/chainet.summary.tsv",
    log:
        logdir + "/chainet_data.log"
    threads: rule_res("chainet").get("threads", 4)
    benchmark: logdir + "/chainet_data.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "chainet", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "chainet.yaml"
    container:
        sif("chainet.yaml", "chainet_data")
    params:
        script = ROOT_DIR + "/modules/chainet/bin/chainet_data.py",
        msp = _msp,
        p = config.get("Params", {}).get("chainet", {}).get(
            "chainet_data", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("chainet_data", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start chainet data build at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"chainet_data_{current_time}.sh")
            plain_script = os.path.join(outdir, "chainet_data.sh")
            cmd = [
                "python", params.script,
                "-f", str(input.fasta),
                "-w", str(input.windows),
                "-o", outdir + "/chainet",
                "--seq-len", str(params.p.get("seq_len", 2048)),
                "--bin-size", str(params.p.get("bin_size", 16)),
                "--bin-cov-min", str(params.p.get("bin_cov_min", 0.5)),
                "--min-fibers", str(params.p.get("min_fibers", 8)),
            ]
            for sample, path in params.msp.items():
                cmd += ["--msp", f"{sample}={path}"]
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
            rule_logger.error(f"Error occurred during chainet_data: {e}\n")
            raise RuntimeError(f"Error occurred during chainet_data: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"chainet data build finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule chainet_train:
    """Train ChAI-Net + average-access baseline on the fold tensors."""
    input:
        train_npz = outdir + "/chainet.train.npz",
        val_npz = outdir + "/chainet.val.npz",
        test_npz = outdir + "/chainet.test.npz",
    output:
        best = outdir + "/chainet_best.pt",
        baseline_best = outdir + "/chainet_baseline_best.pt",
        history = outdir + "/chainet_history.tsv",
        metrics = outdir + "/chainet_metrics.json",
    log:
        logdir + "/chainet_train.log"
    threads: rule_res("chainet").get("threads", 8)
    benchmark: logdir + "/chainet_train.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "chainet", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "chainet.yaml"
    container:
        sif("chainet.yaml", "chainet_train")
    params:
        script = ROOT_DIR + "/modules/chainet/bin/chainet_train.py",
        p = config.get("Params", {}).get("chainet", {}).get(
            "chainet_train", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("chainet_train", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start chainet training at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"chainet_train_{current_time}.sh")
            plain_script = os.path.join(outdir, "chainet_train.sh")
            cmd = [
                "python", params.script,
                "-d", outdir + "/chainet",
                "-o", outdir,
                "--seq-len", str(params.p.get("seq_len", 2048)),
                "--lr", str(params.p.get("lr", 0.0065)),
                "--batch-size", str(params.p.get("batch_size", 16)),
                "--epochs", str(params.p.get("epochs", 60)),
                "--patience", str(params.p.get("patience", 12)),
                "--shift-bins", str(params.p.get("shift_bins", 1)),
                "--seed", str(params.p.get("seed", 8)),
                "--with-baseline",
                "-l", log_path,
            ]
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
            rule_logger.error(f"Error occurred during chainet_train: {e}\n")
            raise RuntimeError(f"Error occurred during chainet_train: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"chainet training finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule chainet_predict:
    """Score one fold's windows with the trained checkpoint."""
    input:
        checkpoint = outdir + "/chainet_best.pt",
        test_npz = outdir + "/chainet.test.npz",
    output:
        scores = outdir + "/chainet_window_scores." + fold + ".tsv",
    log:
        logdir + "/chainet_predict.log"
    threads: rule_res("chainet").get("threads", 4)
    benchmark: logdir + "/chainet_predict.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "chainet", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "chainet.yaml"
    container:
        sif("chainet.yaml", "chainet_predict")
    params:
        script = ROOT_DIR + "/modules/chainet/bin/chainet_predict.py",
        fold = config.get("Params", {}).get("chainet", {}).get(
            "chainet_predict", {}).get("fold") or "test",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("chainet_predict", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start chainet predict at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"chainet_predict_{current_time}.sh")
            plain_script = os.path.join(outdir, "chainet_predict.sh")
            cmd = [
                "python", params.script, "windows",
                "-d", outdir + "/chainet",
                "--fold", str(params.fold),
                "-c", str(input.checkpoint),
                "-o", outdir,
                "-l", log_path,
            ]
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
            rule_logger.error(f"Error occurred during chainet_predict: {e}\n")
            raise RuntimeError(f"Error occurred during chainet_predict: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"chainet predict finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def _chainet_perturb_inputs(wildcards):
    """Checkpoint + the two required FASTA references."""
    return {
        "checkpoint": outdir + "/chainet_best.pt",
        "motif_fasta": _require(
            config.get("Params", {}).get("chainet", {}).get(
                "chainet_perturb", {}).get("motif_fasta"),
            "Params.chainet.chainet_perturb.motif_fasta",
            tool="chainet"),
        "backgrounds": _require(
            config.get("Params", {}).get("chainet", {}).get(
                "chainet_perturb", {}).get("backgrounds"),
            "Params.chainet.chainet_perturb.backgrounds",
            tool="chainet"),
    }


rule chainet_perturb:
    """In silico motif perturbation effect table."""
    input:
        unpack(_chainet_perturb_inputs),
    output:
        perturbation = outdir + "/chainet_perturbation.tsv",
    log:
        logdir + "/chainet_perturb.log"
    threads: rule_res("chainet").get("threads", 4)
    benchmark: logdir + "/chainet_perturb.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "chainet", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "chainet.yaml"
    container:
        sif("chainet.yaml", "chainet_perturb")
    params:
        script = ROOT_DIR + "/modules/chainet/bin/chainet_predict.py",
        p = config.get("Params", {}).get("chainet", {}).get(
            "chainet_perturb", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("chainet_perturb", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start chainet perturb at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"chainet_perturb_{current_time}.sh")
            plain_script = os.path.join(outdir, "chainet_perturb.sh")
            cmd = [
                "python", params.script, "perturb",
                "-c", str(input.checkpoint),
                "-b", str(input.backgrounds),
                "-m", str(input.motif_fasta),
                "--insert-offset", str(params.p.get("insert_offset", 1024)),
                "--bin-size", str(params.p.get("bin_size", 16)),
                "-o", outdir,
                "-l", log_path,
            ]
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
            rule_logger.error(f"Error occurred during chainet_perturb: {e}\n")
            raise RuntimeError(f"Error occurred during chainet_perturb: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"chainet perturb finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule chainet_result:
    input:
        summary = outdir + "/chainet.summary.tsv",
        metrics = outdir + "/chainet_metrics.json",
        scores = outdir + "/chainet_window_scores." + fold + ".tsv",
        best = outdir + "/chainet_best.pt",
