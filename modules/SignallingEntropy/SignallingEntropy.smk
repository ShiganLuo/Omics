include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
normalization_dir = config.get("normalization_dir") or "output/normalization"
genomes = [str(g) for g in (config.get("genomes") or [])]
formats = config.get("Params", {}).get("SignallingEntropy", {}).get("formats") or ["png"]
if isinstance(formats, str):
    formats = [formats]


def _signalling_entropy_inputs(wildcards):
    """Resolve normalized TPM matrix and STRING edge list for one genome."""
    genome = wildcards.genome
    network = (config.get("Params", {}).get("SignallingEntropy", {})
               .get("networks", {}) or {}).get(genome)
    return {
        "expression": f"{normalization_dir}/{genome}/{genome}_tpm.tsv",
        "network": _require(
            network, f"Params.SignallingEntropy.networks.{genome}",
            tool="SignallingEntropy"),
    }


rule signallingentropy_run:
    input:
        unpack(_signalling_entropy_inputs)
    output:
        tsv = outdir + "/{genome}/signalling_entropy.tsv",
        plots = [outdir + "/{genome}/signalling_entropy." + fmt
                 for fmt in formats],
    log:
        logdir + "/SignallingEntropy/signallingentropy_{genome}.log"
    benchmark:
        logdir + "/SignallingEntropy/signallingentropy_{genome}.benchmark.tsv"
    threads:
        rule_res("signallingentropy_run").get("threads", 4)
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "signallingentropy_run", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "SignallingEntropy.yaml"
    container:
        sif("SignallingEntropy.yaml", "signallingentropy_run")
    params:
        rscript = config.get("Procedure", {}).get("Rscript") or "Rscript",
        script = os.path.join(ROOT_DIR, "modules", "SignallingEntropy", "bin",
                              "signalling_entropy.R"),
        score_cutoff = lambda wildcards: config.get("Params", {}).get("SignallingEntropy", {}).get("score_cutoff", 0),
        min_expression = lambda wildcards: config.get("Params", {}).get("SignallingEntropy", {}).get("min_expression", 1e-6),
        normalize_max_sr = lambda wildcards: config.get("Params", {}).get("SignallingEntropy", {}).get("normalize_max_sr", True),
        force_rerun = lambda wildcards: config.get("Params", {}).get("SignallingEntropy", {}).get("force_rerun", False),
        formats = formats,
        dpi = config.get("Params", {}).get("SignallingEntropy", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("signallingentropy_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start signalling entropy for {wildcards.genome} at {current_time}")
            out_root = os.path.dirname(str(output.tsv))
            os.makedirs(out_root, exist_ok=True)
            script = receipt_script(f"signallingentropy_run_{wildcards.genome}_{current_time}.sh")
            plain_script = os.path.join(out_root, "signallingentropy_run.sh")
            cmd = [
                params.rscript, params.script,
                "-e", str(input.expression),
                "-n", str(input.network),
                "-o", out_root,
                "-t", str(threads),
                "--score-cutoff", str(params.score_cutoff),
                "--min-expression", str(params.min_expression),
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            if not params.normalize_max_sr:
                cmd += ["--no-normalize-max-sr"]
            if params.force_rerun:
                cmd += ["--force-rerun"]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during signalling entropy: {e}\n")
            raise RuntimeError(f"Error occurred during signalling entropy: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"signalling entropy finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule signallingentropy_result:
    input:
        tsv = expand(outdir + "/{genome}/signalling_entropy.tsv", genome=genomes),
        plots = expand(outdir + "/{genome}/signalling_entropy.{fmt}",
                       genome=genomes, fmt=formats),
