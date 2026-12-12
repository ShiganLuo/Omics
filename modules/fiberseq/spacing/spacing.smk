include: "../../common/common.smk"


indir = config.get("indir") or "common/4_elements"
outdir = config.get("outdir") or "fiberseq_analysis/spacing"
logdir = config.get("logdir") or "log"
logdir_combine = config.get("logdir_combine", logdir)
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."

formats_typing = config.get("Params", {}).get("fiberseq_spacing", {}).get(
    "spacing_typing", {}).get("formats") or ["png", "pdf"]

formats_hom = config.get("Params", {}).get("fiberseq_spacing", {}).get(
    "spacing_homotypy", {}).get("formats") or ["png", "pdf"]


rule spacing_typing:
    """Per-fibre nucleosome autocorrelogram + Leiden typing (Zhang 2026 /
    Ostrowski 2025), family engine fiber_typing.py."""
    input:
        nuc = indir + "/{sample_id}/{sample_id}.nuc.bed.gz",
    output:
        types = outdir + "/{sample_id}/{sample_id}.fiber_types.tsv",
        summary = outdir + "/{sample_id}/{sample_id}.fiber_type_summary.tsv",
        profiles = outdir + "/{sample_id}/{sample_id}.fiber_type_profiles.tsv",
        plots = [outdir + "/{sample_id}/{sample_id}.fiber_types." + fmt
                 for fmt in formats_typing],
    log:
        logdir + "/{sample_id}/spacing_typing.log"
    threads: rule_res("spacing_typing").get("threads", 4)
    benchmark: logdir + "/{sample_id}/spacing_typing.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "spacing_typing", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "spacing.yaml"
    container:
        sif("spacing.yaml", "spacing_typing")
    params:
        script = ROOT_DIR + "/modules/fiberseq/bin/fiber_typing.py",
        p = config.get("Params", {}).get("fiberseq_spacing", {}).get(
            "spacing_typing", {}),
        formats = formats_typing
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("spacing_typing", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start fiber typing for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.types))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"spacing_typing_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"spacing_typing_{wildcards.sample_id}.sh")
            cmd = [
                "python", params.script,
                "-n", str(input.nuc),
                "-o", sample_outdir,
                "--sample", wildcards.sample_id,
                "-w", str(params.p.get("window", 1000)),
                "-L", str(params.p.get("max_lag", 300)),
                "-m", str(params.p.get("min_nuc", 6)),
                "-f", str(params.p.get("min_fibers", 200)),
                "-r", str(params.p.get("resolution", 0.4)),
                "--n-neighbors", str(params.p.get("n_neighbors", 15)),
                "--n-pcs", str(params.p.get("n_pcs", 20)),
                "--max-removed-frac", str(params.p.get("max_removed_frac", 0.10)),
                "--min-nrl", str(params.p.get("min_nrl", 140)),
                "--max-nrl", str(params.p.get("max_nrl", 240)),
                "--ir-prominence", str(params.p.get("ir_prominence", 0.05)),
                "--seed", str(params.p.get("seed", 0)),
                "--dpi", str(params.p.get("dpi", 300)),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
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
            rule_logger.error(f"Error occurred during spacing_typing for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during spacing_typing for {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"fiber typing for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def _homotypy_inputs(wildcards):
    files = {
        "pairs": _require(
            config.get("Params", {}).get("fiberseq_spacing", {}).get(
                "pairs_tsv"),
            "Params.fiberseq_spacing.pairs_tsv",
            tool="fiberseq_spacing"),
    }
    type_nrl = config.get("Params", {}).get("fiberseq_spacing", {}).get(
        "type_nrl")
    if type_nrl:
        files["type_nrl"] = type_nrl
    return files


rule spacing_homotypy:
    """Fibre homotypy statistics over ligation molecule pairs (Zhang 2026)."""
    input:
        unpack(_homotypy_inputs),
    output:
        pair_or = outdir + "/homotypy/pair_or.tsv",
        score = outdir + "/homotypy/homotypy_score.tsv",
        decay = outdir + "/homotypy/distance_decay.tsv",
        stratified = outdir + "/homotypy/stratified_tests.tsv",
        plots = [outdir + "/homotypy/homotypy." + fmt
                 for fmt in formats_hom],
    log:
        logdir_combine + "/spacing/spacing_homotypy.log"
    threads: rule_res("spacing_homotypy").get("threads", 4)
    benchmark: logdir_combine + "/spacing/spacing_homotypy.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "spacing_homotypy", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "spacing.yaml"
    container:
        sif("spacing.yaml", "spacing_homotypy")
    params:
        script = ROOT_DIR + "/modules/fiberseq/spacing/bin/homotypy.py",
        p = config.get("Params", {}).get("fiberseq_spacing", {}).get(
            "spacing_homotypy", {}),
        formats = formats_hom,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("spacing_homotypy", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start homotypy analysis at {current_time}")
            hom_outdir = os.path.dirname(str(output.pair_or))
            os.makedirs(hom_outdir, exist_ok=True)
            script = receipt_script(f"spacing_homotypy_{current_time}.sh")
            plain_script = os.path.join(hom_outdir, "spacing_homotypy.sh")
            cmd = [
                "python", params.script,
                "-p", str(input.pairs),
                "-o", hom_outdir,
                "--n-shuffle", str(params.p.get("n_shuffle", 100)),
                "--n-bins", str(params.p.get("n_bins", 12)),
                "--min-pairs", str(params.p.get("min_pairs", 200)),
                "--min-pairs-bin", str(params.p.get("min_pairs_bin", 50)),
                "--seed", str(params.p.get("seed", 8)),
                "--dpi", str(params.p.get("dpi", 300)),
            ]
            if getattr(input, "type_nrl", None):
                cmd += ["--type-nrl", str(input.type_nrl)]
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
            rule_logger.error(f"Error occurred during spacing_homotypy: {e}\n")
            raise RuntimeError(f"Error occurred during spacing_homotypy: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"homotypy analysis finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule spacing_result:
    input:
        types = expand(outdir + "/{sample_id}/{sample_id}.fiber_types.tsv",
                       sample_id=samples),
        summary = expand(outdir + "/{sample_id}/{sample_id}.fiber_type_summary.tsv",
                         sample_id=samples),
        profiles = expand(outdir + "/{sample_id}/{sample_id}.fiber_type_profiles.tsv",
                          sample_id=samples),
        typing_plots = expand(outdir + "/{sample_id}/{sample_id}.fiber_types.{fmt}",
                              sample_id=samples, fmt=formats_typing),
        pair_or = outdir + "/homotypy/pair_or.tsv",
        score = outdir + "/homotypy/homotypy_score.tsv",
        decay = outdir + "/homotypy/distance_decay.tsv",
        stratified = outdir + "/homotypy/stratified_tests.tsv",
        plots = [outdir + "/homotypy/homotypy." + fmt
                 for fmt in formats_hom],
