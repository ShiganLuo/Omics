include: "../../common/common.smk"


indir = config.get("indir", "common/4_elements")
outdir = config.get("outdir", "fiberseq_analysis/idli")
logdir = config.get("logdir", "log")
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR", ".")

_formats_fig = config.get("Params", {}).get("fiberseq_idli", {}).get(
    "fiberseq_idli_fig", {}).get("formats") or ["png", "pdf"]
if isinstance(_formats_fig, str):
    _formats_fig = [_formats_fig]


def _idli_inputs(wildcards):
    return {
        "msp": indir + "/{}/{}.msp.bed.gz".format(
            wildcards.sample_id, wildcards.sample_id),
        "m6a": indir + "/{}/{}.m6a.bed.gz".format(
            wildcards.sample_id, wildcards.sample_id),
        "anchors": _require(
            config.get("Params", {}).get("fiberseq_idli", {}).get(
                "anchor_bed"),
            "Params.fiberseq_idli.anchor_bed",
            tool="fiberseq_idli"),
    }


rule fiberseq_idli_run:
    """IDLI nucleosome distortion typing per sample (Yang et al. 2026)."""
    input:
        unpack(_idli_inputs),
    output:
        footprints = outdir + "/{sample_id}/{sample_id}.idli_footprints.tsv",
        summary = outdir + "/{sample_id}/{sample_id}.idli_type_summary.tsv",
        horizon = outdir + "/{sample_id}/{sample_id}.idli_horizon.tsv",
        enrichment = outdir + "/{sample_id}/{sample_id}.idli_enrichment.tsv",
        triplets = outdir + "/{sample_id}/{sample_id}.idli_triplets.tsv",
        qc = outdir + "/{sample_id}/{sample_id}.idli_qc.tsv",
    log:
        logdir + "/{sample_id}/fiberseq_idli_run.log"
    threads: rule_res("fiberseq_idli").get("threads", 4)
    benchmark: logdir + "/{sample_id}/fiberseq_idli_run.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_idli", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "idli.yaml"
    container:
        sif("idli.yaml", "fiberseq_idli_run")
    params:
        script = ROOT_DIR + "/modules/fiberseq/idli/bin/idli_run.py",
        p = config.get("Params", {}).get("fiberseq_idli", {}).get(
            "fiberseq_idli_run", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_idli_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start IDLI for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.footprints))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"fiberseq_idli_run_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"fiberseq_idli_run_{wildcards.sample_id}.sh")
            cmd = [
                "python", params.script,
                "-s", str(input.msp),
                "-m", str(input.m6a),
                "-a", str(input.anchors),
                "-o", sample_outdir,
                "--sample", wildcards.sample_id,
                "-f", str(params.p.get("flank", 500)),
                "-W", str(params.p.get("window", 140)),
                "--feature-bin", str(params.p.get("feature_bin", 5)),
                "--scales", str(params.p.get("scales", "1,5,15")),
                "--max-footprint", str(params.p.get("max_footprint", 200)),
                "--min-footprint", str(params.p.get("min_footprint", 20)),
                "--mdr-min", str(params.p.get("mdr_min", 10)),
                "-r", str(params.p.get("resolution", 0.5)),
                "--n-neighbors", str(params.p.get("n_neighbors", 15)),
                "--n-pcs", str(params.p.get("n_pcs", 20)),
                "--max-removed-frac", str(params.p.get("max_removed_frac", 0.10)),
                "--min-footprints", str(params.p.get("min_footprints", 500)),
                "--size-bin", str(params.p.get("size_bin", 10)),
                "--pos-bin", str(params.p.get("pos_bin", 5)),
                "--seed", str(params.p.get("seed", 0)),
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
            rule_logger.error(f"Error occurred during fiberseq_idli_run for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during fiberseq_idli_run for {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"IDLI for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule fiberseq_idli_fig:
    """Horizon / UMAP / enrichment figures from the IDLI tables."""
    input:
        horizon = outdir + "/{sample_id}/{sample_id}.idli_horizon.tsv",
        footprints = outdir + "/{sample_id}/{sample_id}.idli_footprints.tsv",
        summary = outdir + "/{sample_id}/{sample_id}.idli_type_summary.tsv",
        enrichment = outdir + "/{sample_id}/{sample_id}.idli_enrichment.tsv",
    output:
        plots = [outdir + "/{sample_id}/{sample_id}.idli_horizon." + fmt
                 for fmt in _formats_fig],
    log:
        logdir + "/{sample_id}/fiberseq_idli_fig.log"
    threads: rule_res("fiberseq_idli").get("threads", 2)
    benchmark: logdir + "/{sample_id}/fiberseq_idli_fig.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_idli", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "idli.yaml"
    container:
        sif("idli.yaml", "fiberseq_idli_fig")
    params:
        script = ROOT_DIR + "/modules/fiberseq/idli/bin/idli_fig.py",
        formats = _formats_fig,
        p = config.get("Params", {}).get("fiberseq_idli", {}).get(
            "fiberseq_idli_fig", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_idli_fig", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start IDLI fig for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(input.horizon))
            script = receipt_script(f"fiberseq_idli_fig_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"fiberseq_idli_fig_{wildcards.sample_id}.sh")
            cmd = [
                "python", params.script,
                "-o", sample_outdir,
                "--sample", wildcards.sample_id,
                "--dpi", str(params.p.get("dpi", 300)),
                "--ncols", str(params.p.get("ncols", 4)),
                "--q-grey", str(params.p.get("q_grey", 0.1)),
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["-l", log_path]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during fiberseq_idli_fig for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during fiberseq_idli_fig for {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"IDLI fig for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule fiberseq_idli_result:
    input:
        footprints = expand(outdir + "/{sample_id}/{sample_id}.idli_footprints.tsv",
                            sample_id=samples),
        summary = expand(outdir + "/{sample_id}/{sample_id}.idli_type_summary.tsv",
                         sample_id=samples),
        plots = expand([outdir + "/{sample_id}/{sample_id}.idli_horizon." + fmt
                        for fmt in _formats_fig], sample_id=samples),
