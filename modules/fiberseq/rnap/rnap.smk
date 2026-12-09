include: "../../common/common.smk"


indir = config.get("indir", "common/4_elements")
outdir = config.get("outdir", "fiberseq_analysis/rnap")
logdir = config.get("logdir", "log")
logdir_combine = config.get("logdir_combine", logdir)
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR", ".")
env = config.get("env", {})

feature = config.get("Params", {}).get("fiberseq_rnap", {}).get(
    "fiberseq_rnap_coupling", {}).get("feature") or "ppp"
_formats_coupling = config.get("Params", {}).get("fiberseq_rnap", {}).get(
    "fiberseq_rnap_coupling", {}).get("formats") or ["png", "pdf"]
if isinstance(_formats_coupling, str):
    _formats_coupling = [_formats_coupling]


def _rnap_footprint_inputs(wildcards):
    """MSP + gene BED (+ optional peak / tRNA tracks) for one sample."""
    files = {
        "msp": indir + "/{}/{}.msp.bed.gz".format(
            wildcards.sample_id, wildcards.sample_id),
        "genes": _require(
            config.get("Params", {}).get("fiberseq_rnap", {}).get("genes_bed"),
            "Params.fiberseq_rnap.genes_bed",
            tool="fiberseq_rnap"),
    }
    for key in ("pro_peaks", "cage_peaks", "tf_peaks", "trna_bed"):
        value = config.get("Params", {}).get("fiberseq_rnap", {}).get(key)
        if value:
            files[key] = value
    return files


rule fiberseq_rnap_footprint:
    """RNAP footprint classification per sample (Tullius et al. Mol Cell 2024)."""
    input:
        unpack(_rnap_footprint_inputs),
    output:
        footprints = outdir + "/{sample_id}/{sample_id}.rnap_footprints.tsv",
        gene_reads = outdir + "/{sample_id}/{sample_id}.rnap_gene_reads.tsv",
        nuc_gmm = outdir + "/{sample_id}/{sample_id}.rnap_nuc_gmm.tsv",
        summary = outdir + "/{sample_id}/{sample_id}.rnap_summary.tsv",
    log:
        logdir + "/{sample_id}/fiberseq_rnap_footprint.log"
    threads: rule_res("fiberseq_rnap").get("threads", 4)
    benchmark: logdir + "/{sample_id}/fiberseq_rnap_footprint.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_rnap", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "rnap.yaml"
    container:
        sif("rnap.yaml", "fiberseq_rnap_footprint")
    params:
        script = ROOT_DIR + "/modules/fiberseq/rnap/bin/rnap_footprint.py",
        p = config.get("Params", {}).get("fiberseq_rnap", {}).get(
            "fiberseq_rnap_footprint", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_rnap_footprint", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start RNAP footprint for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.footprints))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"fiberseq_rnap_footprint_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"fiberseq_rnap_footprint_{wildcards.sample_id}.sh")
            cmd = [
                "python", params.script,
                "-s", str(input.msp),
                "-g", str(input.genes),
                "-o", sample_outdir,
                "--sample", wildcards.sample_id,
                "--flank-tss", str(params.p.get("flank_tss", 400)),
                "--min-fp", str(params.p.get("min_fp", 20)),
                "--max-fp", str(params.p.get("max_fp", 400)),
                "--nuc-min-len", str(params.p.get("nuc_min_len", 90)),
                "--ppp-lo", str(params.p.get("ppp_lo", 40)),
                "--ppp-hi", str(params.p.get("ppp_hi", 60)),
                "--ppp-pos", str(params.p.get("ppp_pos", 100)),
                "--pic-lo", str(params.p.get("pic_lo", 60)),
                "--pic-hi", str(params.p.get("pic_hi", 80)),
                "--cage-pos", str(params.p.get("cage_pos", 50)),
                "--tf-lo", str(params.p.get("tf_lo", 20)),
                "--tf-hi", str(params.p.get("tf_hi", 60)),
                "--elong-lo", str(params.p.get("elong_lo", 40)),
                "--elong-hi", str(params.p.get("elong_hi", 60)),
                "--elong-tss-excl", str(params.p.get("elong_tss_excl", 300)),
                "--peak-mid-frac", str(params.p.get("peak_mid_frac", 0.70)),
                "--pol3-lo", str(params.p.get("pol3_lo", 30)),
                "--pol3-max", str(params.p.get("pol3_max", 140)),
                "--pol3-up-lo", str(params.p.get("pol3_up_lo", 45)),
                "--pol3-up-hi", str(params.p.get("pol3_up_hi", 55)),
                "--fiveS-max", str(params.p.get("fiveS_max", 160)),
                "--promoter-acc", str(params.p.get("promoter_acc", 10)),
                "--shifted-lo", str(params.p.get("shifted_lo", 70)),
                "--shifted-hi", str(params.p.get("shifted_hi", 150)),
                "--gmm-components", str(params.p.get("gmm_components", 2)),
                "--gmm-min-reads", str(params.p.get("gmm_min_reads", 100)),
                "--gmm-seeds", str(params.p.get("gmm_seeds", 50)),
                "--seed", str(params.p.get("seed", 0)),
            ]
            if getattr(input, "pro_peaks", None):
                cmd += ["--pro-peaks", str(input.pro_peaks)]
            if getattr(input, "cage_peaks", None):
                cmd += ["--cage-peaks", str(input.cage_peaks)]
            if getattr(input, "tf_peaks", None):
                cmd += ["--tf-peaks", str(input.tf_peaks)]
            if getattr(input, "trna_bed", None):
                cmd += ["-t", str(input.trna_bed)]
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
            rule_logger.error(f"Error occurred during fiberseq_rnap_footprint for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during fiberseq_rnap_footprint for {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"RNAP footprint for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def _rnap_coupling_inputs(wildcards):
    """Per-sample gene-read tables + gene BED (+ optional TAD BED)."""
    files = {
        "gene_reads": expand(
            outdir + "/{sample_id}/{sample_id}.rnap_gene_reads.tsv",
            sample_id=samples),
        "genes": _require(
            config.get("Params", {}).get("fiberseq_rnap", {}).get("genes_bed"),
            "Params.fiberseq_rnap.genes_bed",
            tool="fiberseq_rnap"),
    }
    tads = config.get("Params", {}).get("fiberseq_rnap", {}).get("tads_bed")
    if tads:
        files["tads"] = tads
    return files


rule fiberseq_rnap_coupling:
    """Same-fibre transcription coupling between gene pairs (group level)."""
    input:
        unpack(_rnap_coupling_inputs),
    output:
        pair = outdir + "/coupling/rnap_pair_coupling." + feature + ".tsv",
        binned = outdir + "/coupling/rnap_binned_or." + feature + ".tsv",
        plots = [outdir + "/coupling/rnap_coupling." + feature + "." + fmt
                 for fmt in _formats_coupling],
    log:
        logdir_combine + "/rnap/fiberseq_rnap_coupling.log"
    threads: rule_res("fiberseq_rnap").get("threads", 4)
    benchmark: logdir_combine + "/rnap/fiberseq_rnap_coupling.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_rnap", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "rnap.yaml"
    container:
        sif("rnap.yaml", "fiberseq_rnap_coupling")
    params:
        script = ROOT_DIR + "/modules/fiberseq/rnap/bin/rnap_coupling.py",
        feature = config.get("Params", {}).get("fiberseq_rnap", {}).get(
            "fiberseq_rnap_coupling", {}).get("feature") or "ppp",
        formats = _formats_coupling,
        p = config.get("Params", {}).get("fiberseq_rnap", {}).get(
            "fiberseq_rnap_coupling", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_rnap_coupling", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start RNAP coupling at {current_time}")
            coupling_outdir = outdir + "/coupling"
            os.makedirs(coupling_outdir, exist_ok=True)
            script = receipt_script(f"fiberseq_rnap_coupling_{current_time}.sh")
            plain_script = os.path.join(coupling_outdir, "fiberseq_rnap_coupling.sh")
            cmd = [
                "python", params.script,
                "-g", str(input.genes),
                "-F", str(params.feature),
                "-d", str(params.p.get("max_distance", 10000)),
                "-o", coupling_outdir,
                "--n-bins", str(params.p.get("n_bins", 8)),
                "--n-boot", str(params.p.get("n_boot", 1000)),
                "--seed", str(params.p.get("seed", 0)),
                "--dpi", str(params.p.get("dpi", 300)),
            ]
            for gene_reads in input.gene_reads:
                cmd += ["-r", str(gene_reads)]
            if getattr(input, "tads", None):
                cmd += ["--tads", str(input.tads)]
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
            rule_logger.error(f"Error occurred during fiberseq_rnap_coupling: {e}\n")
            raise RuntimeError(f"Error occurred during fiberseq_rnap_coupling: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"RNAP coupling finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule fiberseq_rnap_result:
    input:
        footprints = expand(
            outdir + "/{sample_id}/{sample_id}.rnap_footprints.tsv",
            sample_id=samples),
        gene_reads = expand(
            outdir + "/{sample_id}/{sample_id}.rnap_gene_reads.tsv",
            sample_id=samples),
        nuc_gmm = expand(
            outdir + "/{sample_id}/{sample_id}.rnap_nuc_gmm.tsv",
            sample_id=samples),
        summary = expand(
            outdir + "/{sample_id}/{sample_id}.rnap_summary.tsv",
            sample_id=samples),
        pair = outdir + "/coupling/rnap_pair_coupling." + feature + ".tsv",
        binned = outdir + "/coupling/rnap_binned_or." + feature + ".tsv",
        plots = [outdir + "/coupling/rnap_coupling." + feature + "." + fmt
                 for fmt in _formats_coupling],
