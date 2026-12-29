include: "../common/common.smk"

outdir = config.get("outdir") or "fiberhmm"
bam_outdir = config.get("bam_outdir") or f"{OUTDIR_ROOT}/common/7_fiberhmm_bam"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."

params_fh = config.get("Params", {}).get("fiberseq_fiberhmm", {}) or {}
call_p = params_fh.get("fiberhmm_call", {}) or {}
extract_p = params_fh.get("fiberhmm_extract", {}) or {}
mg_p = params_fh.get("fiberhmm_metagene", {}) or {}
mg_formats = mg_p.get("formats") or ["png", "pdf"]
mg_groups = mg_p.get("groups") or {}
genome_cfg = config.get("genome", {}) or {}

TRACK_TYPES = ("nucleosome", "msp", "tf", "m6a")


def _fiberhmm_bam(wildcards):
    """Aligned Fiber-seq BAM for one sample (config inputs.fiberhmm.bam)."""
    bams = config.get("inputs", {}).get("fiberhmm", {}).get("bam", {}) or {}
    bam = bams.get(wildcards.sample_id)
    return _require(bam, "inputs.fiberhmm.bam." + wildcards.sample_id,
                    tool="fiberhmm")


def _metagene_inputs(wildcards=None):
    """Per-sample metagene and proximal tables for all metagene group samples."""
    outs = []
    for grp in (mg_groups or {}).values():
        for s in (grp or []):
            outs.append(outdir + "/" + s + "/metagene/" + s + ".fiberhmm_metagene.tsv")
            outs.append(outdir + "/" + s + "/metagene/" + s + ".fiberhmm_tss_proximal.tsv")
    return outs


rule fiberhmm_call:
    """FiberHMM per-read footprint calling (HMM + nuc/TF recall) on the
    aligned Fiber-seq BAM, with the bounded QC report."""
    input:
        bam = _fiberhmm_bam,
    output:
        bam = maybe_temp(
            bam_outdir + "/{sample_id}/{sample_id}.fiberhmm.bam",
            "fiberseq_fiberhmm"),
        bai = maybe_temp(
            bam_outdir + "/{sample_id}/{sample_id}.fiberhmm.bam.bai",
            "fiberseq_fiberhmm"),
        qc_tsv = bam_outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.tsv",
        qc_json = bam_outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.json",
        qc_curves = bam_outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.curves.json",
        qc_png = bam_outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.png",
        qc_pdf = bam_outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.pdf",
    log:
        logdir + "/{sample_id}/fiberhmm_call.log"
    threads: rule_res("fiberhmm_call").get("threads", 16)
    benchmark: logdir + "/{sample_id}/fiberhmm_call.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberhmm_call", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "fiberhmm.yaml"
    container:
        sif("fiberhmm.yaml", "fiberhmm_call")
    params:
        script = ROOT_DIR + "/modules/fiberhmm/bin/run_call.py",
        p = call_p,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberhmm_call", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start FiberHMM call for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bam))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"fiberhmm_call_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"fiberhmm_call_{wildcards.sample_id}.sh")
            p = params.p
            cmd = [
                "python", params.script,
                "--input-bam", str(input.bam),
                "--output-bam", str(output.bam),
                "--threads", str(threads),
                "--enzyme", str(p.get("enzyme", "hia5")),
                "--seq", str(p.get("seq", "pacbio")),
                "--min-read-length", str(p.get("min_read_length", 1000)),
                "--min-mapq", str(p.get("min_mapq", 0)),
            ]
            if p.get("region_parallel", True):
                cmd += ["--region-parallel",
                        "--region-size", str(p.get("region_size", 10000000))]
            if p.get("skip_scaffolds", False):
                cmd += ["--skip-scaffolds"]
            if p.get("prob_threshold") is not None:
                cmd += ["--prob-threshold", str(p.get("prob_threshold"))]
            if p.get("legacy_tags", False):
                cmd += ["--legacy-tags"]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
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
            rule_logger.error(f"Error occurred during fiberhmm_call for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during fiberhmm_call for {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"FiberHMM call for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule fiberhmm_extract:
    """Per-feature BED12 tracks (nucleosome / msp / tf / m6a) from the
    FiberHMM-called BAM, bgzipped; one file per feature type."""
    input:
        bam = bam_outdir + "/{sample_id}/{sample_id}.fiberhmm.bam",
        bai = bam_outdir + "/{sample_id}/{sample_id}.fiberhmm.bam.bai",
    output:
        nuc = outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_nucleosome.bed.gz",
        msp = outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_msp.bed.gz",
        tf = outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_tf.bed.gz",
        m6a = outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_m6a.bed.gz",
    log:
        logdir + "/{sample_id}/fiberhmm_extract.log"
    threads: rule_res("fiberhmm_extract").get("threads", 4)
    benchmark: logdir + "/{sample_id}/fiberhmm_extract.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberhmm_extract", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "fiberhmm.yaml"
    container:
        sif("fiberhmm.yaml", "fiberhmm_extract")
    params:
        script = ROOT_DIR + "/modules/fiberhmm/bin/run_extract.py",
        p = extract_p,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberhmm_extract", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start FiberHMM extract for sample {wildcards.sample_id} at {current_time}")
            tracks_dir = os.path.dirname(str(output.nuc))
            os.makedirs(tracks_dir, exist_ok=True)
            script = receipt_script(f"fiberhmm_extract_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(tracks_dir, f"fiberhmm_extract_{wildcards.sample_id}.sh")
            p = params.p
            cmd = [
                "python", params.script,
                "--input-bam", str(input.bam),
                "--tracks-dir", tracks_dir,
                "--threads", str(threads),
                "--min-tq", str(p.get("min_tq", 50)),
                "--min-mapq", str(p.get("min_mapq", 0)),
            ]
            if p.get("prob_threshold") is not None:
                cmd += ["--prob-threshold", str(p.get("prob_threshold"))]
            if p.get("block_scores", False):
                cmd += ["--block-scores"]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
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
            rule_logger.error(f"Error occurred during fiberhmm_extract for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during fiberhmm_extract for {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"FiberHMM extract for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule fiberhmm_metagene:
    """TSS metagene of FiberHMM footprint size classes (per sample): size-class
    profiles around all TSS anchors (TSS +/- window, strand-aware) with
    genome-wide density normalisation and per-anchor TSS-proximal densities."""
    input:
        m6a = outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_m6a.bed.gz",
        tf = outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_tf.bed.gz",
        nuc = outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_nucleosome.bed.gz",
        tss = lambda wildcards: _require(genome_cfg.get("genes_bed"),
                                         "genome.genes_bed", "fiberhmm_metagene"),
    output:
        metagene = outdir + "/{sample_id}/metagene/{sample_id}.fiberhmm_metagene.tsv",
        proximal = outdir + "/{sample_id}/metagene/{sample_id}.fiberhmm_tss_proximal.tsv",
    log:
        logdir + "/{sample_id}/fiberhmm_metagene.log"
    threads: rule_res("fiberhmm_metagene").get("threads", 1)
    benchmark: logdir + "/{sample_id}/fiberhmm_metagene.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberhmm_metagene", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "fiberhmm.yaml"
    container:
        sif("fiberhmm.yaml", "fiberhmm_metagene")
    params:
        script = ROOT_DIR + "/modules/fiberhmm/bin/tss_metagene.py",
        window_up = mg_p.get("window_up", 500),
        window_down = mg_p.get("window_down", 1000),
        bin_size = mg_p.get("bin", 10),
        proximal = mg_p.get("proximal", 100),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberhmm_metagene", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start FiberHMM metagene for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.metagene))
            os.makedirs(sample_outdir, exist_ok=True)
            tracks_dir = os.path.dirname(str(input.m6a))
            script = receipt_script(f"fiberhmm_metagene_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"fiberhmm_metagene_{wildcards.sample_id}.sh")
            cmd = [
                "python", params.script,
                "--sample", str(wildcards.sample_id),
                "--tracks-dir", tracks_dir,
                "--tss", str(input.tss),
                "--outdir", sample_outdir,
                "--window", str(params.window_up), str(params.window_down),
                "--bin", str(params.bin_size),
                "--proximal", str(params.proximal),
                "--log", log_path,
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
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
            rule_logger.error(f"Error occurred during fiberhmm_metagene for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during fiberhmm_metagene for {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"FiberHMM metagene for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} (elapsed {elapsed:.1f}s)")


rule fiberhmm_result:
    input:
        bams = expand(
            bam_outdir + "/{sample_id}/{sample_id}.fiberhmm.bam", sample_id=samples),
        bais = expand(
            bam_outdir + "/{sample_id}/{sample_id}.fiberhmm.bam.bai", sample_id=samples),
        qc_tsv = expand(
            bam_outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.tsv", sample_id=samples),
        qc_json = expand(
            bam_outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.json", sample_id=samples),
        qc_curves = expand(
            bam_outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.curves.json", sample_id=samples),
        qc_png = expand(
            bam_outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.png", sample_id=samples),
        qc_pdf = expand(
            bam_outdir + "/{sample_id}/qc/{sample_id}.fiberhmm.qc.pdf", sample_id=samples),
        tracks = expand(
            [outdir + "/{sample_id}/tracks/{sample_id}.fiberhmm_" + t + ".bed.gz"
             for t in TRACK_TYPES],
            sample_id=samples),


rule fiberhmm_metagene_result:
    """Two-group TSS metagene comparison (metagene_compare.tsv +
    proximal_class_tests.tsv + tss_metagene figure), groups from
    Params.fiberhmm.fiberhmm_metagene.groups (single sample per group)."""
    input:
        tables = _metagene_inputs,
    output:
        compare = outdir + "/metagene_compare/metagene_compare.tsv",
        tests = outdir + "/metagene_compare/proximal_class_tests.tsv",
        plots = [outdir + "/metagene_compare/tss_metagene." + fmt for fmt in mg_formats],
    log:
        logdir + "/group/fiberhmm_metagene_result.log"
    threads: rule_res("fiberhmm_metagene_result").get("threads", 1)
    benchmark: logdir + "/group/fiberhmm_metagene_result.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberhmm_metagene_result", attempt=attempt).get("mem_mb", 8000),
    conda:
        "fiberhmm.yaml"
    container:
        sif("fiberhmm.yaml", "fiberhmm_metagene_result")
    params:
        script = ROOT_DIR + "/modules/fiberhmm/bin/compare_metagene.py",
        groups = mg_groups,
        formats = mg_formats,
        dpi = mg_p.get("dpi", 300),
        min_exposure = mg_p.get("min_exposure", 100),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberhmm_metagene_result", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start FiberHMM metagene result at {current_time}")
            pairs = [(k, v[0]) for k, v in (params.groups or {}).items() if v]
            if len(pairs) < 2:
                raise RuntimeError(
                    "Params.fiberhmm.fiberhmm_metagene.groups must define two "
                    f"non-empty groups (label -> [sample]); got {params.groups!r}")
            (g1, s1), (g2, s2) = pairs[0], pairs[1]
            out_dir = os.path.dirname(str(output.compare))
            os.makedirs(out_dir, exist_ok=True)
            script = receipt_script(f"fiberhmm_metagene_result_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(out_dir, "fiberhmm_metagene_result.sh")
            cmd = [
                "python", params.script,
                "--indir", str(outdir),
                "--outdir", out_dir,
                "--g1-label", str(g1), "--g1-sample", str(s1),
                "--g2-label", str(g2), "--g2-sample", str(s2),
                "--formats", *[str(f) for f in params.formats],
                "--dpi", str(params.dpi),
                "--min-exposure", str(params.min_exposure),
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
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
            rule_logger.error(f"Error occurred during fiberhmm_metagene_result: {e}\n")
            raise RuntimeError(f"Error occurred during fiberhmm_metagene_result: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info("FiberHMM metagene result finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} (elapsed {elapsed:.1f}s)")
