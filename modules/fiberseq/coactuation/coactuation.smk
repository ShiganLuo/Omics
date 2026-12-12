include: "../../common/common.smk"

import json  # noqa: E402  (groups -> engine CLI JSON)


indir = config.get("indir", "common/4_elements")
outdir = config.get("outdir", "fiberseq_analysis/coactuation")
logdir = config.get("logdir", "log")
logdir_combine = config.get("logdir_combine", logdir)
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR", ".")
env = config.get("env", {})
bam_dir = config.get("bam_dir", "")
bam_suffix = config.get("bam_suffix", ".fiberseq.fire.sorted.bam")

_formats_fig = config.get("Params", {}).get("fiberseq_coactuation", {}).get(
    "fiberseq_coactuation_fig", {}).get("formats") or ["png"]
if isinstance(_formats_fig, str):
    _formats_fig = [_formats_fig]
rule fiberseq_coactuation_run:
    """Same-fiber co-actuation of unit pairs (unit merge + CMH null + MAPQ vetting)."""
    input:
        peaks = indir + "/{sample_id}/{sample_id}.fire_peaks.bed",
        fire = indir + "/{sample_id}/{sample_id}.fire.bed.gz",
        msp = indir + "/{sample_id}/{sample_id}.msp.bed.gz",
        nuc = indir + "/{sample_id}/{sample_id}.nuc.bed.gz",
        bam = bam_dir + "/{sample_id}/{sample_id}" + bam_suffix,
    output:
        pairs = outdir + "/{sample_id}/{sample_id}.coactuation_pairs.tsv",
        unit_scan = outdir + "/{sample_id}/{sample_id}.coactuation_unit_scan.tsv",
        hotspots = outdir + "/{sample_id}/{sample_id}.coactuation_hotspots.tsv",
        summary = outdir + "/{sample_id}/{sample_id}.coactuation_summary.tsv",
        coverage_matrix = outdir + "/{sample_id}/{sample_id}.coverage.npz",
        fire_matrix = outdir + "/{sample_id}/{sample_id}.fire.npz",
        units_bed = outdir + "/{sample_id}/{sample_id}.units.bed",
    log:
        logdir + "/{sample_id}/fiberseq_coactuation_run.log"
    threads: rule_res("fiberseq_coactuation").get("threads", 4)
    benchmark: logdir + "/{sample_id}/fiberseq_coactuation_run.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_coactuation", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "fiberseq_coactuation_run")
    params:
        script = ROOT_DIR + "/modules/fiberseq/bin/coactuation.py",
        max_distance = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_run", {}).get("max_distance", 50000),
        min_fibers = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_run", {}).get("min_fibers", 10),
        alpha = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_run", {}).get("alpha", 0.05),
        merge_gap = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_run", {}).get("merge_gap", 1000),
        mapq_min = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_run", {}).get("mapq_min", 20),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_coactuation_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start co-actuation for sample {wildcards.sample_id} at {current_time}")
            rule_logger.info("Executing: " + " ".join(
                shlex.quote(str(x)) for x in [
                    "python", params.script,
                    "-p", str(input.peaks), "-f", str(input.fire),
                    "-s", str(input.msp), "-u", str(input.nuc),
                    "-b", str(input.bam), "-o", str(outdir),
                    "--sample", wildcards.sample_id]))
            sample_outdir = os.path.dirname(str(output.pairs))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"fiberseq_coactuation_run_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"fiberseq_coactuation_run_{wildcards.sample_id}.sh")
            cmd = [
                "python", params.script,
                "-p", str(input.peaks),
                "-f", str(input.fire),
                "-s", str(input.msp),
                "-u", str(input.nuc),
                "-b", str(input.bam),
                "-o", sample_outdir,
                "--sample", wildcards.sample_id,
                "-d", str(params.max_distance),
                "-i", str(params.min_fibers),
                "-a", str(params.alpha),
                "-g", str(params.merge_gap),
                "-q", str(params.mapq_min),
                "-l", log_path,
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during fiberseq_coactuation_run for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during fiberseq_coactuation_run for {wildcards.sample_id}: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"co-actuation for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def _fig_inputs(wildcards):
    groups = config.get("Params", {}).get("fiberseq_coactuation", {}).get(
        "fiberseq_coactuation_fig", {}).get("groups") or {}
    if not groups:
        raise ValueError(
            "Params.fiberseq_coactuation.fiberseq_coactuation_fig.groups is "
            "empty; set it to {label: [samples]} (control first, experimental "
            "second) to build the co-actuation comparison figures.")
    files = {
        "fai": _require(config.get("genome", {}).get("fai_index"),
                        "genome.fai_index", tool="fiberseq_coactuation"),
        "pairs": [outdir + f"/{s}/{s}.coactuation_pairs.tsv"
                  for group_samples in groups.values() for s in group_samples],
    }
    gene_labels = config.get("Params", {}).get("fiberseq_coactuation", {}).get(
        "fiberseq_coactuation_fig", {}).get("gene_labels")
    if gene_labels:
        files["gene_labels"] = gene_labels
    chrom_alias = config.get("Params", {}).get("fiberseq_coactuation", {}).get(
        "fiberseq_coactuation_fig", {}).get("chrom_alias")
    if chrom_alias:
        files["chrom_alias"] = chrom_alias
    gtf = config.get("genome", {}).get("gtf")
    if gtf:
        files["gtf"] = gtf
    return files

rule fiberseq_coactuation_fig:
    """Cross-group co-actuation comparison figures (structure + genome map)."""
    input:
        unpack(_fig_inputs),
    output:
        fig1 = [outdir + "/figures/fig1_coactuation_structure." + fmt
                for fmt in _formats_fig],
        fig2 = [outdir + "/figures/fig2_coactuation_map." + fmt
                for fmt in _formats_fig],
        counts = outdir + "/figures/fig1c_nesting_counts.tsv",
        readme = outdir + "/figures/README.md",
    log:
        logdir_combine + "/fiberseq_coactuation/fiberseq_coactuation_fig.log"
    threads: rule_res("fiberseq_coactuation").get("threads", 2)
    benchmark: logdir_combine + "/fiberseq_coactuation/fiberseq_coactuation_fig.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "fiberseq_coactuation", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "fiberseq_coactuation_fig")
    params:
        script = ROOT_DIR + "/modules/fiberseq/bin/coactuation_fig.py",
        groups = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_fig", {}).get("groups") or {},
        formats = _formats_fig,
        p = config.get("Params", {}).get("fiberseq_coactuation", {}).get("fiberseq_coactuation_fig", {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("fiberseq_coactuation_fig", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info("Start co-actuation comparison figures at "
                             f"{current_time}")
            fig_outdir = os.path.dirname(str(output.counts))
            pairs_base = os.path.dirname(fig_outdir)
            os.makedirs(fig_outdir, exist_ok=True)
            script = receipt_script(f"fiberseq_coactuation_fig_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(fig_outdir, "fiberseq_coactuation_fig.sh")
            cmd = [
                "python", params.script,
                "-b", pairs_base,
                "-g", json.dumps(params.groups),
                "-r", str(input.fai),
                "-o", fig_outdir,
                "-a", str(params.p.get("alpha", 0.05)),
                "-f", str(params.formats[0]),
                "-d", str(params.p.get("dpi", 300)),
                "-m", str(params.p.get("max_scatter", 40000)),
                "-s", str(params.p.get("seed", 0)),
                "-F", str(params.p.get("label_flank", 3000000)),
                "-G", str(params.p.get("genome_label", "")),
            ]
            for fmt in params.formats[1:]:
                cmd += ["-f", str(fmt)]
            if getattr(input, "gene_labels", None):
                cmd += ["-e", str(input.gene_labels)]
            if getattr(input, "gtf", None):
                cmd += ["-t", str(input.gtf)]
            if getattr(input, "chrom_alias", None):
                cmd += ["-c", str(input.chrom_alias)]
            cmd += ["-l", log_path]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(
                shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during fiberseq_coactuation_fig: {e}\n")
            raise RuntimeError(f"Error occurred during fiberseq_coactuation_fig: {e}, you can check the log file {log_path} for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info("co-actuation comparison figures finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule fiberseq_coactuation_result:
    input:
        pairs = expand(outdir + "/{sample_id}/{sample_id}.coactuation_pairs.tsv",
                       sample_id=samples),
        unit_scan = expand(outdir + "/{sample_id}/{sample_id}.coactuation_unit_scan.tsv",
                           sample_id=samples),
        hotspots = expand(outdir + "/{sample_id}/{sample_id}.coactuation_hotspots.tsv",
                          sample_id=samples),
        summary = expand(outdir + "/{sample_id}/{sample_id}.coactuation_summary.tsv",
                         sample_id=samples),
        fig1 = [outdir + "/figures/fig1_coactuation_structure." + fmt
                for fmt in _formats_fig],
        fig2 = [outdir + "/figures/fig2_coactuation_map." + fmt
                for fmt in _formats_fig],
        fig_counts = outdir + "/figures/fig1c_nesting_counts.tsv",
