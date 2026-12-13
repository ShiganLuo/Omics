include: "../../common/common.smk"

import json  # noqa: E402  (not in common.smk; groups/bams -> engine CLI JSON)


outdir = config.get("outdir") or "fiberseq_analysis/repeatome"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."


def _group_bam_list(wildcards):
    """BAM paths of all samples in the two comparison groups (deduped)."""
    groups = config.get("Params", {}).get("repeat_accessibility", {}).get("groups") or {}
    bams = config.get("inputs", {}).get("repeat_accessibility", {}).get("bam") or {}
    out = []
    for slist in groups.values():
        for s in slist:
            bam = _require(bams.get(s),
                           f"inputs.repeat_accessibility.bam.{s}",
                           "repeat_accessibility")
            if bam not in out:
                out.append(bam)
    return out


rule repeat_accessibility:
    """Genome-wide repeatome m6A/mCpG per-aligned-Mb quantification for two
    groups over telocen regions, satellite arrays, TE family pools and random
    windows, with the four-criterion measurement admission audit."""
    input:
        regions = lambda wildcards: _require(
            config.get("genome", {}).get("telocen_bed"),
            "genome.telocen_bed", "repeat_accessibility"),
        sat_arrays = lambda wildcards: _require(
            config.get("genome", {}).get("sat_arrays_bed"),
            "genome.sat_arrays_bed", "repeat_accessibility"),
        repeat_universe = lambda wildcards: _require(
            config.get("genome", {}).get("repeat_universe_bed"),
            "genome.repeat_universe_bed", "repeat_accessibility"),
        fai = lambda wildcards: _require(
            config.get("genome", {}).get("fai_index"),
            "genome.fai_index", "repeat_accessibility"),
        bams = _group_bam_list,
    output:
        windows_bed = outdir + "/random_windows.bed",
        windows_tsv = outdir + "/random_windows.tsv",
        telocen_tsv = outdir + "/telocen_regions_quant.tsv",
        sat_tsv = outdir + "/sat_arrays_quant.tsv",
        family_tsv = outdir + "/te_family_quant.tsv",
        class_summary = outdir + "/class_summary.tsv",
    log:
        logdir + "/repeat_accessibility/repeat_accessibility.log"
    threads: rule_res("repeat_accessibility").get("threads", 8)
    benchmark: logdir + "/repeat_accessibility/repeat_accessibility.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "repeat_accessibility", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "repeat_accessibility")
    params:
        script = ROOT_DIR + "/modules/fiberseq/repeat_accessibility/bin/repeat_quant.py",
        outdir = outdir,
        groups = config.get("Params", {}).get("repeat_accessibility", {}).get("groups") or {},
        bams = config.get("inputs", {}).get("repeat_accessibility", {}).get("bam") or {},
        random_windows_n = config.get("Params", {}).get("repeat_accessibility", {}).get("random_windows_n") or 200,
        random_seed = config.get("Params", {}).get("repeat_accessibility", {}).get("random_seed") or 20261213,
        mapq_min = config.get("Params", {}).get("repeat_accessibility", {}).get("mapq_min") or 20,
        min_reads = config.get("Params", {}).get("repeat_accessibility", {}).get("min_reads") or 10,
        min_mapq_reads = config.get("Params", {}).get("repeat_accessibility", {}).get("min_mapq_reads") or 10,
        min_breadth = config.get("Params", {}).get("repeat_accessibility", {}).get("min_breadth") or 0.9,
        min_fibers = config.get("Params", {}).get("repeat_accessibility", {}).get("min_fibers") or 1,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("repeat_accessibility", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start repeat_accessibility at {current_time}")
            sample_outdir = os.path.dirname(str(output.class_summary))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"repeat_accessibility_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, "repeat_accessibility.sh")
            cmd = [
                "python", str(params.script),
                "--regions", str(input.regions),
                "--sat-arrays", str(input.sat_arrays),
                "--repeat-universe", str(input.repeat_universe),
                "--fai", str(input.fai),
                "--outdir", params.outdir,
                "--threads", str(threads),
                "--windows", str(params.random_windows_n),
                "--seed", str(params.random_seed),
                "--mapq-min", str(params.mapq_min),
                "--min-reads", str(params.min_reads),
                "--min-mapq-reads", str(params.min_mapq_reads),
                "--min-breadth", str(params.min_breadth),
                "--min-fibers", str(params.min_fibers),
                "--log", log_path,
                "--groups", json.dumps(params.groups),
                "--bams", json.dumps(params.bams),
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
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during repeat_accessibility: {e}\n")
            raise RuntimeError(f"Error occurred during repeat_accessibility: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"repeat_accessibility finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule repeat_accessibility_result:
    input:
        windows_bed = outdir + "/random_windows.bed",
        windows_tsv = outdir + "/random_windows.tsv",
        telocen_tsv = outdir + "/telocen_regions_quant.tsv",
        sat_tsv = outdir + "/sat_arrays_quant.tsv",
        family_tsv = outdir + "/te_family_quant.tsv",
        class_summary = outdir + "/class_summary.tsv",
