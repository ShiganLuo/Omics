include: "../../common/common.smk"



outdir = config.get("outdir") or "fiberseq_analysis/repeatome"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
mods = config.get("Params", {}).get("repeatome", {}).get("mod") or ["m6A", "5mC", "5hmC"]
if isinstance(mods, str):
    mods = [mods]
MOD_TAGS = {"m6A": "m6A", "5mC": "5mC", "5hmC": "5hmC", "5mC+5hmC": "5mC_5hmC"}
mod_tags = ["_" + MOD_TAGS.get(m, m) for m in mods]
formats = config.get("Params", {}).get("repeatome", {}).get("formats") or ["png"]
if isinstance(formats, str):
    formats = [formats]


def _group_bam_list(wildcards):
    """BAM paths of all samples in the two comparison groups (deduped)."""
    groups = config.get("Params", {}).get("repeatome", {}).get("groups") or {}
    bams = config.get("inputs", {}).get("repeatome", {}).get("bam") or {}
    out = []
    for slist in groups.values():
        for s in slist:
            bam = _require(bams.get(s),
                           f"inputs.repeatome.bam.{s}",
                           "repeatome")
            if bam not in out:
                out.append(bam)
    return out


rule repeatome:
    """Genome-wide repeatome modification-channel quantification for two
    groups over telocen regions, satellite arrays, TE family pools and random
    windows, with the four-criterion measurement admission audit. One tagged
    result set per entry of Params.repeatome.mod (default all three: m6A,
    5mC, 5hmC; optional 5mC+5hmC combined channel)."""
    input:
        regions = lambda wildcards: _require(
            config.get("genome", {}).get("telocen_bed"),
            "genome.telocen_bed", "repeatome"),
        sat_arrays = lambda wildcards: _require(
            config.get("genome", {}).get("sat_arrays_bed"),
            "genome.sat_arrays_bed", "repeatome"),
        repeat_universe = lambda wildcards: _require(
            config.get("genome", {}).get("repeat_universe_bed"),
            "genome.repeat_universe_bed", "repeatome"),
        fai = lambda wildcards: _require(
            config.get("genome", {}).get("fai_index"),
            "genome.fai_index", "repeatome"),
        bams = _group_bam_list,
    output:
        windows_bed = outdir + "/random_windows.bed",
        windows_tsv = [outdir + f"/random_windows{t}.tsv" for t in mod_tags],
        telocen_tsv = [outdir + f"/telocen_regions_quant{t}.tsv" for t in mod_tags],
        sat_tsv = [outdir + f"/sat_arrays_quant{t}.tsv" for t in mod_tags],
        family_tsv = [outdir + f"/te_family_quant{t}.tsv" for t in mod_tags],
        class_summary = [outdir + f"/class_summary{t}.tsv" for t in mod_tags],
    log:
        logdir + "/repeatome/repeatome.log"
    threads: rule_res("repeatome").get("threads", 8)
    benchmark: logdir + "/repeatome/repeatome.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "repeatome", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "repeatome")
    params:
        script = ROOT_DIR + "/modules/fiberseq/repeatome/bin/repeat_quant.py",
        outdir = outdir,
        mods = mods,
        groups = config.get("Params", {}).get("repeatome", {}).get("groups") or {},
        bams = config.get("inputs", {}).get("repeatome", {}).get("bam") or {},
        random_windows_n = config.get("Params", {}).get("repeatome", {}).get("random_windows_n") or 200,
        random_seed = config.get("Params", {}).get("repeatome", {}).get("random_seed") or 20261213,
        mapq_min = config.get("Params", {}).get("repeatome", {}).get("mapq_min") or 20,
        min_reads = config.get("Params", {}).get("repeatome", {}).get("min_reads") or 10,
        min_mapq_reads = config.get("Params", {}).get("repeatome", {}).get("min_mapq_reads") or 10,
        min_breadth = config.get("Params", {}).get("repeatome", {}).get("min_breadth") or 0.9,
        min_fibers = config.get("Params", {}).get("repeatome", {}).get("min_fibers") or 1,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("repeatome", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start repeatome at {current_time}")
            sample_outdir = os.path.dirname(str(output.class_summary[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"repeatome_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, "repeatome.sh")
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
            for mod in params.mods:
                cmd += ["--mod", str(mod)]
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
            rule_logger.error(f"Error occurred during repeatome: {e}\n")
            raise RuntimeError(f"Error occurred during repeatome: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"repeatome finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule repeatome_plot:
    """Three-channel repeatome comparison figure (unit-level log2FC spectrum,
    significant TE families per channel, per-window log2FC distributions) from
    the tagged result tables; one output file per Params.repeatome.formats."""
    input:
        windows_tsv = [outdir + f"/random_windows{t}.tsv" for t in mod_tags],
        family_tsv = [outdir + f"/te_family_quant{t}.tsv" for t in mod_tags],
        class_summary = [outdir + f"/class_summary{t}.tsv" for t in mod_tags],
    output:
        plots = [outdir + "/fig_repeatome_mod_channels." + fmt for fmt in formats],
    log:
        logdir + "/repeatome/repeatome_plot.log"
    threads: rule_res("repeatome_plot").get("threads", 2)
    benchmark: logdir + "/repeatome/repeatome_plot.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "repeatome_plot", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "repeatome_plot")
    params:
        script = ROOT_DIR + "/modules/fiberseq/repeatome/bin/plot_repeatome_mod_channels.py",
        indir = outdir,
        groups = config.get("Params", {}).get("repeatome", {}).get("groups") or {},
        formats = formats,
        dpi = config.get("Params", {}).get("repeatome", {}).get("dpi") or 300,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("repeatome_plot", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start repeatome_plot at {current_time}")
            fig_dir = os.path.dirname(str(output.plots[0]))
            os.makedirs(fig_dir, exist_ok=True)
            script = receipt_script(f"repeatome_plot_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(fig_dir, "repeatome_plot.sh")
            cmd = [
                "python", str(params.script),
                "--indir", str(params.indir),
                "--groups", json.dumps(params.groups),
                "--dpi", str(params.dpi),
                "--log", log_path,
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during repeatome_plot: {e}\n")
            raise RuntimeError(f"Error occurred during repeatome_plot: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"repeatome_plot finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule repeatome_result:
    input:
        windows_bed = outdir + "/random_windows.bed",
        windows_tsv = [outdir + f"/random_windows{t}.tsv" for t in mod_tags],
        telocen_tsv = [outdir + f"/telocen_regions_quant{t}.tsv" for t in mod_tags],
        sat_tsv = [outdir + f"/sat_arrays_quant{t}.tsv" for t in mod_tags],
        family_tsv = [outdir + f"/te_family_quant{t}.tsv" for t in mod_tags],
        class_summary = [outdir + f"/class_summary{t}.tsv" for t in mod_tags],
        plots = [outdir + "/fig_repeatome_mod_channels." + fmt for fmt in formats],
