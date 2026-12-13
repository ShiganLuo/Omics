include: "../../common/common.smk"

import json  # noqa: E402  (not in common.smk; groups -> engine CLI JSON)


outdir = config.get("outdir") or "fiberseq_analysis/cen_read_level"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
env = config.get("env", {})

formats = config.get("Params", {}).get("cen_read_level", {}).get("formats") or ["png"]

def _group_samples():
    groups = config.get("Params", {}).get("cen_read_level", {}).get("groups") or {}
    return [s for v in groups.values() for s in v]


def _aligned_indir():
    return config.get("aligned_indir") or config.get("indir")


rule cen_read_level_known_aligned:
    """比对对照集:对齐 BAM 在 alphaSat 阵列区间上的 read 名清单
    (筛查灵敏度对照 + 流失量化)。"""
    input:
        bam = lambda wildcards: _aligned_indir() +
            f"/{wildcards.sample_id}/{wildcards.sample_id}.fiberseq.fire.sorted.bam",
        sat_bed = lambda wildcards: _require(
            config.get("genome", {}).get("sat_arrays_bed"),
            "genome.sat_arrays_bed", "cen_read_level"),
    output:
        names = outdir + "/{sample_id}_known_aligned_names.txt",
    log:
        logdir + "/cen_read_level/cen_read_level_known_aligned.{sample_id}.log"
    threads: rule_res("cen_read_level_known_aligned").get("threads", 2)
    benchmark: logdir + "/cen_read_level/cen_read_level_known_aligned.{sample_id}.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "cen_read_level_known_aligned", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "cen_read_level_known_aligned")
    params:
        script = ROOT_DIR + "/modules/fiberseq/cen_read_level/bin/collect_known_aligned.py",
        outdir = outdir,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("cen_read_level_known_aligned", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start cen_read_level_known_aligned at {current_time}")
            os.makedirs(os.path.dirname(str(output.names)), exist_ok=True)
            script = receipt_script(
                f"cen_read_level_known_aligned_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}.known_aligned.sh")
            cmd = [
                "python", str(params.script),
                "--sample", wildcards.sample_id,
                "--bam", str(input.bam),
                "--sat-bed", str(input.sat_bed),
                "--outdir", params.outdir,
                "--log", log_path,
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
            rule_logger.error(f"Error occurred during cen_read_level_known_aligned: {e}\n")
            raise RuntimeError(f"Error occurred during cen_read_level_known_aligned: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cen_read_level_known_aligned finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule cen_read_level_scan:
    """无比对单分子筛查:原始 fire BAM 全库流式扫描,k-mer 面板命中密度 +
    6mA/mCpG 计数,逐 read 表 + 全库统计(带指纹重放缓存)。"""
    input:
        bam = lambda wildcards: (config.get("indir") or ".") +
            f"/{wildcards.sample_id}/{wildcards.sample_id}.fiberseq.fire.bam",
        panel = lambda wildcards: _require(
            config.get("genome", {}).get("alphasat_panel"),
            "genome.alphasat_panel", "cen_read_level"),
        known = outdir + "/{sample_id}_known_aligned_names.txt",
    output:
        tsv = outdir + "/{sample_id}_alphasat_reads.tsv",
        summary = outdir + "/{sample_id}_scan_summary.json",
    log:
        logdir + "/cen_read_level/cen_read_level_scan.{sample_id}.log"
    threads: rule_res("cen_read_level_scan").get("threads", 2)
    benchmark: logdir + "/cen_read_level/cen_read_level_scan.{sample_id}.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "cen_read_level_scan", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "cen_read_level_scan")
    params:
        script = ROOT_DIR + "/modules/fiberseq/cen_read_level/bin/alphasat_read_scan.py",
        outdir = outdir,
        floor = config.get("Params", {}).get("cen_read_level", {}).get("floor", 0.002),
        force_rerun = config.get("Params", {}).get("cen_read_level", {}).get("force_rerun", False),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("cen_read_level_scan", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start cen_read_level_scan at {current_time}")
            os.makedirs(os.path.dirname(str(output.tsv)), exist_ok=True)
            script = receipt_script(
                f"cen_read_level_scan_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}.scan.sh")
            cmd = [
                "python", str(params.script),
                "--bam", str(input.bam),
                "--sample", wildcards.sample_id,
                "--panel", str(input.panel),
                "--outdir", params.outdir,
                "--known-names", str(input.known),
                "--floor", str(params.floor),
                "--log", log_path,
            ]
            if params.force_rerun:
                cmd += ["--force-rerun"]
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
            rule_logger.error(f"Error occurred during cen_read_level_scan: {e}\n")
            raise RuntimeError(f"Error occurred during cen_read_level_scan: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cen_read_level_scan finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule cen_read_level_compare:
    """两组比较:分子层 MWU(可及性/mCpG)+ 分子占比卡方 + fig1-fig3 +
    cen_read_level_stats.tsv。"""
    input:
        scans = lambda wildcards: (
            [outdir + f"/{s}_alphasat_reads.tsv" for s in _group_samples()] +
            [outdir + f"/{s}_scan_summary.json" for s in _group_samples()]),
    output:
        stats = outdir + "/cen_read_level_stats.tsv",
        figs = [outdir + "/fig1_attrition_abundance." + fmt for fmt in formats] +
               [outdir + "/fig2_accessibility." + fmt for fmt in formats] +
               [outdir + "/fig3_mcpg." + fmt for fmt in formats],
    log:
        logdir + "/cen_read_level/cen_read_level_compare.log"
    threads: rule_res("cen_read_level_compare").get("threads", 2)
    benchmark: logdir + "/cen_read_level/cen_read_level_compare.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "cen_read_level_compare", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "cen_read_level_compare")
    params:
        script = ROOT_DIR + "/modules/fiberseq/cen_read_level/bin/compare_cen_reads.py",
        outdir = outdir,
        groups = config.get("Params", {}).get("cen_read_level", {}).get("groups") or {},
        formats = formats,
        dpi = config.get("Params", {}).get("cen_read_level", {}).get("dpi", 200),
        density_min = config.get("Params", {}).get("cen_read_level", {}).get("density_min", 0.05),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("cen_read_level_compare", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start cen_read_level_compare at {current_time}")
            os.makedirs(os.path.dirname(str(output.stats)), exist_ok=True)
            script = receipt_script(f"cen_read_level_compare_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, "cen_read_level_compare.sh")
            cmd = [
                "python", str(params.script),
                "--groups", json.dumps(params.groups),
                "--outdir", params.outdir,
                "--dpi", str(params.dpi),
                "--density-min", str(params.density_min),
                "--log", log_path,
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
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
            rule_logger.error(f"Error occurred during cen_read_level_compare: {e}\n")
            raise RuntimeError(f"Error occurred during cen_read_level_compare: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"cen_read_level_compare finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule cen_read_level_result:
    input:
        stats = outdir + "/cen_read_level_stats.tsv",
        scans = [outdir + f"/{s}_alphasat_reads.tsv" for s in _group_samples()],
        summaries = [outdir + f"/{s}_scan_summary.json" for s in _group_samples()],
        names = [outdir + f"/{s}_known_aligned_names.txt" for s in _group_samples()],
