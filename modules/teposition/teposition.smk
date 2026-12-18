include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
sample_bams = config.get("sample_bams", {}) or {}

rmsk_gtf = config.get("rmsk_gtf")
gene_gtf = config.get("gene_gtf")

# 指令派生名(读点写全嵌套路径, 变量名 = config 原名)
_formats = (config.get("Params", {}).get("teposition", {}).get("formats")
            or ["png", "svg"])
cell_map_tsv = config.get("Params", {}).get("teposition", {}).get("cell_map_tsv")


rule teposition_annotate:
    """Annotate every rmsk copy of the configured TE units against the gene
    models (position category + strand relation)."""
    input:
        rmsk = lambda wildcards: _require(rmsk_gtf, "rmsk_gtf", tool="teposition"),
        gene_gtf = lambda wildcards: _require(gene_gtf, "gene_gtf", tool="teposition"),
    output:
        per_copy = outdir + "/te_position_per_copy.tsv",
        summary = outdir + "/te_position_summary.tsv",
    log:
        logdir + "/teposition/teposition_annotate.log"
    threads: rule_res("teposition_annotate").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_annotate.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_annotate", input_size=input_size_named(input, "rmsk"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_annotate")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "annotate_gene_position.py"),
        units = config.get("Params", {}).get("teposition", {}).get("units") or [],
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("teposition_annotate", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start teposition_annotate at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"teposition_annotate_{current_time}.sh")
            plain_script = os.path.join(script_dir, "teposition_annotate.sh")
            cmd = [
                "python", params.script,
                "--rmsk-gtf", str(input.rmsk),
                "--gene-gtf", str(input.gene_gtf),
                "--units", ",".join(str(u) for u in params.units),
                "--out-per-copy", str(output.per_copy),
                "--out-summary", str(output.summary),
            ]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during teposition_annotate: {e}\n")
            raise RuntimeError(f"Error occurred during teposition_annotate: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"teposition_annotate finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule teposition_count:
    """Count unique-read support per copy from the scTE BAMs (one unit)."""
    input:
        per_copy = outdir + "/te_position_per_copy.tsv",
        bams = sorted(set(sample_bams.values())),
    output:
        support = outdir + "/te_bam_read_support_per_copy.tsv",
    log:
        logdir + "/teposition/teposition_count.log"
    threads: rule_res("teposition_count").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_count.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_count", input_size=input_size_named(input, "bams"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_count")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "count_bam_reads.py"),
        sample_bams = sample_bams,
        count_unit = config.get("Params", {}).get("teposition", {}).get("count_unit"),
        mapq_unique = config.get("Params", {}).get("teposition", {}).get("mapq_unique"),
        cats = config.get("Params", {}).get("teposition", {}).get("cats"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("teposition_count", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start teposition_count at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"teposition_count_{current_time}.sh")
            plain_script = os.path.join(script_dir, "teposition_count.sh")
            cmd = [
                "python", params.script,
                "--per-copy-tsv", str(input.per_copy),
                "--sample-bams", json.dumps(params.sample_bams),
                "--unit", str(params.count_unit),
                "--out-tsv", str(output.support),
            ]
            if params.mapq_unique:
                cmd += ["--mapq-unique", str(params.mapq_unique)]
            if params.cats:
                cmd += ["--cats", ",".join(str(c) for c in params.cats)]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during teposition_count: {e}\n")
            raise RuntimeError(f"Error occurred during teposition_count: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"teposition_count finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule teposition_mapq:
    """MAPQ distribution probe over the counted copies (QC table)."""
    input:
        per_copy = outdir + "/te_bam_read_support_per_copy.tsv",
        bams = sorted(set(sample_bams.values())),
    output:
        dist = outdir + "/te_mapq_distribution.tsv",
    log:
        logdir + "/teposition/teposition_mapq.log"
    threads: rule_res("teposition_mapq").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_mapq.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_mapq", input_size=input_size_named(input, "bams"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_mapq")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "probe_mapq.py"),
        sample_bams = sample_bams,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("teposition_mapq", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start teposition_mapq at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"teposition_mapq_{current_time}.sh")
            plain_script = os.path.join(script_dir, "teposition_mapq.sh")
            cmd = [
                "python", params.script,
                "--per-copy-tsv", str(input.per_copy),
                "--sample-bams", json.dumps(params.sample_bams),
                "--out-tsv", str(output.dist),
            ]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during teposition_mapq: {e}\n")
            raise RuntimeError(f"Error occurred during teposition_mapq: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"teposition_mapq finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule teposition_sensitivity:
    """Overlap-size sensitivity probe (QC tables)."""
    input:
        per_copy = outdir + "/te_bam_read_support_per_copy.tsv",
        bams = sorted(set(sample_bams.values())),
    output:
        sens = outdir + "/te_overlap_sensitivity.tsv",
        hist = outdir + "/te_overlap_histogram.tsv",
    log:
        logdir + "/teposition/teposition_sensitivity.log"
    threads: rule_res("teposition_sensitivity").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_sensitivity.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_sensitivity", input_size=input_size_named(input, "bams"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_sensitivity")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "probe_overlap_sensitivity.py"),
        sample_bams = sample_bams,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("teposition_sensitivity", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start teposition_sensitivity at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"teposition_sensitivity_{current_time}.sh")
            plain_script = os.path.join(script_dir, "teposition_sensitivity.sh")
            cmd = [
                "python", params.script,
                "--per-copy-tsv", str(input.per_copy),
                "--sample-bams", json.dumps(params.sample_bams),
                "--out-tsv", str(output.sens),
                "--out-hist", str(output.hist),
            ]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during teposition_sensitivity: {e}\n")
            raise RuntimeError(f"Error occurred during teposition_sensitivity: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"teposition_sensitivity finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule teposition_celltype:
    """Attribute counted reads to cell types via the barcode map (only
    registered when cell_map_tsv is configured)."""
    input:
        per_copy = outdir + "/te_bam_read_support_per_copy.tsv",
        cell_map = lambda wildcards: _require(cell_map_tsv, "Params.teposition.cell_map_tsv", tool="teposition"),
        bams = sorted(set(sample_bams.values())),
    output:
        celltype = outdir + "/te_reads_by_celltype.tsv",
        top_loci = outdir + "/te_reads_top_loci_by_celltype.tsv",
        checkpoint = outdir + "/te_reads_by_celltype_checkpoint.tsv",
    log:
        logdir + "/teposition/teposition_celltype.log"
    threads: rule_res("teposition_celltype").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_celltype.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_celltype", input_size=input_size_named(input, "bams"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_celltype")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "assign_reads_celltype.py"),
        sample_bams = sample_bams,
        cats = config.get("Params", {}).get("teposition", {}).get("cats"),
        top_n = config.get("Params", {}).get("teposition", {}).get("top_n"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("teposition_celltype", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start teposition_celltype at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"teposition_celltype_{current_time}.sh")
            plain_script = os.path.join(script_dir, "teposition_celltype.sh")
            cmd = [
                "python", params.script,
                "--per-copy-tsv", str(input.per_copy),
                "--cell-map-tsv", str(input.cell_map),
                "--sample-bams", json.dumps(params.sample_bams),
                "--out-celltype-tsv", str(output.celltype),
                "--out-top-loci-tsv", str(output.top_loci),
                "--out-checkpoint-tsv", str(output.checkpoint),
            ]
            if params.cats:
                cmd += ["--cats", ",".join(str(c) for c in params.cats)]
            if params.top_n:
                cmd += ["--top-n", str(params.top_n)]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during teposition_celltype: {e}\n")
            raise RuntimeError(f"Error occurred during teposition_celltype: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"teposition_celltype finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule teposition_fig_position:
    """Figure: position-category distribution of one TE unit."""
    input:
        per_copy = outdir + "/te_position_per_copy.tsv",
        summary = outdir + "/te_position_summary.tsv",
    output:
        figures = [outdir + "/te_gene_position." + fmt for fmt in _formats],
    log:
        logdir + "/teposition/teposition_fig_position.log"
    threads: rule_res("teposition_fig_position").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_fig_position.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_fig_position", attempt=attempt).get("mem_mb", 4000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_fig_position")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "plot_gene_position.py"),
        dpi = config.get("Params", {}).get("teposition", {}).get("dpi", 300),
        fig_unit = config.get("Params", {}).get("teposition", {}).get("fig_unit"),
        formats = _formats,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("teposition_fig_position", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start teposition_fig_position at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"teposition_fig_position_{current_time}.sh")
            plain_script = os.path.join(script_dir, "teposition_fig_position.sh")
            cmd = [
                "python", params.script,
                "--per-copy-tsv", str(input.per_copy),
                "--summary-tsv", str(input.summary),
                "--out-prefix", script_dir + "/te_gene_position",
                "--dpi", str(params.dpi),
            ]
            if params.fig_unit:
                cmd += ["--unit", str(params.fig_unit)]
            for fmt in params.formats:
                cmd += ["--format", fmt]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during teposition_fig_position: {e}\n")
            raise RuntimeError(f"Error occurred during teposition_fig_position: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"teposition_fig_position finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule teposition_fig_support:
    """Figure: unique-read support by category (non-read-through copies).
    Also writes the per-category summary TSV."""
    input:
        per_copy = outdir + "/te_bam_read_support_per_copy.tsv",
    output:
        summary = outdir + "/te_bam_read_support_summary.tsv",
        figures = [outdir + "/te_bam_read_support." + fmt for fmt in _formats],
    log:
        logdir + "/teposition/teposition_fig_support.log"
    threads: rule_res("teposition_fig_support").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_fig_support.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_fig_support", attempt=attempt).get("mem_mb", 4000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_fig_support")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "plot_read_support.py"),
        dpi = config.get("Params", {}).get("teposition", {}).get("dpi", 300),
        formats = _formats,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("teposition_fig_support", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start teposition_fig_support at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"teposition_fig_support_{current_time}.sh")
            plain_script = os.path.join(script_dir, "teposition_fig_support.sh")
            cmd = [
                "python", params.script,
                "--per-copy-tsv", str(input.per_copy),
                "--summary-tsv", str(output.summary),
                "--out-prefix", script_dir + "/te_bam_read_support",
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["--format", fmt]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during teposition_fig_support: {e}\n")
            raise RuntimeError(f"Error occurred during teposition_fig_support: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"teposition_fig_support finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule teposition_fig_celltype:
    """Figure: per-celltype read composition + top loci (with per-100
    normalization table). Only registered when cell_map_tsv is set."""
    input:
        celltype = outdir + "/te_reads_by_celltype.tsv",
        top_loci = outdir + "/te_reads_top_loci_by_celltype.tsv",
        cell_map = lambda wildcards: _require(cell_map_tsv, "Params.teposition.cell_map_tsv", tool="teposition"),
    output:
        norm = outdir + "/te_reads_by_celltype_per100.tsv",
        figures = [outdir + "/te_reads_celltype." + fmt for fmt in _formats],
    log:
        logdir + "/teposition/teposition_fig_celltype.log"
    threads: rule_res("teposition_fig_celltype").get("threads", 1)
    benchmark: logdir + "/teposition/teposition_fig_celltype.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "teposition_fig_celltype", attempt=attempt).get("mem_mb", 4000),
    conda:
        "teposition.yaml"
    container:
        sif("teposition.yaml", "teposition_fig_celltype")
    params:
        script = os.path.join(ROOT_DIR, "modules", "teposition", "bin",
                              "plot_reads_celltype.py"),
        dpi = config.get("Params", {}).get("teposition", {}).get("dpi", 300),
        sample_label = config.get("Params", {}).get("teposition", {}).get("sample_label"),
        formats = _formats,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("teposition_fig_celltype", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start teposition_fig_celltype at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"teposition_fig_celltype_{current_time}.sh")
            plain_script = os.path.join(script_dir, "teposition_fig_celltype.sh")
            cmd = [
                "python", params.script,
                "--celltype-tsv", str(input.celltype),
                "--top-loci-tsv", str(input.top_loci),
                "--cell-map-tsv", str(input.cell_map),
                "--out-prefix", script_dir + "/te_reads_celltype",
                "--out-norm-tsv", str(output.norm),
                "--dpi", str(params.dpi),
            ]
            if params.sample_label:
                cmd += ["--sample-label", json.dumps(params.sample_label)]
            for fmt in params.formats:
                cmd += ["--format", fmt]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> "
                      f"{shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during teposition_fig_celltype: {e}\n")
            raise RuntimeError(f"Error occurred during teposition_fig_celltype: {e}, "
                               f"you can check the log file {log_path} for more "
                               f"details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"teposition_fig_celltype finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule teposition_result:
    """Panel rule: aggregate this module's deliverables as the node.py
    registration point (modules.md 收尾规则)."""

    input:
        per_copy = outdir + "/te_position_per_copy.tsv",
        summary = outdir + "/te_position_summary.tsv",
        support = outdir + "/te_bam_read_support_per_copy.tsv",
        mapq = outdir + "/te_mapq_distribution.tsv",
        sens = outdir + "/te_overlap_sensitivity.tsv",
        hist = outdir + "/te_overlap_histogram.tsv",
        support_summary = outdir + "/te_bam_read_support_summary.tsv",
        support_figures = [outdir + "/te_bam_read_support." + fmt
                           for fmt in _formats],
        position_figures = [outdir + "/te_gene_position." + fmt
                            for fmt in _formats],
        celltype = ([outdir + "/te_reads_by_celltype.tsv",
                     outdir + "/te_reads_top_loci_by_celltype.tsv",
                     outdir + "/te_reads_by_celltype_checkpoint.tsv",
                     outdir + "/te_reads_by_celltype_per100.tsv"]
                    + [outdir + "/te_reads_celltype." + fmt
                       for fmt in _formats]) if cell_map_tsv else [],
