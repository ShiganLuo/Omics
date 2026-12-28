
include: "../common/common.smk"


ROOT_DIR = config.get("ROOT_DIR") or "."
indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
logdir_combine = config.get("logdir_combine", logdir)
vep_outdir = config.get("vep_outdir") or outdir
comparisons = config.get("comparisons", {})
comparison_names = list(comparisons)
vcf_dir = config.get("vcf_dir", "")
vcf_suffix = config.get("vcf_suffix", ".sv.vcf.gz")
vcf_pattern = config.get("vcf_pattern") or "{sample_id}/{sample_id}{vcf_suffix}"

_formats_sv_exp_specific = config.get("Params", {}).get("sv", {}).get("sv_exp_specific", {}).get("formats") or ["png"]
if isinstance(_formats_sv_exp_specific, str):
    _formats_sv_exp_specific = [_formats_sv_exp_specific]
_formats_sv_exp_circos = config.get("Params", {}).get("sv", {}).get("sv_exp_circos", {}).get("formats") or ["png"]
if isinstance(_formats_sv_exp_circos, str):
    _formats_sv_exp_circos = [_formats_sv_exp_circos]
_formats_sv_gene_model = config.get("Params", {}).get("sv", {}).get("sv_gene_model", {}).get("formats") or ["png"]
if isinstance(_formats_sv_gene_model, str):
    _formats_sv_gene_model = [_formats_sv_gene_model]
_formats_sv_diff_analysis = config.get("Params", {}).get("sv", {}).get("sv_diff_analysis", {}).get("formats") or ["png"]
if isinstance(_formats_sv_diff_analysis, str):
    _formats_sv_diff_analysis = [_formats_sv_diff_analysis]
_formats_sv_oncoprint = config.get("Params", {}).get("sv", {}).get("sv_oncoprint", {}).get("formats") or ["png"]
if isinstance(_formats_sv_oncoprint, str):
    _formats_sv_oncoprint = [_formats_sv_oncoprint]
_formats_sv_mei = config.get("Params", {}).get("sv", {}).get("sv_mei", {}).get("formats") or ["png"]
if isinstance(_formats_sv_mei, str):
    _formats_sv_mei = [_formats_sv_mei]

_genes_sv_gene_model = config.get("Params", {}).get("sv", {}).get("sv_gene_model", {}).get("genes", [])
_threads_sv_gene_model = config.get("Params", {}).get("sv", {}).get("gene_model", {}).get("threads", 1)


def sv_exp_specific_inputs(wildcards):
    """sv_exp_specific file inputs — declared so the DAG validates them up front.

    Per-sample SV VCFs resolve under vcf_dir as
    ``{vcf_dir}/{sample_id}/{sample_id}{vcf_suffix}``.
    """
    c = comparisons[wildcards.comparison]
    return {
        "control_vcfs": [os.path.join(vcf_dir, vcf_pattern.format(sample_id=s, vcf_suffix=vcf_suffix))
                         for s in c["control_samples"]],
        "experiment_vcfs": [os.path.join(vcf_dir, vcf_pattern.format(sample_id=s, vcf_suffix=vcf_suffix))
                            for s in c["experimental_samples"]],
        "fasta": _require(config.get("genome", {}).get("fasta"), "genome.fasta", "sv"),
    }


rule sv_exp_specific_prepare:
    """Merge + extract experiment-specific SVs (no VEP annotation)."""
    input:
        unpack(sv_exp_specific_inputs),
    output:
        merged_vcf = outdir + "/{comparison}/{comparison}_merged.vcf",
        specific_vcf = outdir + "/{comparison}/{comparison}_only.vcf",
        control_vcf = outdir + "/{comparison}/{comparison}_control_callset.vcf",
    log:
        logdir + "/{comparison}/sv_exp_specific_prepare.log"
    threads: rule_res("sv_exp_specific_prepare").get("threads", 1)
    benchmark: logdir + "/{comparison}/sv_exp_specific_prepare.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_exp_specific_prepare", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        script = os.path.join(ROOT_DIR, "modules/sv/bin/exp_specific.py"),
        dist = config.get("Params", {}).get("sv", {}).get("exp_specific", {}).get("dist", 500),
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_exp_specific_prepare")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_exp_specific_prepare", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start sv_exp_specific_prepare for comparison {wildcards.comparison} at {current_time}")
            sample_outdir = os.path.dirname(str(output.merged_vcf))
            os.makedirs(sample_outdir, exist_ok=True)
            outprefix = os.path.join(sample_outdir, wildcards.comparison)
            script = receipt_script(f"sv_exp_specific_prepare_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"sv_exp_specific_prepare_{wildcards.comparison}.sh")
            cmd = [
                "python", params.script, "--stage", "prepare",
                "-c", *list(input.control_vcfs),
                "-e", *list(input.experiment_vcfs),
                "-o", outprefix,
                "-d", str(params.dist),
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_exp_specific_prepare for comparison {wildcards.comparison}: {e}\n")
            raise RuntimeError(f"Error occurred during sv_exp_specific_prepare for comparison {wildcards.comparison}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_exp_specific_prepare for comparison {wildcards.comparison} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule sv_exp_specific:
    """Analyze experiment-specific SVs: summary plots + TE enrichment."""
    input:
        specific_vcf = outdir + "/{comparison}/{comparison}_only.vcf",
        control_vcf = outdir + "/{comparison}/{comparison}_control_callset.vcf",
    output:
        repeatmasker_done = outdir + "/{comparison}/repeatmasker/repeatmasker.done",
        statistics_done = outdir + "/{comparison}/statistics/statistics.done",
    log:
        logdir + "/{comparison}/sv_exp_specific.log"
    threads: rule_res("sv_exp_specific").get("threads", 1)
    benchmark: logdir + "/{comparison}/sv_exp_specific.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_exp_specific", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        script = os.path.join(ROOT_DIR, "modules/sv/bin/exp_specific.py"),
        te_lib = config.get("genome", {}).get("te_lib", ""),
        formats = _formats_sv_exp_specific,
        dpi = config.get("Params", {}).get("sv", {}).get("sv_exp_specific", {}).get("dpi", 300),
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_exp_specific")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_exp_specific", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_exp_specific for comparison {wildcards.comparison} at {current_time}")
            sample_outdir = os.path.dirname(str(input.specific_vcf))
            os.makedirs(sample_outdir, exist_ok=True)
            outprefix = os.path.join(sample_outdir, wildcards.comparison)
            script = receipt_script(f"sv_exp_specific_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"sv_exp_specific_{wildcards.comparison}.sh")
            fmt_args = []
            for fmt in params.formats:
                fmt_args += ["-f", fmt]
            cmd = [
                "python", params.script, "--stage", "analyze",
                "-o", outprefix,
                "--dpi", str(params.dpi),
            ] + fmt_args
            if params.te_lib:
                cmd += ["--te_lib", params.te_lib]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
                with open(str(output.repeatmasker_done), "w") as f:
                    f.write("ok\n")
                with open(str(output.statistics_done), "w") as f:
                    f.write("ok\n")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_exp_specific for comparison {wildcards.comparison}: {e}\n")
            raise RuntimeError(f"Error occurred during sv_exp_specific for comparison {wildcards.comparison}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_exp_specific for comparison {wildcards.comparison} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule sv_exp_circos:
    """Generate Circos plot for experiment-specific SVs."""
    input:
        specific_vcf = outdir + "/{comparison}/{comparison}_only.vcf",
        fasta = lambda wildcards: _require(config.get("genome", {}).get("fasta"), "genome.fasta", "sv"),
    output:
        circos_done = outdir + "/{comparison}/circos/circos.done",
    log:
        logdir + "/{comparison}/sv_exp_circos.log"
    threads: rule_res("sv_exp_circos").get("threads", 1)
    benchmark: logdir + "/{comparison}/sv_exp_circos.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_exp_circos", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        script = os.path.join(ROOT_DIR, "modules/sv/bin/run_circos.py"),
        genome = config.get("Params", {}).get("sv", {}).get("circos", {}).get("genome", "mm39"),
        cytoband = config.get("Params", {}).get("sv", {}).get("circos", {}).get("cytoband", ""),
        ins_bin_size = config.get("Params", {}).get("sv", {}).get("circos", {}).get("ins_bin_size", 100000),
        formats = _formats_sv_exp_circos,
        dpi = config.get("Params", {}).get("sv", {}).get("sv_exp_circos", {}).get("dpi", 300),
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_exp_circos")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_exp_circos", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_exp_circos for comparison {wildcards.comparison} at {current_time}")
            circos_outdir = os.path.dirname(str(output.circos_done))
            os.makedirs(circos_outdir, exist_ok=True)
            script = receipt_script(f"sv_exp_circos_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(os.path.dirname(circos_outdir), f"sv_exp_circos_{wildcards.comparison}.sh")
            fmt_args = []
            for fmt in params.formats:
                fmt_args += ["-f", fmt]
            cmd = [
                "python", params.script,
                "--vcf", input.specific_vcf,
                "--fasta", input.fasta,
                "--outdir", circos_outdir,
                "--genome", params.genome,
                "--ins_bin_size", str(params.ins_bin_size),
                "--dpi", str(params.dpi),
            ] + fmt_args
            if params.cytoband:
                cmd += ["--cytoband", params.cytoband]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
                with open(str(output.circos_done), "w") as f:
                    f.write("ok\n")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_exp_circos for comparison {wildcards.comparison}: {e}\n")
            raise RuntimeError(f"Error occurred during sv_exp_circos for comparison {wildcards.comparison}: {e}, you can check the log file {log_path} for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_exp_circos for comparison {wildcards.comparison} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule sv_gene_model:
    """Generate gene model plots with SV overlay for specified genes."""
    input:
        fasta = lambda wildcards: _require(config.get("genome", {}).get("fasta"), "genome.fasta", "sv"),
        specific_vcf = outdir + "/{comparison}/{comparison}_only.vcf",
        gtf = lambda wildcards: _require(config.get("genome", {}).get("gtf"), "genome.gtf", "sv"),
    output:
        gene_model_done = outdir + "/{comparison}/gene_model/gene_model.done",
    log:
        logdir + "/{comparison}/sv_gene_model.log"
    threads: rule_res("sv_gene_model").get("threads", _threads_sv_gene_model)
    benchmark: logdir + "/{comparison}/sv_gene_model.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_gene_model", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        script = os.path.join(ROOT_DIR, "modules/sv/bin/utils/gene_model.py"),
        genes = _genes_sv_gene_model,
        formats = _formats_sv_gene_model,
        dpi = config.get("Params", {}).get("sv", {}).get("sv_gene_model", {}).get("dpi", 300),
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_gene_model")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_gene_model", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_gene_model for comparison {wildcards.comparison} at {current_time}")
            gene_outdir = os.path.dirname(str(output.gene_model_done))
            os.makedirs(gene_outdir, exist_ok=True)
            script = receipt_script(f"sv_gene_model_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(os.path.dirname(gene_outdir), f"sv_gene_model_{wildcards.comparison}.sh")
            gene_args = []
            for g in params.genes:
                gene_args += ["-g", g]
            fmt_args = []
            for fmt in params.formats:
                fmt_args += ["-f", fmt]
            cmd = [
                "python", params.script,
                "-t", input.gtf,
            ] + gene_args + [
                "-m", input.specific_vcf,
                "-o", gene_outdir,
                "-j", str(threads),
                "--dpi", str(params.dpi),
            ] + fmt_args
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
                with open(str(output.gene_model_done), "w") as f:
                    f.write("ok\n")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_gene_model for comparison {wildcards.comparison}: {e}\n")
            raise RuntimeError(f"Error occurred during sv_gene_model for comparison {wildcards.comparison}: {e}, you can check the log file {log_path} for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_gene_model for comparison {wildcards.comparison} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule sv_diff_analysis:
    """Run SV differential analysis across all comparison groups."""
    input:
        specific_vcfs = expand(outdir + "/{comparison}/{comparison}_only.vcf", comparison=comparison_names),
    output:
        diff_done = outdir + "/sv_diff_analysis/sv_diff_analysis.done",
    log:
        logdir_combine + "/sv/sv_diff_analysis.log"
    threads: rule_res("sv_diff_analysis").get("threads", 1)
    benchmark: logdir_combine + "/sv/sv_diff_analysis.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_diff_analysis", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        script = os.path.join(ROOT_DIR, "modules/sv/bin/pbsv_sv_diff_analysis.py"),
        large_sv_threshold = config.get("Params", {}).get("sv", {}).get("diff_analysis", {}).get("large_sv_threshold", 10000),
        comparison_names = comparison_names,
        formats = _formats_sv_diff_analysis,
        dpi = config.get("Params", {}).get("sv", {}).get("sv_diff_analysis", {}).get("dpi", 300),
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_diff_analysis")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_diff_analysis", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_diff_analysis at {current_time}")
            diff_outdir = os.path.dirname(str(output.diff_done))
            os.makedirs(diff_outdir, exist_ok=True)
            script = receipt_script(f"sv_diff_analysis_{current_time}.sh")
            plain_script = os.path.join(diff_outdir, "sv_diff_analysis.sh")
            fmt_args = []
            for fmt in params.formats:
                fmt_args += ["-f", fmt]
            groups = {name: str(vcf) for name, vcf in zip(params.comparison_names, input.specific_vcfs)}
            cmd = [
                "python", params.script,
                "-o", diff_outdir,
                "-s", str(params.large_sv_threshold),
                "--groups-json", json.dumps(groups, ensure_ascii=False),
                "--dpi", str(params.dpi),
            ] + fmt_args
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
                with open(str(output.diff_done), "w") as f:
                    f.write("ok\n")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_diff_analysis: {e}\n")
            raise RuntimeError(f"Error occurred during sv_diff_analysis: {e}, you can check the log file {log_path} for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_diff_analysis finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule sv_oncoprint:
    """Generate OncoPrint plot from annotated SVs, COSMIC genes, and DESeq2 results."""
    input:
        annotated_tabs = expand(vep_outdir + "/{comp}/{comp}.vep.tab", comp=comparison_names),
        cosmic_file = lambda wildcards: _require(config.get("Params", {}).get("sv", {}).get("oncoprint", {}).get("cosmic_file"), "Params.sv.oncoprint.cosmic_file", "sv"),
    output:
        oncoprint_matrix = outdir + "/sv_oncoprint/oncoprint_matrix.csv",
        oncoprint_done = outdir + "/sv_oncoprint/oncoprint.done",
    log:
        logdir_combine + "/sv/sv_oncoprint.log"
    threads: rule_res("sv_oncoprint").get("threads", 1)
    benchmark: logdir_combine + "/sv/sv_oncoprint.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_oncoprint", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        script = os.path.join(ROOT_DIR, "modules/sv/bin/run_OncoPrint.py"),
        deseq2_files = config.get("Params", {}).get("sv", {}).get("oncoprint", {}).get("deseq2_files", {}),
        comparison_names = comparison_names,
        formats = _formats_sv_oncoprint,
        dpi = config.get("Params", {}).get("sv", {}).get("sv_oncoprint", {}).get("dpi", 300),
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_oncoprint")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_oncoprint", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_oncoprint at {current_time}")
            oncoprint_outdir = os.path.dirname(str(output.oncoprint_matrix))
            os.makedirs(oncoprint_outdir, exist_ok=True)
            script = receipt_script(f"sv_oncoprint_{current_time}.sh")
            plain_script = os.path.join(oncoprint_outdir, "sv_oncoprint.sh")
            fmt_args = []
            for fmt in params.formats:
                fmt_args += ["-f", fmt]
            groups = {name: str(tab) for name, tab in zip(params.comparison_names, input.annotated_tabs)}
            cmd = [
                "python", params.script,
                "--cosmic_file", input.cosmic_file,
                "-o", oncoprint_outdir,
                "--groups-json", json.dumps(groups, ensure_ascii=False),
                "--deseq2-json", json.dumps(params.deseq2_files, ensure_ascii=False),
                "--dpi", str(params.dpi),
            ] + fmt_args
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
                with open(str(output.oncoprint_done), "w") as f:
                    f.write("ok\n")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_oncoprint: {e}\n")
            raise RuntimeError(f"Error occurred during sv_oncoprint: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_oncoprint finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def sv_mei_inputs(wildcards):
    """sv_mei file inputs — declared so the DAG validates them up front.

    Classifier source: Dfam FamDB h5 partition(s) (Params.sv.mei.dfam_h5,
    preferred) or the legacy te_lib consensus FASTA (genome.te_lib).
    Optional reference files join the inputs only when configured, so a
    missing file fails at DAG build instead of mid-execution.
    """
    mei = dict(config.get("Params", {}).get("sv", {}).get("mei", {}) or {})
    dfam_h5 = mei.get("dfam_h5") or []
    mei["dfam_h5"] = [dfam_h5] if isinstance(dfam_h5, str) else list(dfam_h5)
    te_lib = config.get("genome", {}).get("te_lib") or ""
    classifier = mei["dfam_h5"] or ([te_lib] if te_lib and os.path.exists(te_lib) else [])
    if not classifier:
        raise ValueError("sv_mei: set Params.sv.mei.dfam_h5 or genome.te_lib")
    files = {
        "merged_vcf": outdir + f"/{wildcards.comparison}/{wildcards.comparison}_merged.vcf",
        "classifier": classifier,
    }
    genome = config.get("genome", {})
    for name, key in (("fasta", "fasta"), ("gtf", "gtf"), ("te_bed", "repeat_bed")):
        if genome.get(key):
            files[name] = genome[key]
    return files


rule sv_mei:
    """MEI (mobile element insertion) analysis per comparison.

    Consumes the SURVIVOR-merged VCF from sv_exp_specific; classifies INS
    alleles by RepeatMasker (Dfam famdb export or the te_lib consensus),
    detects poly(A)/TSD fingerprints, annotates genomic context, and
    renders the 6-figure suite via the single entry
    modules/sv/bin/mei_analysis.py. TE insertion dating
    (te_age_analysis.py) is a separate standalone analysis, not run here.
    """
    input:
        unpack(sv_mei_inputs),
    output:
        mei_done = outdir + "/{comparison}/mei/mei.done",
    log:
        logdir + "/{comparison}/sv_mei.log"
    threads: rule_res("sv_mei").get("threads", 4)
    benchmark: logdir + "/{comparison}/sv_mei.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_mei", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    params:
        analysis = os.path.join(ROOT_DIR, "modules/sv/bin/mei_analysis.py"),
        mei = config.get("Params", {}).get("sv", {}).get("mei", {}) or {},
        te_lib = config.get("genome", {}).get("te_lib") or "",
        formats = _formats_sv_mei,
        dpi = config.get("Params", {}).get("sv", {}).get("sv_mei", {}).get("dpi", 300),
        ctrl_name = lambda wildcards: (comparisons.get(wildcards.comparison, {}) or {}).get("control_group_name") or "",
        exp_name = lambda wildcards: (comparisons.get(wildcards.comparison, {}) or {}).get("experimental_group_name") or "",
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_mei")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_mei", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_mei for comparison {wildcards.comparison} at {current_time}")
            mei_out = os.path.dirname(str(output.mei_done))
            os.makedirs(mei_out, exist_ok=True)
            script = receipt_script(f"sv_mei_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(os.path.dirname(mei_out), f"sv_mei_{wildcards.comparison}.sh")
            mei = dict(params.mei)
            dfam_h5 = mei.get("dfam_h5") or []
            mei["dfam_h5"] = [dfam_h5] if isinstance(dfam_h5, str) else list(dfam_h5)
            cmd = [
                "python", params.analysis,
                "-i", str(input.merged_vcf),
                "-o", mei_out,
                "--min-len", str(mei.get("min_len", 100)),
                "--full-length-l1", str(mei.get("full_length", 6000)),
                "--full-length-family", mei.get("full_length_family", "L1"),
                "--threads", str(threads),
                "--title", wildcards.comparison,
            ]
            if mei["dfam_h5"]:
                for h5 in mei["dfam_h5"]:
                    cmd += ["--dfam-h5", h5]
                cmd += ["--rm-species", mei.get("rm_species") or "",
                        "--dfam-mode", mei.get("dfam_mode", "export")]
            elif params.te_lib:
                cmd += ["--te-lib", params.te_lib]
            if mei.get("force_rerun"):
                cmd += ["--force-rerun"]
            cmd += ["--te-buckets",
                    json.dumps(mei.get("te_buckets"), ensure_ascii=False)]
            for flag, val in (("--ctrl-name", params.ctrl_name),
                              ("--exp-name", params.exp_name),
                              ("--fasta", getattr(input, "fasta", "")),
                              ("--gtf", getattr(input, "gtf", "")),
                              ("--te-bed", getattr(input, "te_bed", ""))):
                if val:
                    cmd += [flag, str(val)]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
                with open(str(output.mei_done), "w") as f:
                    f.write("ok\n")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_mei for comparison {wildcards.comparison}: {e}\n")
            raise RuntimeError(f"Error occurred during sv_mei for comparison {wildcards.comparison}: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_mei for comparison {wildcards.comparison} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def sv_tra_te_inputs(wildcards):
    """sv_tra_te file inputs — validated up front.

    Needs the SURVIVOR-merged VCF (same as sv_mei), the reference FASTA
    (samtools faidx TE-copy extraction), the TE BED (official col7
    family_id / col8 class_id used verbatim when present) and optionally
    its .fai (real chromosome lengths for the panorama figure).
    """
    files = {
        "merged_vcf": outdir + f"/{wildcards.comparison}/{wildcards.comparison}_merged.vcf",
    }
    genome = config.get("genome", {})
    for name, key in (("fasta", "fasta"), ("te_bed", "repeat_bed"),
                      ("fai", "fai")):
        if genome.get(key):
            files[name] = genome[key]
    if "fasta" not in files:
        raise ValueError("sv_tra_te: genome.fasta is required "
                         "(TE-copy sequence extraction via samtools faidx)")
    if "te_bed" not in files:
        raise ValueError("sv_tra_te: genome.repeat_bed is required "
                         "(breakpoint TE annotation)")
    return files


rule sv_tra_te:
    """TE-associated TRA analysis per comparison (T0-T3 evidence funnel).

    Consumes the SURVIVOR-merged VCF; extracts inter-chromosomal TRA
    events (mirror dedup), tests breakpoint-TE enrichment against a
    permutation null, pairs official RepeatMasker family ids against a
    shuffle expectation, and validates NAHR-grade homology by blastn of
    the two TE copies. Methods: modules/sv/README.md section 3.3 (TRA/TE-TE funnel).
    (bin/utils/tra_te_analysis.py). Figures (tra_te_figures) are part of
    that entry's stage 4.
    """
    input:
        unpack(sv_tra_te_inputs),
    output:
        tra_te_done = outdir + "/{comparison}/tra_te/tra_te.done",
        tra_events_annotated = outdir + "/{comparison}/tra_te/tra_events_annotated.tsv",
        stage3_homology = outdir + "/{comparison}/tra_te/stage3_homology.tsv",
        stage1_by_group = outdir + "/{comparison}/tra_te/stage1_enrichment_by_group.tsv",
        stage2_by_group = outdir + "/{comparison}/tra_te/stage2_family_pairs_by_group.tsv",
    log:
        logdir + "/{comparison}/sv_tra_te.log"
    threads: rule_res("sv_tra_te").get("threads", 4)
    benchmark: logdir + "/{comparison}/sv_tra_te.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_tra_te", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    params:
        analysis = os.path.join(ROOT_DIR, "modules/sv/bin/utils/tra_te_analysis.py"),
        tra_te = config.get("Params", {}).get("sv", {}).get("tra_te", {}) or {},
        samtools_sif = sif("../samtools/samtools.yaml"),
        blast_sif = sif("sv.yaml"),
        n_control = lambda wildcards: len(comparisons[wildcards.comparison].get("control_samples") or []),
        control_label = lambda wildcards: comparisons[wildcards.comparison].get("control_group_name") or "control",
        experimental_label = lambda wildcards: comparisons[wildcards.comparison].get("experimental_group_name") or "experimental",
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_tra_te")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_tra_te", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_tra_te for comparison {wildcards.comparison} at {current_time}")
            tra_out = os.path.dirname(str(output.tra_te_done))
            os.makedirs(tra_out, exist_ok=True)
            script = receipt_script(f"sv_tra_te_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(os.path.dirname(tra_out), f"sv_tra_te_{wildcards.comparison}.sh")
            tt = dict(params.tra_te)
            cmd = [
                "python", params.analysis,
                "--vcf", str(input.merged_vcf),
                "--te-bed", str(input.te_bed),
                "--fasta", str(input.fasta),
                "-o", tra_out,
                "--threads", str(threads),
                "--samtools-sif", params.samtools_sif,
                "--blast-sif", params.blast_sif,
                "--n-perm", str(tt.get("n_perm", 1000)),
                "--n-control", str(params.n_control),
                "--control-label", str(params.control_label),
                "--experimental-label", str(params.experimental_label),
            ]
            fai = getattr(input, "fai", "")
            if fai:
                cmd += ["--fai", str(fai)]
            if tt.get("seed") is not None:
                cmd += ["--seed", str(tt.get("seed", 42))]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
                with open(str(output.tra_te_done), "w") as f:
                    f.write("ok\n")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_tra_te for comparison {wildcards.comparison}: {e}\n")
            raise RuntimeError(f"Error occurred during sv_tra_te for comparison {wildcards.comparison}: {e}, you can check the log file {log_path} for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_tra_te for comparison {wildcards.comparison} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule sv_tra_event_checkpoint:
    """TRA event checkpoint per comparison (n_events / n_breakpoints / has_tra).

    Materialises the empty-TRA decision as a file so the bp_motif rules can
    emit placeholder outputs instead of running the engines on zero events
    (bin/utils/tra_event_checkpoint.py).
    """
    input:
        events = outdir + "/{comparison}/tra_te/tra_events_annotated.tsv",
        tra_te_done = outdir + "/{comparison}/tra_te/tra_te.done",
    output:
        checkpoint = outdir + "/{comparison}/tra_te/tra_event_checkpoint.tsv",
    log:
        logdir + "/{comparison}/sv_tra_event_checkpoint.log"
    benchmark: logdir + "/{comparison}/sv_tra_event_checkpoint.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_tra_event_checkpoint", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        analysis = os.path.join(ROOT_DIR, "modules/sv/bin/utils/tra_event_checkpoint.py"),
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_tra_event_checkpoint")
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_tra_event_checkpoint", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_tra_event_checkpoint for comparison {wildcards.comparison} at {current_time}")
            out_ckpt = str(output.checkpoint)
            os.makedirs(os.path.dirname(out_ckpt), exist_ok=True)
            script = receipt_script(f"sv_tra_event_checkpoint_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(os.path.dirname(os.path.dirname(out_ckpt)),
                                        f"sv_tra_event_checkpoint_{wildcards.comparison}.sh")
            cmd = [
                "python", params.analysis,
                "-e", str(input.events),
                "-o", out_ckpt,
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_tra_event_checkpoint for comparison {wildcards.comparison}: {e}\n")
            raise RuntimeError(f"Error occurred during sv_tra_event_checkpoint for comparison {wildcards.comparison}: {e}, you can check the log file {log_path} for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_tra_event_checkpoint for comparison {wildcards.comparison} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


def sv_tra_bp_motif_inputs(wildcards):
    """sv_tra_bp_motif file inputs — validated up front.

    Consumes the sv_tra_te products (annotated TRA events + blastn homology
    table) plus the reference FASTA (/.fai), the TE BED (TE-context matching
    and TE class labels) and the optional telomere/centromere BED. Per-sample
    SV VCFs of both comparison groups resolve from vcf_dir + vcf_suffix
    (recovery of the BND join form).
    """
    genome = config.get("genome", {})
    c = comparisons[wildcards.comparison]
    te_dir = outdir + f"/{wildcards.comparison}/tra_te"
    files = {
        "events": te_dir + "/tra_events_annotated.tsv",
        "homology": te_dir + "/stage3_homology.tsv",
        "sample_vcfs": [os.path.join(vcf_dir, vcf_pattern.format(sample_id=s, vcf_suffix=vcf_suffix))
                        for s in (list(c.get("control_samples") or []) +
                                  list(c.get("experimental_samples") or []))],
    }
    for name, key in (("fasta", "fasta"), ("te_bed", "repeat_bed"),
                      ("fai", "fai"), ("telocen_bed", "telocen_bed")):
        if genome.get(key):
            files[name] = genome[key]
    if "fasta" not in files:
        raise ValueError("sv_tra_bp_motif: genome.fasta is required "
                         "(breakpoint window extraction)")
    if "te_bed" not in files:
        raise ValueError("sv_tra_bp_motif: genome.repeat_bed is required "
                         "(TE-context background matching)")
    if not files["sample_vcfs"]:
        raise ValueError(
            "sv_tra_bp_motif: comparison "
            f"'{wildcards.comparison}' lists no samples "
            "(control_samples/experimental_samples needed for per-sample "
            "VCF join-form recovery)")
    motif_dir = (config.get("Params", {}).get("sv", {})
                 .get("tra_bp_motif", {}).get("motif_dir")
                 or os.path.join(ROOT_DIR, "modules/sv/assets/motif_lib"))
    if not os.path.isdir(motif_dir):
        raise ValueError(
            "sv_tra_bp_motif: motif directory not found: "
            f"{motif_dir} (set Params.sv.tra_bp_motif.motif_dir or ship "
            "HOMER .motif files in modules/sv/assets/motif_lib)")
    return files


rule sv_tra_bp_motif:
    """Breakpoint-sequence motif mining for TRA events per comparison (stage 4-7).

    Consumes the sv_tra_te products (tra_events_annotated.tsv +
    stage3_homology.tsv); extracts reference windows around every breakpoint
    cluster, builds uniform and GC+TE-context matched backgrounds, tests
    structural-motif / TF-PWM / k-mer enrichment, calls junction
    microhomology and per-event mechanism. Methods:
    bin/utils/TRA_BP_MOTIF_METHODS.md (bin/utils/tra_bp_motif.py).
    """
    input:
        unpack(sv_tra_bp_motif_inputs),
        checkpoint = outdir + "/{comparison}/tra_te/tra_event_checkpoint.tsv",
    output:
        breakpoints = outdir + "/{comparison}/tra_te/bp_motif/breakpoints.tsv",
        events_mechanism = outdir + "/{comparison}/tra_te/bp_motif/events_mechanism.tsv",
        stage4 = outdir + "/{comparison}/tra_te/bp_motif/stage4_composition.tsv",
        stage5 = outdir + "/{comparison}/tra_te/bp_motif/stage5_motif_enrichment.tsv",
        stage5_stratified = outdir + "/{comparison}/tra_te/bp_motif/stage5_stratified.tsv",
        stage6 = outdir + "/{comparison}/tra_te/bp_motif/stage6_kmer.tsv",
        stage7 = outdir + "/{comparison}/tra_te/bp_motif/stage7_junction_mh.tsv",
        windows_all = outdir + "/{comparison}/tra_te/bp_motif/windows_all.tsv",
        windows_features = outdir + "/{comparison}/tra_te/bp_motif/windows_features.tsv",
        windows_bed = outdir + "/{comparison}/tra_te/bp_motif/windows.bed",
        windows_bp = outdir + "/{comparison}/tra_te/bp_motif/windows_bp.fa",
        windows_bg_matched = outdir + "/{comparison}/tra_te/bp_motif/windows_bg_matched.fa",
        windows_bg_uniform = outdir + "/{comparison}/tra_te/bp_motif/windows_bg_uniform.fa",
        summary = outdir + "/{comparison}/tra_te/bp_motif/summary.txt",
        stage4_by_group = outdir + "/{comparison}/tra_te/bp_motif/stage4_composition_by_group.tsv",
        stage5_by_group = outdir + "/{comparison}/tra_te/bp_motif/stage5_motif_enrichment_by_group.tsv",
        stage6_by_group = outdir + "/{comparison}/tra_te/bp_motif/stage6_kmer_by_group.tsv",
    log:
        logdir + "/{comparison}/sv_tra_bp_motif.log"
    threads: rule_res("sv_tra_bp_motif").get("threads", 4)
    benchmark: logdir + "/{comparison}/sv_tra_bp_motif.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_tra_bp_motif", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    params:
        analysis = os.path.join(ROOT_DIR, "modules/sv/bin/utils/tra_bp_motif.py"),
        motif_dir = config.get("Params", {}).get("sv", {}).get("tra_bp_motif", {}).get("motif_dir") or os.path.join(ROOT_DIR, "modules/sv/assets/motif_lib"),
        window = config.get("Params", {}).get("sv", {}).get("tra_bp_motif", {}).get("window", 250),
        bg_per_bp = config.get("Params", {}).get("sv", {}).get("tra_bp_motif", {}).get("bg_per_bp", 10),
        cpg_tol = config.get("Params", {}).get("sv", {}).get("tra_bp_motif", {}).get("cpg_tol", 0.05),
        kmer = config.get("Params", {}).get("sv", {}).get("tra_bp_motif", {}).get("kmer", 6),
        seed = config.get("Params", {}).get("sv", {}).get("tra_bp_motif", {}).get("seed", 42),
        pwm_threshold = config.get("Params", {}).get("sv", {}).get("tra_bp_motif", {}).get("pwm_threshold", 0.8),
        max_events = config.get("Params", {}).get("sv", {}).get("tra_bp_motif", {}).get("max_events", 0),
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_tra_bp_motif")
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_tra_bp_motif", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_tra_bp_motif for comparison {wildcards.comparison} at {current_time}")
            bp_out = os.path.dirname(str(output.stage4))
            os.makedirs(bp_out, exist_ok=True)
            script = receipt_script(f"sv_tra_bp_motif_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(os.path.dirname(bp_out), f"sv_tra_bp_motif_{wildcards.comparison}.sh")
            cmd = [
                "python", params.analysis,
                "-e", str(input.events),
                "-H", str(input.homology),
                "-f", str(input.fasta),
                "-t", str(input.te_bed),
                "-m", str(params.motif_dir),
                "-o", bp_out,
                "-w", str(params.window),
                "-k", str(params.bg_per_bp),
                "-K", str(params.kmer),
                "-r", str(params.seed),
                "-n", str(params.max_events),
                "--pwm-threshold", str(params.pwm_threshold),
                "--cpg-tol", str(params.cpg_tol),
            ]
            fai = getattr(input, "fai", "")
            if fai:
                cmd += ["-x", str(fai)]
            telocen_bed = getattr(input, "telocen_bed", "")
            if telocen_bed:
                cmd += ["-c", str(telocen_bed)]
            for sample_vcf in input.sample_vcfs:
                cmd += ["-s", str(sample_vcf)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_tra_bp_motif for comparison {wildcards.comparison}: {e}\n")
            raise RuntimeError(f"Error occurred during sv_tra_bp_motif for comparison {wildcards.comparison}: {e}, you can check the log file {log_path} for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_tra_bp_motif for comparison {wildcards.comparison} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule sv_tra_bp_motif_strata:
    """TE-class-stratified confound check for the bp_motif enrichment signals.

    Repeats the key enrichment tests inside TE-class strata (LTR/LINE/SINE/
    nonTE) from windows_all.tsv; a signal that survives within strata is not
    a TE-family-composition artifact (bin/utils/verify_te_strata.py).
    """
    input:
        windows_all = outdir + "/{comparison}/tra_te/bp_motif/windows_all.tsv",
    output:
        strata = outdir + "/{comparison}/tra_te/bp_motif/verify_te_strata.tsv",
    log:
        logdir + "/{comparison}/sv_tra_bp_motif_strata.log"
    benchmark: logdir + "/{comparison}/sv_tra_bp_motif_strata.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_tra_bp_motif_strata", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        analysis = os.path.join(ROOT_DIR, "modules/sv/bin/utils/verify_te_strata.py"),
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_tra_bp_motif_strata")
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_tra_bp_motif_strata", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_tra_bp_motif_strata for comparison {wildcards.comparison} at {current_time}")
            bp_out = os.path.dirname(str(output.strata))
            os.makedirs(bp_out, exist_ok=True)
            script = receipt_script(f"sv_tra_bp_motif_strata_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(os.path.dirname(bp_out), f"sv_tra_bp_motif_strata_{wildcards.comparison}.sh")
            cmd = [
                "python", params.analysis,
                "-i", bp_out,
                "-o", bp_out,
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_tra_bp_motif_strata for comparison {wildcards.comparison}: {e}\n")
            raise RuntimeError(f"Error occurred during sv_tra_bp_motif_strata for comparison {wildcards.comparison}: {e}, you can check the log file {log_path} for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_tra_bp_motif_strata for comparison {wildcards.comparison} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule sv_tra_bp_motif_homer:
    """HOMER de novo motif discovery on breakpoint windows (matched background).

    Optional second branch of the bp_motif analysis; runs findMotifs.pl in the
    HOMER SIF (config env['homer']) on windows_bp.fa against
    windows_bg_matched.fa. Gated on Params.sv.tra_bp_motif.homer.enabled in
    node.py (outputs decide flow).
    """
    input:
        bp_fa = outdir + "/{comparison}/tra_te/bp_motif/windows_bp.fa",
        bg_fa = outdir + "/{comparison}/tra_te/bp_motif/windows_bg_matched.fa",
        checkpoint = outdir + "/{comparison}/tra_te/tra_event_checkpoint.tsv",
    output:
        known_results = outdir + "/{comparison}/tra_te/bp_motif/homer/knownResults.txt",
        homer_done = outdir + "/{comparison}/tra_te/bp_motif/homer/homer.done",
    log:
        logdir + "/{comparison}/sv_tra_bp_motif_homer.log"
    threads: rule_res("sv_tra_bp_motif_homer").get("threads", 4)
    benchmark: logdir + "/{comparison}/sv_tra_bp_motif_homer.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_tra_bp_motif_homer", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        findMotifs = config.get("Procedure", {}).get("findMotifs") or "findMotifs.pl",
        length = config.get("Params", {}).get("sv", {}).get("tra_bp_motif", {}).get("homer", {}).get("len", "6,8,10"),
        score = config.get("Params", {}).get("sv", {}).get("tra_bp_motif", {}).get("homer", {}).get("score", 8),
    conda:
        "../homer/homer.yaml"
    container:
        sif("homer.yaml", "sv_tra_bp_motif_homer")
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_tra_bp_motif_homer", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_tra_bp_motif_homer for comparison {wildcards.comparison} at {current_time}")
            homer_out = os.path.dirname(str(output.known_results))
            os.makedirs(homer_out, exist_ok=True)
            has_tra = 0
            with open(str(input.checkpoint)) as fh:
                ck = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
            if len(ck) >= 2 and "has_tra" in ck[0]:
                has_tra = int(ck[1][ck[0].index("has_tra")] or 0)
            if not has_tra:
                rule_logger.info(f"sv_tra_bp_motif_homer: no TRA events for {wildcards.comparison}; writing placeholder outputs")
                if SCRIPT_ONLY:
                    script_only_touch(output)
                else:
                    with open(str(output.known_results), "w") as f:
                        f.write("Motif Name\tConsensus\tP-value\tLog P-value\tq-value (Benjamini)\n")
                    with open(str(output.homer_done), "w") as f:
                        f.write("ok\n")
                return
            script = receipt_script(f"sv_tra_bp_motif_homer_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(os.path.dirname(homer_out), f"sv_tra_bp_motif_homer_{wildcards.comparison}.sh")
            cmd = [
                params.findMotifs,
                str(input.bp_fa), "fasta", homer_out,
                "-bg", str(input.bg_fa),
                "-len", str(params.length),
                "-S", str(params.score),
                "-p", str(threads),
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
                with open(str(output.homer_done), "w") as f:
                    f.write("ok\n")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_tra_bp_motif_homer for comparison {wildcards.comparison}: {e}\n")
            raise RuntimeError(f"Error occurred during sv_tra_bp_motif_homer for comparison {wildcards.comparison}: {e}, you can check the log file {log_path} for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_tra_bp_motif_homer for comparison {wildcards.comparison} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


def sv_tra_bp_motif_fig_inputs(wildcards):
    """sv_tra_bp_motif_figures inputs: bp_motif tables + optional refs."""
    bp_dir = outdir + f"/{wildcards.comparison}/tra_te/bp_motif"
    files = {
        "stage4": bp_dir + "/stage4_composition.tsv",
        "stage5": bp_dir + "/stage5_motif_enrichment.tsv",
        "stage6": bp_dir + "/stage6_kmer.tsv",
        "stage7": bp_dir + "/stage7_junction_mh.tsv",
        "windows_features": bp_dir + "/windows_features.tsv",
        "breakpoints": bp_dir + "/breakpoints.tsv",
    }
    genome = config.get("genome", {})
    for name, key in (("telocen_bed", "telocen_bed"), ("fai", "fai")):
        if genome.get(key):
            files[name] = genome[key]
    return files


rule sv_tra_bp_motif_figures:
    """Figures motif enrichment/composition/mechanism/context for the bp_motif tables (marker: bp_motif.done)."""
    input:
        unpack(sv_tra_bp_motif_fig_inputs),
    output:
        motif_enrichment = outdir + "/{comparison}/tra_te/bp_motif/figs/motif_enrichment.png",
        composition_kmer = outdir + "/{comparison}/tra_te/bp_motif/figs/composition_kmer.png",
        mechanism = outdir + "/{comparison}/tra_te/bp_motif/figs/mechanism.png",
        context = outdir + "/{comparison}/tra_te/bp_motif/figs/context.png",
        bp_motif_done = outdir + "/{comparison}/tra_te/bp_motif/bp_motif.done",
    log:
        logdir + "/{comparison}/sv_tra_bp_motif_figures.log"
    benchmark: logdir + "/{comparison}/sv_tra_bp_motif_figures.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sv_tra_bp_motif_figures", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        analysis = os.path.join(ROOT_DIR, "modules/sv/bin/utils/tra_bp_motif_figures.py"),
        dpi = config.get("Params", {}).get("sv", {}).get("tra_bp_motif", {}).get("dpi", 300),
    conda:
        "sv.yaml"
    container:
        sif("sv.yaml", "sv_tra_bp_motif_figures")
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("sv_tra_bp_motif_figures", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start sv_tra_bp_motif_figures for comparison {wildcards.comparison} at {current_time}")
            fig_out = os.path.dirname(str(output.motif_enrichment))
            bp_out = os.path.dirname(fig_out)
            os.makedirs(fig_out, exist_ok=True)
            script = receipt_script(f"sv_tra_bp_motif_figures_{wildcards.comparison}_{current_time}.sh")
            plain_script = os.path.join(os.path.dirname(bp_out), f"sv_tra_bp_motif_figures_{wildcards.comparison}.sh")
            cmd = [
                "python", params.analysis,
                "-i", bp_out,
                "-o", fig_out,
                "--dpi", str(params.dpi),
            ]
            telocen_bed = getattr(input, "telocen_bed", "")
            if telocen_bed:
                cmd += ["-c", str(telocen_bed)]
            fai = getattr(input, "fai", "")
            if fai:
                cmd += ["-x", str(fai)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
                with open(str(output.bp_motif_done), "w") as f:
                    f.write("ok\n")
        except Exception as e:
            rule_logger.error(f"Error occurred during sv_tra_bp_motif_figures for comparison {wildcards.comparison}: {e}\n")
            raise RuntimeError(f"Error occurred during sv_tra_bp_motif_figures for comparison {wildcards.comparison}: {e}, you can check the log file {log_path} for more details.\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"sv_tra_bp_motif_figures for comparison {wildcards.comparison} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule sv_result:
    """Aggregate all SV analysis outputs as dependency endpoint."""
    input:
        annotated_tabs = expand(vep_outdir + "/{comp}/{comp}.vep.tab", comp=comparison_names),
        repeatmasker_done = expand(outdir + "/{comp}/repeatmasker/repeatmasker.done", comp=comparison_names),
        statistics_done = expand(outdir + "/{comp}/statistics/statistics.done", comp=comparison_names),
        circos_done = expand(outdir + "/{comp}/circos/circos.done", comp=comparison_names),
        gene_model_done = expand(outdir + "/{comp}/gene_model/gene_model.done", comp=comparison_names),
        mei_done = expand(outdir + "/{comp}/mei/mei.done", comp=comparison_names),
        tra_te_done = expand(outdir + "/{comp}/tra_te/tra_te.done", comp=comparison_names),
        tra_event_checkpoint = expand(outdir + "/{comp}/tra_te/tra_event_checkpoint.tsv", comp=comparison_names),
        bp_motif_done = expand(outdir + "/{comp}/tra_te/bp_motif/bp_motif.done", comp=comparison_names),
        diff_done = outdir + "/sv_diff_analysis/sv_diff_analysis.done",
        oncoprint_done = outdir + "/sv_oncoprint/oncoprint.done",
