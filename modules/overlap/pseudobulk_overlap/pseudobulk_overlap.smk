include: "../../common/common.smk"
import json  # noqa: E402  (common.smk 未导入而本模块需要的包)

indir = config.get("indir") or "output/diff_expression"
outdir = config.get("outdir") or "output/overlap"
logdir = config.get("logdir") or "logs"
ROOT_DIR = config.get("ROOT_DIR") or "."

# 指令串联所需的派生名(变量名 = config 原名)
analyses = list(config.get("overlap_analyses", {}).keys())
formats = config.get("Params", {}).get("pseudobulk_overlap", {}).get("pseudobulk_overlap_run", {}).get("formats") or ["png"]

wildcard_constraints:
    analysis = "[^/]+"


def get_input_for_pseudobulk_overlap(wildcards):
    """Resolve per-analysis inputs by member (derived contrast) name.

    overlap_analyses is the design v2 overlap block verbatim: analysis name ->
    derived contrast strings (<name>.<ref_vs_test>). deg_inputs maps each
    derived contrast to its pseudobulk DEG table; deg_tables order follows the
    member order of the analysis. The DEG tables are side products of the
    scanpy_pseudobulk jobs (only pseudobulk_report.html is a declared output),
    so inside a workflow the ordering edge is `prerequisites` (one report html
    per tissue/counter) and a deg table joins the DAG only when it already
    exists; standalone runs keep the tables as real inputs.
    """
    members = config.get("overlap_analyses", {}).get(wildcards.analysis, [])
    deg_inputs = config.get("deg_inputs", {})
    return {
        "deg_tables": [deg_inputs[m] for m in members
                       if os.path.isfile(str(deg_inputs.get(m)))],
        "prerequisites": config.get("prerequisites") or [],
    }


rule pseudobulk_overlap_run:
    input:
        unpack(get_input_for_pseudobulk_overlap)
    output:
        counts = outdir + "/{analysis}/overlap_counts.tsv",
        members = outdir + "/{analysis}/region_members.tsv",
        figs = [outdir + "/{analysis}/venn." + fmt for fmt in formats],
    log:
        logdir + "/{analysis}/pseudobulk_overlap_run.log"
    threads: rule_res("pseudobulk_overlap_run").get("threads", 1)
    benchmark: logdir + "/{analysis}/pseudobulk_overlap_run.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "pseudobulk_overlap_run", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    params:
        python = config.get("Procedure", {}).get("python") or "python",
        script = os.path.join(ROOT_DIR, "modules", "overlap", "bin", "pseudobulk_overlap.py"),
        deg_inputs = lambda wildcards: {
            m: config.get("deg_inputs", {}).get(m)
            for m in config.get("overlap_analyses", {}).get(wildcards.analysis, [])},
        padj_cut = config.get("Params", {}).get("pseudobulk_overlap", {}).get("pseudobulk_overlap_run", {}).get("padj_cut", 0.05),
        lfc_cut = config.get("Params", {}).get("pseudobulk_overlap", {}).get("pseudobulk_overlap_run", {}).get("lfc_cut", 1.0),
        unit = config.get("Params", {}).get("pseudobulk_overlap", {}).get("pseudobulk_overlap_run", {}).get("unit", "te_subfamily"),
        aggregate = config.get("Params", {}).get("pseudobulk_overlap", {}).get("pseudobulk_overlap_run", {}).get("aggregate", "any_cell_type"),
        formats = formats,
        dpi = config.get("Params", {}).get("pseudobulk_overlap", {}).get("pseudobulk_overlap_run", {}).get("dpi", 300),
    conda:
        "../overlap.yaml"
    container:
        sif("overlap.yaml", "pseudobulk_overlap_run")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("pseudobulk_overlap_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start pseudobulk_overlap run for analysis {wildcards.analysis} at {current_time}")
            sample_outdir = os.path.dirname(str(output.counts))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"pseudobulk_overlap_run_{wildcards.analysis}_{current_time}.sh")
            plain_script = os.path.join(
                sample_outdir,
                f"pseudobulk_overlap_run_{wildcards.analysis}.sh")
            cmd = [
                params.python, params.script,
                "--analysis", str(wildcards.analysis),
                "--outdir", sample_outdir,
                "--deg-inputs", json.dumps(params.deg_inputs),
                "--padj", str(params.padj_cut),
                "--lfc", str(params.lfc_cut),
                "--unit", str(params.unit),
                "--aggregate", str(params.aggregate),
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(str(x) for x in cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during pseudobulk_overlap run for analysis {wildcards.analysis}: {e}\n")
            raise RuntimeError(f"Error occurred during pseudobulk_overlap run for analysis {wildcards.analysis}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"pseudobulk_overlap run for analysis {wildcards.analysis} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule pseudobulk_overlap_result:
    input:
        counts = expand(outdir + "/{analysis}/overlap_counts.tsv",
                        analysis=analyses),
        members = expand(outdir + "/{analysis}/region_members.tsv",
                         analysis=analyses),
        figs = expand(outdir + "/{analysis}/venn.{fmt}",
                      analysis=analyses, fmt=formats),
