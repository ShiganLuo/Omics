include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
queries = config.get("Params", {}).get("markerexpr", {}).get("queries") or {}
formats = config.get("Params", {}).get("markerexpr", {}).get("formats") or ["png"]


def _markerexpr_inputs(wildcards):
    """Declare the query's input files; missing inputs fail at DAG build."""
    query = queries[wildcards.query]  # <- Params.markerexpr.queries.{query}
    files = {"h5ad": _require(query.get("h5ad"),
                             f"Params.markerexpr.queries.{wildcards.query}.h5ad",
                             tool="markerexpr")}
    for key in ("marker_file", "cells_file"):
        if query.get(key):
            files[key] = _require(query[key],
                                 f"Params.markerexpr.queries.{wildcards.query}.{key}",
                                 tool="markerexpr")
    return files


wildcard_constraints:
    query = "[^/]+"


rule markerexpr_run:
    """Render one marker-expression dotplot + stats table for one query."""
    input:
        unpack(_markerexpr_inputs),
    output:
        table = outdir + "/{query}/{query}_expression.tsv",
        readme = outdir + "/{query}/README.md",
        plots = [outdir + "/{query}/{query}_dotplot." + fmt for fmt in formats],
    log:
        logdir + "/{query}/markerexpr_run.log"
    threads: rule_res("markerexpr_run").get("threads", 4)
    benchmark: logdir + "/{query}/markerexpr_run.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "markerexpr_run", input_size=input_size_named(input, "h5ad"),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "markerexpr.yaml"
    container:
        sif("markerexpr.yaml", "markerexpr_run")
    params:
        script = os.path.join(ROOT_DIR, "modules", "markerexpr", "bin", "markerexpr.py"),
        python_bin = config.get("Procedure", {}).get("python") or "python",
        query_cfg = queries,
        image_formats = formats,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("markerexpr_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start markerexpr run for query {wildcards.query} at {current_time}")
            query_outdir = os.path.dirname(str(output.table))
            os.makedirs(query_outdir, exist_ok=True)
            script = receipt_script(f"markerexpr_run_{wildcards.query}_{current_time}.sh")
            plain_script = os.path.join(query_outdir, f"markerexpr_run_{wildcards.query}.sh")
            q = params.query_cfg[wildcards.query]  # <- Params.markerexpr.queries.{query}
            cmd = [
                params.python_bin, str(params.script),
                "--h5ad", str(input.h5ad),
                "--out-dir", query_outdir,
                "--out-prefix", wildcards.query,
            ]
            if q.get("cluster"):
                cmd += ["--cluster", str(q["cluster"])]
            if q.get("cells"):
                cmd += ["--cells", *[str(x) for x in q["cells"]]]
            if getattr(input, "cells_file", ""):
                cmd += ["--cells-file", str(input.cells_file)]
            if q.get("markers"):
                cmd += ["--markers", *[str(x) for x in q["markers"]]]
            if getattr(input, "marker_file", ""):
                cmd += ["--marker-file", str(input.marker_file)]
            for key, flag in (("cluster_col", "--cluster-col"),
                              ("marker_category", "--marker-category"),
                              ("label", "--label"),
                              ("vmin", "--vmin"), ("vmax", "--vmax")):
                val = q.get(key)
                if val is not None:
                    cmd += [flag, str(val)]
            for fmt in params.image_formats:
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
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during markerexpr run for query {wildcards.query}: {e}\n")
            raise RuntimeError(f"Error occurred during markerexpr run for query {wildcards.query}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"markerexpr run for query {wildcards.query} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule markerexpr_result:
    """Panel rule: aggregate deliverables as the node.py registration point."""

    input:
        table = expand(outdir + "/{q}/{q}_expression.tsv", q=list(queries)),
        readme = expand(outdir + "/{q}/README.md", q=list(queries)),
        plots = expand(outdir + "/{q}/{q}_dotplot.{fmt}",
                       q=list(queries), fmt=formats),
