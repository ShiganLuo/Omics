include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
indir = config.get("indir") or ""
tissues = config.get("tissues") or []
basename = (config.get("Params", {}).get("RenewalBaseline", {}).get("basename")
            or "renewal_baseline")
formats = config.get("Params", {}).get("RenewalBaseline", {}).get("formats") or ["png"]
if isinstance(formats, str):
    formats = [formats]


def renewal_baseline_inputs(wildcards):
    """Declare the auto h5ad of every tissue plus the gene-set GMT."""
    counter = (config.get("Params", {}).get("RenewalBaseline", {}).get("counter")
               or "scTE")
    files = {
        "geneset_gmt": _require(
            config.get("Params", {}).get("RenewalBaseline", {}).get("geneset_gmt"),
            "Params.RenewalBaseline.geneset_gmt", tool="RenewalBaseline"),
    }
    h5ads = []
    for tissue in tissues:
        h5ads.append(_require(
            os.path.join(indir, tissue, f"{tissue}_{counter}_auto.h5ad"),
            f"indir/{tissue}/{tissue}_{counter}_auto.h5ad", tool="RenewalBaseline"))
    files["h5ads"] = h5ads
    return files


rule renewal_baseline_figure:
    "Renewing-compartment fraction and baseline proliferation-load figure."
    input:
        unpack(renewal_baseline_inputs)
    output:
        plots = [outdir + "/" + basename + "." + fmt for fmt in formats],
        renewal = outdir + "/renewing_compartment_fraction.tsv",
        baseline = outdir + "/baseline_proliferation.tsv",
    log:
        logdir + "/RenewalBaseline/renewal_baseline_figure.log"
    benchmark: logdir + "/RenewalBaseline/renewal_baseline_figure.benchmark.tsv"
    threads: rule_res("renewal_baseline_figure").get("threads", 4)
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "renewal_baseline_figure", attempt=attempt).get("mem_mb", 8000),
    conda:
        "RenewalBaseline.yaml"
    container:
        sif("RenewalBaseline.yaml", "renewal_baseline_figure")
    params:
        python = config.get("Procedure", {}).get("python") or "python",
        script = os.path.join(ROOT_DIR, "modules", "RenewalBaseline", "bin",
                              "renewal_baseline.py"),
        counter = lambda wildcards: (
            config.get("Params", {}).get("RenewalBaseline", {}).get("counter") or "scTE"),
        tissues = tissues,
        basename = basename,
        formats = formats,
        dpi = lambda wildcards: (
            config.get("Params", {}).get("RenewalBaseline", {}).get("dpi") or 300),
        proliferation_set = lambda wildcards: (
            config.get("Params", {}).get("RenewalBaseline", {})
            .get("proliferation_set") or "Proliferation load (E2F/G2M, Hallmark)"),
        baseline_group = lambda wildcards: config.get("Params", {}).get(
            "RenewalBaseline", {}).get("baseline_group"),
        group_order = lambda wildcards: (
            config.get("Params", {}).get("RenewalBaseline", {}).get("group_order") or []),
        group_labels = lambda wildcards: (
            config.get("Params", {}).get("RenewalBaseline", {}).get("group_labels") or {}),
        group_colors = lambda wildcards: (
            config.get("Params", {}).get("RenewalBaseline", {}).get("group_colors") or {}),
        group_samples = lambda wildcards: config.get("sample_groups") or {},
        renewing_cell_types = lambda wildcards: (
            config.get("Params", {}).get("RenewalBaseline", {})
            .get("renewing_cell_types") or {}),
        min_genes = lambda wildcards: (
            config.get("Params", {}).get("RenewalBaseline", {}).get("min_genes") or 10),
        seed = lambda wildcards: (
            config.get("Params", {}).get("RenewalBaseline", {}).get("seed") or 20261223),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("renewal_baseline_figure", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start renewal baseline figure at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script = receipt_script(f"renewal_baseline_figure_{current_time}.sh")
            plain_script = os.path.join(outdir, "renewal_baseline_figure.sh")
            cmd = [
                params.python, params.script,
                "-i", str(indir),
                "-c", str(params.counter),
                "-t", *[str(x) for x in params.tissues],
                "-g", str(input.geneset_gmt),
                "-s", str(params.proliferation_set),
                "-r", json.dumps(params.renewing_cell_types, ensure_ascii=False),
                "-G", json.dumps(params.group_samples, ensure_ascii=False),
                "-b", str(params.baseline_group),
                "-m", str(params.min_genes),
                "-e", str(params.seed),
                "-o", str(outdir),
                "-B", str(params.basename),
                "-f", *[str(x) for x in params.formats],
                "-d", str(params.dpi),
            ]
            if params.group_order:
                cmd += ["-O", *[str(x) for x in params.group_order]]
            if params.group_labels:
                cmd += ["-L", json.dumps(params.group_labels, ensure_ascii=False)]
            if params.group_colors:
                cmd += ["-C", json.dumps(params.group_colors, ensure_ascii=False)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during renewal baseline figure: {e}\n")
            raise RuntimeError(
                f"Error occurred during renewal baseline figure: {e}, "
                f"you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"renewal baseline figure finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule renewal_baseline_result:
    """Panel rule: aggregate deliverables as the node.py registration point."""

    input:
        plots = [outdir + "/" + basename + "." + fmt for fmt in formats],
        renewal = outdir + "/renewing_compartment_fraction.tsv",
        baseline = outdir + "/baseline_proliferation.tsv",
