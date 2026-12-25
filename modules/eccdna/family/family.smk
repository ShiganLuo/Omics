include: "../../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
logdir_combine = config.get("logdir_combine", logdir)
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."
ecdna_dir = config.get("ecdna_dir") or outdir
genome_gtf = (config.get("genome", {}) or {}).get("gtf")

_family_formats = (config.get("Params", {}).get("eccdna", {})
                   .get("family", {}).get("formats") or ["png"])
if isinstance(_family_formats, str):
    _family_formats = [_family_formats]

FAMILY_DIR = os.path.join(outdir, "family")


def _family_beds(wildcards=None):
    """Per-sample decoil filtered BED inputs for the cohort-level rules."""
    return expand(os.path.join(ecdna_dir, "{sample_id}", "decoil",
                               "reconstruct.ecDNA.filtered.bed"),
                  sample_id=samples)


def _require_gtf(wildcards=None):
    return _require(genome_gtf, "genome.gtf", tool="eccdna_family")


rule eccdna_family_cluster:
    """Cross-sample breakpoint-sharing families of ecDNA circles."""
    input:
        beds = _family_beds,
    output:
        families = os.path.join(FAMILY_DIR, "breakpoint_families.tsv"),
    log:
        logdir_combine + "/eccdna/eccdna_family_cluster.log",
    threads: rule_res("eccdna_family_cluster").get("threads", 1)
    benchmark: logdir_combine + "/eccdna/eccdna_family_cluster.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "eccdna_family_cluster", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "../eccdna.yaml"
    container:
        sif("../eccdna.yaml", "eccdna_family_cluster")
    params:
        script = ROOT_DIR + "/modules/eccdna/bin/breakpoint_families.py",
        ecdna_dir = ecdna_dir,
        samples = samples,
        tolerance = config.get("Params", {}).get("eccdna", {}).get(
            "family", {}).get("tolerance", 200),
        min_shared = config.get("Params", {}).get("eccdna", {}).get(
            "family", {}).get("min_shared", 2)
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("eccdna_family_cluster", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start eccdna_family_cluster at {current_time}")
            out_dir = os.path.dirname(str(output.families))
            os.makedirs(out_dir, exist_ok=True)
            script = receipt_script(f"eccdna_family_cluster_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(out_dir, "eccdna_family_cluster.sh")
            cmd = [
                "python", str(params.script),
                "--decoil-dir", str(params.ecdna_dir),
            ]
            for sid in params.samples:
                cmd += ["--samples", str(sid)]
            cmd += [
                "--tolerance", str(params.tolerance),
                "--min-shared", str(params.min_shared),
                "--out", str(output.families),
                "-l", log_path,
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"eccdna_family_cluster failed: {e}")
            raise RuntimeError(
                f"eccdna_family_cluster failed: {e}, check {log_path}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"eccdna_family_cluster finished (elapsed {elapsed:.1f}s)")


rule eccdna_family_genes:
    """Gene annotation of breakpoint-family loci (full/partial containment)."""
    input:
        families = os.path.join(FAMILY_DIR, "breakpoint_families.tsv"),
        beds = _family_beds,
        gtf = _require_gtf,
    output:
        genes = os.path.join(FAMILY_DIR, "breakpoint_family_genes.tsv"),
        structures = os.path.join(FAMILY_DIR,
                                  "breakpoint_family_genes_structures.tsv"),
    log:
        logdir_combine + "/eccdna/eccdna_family_genes.log",
    threads: rule_res("eccdna_family_genes").get("threads", 1)
    benchmark: logdir_combine + "/eccdna/eccdna_family_genes.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "eccdna_family_genes", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../eccdna.yaml"
    container:
        sif("../eccdna.yaml", "eccdna_family_genes")
    params:
        script = ROOT_DIR + "/modules/eccdna/bin/annotate_family_genes.py",
        ecdna_dir = ecdna_dir,
        samples = samples
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("eccdna_family_genes", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start eccdna_family_genes at {current_time}")
            out_dir = os.path.dirname(str(output.genes))
            os.makedirs(out_dir, exist_ok=True)
            script = receipt_script(f"eccdna_family_genes_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(out_dir, "eccdna_family_genes.sh")
            cmd = [
                "python", str(params.script),
                "--families-tsv", str(input.families),
                "--ecdna-dir", str(params.ecdna_dir),
            ]
            for sid in params.samples:
                cmd += ["--samples", str(sid)]
            cmd += [
                "--gtf", str(input.gtf),
                "--out", str(output.genes),
                "-l", log_path,
            ]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"eccdna_family_genes failed: {e}")
            raise RuntimeError(
                f"eccdna_family_genes failed: {e}, check {log_path}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"eccdna_family_genes finished (elapsed {elapsed:.1f}s)")


rule eccdna_family_figure:
    """Breakpoint-family panel figure (one row per family)."""
    input:
        families = os.path.join(FAMILY_DIR, "breakpoint_families.tsv"),
        beds = _family_beds,
        gtf = _require_gtf,
    output:
        plots = [os.path.join(FAMILY_DIR, "breakpoint_families." + fmt)
                 for fmt in _family_formats],
    log:
        logdir_combine + "/eccdna/eccdna_family_figure.log",
    threads: rule_res("eccdna_family_figure").get("threads", 1)
    benchmark: logdir_combine + "/eccdna/eccdna_family_figure.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "eccdna_family_figure", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "../eccdna.yaml"
    container:
        sif("../eccdna.yaml", "eccdna_family_figure")
    params:
        script = ROOT_DIR + "/modules/eccdna/bin/plot_breakpoint_families.py",
        ecdna_dir = ecdna_dir,
        samples = samples,
        formats = _family_formats,
        tolerance = config.get("Params", {}).get("eccdna", {}).get(
            "family", {}).get("tolerance", 200),
        min_shared = config.get("Params", {}).get("eccdna", {}).get(
            "family", {}).get("min_shared", 2),
        dpi = config.get("Params", {}).get("eccdna", {}).get(
            "family", {}).get("dpi", 300)
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("eccdna_family_figure", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start eccdna_family_figure at {current_time}")
            out_dir = os.path.dirname(str(output.plots[0]))
            os.makedirs(out_dir, exist_ok=True)
            script = receipt_script(f"eccdna_family_figure_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(out_dir, "eccdna_family_figure.sh")
            cmd = [
                "python", str(params.script),
                "-d", str(params.ecdna_dir),
            ]
            for sid in params.samples:
                cmd += ["-s", str(sid)]
            cmd += [
                "--families-tsv", str(input.families),
                "-g", str(input.gtf),
                "-t", str(params.tolerance),
                "-m", str(params.min_shared),
                "-o", os.path.join(out_dir, "breakpoint_families"),
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["-f", str(fmt)]
            cmd += ["-l", log_path]
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"eccdna_family_figure failed: {e}")
            raise RuntimeError(
                f"eccdna_family_figure failed: {e}, check {log_path}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"eccdna_family_figure finished (elapsed {elapsed:.1f}s)")
