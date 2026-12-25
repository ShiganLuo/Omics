include: "../../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
logdir_combine = config.get("logdir_combine", logdir)
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."
ecdna_dir = config.get("ecdna_dir") or outdir

_repeat_formats = config.get("Params", {}).get("eccdna", {}).get(
    "repeat", {}).get("formats") or ["png"]
if isinstance(_repeat_formats, str):
    _repeat_formats = [_repeat_formats]

REPEAT_DIR = os.path.join(outdir, "repeat")


def _repeat_beds(wildcards=None):
    """Per-sample decoil filtered BED inputs for the cohort-level rules."""
    return expand(os.path.join(ecdna_dir, "{sample_id}", "decoil",
                               "reconstruct.ecDNA.filtered.bed"),
                  sample_id=samples)


def _repeat_links(wildcards=None):
    """Per-sample decoil filtered junction links for the cohort-level rules."""
    return expand(os.path.join(ecdna_dir, "{sample_id}", "decoil",
                               "reconstruct.links.ecDNA.filtered.txt"),
                  sample_id=samples)


def _repeat_rmsk(wildcards=None):
    return _require((config.get("genome", {}) or {}).get("rmsk_gtf"),
                    "genome.rmsk_gtf", tool="eccdna_repeat")


def _repeat_fai(wildcards=None):
    return _require((config.get("genome", {}) or {}).get("fai"),
                    "genome.fai", tool="eccdna_repeat")


def _repeat_fasta(wildcards=None):
    return _require((config.get("genome", {}) or {}).get("fasta"),
                    "genome.fasta", tool="eccdna_repeat")


rule eccdna_repeat_breakpoint:
    """Repeat content at eccDNA breakpoints against three null models."""
    input:
        beds = _repeat_beds,
        rmsk = _repeat_rmsk,
        chrom_sizes = _repeat_fai,
    output:
        loci = os.path.join(REPEAT_DIR, "breakpoint_loci.tsv"),
        windows = os.path.join(REPEAT_DIR, "breakpoint_window_summary.tsv"),
        families = os.path.join(REPEAT_DIR,
                                "breakpoint_family_composition.tsv"),
    log:
        logdir_combine + "/eccdna/eccdna_repeat_breakpoint.log",
    threads: rule_res("eccdna_repeat_breakpoint").get("threads", 1)
    benchmark: logdir_combine + "/eccdna/eccdna_repeat_breakpoint.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "eccdna_repeat_breakpoint", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../eccdna.yaml"
    container:
        sif("../eccdna.yaml", "eccdna_repeat_breakpoint")
    params:
        script = ROOT_DIR + "/modules/eccdna/bin/breakpoint_repeat.py",
        ecdna_dir = ecdna_dir,
        samples = samples,
        windows = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("breakpoint", {}).get("windows", "0,25,50,100,250,500,1000,2000,5000"),
        comp_window = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("breakpoint", {}).get("comp_window", 500),
        tolerance = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("breakpoint", {}).get("tolerance", 200),
        local_flank = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("breakpoint", {}).get("local_flank", 50000),
        n_draws = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("breakpoint", {}).get("n_draws", 1000),
        seed = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("breakpoint", {}).get("seed", 0)
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("eccdna_repeat_breakpoint",
                                   log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start eccdna_repeat_breakpoint at {current_time}")
            out_dir = os.path.dirname(str(output.loci))
            os.makedirs(out_dir, exist_ok=True)
            cache_dir = os.path.join(out_dir, "_cache", "breakpoint")
            script = receipt_script(
                f"eccdna_repeat_breakpoint_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(out_dir, "eccdna_repeat_breakpoint.sh")
            cmd = ["python", str(params.script)]
            for sid in params.samples:
                bed = os.path.join(params.ecdna_dir, str(sid), "decoil",
                                   "reconstruct.ecDNA.filtered.bed")
                cmd += ["--ecdna-bed", f"{sid}={bed}"]
            cmd += [
                "--rmsk", str(input.rmsk),
                "--chrom-sizes", str(input.chrom_sizes),
                "--windows", str(params.windows),
                "--comp-window", str(params.comp_window),
                "--tolerance", str(params.tolerance),
                "--local-flank", str(params.local_flank),
                "--n-draws", str(params.n_draws),
                "--seed", str(params.seed),
                "--cache-dir", cache_dir,
                "--out-dir", out_dir,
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
            rule_logger.error(f"eccdna_repeat_breakpoint failed: {e}")
            raise RuntimeError(
                f"eccdna_repeat_breakpoint failed: {e}, check {log_path}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"eccdna_repeat_breakpoint finished (elapsed {elapsed:.1f}s)")


rule eccdna_repeat_body:
    """Repeat-element enrichment across eccDNA bodies (matched background)."""
    input:
        beds = _repeat_beds,
        rmsk = _repeat_rmsk,
        chrom_sizes = _repeat_fai,
    output:
        regions = os.path.join(REPEAT_DIR, "ecdna_regions.tsv"),
        classes = os.path.join(REPEAT_DIR,
                               "ecdna_repeat_enrichment_class.tsv"),
        families = os.path.join(REPEAT_DIR,
                                "ecdna_repeat_enrichment_family.tsv"),
        per_sample = os.path.join(REPEAT_DIR, "ecdna_repeat_per_sample.tsv"),
    log:
        logdir_combine + "/eccdna/eccdna_repeat_body.log",
    threads: rule_res("eccdna_repeat_body").get("threads", 1)
    benchmark: logdir_combine + "/eccdna/eccdna_repeat_body.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "eccdna_repeat_body", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../eccdna.yaml"
    container:
        sif("../eccdna.yaml", "eccdna_repeat_body")
    params:
        script = ROOT_DIR + "/modules/eccdna/bin/ecdna_repeat_enrichment.py",
        ecdna_dir = ecdna_dir,
        samples = samples,
        n_draws = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("enrichment", {}).get("n_draws", 1000),
        seed = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("enrichment", {}).get("seed", 0)
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("eccdna_repeat_body", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start eccdna_repeat_body at {current_time}")
            out_dir = os.path.dirname(str(output.regions))
            os.makedirs(out_dir, exist_ok=True)
            cache_dir = os.path.join(out_dir, "_cache", "body")
            script = receipt_script(f"eccdna_repeat_body_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(out_dir, "eccdna_repeat_body.sh")
            cmd = ["python", str(params.script)]
            for sid in params.samples:
                bed = os.path.join(params.ecdna_dir, str(sid), "decoil",
                                   "reconstruct.ecDNA.filtered.bed")
                cmd += ["--ecdna-bed", f"{sid}={bed}"]
            cmd += [
                "--rmsk", str(input.rmsk),
                "--chrom-sizes", str(input.chrom_sizes),
                "--n-draws", str(params.n_draws),
                "--seed", str(params.seed),
                "--cache-dir", cache_dir,
                "--out-dir", out_dir,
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
            rule_logger.error(f"eccdna_repeat_body failed: {e}")
            raise RuntimeError(
                f"eccdna_repeat_body failed: {e}, check {log_path}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"eccdna_repeat_body finished (elapsed {elapsed:.1f}s)")


rule eccdna_repeat_microhomology:
    """Junction microhomology against random same-chromosome breakpoints."""
    input:
        beds = _repeat_beds,
        links = _repeat_links,
        fasta = _repeat_fasta,
    output:
        junctions = os.path.join(REPEAT_DIR, "junction_microhomology.tsv"),
        summary = os.path.join(REPEAT_DIR, "microhomology_summary.tsv"),
    log:
        logdir_combine + "/eccdna/eccdna_repeat_microhomology.log",
    threads: rule_res("eccdna_repeat_microhomology").get("threads", 1)
    benchmark: logdir_combine + "/eccdna/eccdna_repeat_microhomology.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "eccdna_repeat_microhomology", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../eccdna.yaml"
    container:
        sif("../eccdna.yaml", "eccdna_repeat_microhomology")
    params:
        script = ROOT_DIR + "/modules/eccdna/bin/junction_microhomology.py",
        ecdna_dir = ecdna_dir,
        samples = samples,
        flank = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("microhomology", {}).get("flank", 50),
        tolerance = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("microhomology", {}).get("tolerance", 200),
        n_draws = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("microhomology", {}).get("n_draws", 1000),
        seed = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("microhomology", {}).get("seed", 0)
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("eccdna_repeat_microhomology",
                                   log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start eccdna_repeat_microhomology at {current_time}")
            out_dir = os.path.dirname(str(output.junctions))
            os.makedirs(out_dir, exist_ok=True)
            script = receipt_script(
                f"eccdna_repeat_microhomology_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(
                out_dir, "eccdna_repeat_microhomology.sh")
            cmd = ["python", str(params.script)]
            for sid in params.samples:
                base = os.path.join(params.ecdna_dir, str(sid), "decoil")
                bed = os.path.join(base, "reconstruct.ecDNA.filtered.bed")
                links = os.path.join(
                    base, "reconstruct.links.ecDNA.filtered.txt")
                cmd += ["--ecdna-bed", f"{sid}={bed}",
                        "--ecdna-links", f"{sid}={links}"]
            cmd += [
                "--genome-fasta", str(input.fasta),
                "--flank", str(params.flank),
                "--tolerance", str(params.tolerance),
                "--n-draws", str(params.n_draws),
                "--seed", str(params.seed),
                "--out-dir", out_dir,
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
            rule_logger.error(f"eccdna_repeat_microhomology failed: {e}")
            raise RuntimeError(
                f"eccdna_repeat_microhomology failed: {e}, check {log_path}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                "eccdna_repeat_microhomology finished "
                f"(elapsed {elapsed:.1f}s)")


rule eccdna_repeat_figure:
    """2x2 summary figure for the three eccDNA repeat analyses."""
    input:
        windows = os.path.join(REPEAT_DIR, "breakpoint_window_summary.tsv"),
        families = os.path.join(REPEAT_DIR,
                                "breakpoint_family_composition.tsv"),
        enrichment = os.path.join(REPEAT_DIR,
                                  "ecdna_repeat_enrichment_family.tsv"),
        microhomology = os.path.join(REPEAT_DIR, "microhomology_summary.tsv"),
    output:
        plots = [os.path.join(REPEAT_DIR, "eccdna_repeats_summary." + fmt)
                 for fmt in _repeat_formats],
    log:
        logdir_combine + "/eccdna/eccdna_repeat_figure.log",
    threads: rule_res("eccdna_repeat_figure").get("threads", 1)
    benchmark: logdir_combine + "/eccdna/eccdna_repeat_figure.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "eccdna_repeat_figure", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "../eccdna.yaml"
    container:
        sif("../eccdna.yaml", "eccdna_repeat_figure")
    params:
        script = ROOT_DIR + "/modules/eccdna/bin/plot_eccdna_repeats.py",
        out_dir = REPEAT_DIR,
        min_family_bp = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("figure", {}).get("min_family_bp", 5000),
        top_n = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("figure", {}).get("top_n", 10),
        formats = _repeat_formats,
        dpi = config.get("Params", {}).get("eccdna", {}).get("repeat", {}).get("dpi", 200)
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("eccdna_repeat_figure", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start eccdna_repeat_figure at {current_time}")
            os.makedirs(params.out_dir, exist_ok=True)
            script = receipt_script(f"eccdna_repeat_figure_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(
                params.out_dir, "eccdna_repeat_figure.sh")
            cmd = [
                "python", str(params.script),
                "--out-dir", str(params.out_dir),
                "--min-family-bp", str(params.min_family_bp),
                "--top-n", str(params.top_n),
                "--dpi", str(params.dpi),
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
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
            rule_logger.error(f"eccdna_repeat_figure failed: {e}")
            raise RuntimeError(
                f"eccdna_repeat_figure failed: {e}, check {log_path}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"eccdna_repeat_figure finished (elapsed {elapsed:.1f}s)")
