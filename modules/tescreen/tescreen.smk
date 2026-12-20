include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
sample_bams = config.get("sample_bams", {}) or {}
gene_gtf = config.get("gene_gtf")

# 指令派生名(读点写全嵌套路径, 变量名 = config 原名)
_tescreen = config.get("Params", {}).get("tescreen", {}) or {}
_teposition_root = _tescreen.get("teposition_root")
_families = _tescreen.get("families") or []
_control_families = _tescreen.get("control_families") or []
_anchor_genes = _tescreen.get("anchor_genes")
_exemplar_loci = _tescreen.get("exemplar_loci")
_formats = _tescreen.get("formats") or ["png", "svg"]
_bed_levels = _tescreen.get("bed_levels") or ["strong", "element_sense"]


def _teposition_family_tables():
    """Input function: per-copy tables of every configured family (the
    teposition runs this module consumes). Deferred to DAG build so a
    disabled module still parses."""
    files = []
    if _teposition_root:
        for fam in list(_families) + list(_control_families):
            base = os.path.join(str(_teposition_root), str(fam))
            files.append(_require(base + "/te_position_per_copy.tsv",
                                  "Params.tescreen.teposition_root",
                                  tool="tescreen"))
            files.append(_require(base + "/te_bam_read_support_per_copy.tsv",
                                  "Params.tescreen.teposition_root",
                                  tool="tescreen"))
    return files


rule tescreen_tables:
    """Locus merge + dead-panel floor + copy-layer filter + stability +
    promoter sense skew, from the teposition per-family tables."""
    input:
        tables = lambda wildcards: _teposition_family_tables(),
    output:
        locus = outdir + "/A_locus_candidates.tsv",
        panel = outdir + "/panel_loci_floor.tsv",
        stability = outdir + "/A4_stability_celltype.tsv",
        promoter = outdir + "/B_regulatory_candidates.tsv",
        panel_promoter = outdir + "/B_panel_floor.tsv",
    log:
        logdir + "/tescreen/tescreen_tables.log"
    threads: rule_res("tescreen_tables").get("threads", 1)
    benchmark: logdir + "/tescreen/tescreen_tables.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "tescreen_tables", input_size=input_size_named(input, "tables"),
            attempt=attempt).get("mem_mb", 4000),
    conda:
        "tescreen.yaml"
    container:
        sif("tescreen.yaml", "tescreen_tables")
    params:
        script = os.path.join(ROOT_DIR, "modules", "tescreen", "bin",
                              "screen_tables.py"),
        root = _teposition_root,
        families = _families,
        control_families = _control_families,
        merge_gap = _tescreen.get("merge_gap", 100),
        mapq_dominance = _tescreen.get("mapq_dominance", 0.6),
        panel_quantile = _tescreen.get("panel_quantile", 0.95),
        near_full_quantile = _tescreen.get("near_full_quantile", 0.9),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("tescreen_tables", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tescreen_tables at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"tescreen_tables_{current_time}.sh")
            plain_script = os.path.join(script_dir, "tescreen_tables.sh")
            cmd = [
                "python", params.script,
                "--teposition-root", str(params.root),
                "--families", ",".join(str(u) for u in params.families),
                "--control-families", ",".join(
                    str(u) for u in params.control_families),
                "--merge-gap", str(params.merge_gap),
                "--mapq-dominance", str(params.mapq_dominance),
                "--panel-quantile", str(params.panel_quantile),
                "--near-full-quantile", str(params.near_full_quantile),
                "--out-locus-candidates", str(output.locus),
                "--out-panel-loci", str(output.panel),
                "--out-stability", str(output.stability),
                "--out-promoter-candidates", str(output.promoter),
                "--out-panel-promoter", str(output.panel_promoter),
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
            rule_logger.error(f"Error occurred during tescreen_tables: {e}\n")
            raise RuntimeError(f"Error occurred during tescreen_tables: {e}, "
                               f"you can check the log file {log_path} for "
                               f"more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tescreen_tables finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule tescreen_reads:
    """Read-level layers: strand anchor + strand test + flanks (only when
    anchor_genes is configured) and the strand-free element profile."""
    input:
        locus = outdir + "/A_locus_candidates.tsv",
        panel = outdir + "/panel_loci_floor.tsv",
        bams = sorted(set(sample_bams.values())),
        gene_gtf = (lambda wildcards: _require(
            gene_gtf, "gene_gtf", tool="tescreen")) if _anchor_genes else [],
    output:
        anchor = (outdir + "/A2_strand_anchor.tsv"
                  if _anchor_genes else []),
        strand = (outdir + "/A2b_strand_test.tsv"
                  if _anchor_genes else []),
        profile = outdir + "/A3_profile_enrichment.tsv",
        thresholds = outdir + "/A3_control_thresholds.tsv",
        exemplar = outdir + "/exemplar_locus_profiles.tsv",
    log:
        logdir + "/tescreen/tescreen_reads.log"
    threads: rule_res("tescreen_reads").get("threads", 1)
    benchmark: logdir + "/tescreen/tescreen_reads.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "tescreen_reads", input_size=input_size_named(input, "bams"),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "tescreen.yaml"
    container:
        sif("tescreen.yaml", "tescreen_reads")
    params:
        script = os.path.join(ROOT_DIR, "modules", "tescreen", "bin",
                              "screen_reads.py"),
        sample_bams = sample_bams,
        anchor_genes = _anchor_genes,
        exemplar_loci = _exemplar_loci,
        mapq_unique = _tescreen.get("mapq_unique", 250),
        flank_kb = _tescreen.get("flank_kb", 2),
        min_body_reads = _tescreen.get("min_body_reads", 50),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("tescreen_reads", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tescreen_reads at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"tescreen_reads_{current_time}.sh")
            plain_script = os.path.join(script_dir, "tescreen_reads.sh")
            cmd = [
                "python", params.script,
                "--locus-tsv", str(input.locus),
                "--panel-tsv", str(input.panel),
                "--sample-bams", json.dumps(params.sample_bams),
                "--mapq-unique", str(params.mapq_unique),
                "--flank-kb", str(params.flank_kb),
                "--min-body-reads", str(params.min_body_reads),
                "--out-anchor-tsv", os.path.join(
                    script_dir, "A2_strand_anchor.tsv"),
                "--out-strand-tsv", os.path.join(
                    script_dir, "A2b_strand_test.tsv"),
                "--out-profile-tsv", str(output.profile),
                "--out-thresholds-tsv", str(output.thresholds),
                "--out-exemplar-tsv", str(output.exemplar),
            ]
            if params.anchor_genes:
                cmd += ["--anchor-genes", ",".join(
                    str(g) for g in params.anchor_genes),
                    "--gene-gtf", str(input.gene_gtf)]
            if params.exemplar_loci:
                cmd += ["--exemplar-loci", json.dumps(params.exemplar_loci)]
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
            rule_logger.error(f"Error occurred during tescreen_reads: {e}\n")
            raise RuntimeError(f"Error occurred during tescreen_reads: {e}, "
                               f"you can check the log file {log_path} for "
                               f"more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tescreen_reads finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule tescreen_verdict:
    """Join every layer, apply the decision matrix, write the verdict
    table, the handoff BED and the per-family summary."""
    input:
        locus = outdir + "/A_locus_candidates.tsv",
        stability = outdir + "/A4_stability_celltype.tsv",
        profile = outdir + "/A3_profile_enrichment.tsv",
        thresholds = outdir + "/A3_control_thresholds.tsv",
        strand = (outdir + "/A2b_strand_test.tsv"
                  if _anchor_genes else []),
    output:
        verdicts = outdir + "/A_final_verdicts.tsv",
        bed = outdir + "/tescreen_candidates.bed",
        summary = outdir + "/tescreen_summary.tsv",
    log:
        logdir + "/tescreen/tescreen_verdict.log"
    threads: rule_res("tescreen_verdict").get("threads", 1)
    benchmark: logdir + "/tescreen/tescreen_verdict.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "tescreen_verdict", attempt=attempt).get("mem_mb", 4000),
    conda:
        "tescreen.yaml"
    container:
        sif("tescreen.yaml", "tescreen_verdict")
    params:
        script = os.path.join(ROOT_DIR, "modules", "tescreen", "bin",
                              "verdicts.py"),
        frac_sense_min = _tescreen.get("frac_sense_min", 0.9),
        strand_p = _tescreen.get("strand_p", 0.05),
        front_quantile = _tescreen.get("front_quantile", 0.05),
        host_driven_p05 = _tescreen.get("host_driven_p05", 0.06),
        bed_levels = _bed_levels,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("tescreen_verdict", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tescreen_verdict at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"tescreen_verdict_{current_time}.sh")
            plain_script = os.path.join(script_dir, "tescreen_verdict.sh")
            cmd = [
                "python", params.script,
                "--locus-tsv", str(input.locus),
                "--stability-tsv", str(input.stability),
                "--profile-tsv", str(input.profile),
                "--thresholds-tsv", str(input.thresholds),
                "--frac-sense-min", str(params.frac_sense_min),
                "--strand-p", str(params.strand_p),
                "--front-quantile", str(params.front_quantile),
                "--host-driven-p05", str(params.host_driven_p05),
                "--bed-levels", ",".join(
                    str(x) for x in params.bed_levels),
                "--out-verdicts-tsv", str(output.verdicts),
                "--out-candidates-bed", str(output.bed),
                "--out-summary-tsv", str(output.summary),
            ]
            if _anchor_genes:
                cmd += ["--strand-tsv", str(input.strand)]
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
            rule_logger.error(f"Error occurred during tescreen_verdict: {e}\n")
            raise RuntimeError(f"Error occurred during tescreen_verdict: {e}, "
                               f"you can check the log file {log_path} for "
                               f"more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tescreen_verdict finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule tescreen_figures:
    """Figures: evidence composite (floor / discrimination plane /
    strand-resolved exemplar profiles) and promoter sense skew."""
    input:
        locus = outdir + "/A_locus_candidates.tsv",
        panel = outdir + "/panel_loci_floor.tsv",
        verdicts = outdir + "/A_final_verdicts.tsv",
        profile = outdir + "/A3_profile_enrichment.tsv",
        strand = (outdir + "/A2b_strand_test.tsv"
                  if _anchor_genes else []),
        promoter = outdir + "/B_regulatory_candidates.tsv",
        exemplar = outdir + "/exemplar_locus_profiles.tsv",
    output:
        figures = ([outdir + "/te_autonomous_screen_evidence." + fmt
                    for fmt in _formats]
                   + [outdir + "/te_promoter_sense_skew." + fmt
                      for fmt in _formats]),
        summary_json = outdir + "/figure_screens_summary.json",
    log:
        logdir + "/tescreen/tescreen_figures.log"
    threads: rule_res("tescreen_figures").get("threads", 1)
    benchmark: logdir + "/tescreen/tescreen_figures.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "tescreen_figures", attempt=attempt).get("mem_mb", 4000),
    conda:
        "tescreen.yaml"
    container:
        sif("tescreen.yaml", "tescreen_figures")
    params:
        script = os.path.join(ROOT_DIR, "modules", "tescreen", "bin",
                              "figures.py"),
        root = _teposition_root,
        control_families = _control_families,
        dpi = _tescreen.get("dpi", 300),
        formats = _formats,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("tescreen_figures", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tescreen_figures at {current_time}")
            script_dir = os.path.dirname(str(list(output)[0]))
            os.makedirs(script_dir, exist_ok=True)
            script_path = receipt_script(f"tescreen_figures_{current_time}.sh")
            plain_script = os.path.join(script_dir, "tescreen_figures.sh")
            cmd = [
                "python", params.script,
                "--locus-tsv", str(input.locus),
                "--panel-loci-tsv", str(input.panel),
                "--verdicts-tsv", str(input.verdicts),
                "--profile-tsv", str(input.profile),
                "--promoter-candidates-tsv", str(input.promoter),
                "--teposition-root", str(params.root),
                "--control-families", ",".join(
                    str(u) for u in params.control_families),
                "--out-dir", script_dir,
                "--out-summary-json", str(output.summary_json),
                "--dpi", str(params.dpi),
            ]
            if _anchor_genes:
                cmd += ["--strand-tsv", str(input.strand)]
            for fmt in params.formats:
                cmd += ["--formats", fmt]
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
            rule_logger.error(f"Error occurred during tescreen_figures: {e}\n")
            raise RuntimeError(f"Error occurred during tescreen_figures: {e}, "
                               f"you can check the log file {log_path} for "
                               f"more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tescreen_figures finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule tescreen_result:
    """Panel rule: aggregate this module's deliverables as the node.py
    registration point (modules.md 收尾规则)."""

    input:
        locus = outdir + "/A_locus_candidates.tsv",
        panel = outdir + "/panel_loci_floor.tsv",
        stability = outdir + "/A4_stability_celltype.tsv",
        promoter = outdir + "/B_regulatory_candidates.tsv",
        panel_promoter = outdir + "/B_panel_floor.tsv",
        profile = outdir + "/A3_profile_enrichment.tsv",
        thresholds = outdir + "/A3_control_thresholds.tsv",
        exemplar = outdir + "/exemplar_locus_profiles.tsv",
        strand_tables = ([outdir + "/A2_strand_anchor.tsv",
                          outdir + "/A2b_strand_test.tsv"]
                         if _anchor_genes else []),
        verdicts = outdir + "/A_final_verdicts.tsv",
        bed = outdir + "/tescreen_candidates.bed",
        summary = outdir + "/tescreen_summary.tsv",
        figures = ([outdir + "/te_autonomous_screen_evidence." + fmt
                    for fmt in _formats]
                   + [outdir + "/te_promoter_sense_skew." + fmt
                      for fmt in _formats]
                   + [outdir + "/figure_screens_summary.json"]),
