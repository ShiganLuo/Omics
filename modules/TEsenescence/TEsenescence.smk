include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
h5ad_counts = config.get("h5ad_counts", {})
h5ad_annot = config.get("h5ad_annot", {})
deg_te = config.get("deg_te", {})
deg_gene = config.get("deg_gene", {})
rmsk_gtf = config.get("rmsk_gtf")
gmts = config.get("gmts", [])
Procedure = config.get("Procedure", {})


def tesen_covariation_inputs(wildcards):
    """声明全部消费文件;可选文件(rmsk_gtf)配置了才进 input。"""
    files = {}
    for tissue, path in deg_te.items():
        files[f"deg_te_{tissue}"] = path
    for tissue, path in deg_gene.items():
        files[f"deg_gene_{tissue}"] = path
    if rmsk_gtf:
        files["rmsk_gtf"] = rmsk_gtf
    return files


def tesen_coupling_inputs(wildcards):
    """声明全部消费文件;merged h5ad 出计数、auto h5ad 出注释(按 barcode 关联)。"""
    files = {}
    for tissue, path in h5ad_counts.items():
        files[f"h5ad_counts_{tissue}"] = path
    for tissue, path in h5ad_annot.items():
        files[f"h5ad_annot_{tissue}"] = path
    return files


def tesen_gsea_inputs(wildcards):
    """GSEA 层消费耦合表(选行)与 h5ad(基因排序),gmts 已由 output 门控。"""
    files = {
        "coupling": outdir + "/te_panel_coupling.tsv",
    }
    for tissue, path in h5ad_counts.items():
        files[f"h5ad_counts_{tissue}"] = path
    for tissue, path in h5ad_annot.items():
        files[f"h5ad_annot_{tissue}"] = path
    return files


def tesen_figures_inputs(wildcards):
    """声明全部消费文件;rmsk_gtf 配置了才进 input(DAG 依赖)。"""
    files = {
        "covariation": outdir + "/te_panel_covariation.tsv",
        "enrichment": outdir + "/te_covariation_enrichment.tsv",
        "coupling": outdir + "/te_panel_coupling.tsv",
        "gsea_manifest": outdir + "/te_gsea_manifest.tsv",
    }
    if rmsk_gtf:
        files["rmsk_gtf"] = rmsk_gtf
    return files


rule tesen_covariation:
    """伪批量 TE×面板共变 + 超几何零分布校准 + 可选 ERVK 家族聚合。"""
    input:
        unpack(tesen_covariation_inputs),
    output:
        covariation = outdir + "/te_panel_covariation.tsv",
        enrichment = outdir + "/te_covariation_enrichment.tsv",
        family = (outdir + "/te_family_covariation.tsv") if rmsk_gtf else [],
    log:
        logdir + "/TEsenescence/tesen_covariation.log"
    params:
        py=os.path.join(ROOT_DIR, "modules", "TEsenescence", "bin", "te_senescence.py"),
        py_proc=Procedure.get("python3") or "python3",
        deg_te_json=json.dumps(deg_te),
        deg_gene_json=json.dumps(deg_gene),
        tissues=sorted(deg_te),
        panels_json=json.dumps(config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("panels", {})),
        te_candidates=config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("te_candidates"),
        strict_padj=config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("strict_padj", 0.05),
        strict_lfc=config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("strict_lfc", 1.0),
        nominal_padj=config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("nominal_padj", 0.05),
        family_aggregate=bool(rmsk_gtf),
    benchmark: logdir + "/TEsenescence/tesen_covariation.benchmark.tsv",
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res("tesen_covariation", input_size=input_size_mb(input), attempt=attempt).get("mem_mb", 8000),
    conda:
        "TEsenescence.yaml"
    container:
        sif("TEsenescence.yaml", "tesen_covariation")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("tesen_covariation", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tesen covariation at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script_path = receipt_script(f"tesen_covariation_{current_time}.sh")
            plain_script = os.path.join(outdir, "tesen_covariation.sh")

            cmd = [
                params.py_proc, params.py, "covariation",
                "--deg-te-json", params.deg_te_json,
                "--deg-gene-json", params.deg_gene_json,
                "--tissues", *[str(t) for t in params.tissues],
                "--panels-json", params.panels_json,
                "--outdir", str(outdir),
                "--strict-padj", str(params.strict_padj),
                "--strict-lfc", str(params.strict_lfc),
                "--nominal-padj", str(params.nominal_padj),
            ]
            if params.te_candidates is not None:
                cmd += ["--te-candidates", *[str(x) for x in params.te_candidates]]
            if params.family_aggregate:
                cmd += ["--family-aggregate", "--rmsk-gtf", str(input.rmsk_gtf)]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during tesen covariation: {e}\n")
            raise RuntimeError(f"Error occurred during tesen covariation: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tesen covariation finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule tesen_coupling:
    """单细胞 TE×面板耦合 + 各面板深度对照(含 GSEA 用基因排序表)。"""
    input:
        unpack(tesen_coupling_inputs),
    output:
        coupling = outdir + "/te_panel_coupling.tsv",
    log:
        logdir + "/TEsenescence/tesen_coupling.log"
    params:
        py=os.path.join(ROOT_DIR, "modules", "TEsenescence", "bin", "te_senescence.py"),
        py_proc=Procedure.get("python3") or "python3",
        h5ad_counts_json=json.dumps(h5ad_counts),
        h5ad_annot_json=json.dumps(h5ad_annot),
        panels_json=json.dumps(config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("panels", {})),
        focus_cell_types_json=json.dumps(config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("focus_cell_types", {})),
        te_candidates=config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("te_candidates"),
        depth_control=bool(config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("depth_control", True)),
        gmts=[str(g) for g in gmts],
    benchmark: logdir + "/TEsenescence/tesen_coupling.benchmark.tsv",
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res("tesen_coupling", input_size=input_size_mb(input), attempt=attempt).get("mem_mb", 16000),
    conda:
        "TEsenescence.yaml"
    container:
        sif("TEsenescence.yaml", "tesen_coupling")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("tesen_coupling", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tesen coupling at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script_path = receipt_script(f"tesen_coupling_{current_time}.sh")
            plain_script = os.path.join(outdir, "tesen_coupling.sh")

            cmd = [
                params.py_proc, params.py, "coupling",
                "--h5ad-counts-json", params.h5ad_counts_json,
                "--h5ad-annot-json", params.h5ad_annot_json,
                "--panels-json", params.panels_json,
                "--focus-cell-types-json", params.focus_cell_types_json,
                "--outdir", str(outdir),
            ]
            if params.te_candidates is not None:
                cmd += ["--te-candidates", *[str(x) for x in params.te_candidates]]
            if params.gmts:
                cmd += ["--gmts", *[str(g) for g in params.gmts]]
            if params.depth_control:
                cmd += ["--depth-control"]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during tesen coupling: {e}\n")
            raise RuntimeError(f"Error occurred during tesen coupling: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tesen coupling finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule tesen_gsea:
    """TE 相关基因排序 + GSEA + 深度对照裁剪(gmts 未配置时不产正文表)。"""
    input:
        unpack(tesen_gsea_inputs),
    output:
        manifest = outdir + "/te_gsea_manifest.tsv",
        gsea = (outdir + "/te_gsea.tsv") if gmts else [],
        depth = (outdir + "/depth_control_gsea.tsv") if gmts else [],
    log:
        logdir + "/TEsenescence/tesen_gsea.log"
    params:
        py=os.path.join(ROOT_DIR, "modules", "TEsenescence", "bin", "te_senescence.py"),
        py_proc=Procedure.get("python3") or "python3",
        h5ad_counts_json=json.dumps(h5ad_counts),
        h5ad_annot_json=json.dumps(h5ad_annot),
        gmts=[str(g) for g in gmts],
        focus_cell_types_json=json.dumps(config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("focus_cell_types", {})),
        te_candidates=config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("te_candidates"),
        depth_control=bool(config.get("Params", {}).get("TEsenescence", {}).get("shared", {}).get("depth_control", True)),
        permutation_num=config.get("Params", {}).get("TEsenescence", {}).get("tesen_gsea", {}).get("permutation_num", 1000),
        min_set_size=config.get("Params", {}).get("TEsenescence", {}).get("tesen_gsea", {}).get("min_set_size", 15),
        max_set_size=config.get("Params", {}).get("TEsenescence", {}).get("tesen_gsea", {}).get("max_set_size", 500),
        seed=config.get("Params", {}).get("TEsenescence", {}).get("tesen_gsea", {}).get("seed", 0),
    benchmark: logdir + "/TEsenescence/tesen_gsea.benchmark.tsv",
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res("tesen_gsea", input_size=input_size_mb(input), attempt=attempt).get("mem_mb", 16000),
    conda:
        "TEsenescence.yaml"
    container:
        sif("TEsenescence.yaml", "tesen_gsea")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("tesen_gsea", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tesen gsea at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script_path = receipt_script(f"tesen_gsea_{current_time}.sh")
            plain_script = os.path.join(outdir, "tesen_gsea.sh")

            cmd = [
                params.py_proc, params.py, "gsea",
                "--h5ad-counts-json", params.h5ad_counts_json,
                "--h5ad-annot-json", params.h5ad_annot_json,
                "--coupling-tsv", str(input.coupling),
                "--outdir", str(outdir),
                "--focus-cell-types-json", params.focus_cell_types_json,
                "--gmts", *[str(g) for g in params.gmts],
                "--permutation-num", str(params.permutation_num),
                "--min-set-size", str(params.min_set_size),
                "--max-set-size", str(params.max_set_size),
                "--seed", str(params.seed),
            ]
            if params.te_candidates is not None:
                cmd += ["--te-candidates", *[str(x) for x in params.te_candidates]]
            if params.depth_control:
                cmd += ["--depth-control"]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during tesen gsea: {e}\n")
            raise RuntimeError(f"Error occurred during tesen gsea: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tesen gsea finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule tesen_figures:
    """读前三步产物画判据表/耦合图,并随图交付口径文档(重绘不重算)。"""
    input:
        unpack(tesen_figures_inputs),
    output:
        readme = outdir + "/diag_readme.md",
        figs_criteria=expand(outdir + "/fig_te_program_criteria.{fmt}", fmt=config.get("Params", {}).get("TEsenescence", {}).get("tesen_figures", {}).get("formats", ["png"])),
        figs_coupling=expand(outdir + "/fig_te_coupling.{fmt}", fmt=config.get("Params", {}).get("TEsenescence", {}).get("tesen_figures", {}).get("formats", ["png"])),
    log:
        logdir + "/TEsenescence/tesen_figures.log"
    params:
        py=os.path.join(ROOT_DIR, "modules", "TEsenescence", "bin", "te_senescence.py"),
        py_proc=Procedure.get("python3") or "python3",
        formats=config.get("Params", {}).get("TEsenescence", {}).get("tesen_figures", {}).get("formats", ["png"]),
        dpi=config.get("Params", {}).get("TEsenescence", {}).get("tesen_figures", {}).get("dpi", 300),
        capable_families=config.get("Params", {}).get("TEsenescence", {}).get("tesen_figures", {}).get("capable_families"),
        max_rows=config.get("Params", {}).get("TEsenescence", {}).get("tesen_figures", {}).get("max_rows", 30),
        rmsk_gtf=rmsk_gtf,
    benchmark: logdir + "/TEsenescence/tesen_figures.benchmark.tsv",
    resources:
        mem_mb=lambda wildcards, input, attempt: rule_res("tesen_figures", input_size=input_size_mb(input), attempt=attempt).get("mem_mb", 8000),
    conda:
        "TEsenescence.yaml"
    container:
        sif("TEsenescence.yaml", "tesen_figures")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("tesen_figures", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start tesen figures at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script_path = receipt_script(f"tesen_figures_{current_time}.sh")
            plain_script = os.path.join(outdir, "tesen_figures.sh")

            cmd = [
                params.py_proc, params.py, "figures",
                "--outdir", str(outdir),
                "--formats", *[str(x) for x in params.formats],
                "--dpi", str(params.dpi),
                "--max-rows", str(params.max_rows),
            ]
            if params.rmsk_gtf:
                cmd += ["--rmsk-gtf", str(params.rmsk_gtf)]
            if params.capable_families is not None:
                cmd += ["--capable-families", *[str(x) for x in params.capable_families]]
            with open(script_path, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during tesen figures: {e}\n")
            raise RuntimeError(f"Error occurred during tesen figures: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"tesen figures finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule TEsenescence_result:
    input:
        covariation = outdir + "/te_panel_covariation.tsv",
        enrichment = outdir + "/te_covariation_enrichment.tsv",
        family = (outdir + "/te_family_covariation.tsv") if rmsk_gtf else [],
        coupling = outdir + "/te_panel_coupling.tsv",
        gsea_manifest = outdir + "/te_gsea_manifest.tsv",
        readme = outdir + "/diag_readme.md",
        figs_criteria=expand(outdir + "/fig_te_program_criteria.{fmt}", fmt=config.get("Params", {}).get("TEsenescence", {}).get("tesen_figures", {}).get("formats", ["png"])),
        figs_coupling=expand(outdir + "/fig_te_coupling.{fmt}", fmt=config.get("Params", {}).get("TEsenescence", {}).get("tesen_figures", {}).get("formats", ["png"])),
