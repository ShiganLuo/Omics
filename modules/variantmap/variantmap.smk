include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."

Procedure = config.get("Procedure", {})

# 指令派生名: output:/params: 共用的图格式列表
_variantmap_formats = (config.get("plot") or {}).get("formats") or ["png"]


def variantmap_te_inputs(wildcards):
    """Declare the consumed files of variantmap_te (VEP VCFs + TE BED)."""
    vcf_map = dict(config.get("sample_vep_vcf_dict") or {})
    vcf_map = {k: (v if os.path.isabs(str(v)) else os.path.join(outdir, str(v)))
               for k, v in vcf_map.items()}
    te_bed = config.get("te_bed")
    if not te_bed:
        raise ValueError(
            "Missing TE annotation BED: set 'te_bed' (workflow config "
            "Params.variantmap.te_bed, e.g. the GENCODE rmsk TE BED) , then rerun."
        )
    return {"vcfs": list(vcf_map.values()), "te_bed": te_bed}


def variantmap_program_inputs(wildcards):
    """Declare the consumed files of variantmap_program (VEP VCFs + GMT)."""
    vcf_map = dict(config.get("sample_vep_vcf_dict") or {})
    vcf_map = {k: (v if os.path.isabs(str(v)) else os.path.join(outdir, str(v)))
               for k, v in vcf_map.items()}
    gmt = config.get("gmt")
    if not gmt:
        raise ValueError(
            "Missing gene-set GMT: set 'gmt' (workflow config "
            "Params.variantmap.gmt, e.g. GSI_mouse.gmt), then rerun."
        )
    return {"vcfs": list(vcf_map.values()), "gmt": gmt}


rule variantmap_te:
    input:
        unpack(variantmap_te_inputs)
    output:
        sample_stats = outdir + "/variantmap_te_sample_stats.tsv",
        family_counts = outdir + "/variantmap_te_family_counts.tsv",
        distance_bins = outdir + "/variantmap_te_distance_bins.tsv",
        distance_hist = [outdir + "/variantmap_te_distance_hist." + fmt
                         for fmt in _variantmap_formats],
        family_heatmap = [outdir + "/variantmap_te_family_heatmap." + fmt
                          for fmt in _variantmap_formats],
        family_bar = [outdir + "/variantmap_te_family_bar." + fmt
                      for fmt in _variantmap_formats],
    log:
        logdir + "/variantmap/variantmap_te.log"
    threads: rule_res("variantmap_te").get("threads", 1)
    benchmark:
        logdir + "/variantmap/variantmap_te.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "variantmap_te", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        python3 = Procedure.get("python3") or "python3",
        variantmap_script = os.path.join(ROOT_DIR, "modules/variantmap/bin/variantmap.py"),
        outprefix = outdir + "/variantmap",
        formats = (config.get("plot") or {}).get("formats") or ["png"],
        dpi = (config.get("plot") or {}).get("dpi", 300),
        vcf_map = dict(config.get("sample_vep_vcf_dict") or {}),
        group_map = dict(config.get("sample_group_dict") or {}),
        min_vaf = config.get("min_vaf", 0.05),
        contig_scope = config.get("contig_scope", "autosome"),
        top_n = config.get("top_n", 10),
    conda:
        "variantmap.yaml"
    container:
        sif("variantmap.yaml", "variantmap_te")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("variantmap_te", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start variantmap te for {len(params.vcf_map)} samples at {current_time}")
            if not params.vcf_map:
                raise ValueError(
                    "sample_vep_vcf_dict is empty: set Params.variantmap."
                    "sample_vep_vcf_dict (sample -> vep module <sample>.vep.vcf), "
                    "then rerun.")
            if not params.group_map:
                raise ValueError(
                    "sample_group_dict is empty: set Params.variantmap."
                    "sample_group_dict (sample -> culture condition), then rerun.")
            out_dirname = os.path.dirname(str(output.sample_stats))
            os.makedirs(out_dirname, exist_ok=True)
            script = receipt_script(f"variantmap_te_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(out_dirname, "variantmap_te.sh")
            vcf_map_file = os.path.join(out_dirname, "variantmap_te_vcf_map.tsv")
            with open(vcf_map_file, "w") as f:
                f.write("experiment_sample_id\tvcf\n")
                for experiment_id, vcf_file in params.vcf_map.items():
                    f.write(f"{experiment_id}\t{vcf_file}\n")
            group_map_file = os.path.join(out_dirname, "variantmap_te_group_map.tsv")
            with open(group_map_file, "w") as f:
                f.write("experiment_sample_id\tgroup\n")
                for experiment_id, group_id in params.group_map.items():
                    f.write(f"{experiment_id}\t{group_id}\n")
            cmd = [params.python3, params.variantmap_script, "te",
                   "--vcf-map", vcf_map_file,
                   "--group-map", group_map_file,
                   "--te-bed", str(input.te_bed),
                   "--output-prefix", params.outprefix,
                   "--min-vaf", str(params.min_vaf),
                   "--contig-scope", str(params.contig_scope),
                   "--top-n", str(params.top_n),
                   "--dpi", str(params.dpi),
                   ]
            for fmt in ([params.formats] if isinstance(params.formats, str)
                        else list(params.formats)):
                cmd += ["--format", str(fmt)]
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
            rule_logger.info(f"Variantmap te completed for output {params.outprefix}")
        except Exception as e:
            rule_logger.error(f"Error occurred during variantmap te: {e}\n")
            raise RuntimeError(f"Error occurred during variantmap te: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"variantmap te for {len(params.vcf_map)} samples finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule variantmap_program:
    input:
        unpack(variantmap_program_inputs)
    output:
        program_variant = outdir + "/variantmap_program_variant.tsv",
        program_summary = outdir + "/variantmap_program_summary.tsv",
        type_heatmap = [outdir + "/variantmap_program_type_heatmap." + fmt
                        for fmt in _variantmap_formats],
    log:
        logdir + "/variantmap/variantmap_program.log"
    threads: rule_res("variantmap_program").get("threads", 1)
    benchmark:
        logdir + "/variantmap/variantmap_program.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "variantmap_program", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        python3 = Procedure.get("python3") or "python3",
        variantmap_script = os.path.join(ROOT_DIR, "modules/variantmap/bin/variantmap.py"),
        outprefix = outdir + "/variantmap",
        formats = (config.get("plot") or {}).get("formats") or ["png"],
        dpi = (config.get("plot") or {}).get("dpi", 300),
        vcf_map = dict(config.get("sample_vep_vcf_dict") or {}),
        group_map = dict(config.get("sample_group_dict") or {}),
        gene_sets = list(config.get("gene_sets") or []),
        min_vaf = config.get("min_vaf", 0.05),
        contig_scope = config.get("contig_scope", "autosome"),
    conda:
        "variantmap.yaml"
    container:
        sif("variantmap.yaml", "variantmap_program")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("variantmap_program", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start variantmap program for {len(params.vcf_map)} samples at {current_time}")
            if not params.vcf_map:
                raise ValueError(
                    "sample_vep_vcf_dict is empty: set Params.variantmap."
                    "sample_vep_vcf_dict (sample -> vep module <sample>.vep.vcf), "
                    "then rerun.")
            if not params.group_map:
                raise ValueError(
                    "sample_group_dict is empty: set Params.variantmap."
                    "sample_group_dict (sample -> culture condition), then rerun.")
            out_dirname = os.path.dirname(str(output.program_variant))
            os.makedirs(out_dirname, exist_ok=True)
            script = receipt_script(f"variantmap_program_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(out_dirname, "variantmap_program.sh")
            vcf_map_file = os.path.join(out_dirname, "variantmap_program_vcf_map.tsv")
            with open(vcf_map_file, "w") as f:
                f.write("experiment_sample_id\tvcf\n")
                for experiment_id, vcf_file in params.vcf_map.items():
                    f.write(f"{experiment_id}\t{vcf_file}\n")
            group_map_file = os.path.join(out_dirname, "variantmap_program_group_map.tsv")
            with open(group_map_file, "w") as f:
                f.write("experiment_sample_id\tgroup\n")
                for experiment_id, group_id in params.group_map.items():
                    f.write(f"{experiment_id}\t{group_id}\n")
            cmd = [params.python3, params.variantmap_script, "program",
                   "--vcf-map", vcf_map_file,
                   "--group-map", group_map_file,
                   "--gmt", str(input.gmt),
                   "--output-prefix", params.outprefix,
                   "--min-vaf", str(params.min_vaf),
                   "--contig-scope", str(params.contig_scope),
                   "--dpi", str(params.dpi),
                   ]
            if params.gene_sets:
                cmd += ["--gene-sets"] + [str(x) for x in params.gene_sets]
            for fmt in ([params.formats] if isinstance(params.formats, str)
                        else list(params.formats)):
                cmd += ["--format", str(fmt)]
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
            rule_logger.info(f"Variantmap program completed for output {params.outprefix}")
        except Exception as e:
            rule_logger.error(f"Error occurred during variantmap program: {e}\n")
            raise RuntimeError(f"Error occurred during variantmap program: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"variantmap program for {len(params.vcf_map)} samples finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule variantmap_result:
    input:
        sample_stats = outdir + "/variantmap_te_sample_stats.tsv",
        family_counts = outdir + "/variantmap_te_family_counts.tsv",
        distance_bins = outdir + "/variantmap_te_distance_bins.tsv",
        distance_hist = [outdir + "/variantmap_te_distance_hist." + fmt
                         for fmt in _variantmap_formats],
        family_heatmap = [outdir + "/variantmap_te_family_heatmap." + fmt
                          for fmt in _variantmap_formats],
        family_bar = [outdir + "/variantmap_te_family_bar." + fmt
                      for fmt in _variantmap_formats],
        program_variant = outdir + "/variantmap_program_variant.tsv",
        program_summary = outdir + "/variantmap_program_summary.tsv",
        type_heatmap = [outdir + "/variantmap_program_type_heatmap." + fmt
                        for fmt in _variantmap_formats],
