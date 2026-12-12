include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."

_spectrum_formats = (config.get("plot") or {}).get("formats") or ["png"]
if isinstance(_spectrum_formats, str):
    _spectrum_formats = [_spectrum_formats]
_sig_formats = (config.get("signature") or {}).get("formats") or ["png"]
if isinstance(_sig_formats, str):
    _sig_formats = [_sig_formats]


def _spectrum_cfg():
    """Normalized spectrum config block (single source for input fns + params).

    Keys: vcf_map (sample -> VCF), group_map (sample -> group), fasta,
    signature_matrix (COSMIC TSV path), signature (analysis parameters).
    """
    cfg = {
        "vcf_map": dict(config.get("sample_somatic_vcf_dict") or {}),
        "group_map": dict(config.get("sample_group_dict") or {}),
        "fasta": (config.get("genome") or {}).get("fasta"),
        "signature_matrix": (config.get("genome") or {}).get("signature_matrix"),
        "signature": dict(config.get("signature") or {}),
    }
    cfg["min_vaf"] = config.get("min_vaf", 0.05)
    cfg["contig_scope"] = config.get("contig_scope", "autosome")
    cfg["signature"].setdefault("mode", "both")
    cfg["signature"].setdefault("min_mutations", 200)
    cfg["signature"].setdefault("min_exposure_frac", 0.02)
    cfg["signature"].setdefault("family_map", None)
    cfg["signature"].setdefault("max_rank", 8)
    cfg["signature"].setdefault("restarts", 20)
    cfg["signature"].setdefault("seed", 42)
    cfg["signature"].setdefault("rank", None)
    return cfg


def _spectrum_inputs(wildcards):
    """Declare all inputs of somatic_spectrum; missing key fails at build time."""
    cfg = _spectrum_cfg()
    if not cfg["fasta"]:
        raise ValueError(
            "Missing reference fasta: set 'genome.fasta' in the workflow "
            "config JSON, then rerun."
        )
    files = {"fasta": cfg["fasta"], "vcfs": list(cfg["vcf_map"].values())}
    return files


def _signature_inputs(wildcards):
    """Declare inputs of the signature rules; matrix key is required."""
    cfg = _spectrum_cfg()
    if not cfg["signature_matrix"]:
        raise ValueError(
            "Missing COSMIC signature matrix: set 'genome.signature_matrix' in "
            "the workflow config JSON (e.g. "
            "/data/16T/Database/Reference/human/cosmic_signatures/GRCh38/COSMIC_v3.6_SBS_GRCh38.txt "
            "or .../mm39/COSMIC_v3.6_SBS_mm39.txt), then rerun."
        )
    return {
        "counts": outdir + "/somatic_spectrum_per_sample.csv",
        "signatures": cfg["signature_matrix"],
    }


rule somatic_spectrum:
    input:
        unpack(_spectrum_inputs)
    output:
        stacked_bar = [outdir + "/somatic_spectrum_stacked_bar." + fmt for fmt in _spectrum_formats],
        heatmap = [outdir + "/somatic_spectrum_heatmap." + fmt for fmt in _spectrum_formats],
        spectrum_csv = outdir + "/somatic_spectrum.csv",
        per_sample = outdir + "/somatic_spectrum_per_sample.csv",
        sample_stats = outdir + "/somatic_spectrum_sample_stats.csv"
    log:
        logdir + "/spectrum/somatic_spectrum.log"
    threads: rule_res("somatic_spectrum").get("threads", 1)
    benchmark: logdir + "/spectrum/somatic_spectrum.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "somatic_spectrum", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        spectrum_script = os.path.join(ROOT_DIR, "modules/spectrum/bin/spectrum.py"),
        outprefix = outdir + "/somatic_spectrum",
        formats = _spectrum_formats,
        dpi = (config.get("plot") or {}).get("dpi", 300),
        cfg = _spectrum_cfg()
    conda:
        "spectrum.yaml"
    container:
        sif("spectrum.yaml", "somatic_spectrum")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("somatic_spectrum", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start somatic spectrum for {len(params.cfg['vcf_map'])} samples at {current_time}")
            sample_outdir = os.path.dirname(str(output.stacked_bar[0]))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"somatic_spectrum_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, "somatic_spectrum.sh")
            experiment_vcf_map_file = os.path.join(sample_outdir, "experiment_vcf_map.tsv")
            with open(experiment_vcf_map_file, "w") as f:
                f.write("experiment_sample_id\tvcf\n")
                for experiment_id, vcf_file in params.cfg["vcf_map"].items():
                    f.write(f"{experiment_id}\t{vcf_file}\n")
            experiment_group_map_file = os.path.join(sample_outdir, "experiment_group_map.tsv")
            with open(experiment_group_map_file, "w") as f:
                f.write("experiment_sample_id\tgroup\n")
                for experiment_id, group_id in params.cfg["group_map"].items():
                    f.write(f"{experiment_id}\t{group_id}\n")
            cmd = ["python", params.spectrum_script,
                   "--vcf-map", experiment_vcf_map_file,
                   "--group-map", experiment_group_map_file,
                   "--ref-fasta", str(input.fasta),
                   "--output-prefix", params.outprefix,
                   "--min-vaf", str(params.cfg["min_vaf"]),
                   "--contig-scope", str(params.cfg["contig_scope"]),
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
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"Somatic spectrum completed for output {params.outprefix}")
        except Exception as e:
            rule_logger.error(f"Error occurred during somatic spectrum: {e}\n")
            raise RuntimeError(f"Error occurred during somatic spectrum: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"somatic spectrum for {len(params.cfg['vcf_map'])} samples finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule somatic_signature_refit:
    input:
        unpack(_signature_inputs)
    output:
        exposures = outdir + "/signature_refit_exposures.csv",
        fractions = outdir + "/signature_refit_exposure_fractions.csv",
        families = outdir + "/signature_refit_family_exposures.csv",
        summary = outdir + "/signature_refit_summary.csv",
        stacked_bar = [outdir + "/signature_refit_exposure_stacked_bar." + fmt for fmt in _sig_formats],
        heatmap = [outdir + "/signature_refit_exposure_heatmap." + fmt for fmt in _sig_formats],
        sig_cosine = [outdir + "/signature_refit_signature_cosine." + fmt for fmt in _sig_formats]
    log:
        logdir + "/spectrum/somatic_signature_refit.log"
    threads: rule_res("somatic_signature_refit").get("threads", 1)
    benchmark: logdir + "/spectrum/somatic_signature_refit.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "somatic_signature_refit", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        refit_script = os.path.join(ROOT_DIR, "modules/spectrum/bin/signature_refit.py"),
        outprefix = outdir + "/signature_refit",
        formats = _sig_formats,
        dpi = (config.get("signature") or {}).get("dpi", 300),
        cfg = _spectrum_cfg()
    conda:
        "spectrum.yaml"
    container:
        sif("spectrum.yaml", "somatic_signature_refit")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("somatic_signature_refit", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start signature refit at {current_time}")
            sample_outdir = os.path.dirname(str(output.exposures))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"somatic_signature_refit_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, "somatic_signature_refit.sh")
            sig = params.cfg["signature"]
            cmd = ["python", params.refit_script,
                   "--counts", str(input.counts),
                   "--signatures", str(input.signatures),
                   "--output-prefix", params.outprefix,
                   "--min-mutations", str(sig["min_mutations"]),
                   "--min-exposure-frac", str(sig["min_exposure_frac"]),
                   "--dpi", str(params.dpi),
                   ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            if sig["family_map"]:
                cmd += ["--family-map", sig["family_map"]]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"Signature refit completed for output {params.outprefix}")
        except Exception as e:
            rule_logger.error(f"Error occurred during signature refit: {e}\n")
            raise RuntimeError(f"Error occurred during signature refit: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"signature refit finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule somatic_signature_nmf:
    input:
        unpack(_signature_inputs)
    output:
        signatures = outdir + "/signature_nmf_signatures.csv",
        exposures = outdir + "/signature_nmf_exposures.csv",
        rank_diagnostics = outdir + "/signature_nmf_rank_diagnostics.csv",
        rank_plot = [outdir + "/signature_nmf_rank_diagnostics." + fmt for fmt in _sig_formats],
        stacked_bar = [outdir + "/signature_nmf_exposures_stacked_bar." + fmt for fmt in _sig_formats],
        cosmic_similarity = outdir + "/signature_nmf_cosmic_similarity.csv",
        cosmic_best = outdir + "/signature_nmf_cosmic_best_match.csv",
        cosmic_match = [outdir + "/signature_nmf_cosmic_match." + fmt for fmt in _sig_formats]
    log:
        logdir + "/spectrum/somatic_signature_nmf.log"
    threads: rule_res("somatic_signature_nmf").get("threads", 1)
    benchmark: logdir + "/spectrum/somatic_signature_nmf.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "somatic_signature_nmf", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        nmf_script = os.path.join(ROOT_DIR, "modules/spectrum/bin/signature_nmf.py"),
        outprefix = outdir + "/signature_nmf",
        formats = _sig_formats,
        dpi = (config.get("signature") or {}).get("dpi", 300),
        cfg = _spectrum_cfg()
    conda:
        "spectrum.yaml"
    container:
        sif("spectrum.yaml", "somatic_signature_nmf")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("somatic_signature_nmf", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start signature NMF at {current_time}")
            sample_outdir = os.path.dirname(str(output.signatures))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"somatic_signature_nmf_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, "somatic_signature_nmf.sh")
            sig = params.cfg["signature"]
            cmd = ["python", params.nmf_script,
                   "--counts", str(input.counts),
                   "--signatures", str(input.signatures),
                   "--output-prefix", params.outprefix,
                   "--max-rank", str(sig["max_rank"]),
                   "--restarts", str(sig["restarts"]),
                   "--seed", str(sig["seed"]),
                   "--dpi", str(params.dpi),
                   ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            if sig["rank"]:
                cmd += ["--rank", str(sig["rank"])]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"Signature NMF completed for output {params.outprefix}")
        except Exception as e:
            rule_logger.error(f"Error occurred during signature NMF: {e}\n")
            raise RuntimeError(f"Error occurred during signature NMF: {e}, you can check the log file {log_path} for more details.\n")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"signature NMF finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule spectrum_result:
    input:
        spectrum_stacked_bar = [outdir + "/somatic_spectrum_stacked_bar." + fmt for fmt in _spectrum_formats],
        spectrum_heatmap = [outdir + "/somatic_spectrum_heatmap." + fmt for fmt in _spectrum_formats],
        spectrum_csv = outdir + "/somatic_spectrum.csv",
        per_sample = outdir + "/somatic_spectrum_per_sample.csv",
        sample_stats = outdir + "/somatic_spectrum_sample_stats.csv",
        refit_exposures = outdir + "/signature_refit_exposures.csv",
        refit_summary = outdir + "/signature_refit_summary.csv",
        nmf_signatures = outdir + "/signature_nmf_signatures.csv",
        nmf_rank_diagnostics = outdir + "/signature_nmf_rank_diagnostics.csv"
