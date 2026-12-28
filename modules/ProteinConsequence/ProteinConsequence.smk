include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."

Procedure = config.get("Procedure", {})
pc_params = config.get("Params", {}).get("ProteinConsequence", {})

program_variant = config.get("program_variant")
sample_vep_vcf_dict = dict(config.get("sample_vep_vcf_dict") or {})
gtf = config.get("gtf")
structures_dir = config.get("structures_dir") or ""
_genome = config.get("genome") or {}
fasta = _genome.get("fasta") or config.get("fasta") or ""
fai_index = _genome.get("fai_index") or (fasta + ".fai")
dpi = pc_params.get("dpi") or 300


def pc_analyze_inputs(wildcards):
    """Declare the consumed files of proteinconsequence_analyze."""
    if not program_variant:
        raise ValueError(
            "Missing program_variant table: set Params.ProteinConsequence."
            "program_variant (variantmap_program_variant.tsv), then rerun.")
    if not sample_vep_vcf_dict:
        raise ValueError(
            "Missing sample_vep_vcf_dict: set Params.ProteinConsequence."
            "sample_vep_vcf_dict (sample -> vep module <sample>.vep.vcf), then rerun.")
    if not gtf:
        raise ValueError(
            "Missing GTF: set Params.ProteinConsequence.gtf "
            "(GENCODE annotation with CDS records), then rerun.")
    if not fasta:
        raise ValueError(
            "Missing genome FASTA: set the workflow genome reference "
            "'fasta' (with its .fai index), then rerun.")
    files = {"program_variant": program_variant, "gtf": gtf, "fasta": fasta,
             "fai_index": fai_index}
    for sample_id, vcf_file in sample_vep_vcf_dict.items():
        files[f"vep_{sample_id}"] = vcf_file
    return files


def pc_figures_inputs(wildcards):
    """Declare the consumed files of proteinconsequence_figures."""
    files = {"detail": outdir + "/variant_consequence_detail.tsv",
             "gtf": gtf, "fasta": fasta, "fai_index": fai_index}
    if structures_dir and os.path.isdir(structures_dir):
        pdb_files = [os.path.join(structures_dir, name)
                     for name in sorted(os.listdir(structures_dir))
                     if name.endswith(".pdb")]
        if pdb_files:
            files["structures"] = pdb_files
    return files


rule proteinconsequence_analyze:
    """Reading-frame / protein consequence table of the truncating events."""
    input:
        unpack(pc_analyze_inputs),
    output:
        detail = outdir + "/variant_consequence_detail.tsv",
        wildtype_fasta = outdir + "/protein_sequences_wildtype.fasta",
        mutant_fasta = outdir + "/protein_sequences_mutant.fasta",
    log:
        logdir + "/proteinconsequence_analyze.log"
    threads: rule_res("proteinconsequence_analyze").get("threads", 1)
    benchmark:
        logdir + "/proteinconsequence_analyze.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "proteinconsequence_analyze", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 4000),
    params:
        py = os.path.join(ROOT_DIR, "modules", "ProteinConsequence", "bin",
                          "proteinconsequence.py"),
        py_proc = Procedure.get("python3") or "python3",
        outdir = outdir,
        vcf_map = sample_vep_vcf_dict,
    conda:
        "ProteinConsequence.yaml"
    container:
        sif("ProteinConsequence.yaml", "proteinconsequence_analyze")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("proteinconsequence_analyze", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start proteinconsequence analyze at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script_path = receipt_script(
                f"proteinconsequence_analyze_{current_time}.sh")
            plain_script = os.path.join(outdir, "proteinconsequence_analyze.sh")
            vcf_map_file = os.path.join(outdir, "proteinconsequence_vcf_map.tsv")
            with open(vcf_map_file, "w") as fh:
                fh.write("experiment_sample_id\tvcf\n")
                for sample_id, vcf_file in params.vcf_map.items():
                    fh.write(f"{sample_id}\t{vcf_file}\n")
            cmd = [params.py_proc, params.py, "analyze",
                   "--program-variant", str(input.program_variant),
                   "--vcf-map", vcf_map_file,
                   "--gtf", str(input.gtf),
                   "--fasta", str(input.fasta),
                   "--outdir", params.outdir]
            with open(script_path, "w") as fh:
                fh.write("#!/bin/bash\nset -euo pipefail\n")
                fh.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during proteinconsequence analyze: {e}\n")
            raise RuntimeError(
                f"Error occurred during proteinconsequence analyze: {e}, you can check the "
                f"log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"proteinconsequence analyze finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule proteinconsequence_figures:
    """Reading-frame and structure figures from the consequence table."""
    input:
        unpack(pc_figures_inputs),
    output:
        readingframe = outdir + "/readingframe_figures.tsv",
        structure = (outdir + "/structure_figures.tsv") if structures_dir else [],
    log:
        logdir + "/proteinconsequence_figures.log"
    threads: rule_res("proteinconsequence_figures").get("threads", 1)
    benchmark:
        logdir + "/proteinconsequence_figures.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "proteinconsequence_figures", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    params:
        py = os.path.join(ROOT_DIR, "modules", "ProteinConsequence", "bin",
                          "proteinconsequence.py"),
        py_proc = Procedure.get("python3") or "python3",
        outdir = outdir,
        structures_dir = structures_dir,
        dpi = dpi,
    conda:
        "ProteinConsequence.yaml"
    container:
        sif("ProteinConsequence.yaml", "proteinconsequence_figures")
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("proteinconsequence_figures", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start proteinconsequence figures at {current_time}")
            os.makedirs(outdir, exist_ok=True)
            script_path = receipt_script(
                f"proteinconsequence_figures_{current_time}.sh")
            plain_script = os.path.join(outdir, "proteinconsequence_figures.sh")
            cmd = [params.py_proc, params.py, "figures",
                   "--detail", str(input.detail),
                   "--gtf", str(input.gtf),
                   "--fasta", str(input.fasta),
                   "--dpi", str(params.dpi),
                   "--outdir", params.outdir]
            if params.structures_dir:
                cmd += ["--structures-dir", str(params.structures_dir)]
            with open(script_path, "w") as fh:
                fh.write("#!/bin/bash\nset -euo pipefail\n")
                fh.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during proteinconsequence figures: {e}\n")
            raise RuntimeError(
                f"Error occurred during proteinconsequence figures: {e}, you can check the "
                f"log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"proteinconsequence figures finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule proteinconsequence_result:
    """Result aggregation rule for subworkflow use rule import."""
    input:
        detail = outdir + "/variant_consequence_detail.tsv",
        wildtype_fasta = outdir + "/protein_sequences_wildtype.fasta",
        mutant_fasta = outdir + "/protein_sequences_mutant.fasta",
        readingframe = outdir + "/readingframe_figures.tsv",
        structure = (outdir + "/structure_figures.tsv") if structures_dir else [],
