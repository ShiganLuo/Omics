include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
logdir_combine = config.get("logdir_combine", logdir)

unit_vcf_dict = config.get("unit_vcf_dict") or {}
units = list(unit_vcf_dict)

_vep_params = config.get("Params", {}).get("vep", {})
vep_cache = _vep_params.get("vep_cache") or "~/.vep"
species = _vep_params.get("species")
assembly = _vep_params.get("assembly")
custom_gtf = _vep_params.get("custom_gtf") or ""
custom_fasta = _vep_params.get("custom_fasta") or ""
if not custom_gtf and not (species and assembly):
    logger.warning(
        "vep module: no Params.vep.species/assembly and no custom_gtf/"
        "custom_fasta — VEP annotation disabled (no unit targets will be "
        "built; set the VEP resources in the config JSON to enable it)")
_vep_formats = _vep_params.get("formats") or ["vcf"]
if isinstance(_vep_formats, str):
    _vep_formats = [_vep_formats]


rule vep_annotate:
    """Annotate one VCF with Ensembl VEP (offline cache or custom GTF/FASTA)."""
    input:
        vcf = lambda wildcards: _require(
            unit_vcf_dict.get(wildcards.unit), "unit_vcf_dict", "vep"),
    output:
        annotated = outdir + "/{unit}/{unit}.vep.{fmt}",
    wildcard_constraints:
        unit = "[^/]+",
        fmt = "vcf|tab",
    log:
        logdir + "/{unit}/{unit}.vep.{fmt}.log"
    threads: rule_res("vep_annotate").get("threads", 1)
    benchmark: logdir + "/{unit}/{unit}.vep.{fmt}.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "vep_annotate", input_size=input_size_named(input, 'vcf'),
            attempt=attempt).get("mem_mb", 8000),
    params:
        script = os.path.join(ROOT_DIR, "modules/vep/bin/vep.py"),
        vep_cache = vep_cache,
        species = species,
        assembly = assembly,
        custom_gtf = custom_gtf,
        custom_fasta = custom_fasta,
        fmt = lambda wildcards: wildcards.fmt,
    conda:
        "vep.yaml"
    container:
        sif("vep.yaml", "vep_annotate")
    run:
        log_path = str(log)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        open(log_path, "a").close()
        rule_logger = setup_logger("vep_annotate", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(
                f"Start VEP annotation for {wildcards.unit} at {current_time}")
            unit_outdir = os.path.dirname(str(output.annotated))
            os.makedirs(unit_outdir, exist_ok=True)
            script = receipt_script(
                f"vep_annotate_{wildcards.unit}_{wildcards.fmt}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(
                unit_outdir, f"vep_annotate_{wildcards.unit}_{wildcards.fmt}.sh")
            cmd = [
                "python", params.script,
                "-i", str(input.vcf),
                "-o", str(output.annotated),
                "-f", str(params.fmt),
                "-c", str(params.vep_cache),
                "-s", str(params.species),
                "-y", str(params.assembly),
                "-w",
            ]
            if params.custom_gtf:
                cmd += ["--custom-gtf", str(params.custom_gtf)]
                if params.custom_fasta:
                    cmd += ["--custom-fasta", str(params.custom_fasta)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {shlex.quote(plain_script)} >> {shlex.quote(log_path)} 2>&1")
        except Exception as e:
            rule_logger.error(
                f"Error occurred during VEP annotation of {wildcards.unit}: {e}\n")
            raise RuntimeError(
                f"Error occurred during VEP annotation of {wildcards.unit}: {e}, "
                f"you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"VEP annotation of {wildcards.unit} finished at "
                f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                f"(elapsed {elapsed:.1f}s)")


rule vep_result:
    """Result aggregation target: every unit in Params.vep.formats."""
    input:
        annotated = expand(outdir + "/{unit}/{unit}.vep.{fmt}",
                           unit=units, fmt=_vep_formats),
