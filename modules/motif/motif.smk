include: "../common/common.smk"
import json

outdir = config.get("outdir") or "motif_analysis"
logdir = config.get("logdir") or "log"
regions = config.get("regions") or {}
ROOT_DIR = config.get("ROOT_DIR") or "."

wildcard_constraints:
    set = "[^/]+",


def _region_bed(wildcards):
    path = (config.get("regions") or {}).get(wildcards.set)
    if not path:
        raise ValueError(
            f"config regions.{wildcards.set} is empty: add the region BED path "
            f"for this motif scan set"
        )
    return path


def _result_inputs(wildcards=None):
    files = []
    if config.get("regions"):
        files += expand(outdir + "/motif_scan/{set}/{set}.motif_sites.bed",
                        set=list(config.get("regions")))
        files += [outdir + "/motif_scan/motif_sites_combined.bed",
                  outdir + "/motif_scan/motif_sites_combined.meta.tsv"]
    return files


rule motif_scan:
    """Scan a MEME motif file in region-set sequences (any species)."""
    input:
        regions = _region_bed,
        fasta = lambda wildcards: _require((config.get("genome") or {}).get("fasta"),
                                           "genome.fasta", "motif"),
        motif_file = lambda wildcards: _require((config.get("genome") or {}).get("motif_file"),
                                                "genome.motif_file", "motif"),
    output:
        sites = outdir + "/motif_scan/{set}/{set}.motif_sites.bed",
    log:
        logdir + "/{set}/motif_scan.log"
    threads: rule_res("motif_scan").get("threads", 8)
    benchmark: logdir + "/{set}/motif_scan.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "motif_scan", input_size=input_size_mb(input), attempt=attempt).get("mem_mb", 8000),
    conda:
        "motif.yaml"
    container:
        sif("motif.yaml", "motif_scan")
    params:
        script = ROOT_DIR + "/modules/motif/bin/motif_scan.py",
        pwm_threshold = config.get("Params", {}).get("motif", {}).get("motif_scan", {}).get("pwm_threshold", 0.8),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("motif_scan", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start motif scan for set {wildcards.set} at {current_time}")
            set_outdir = os.path.dirname(str(output.sites))
            os.makedirs(set_outdir, exist_ok=True)
            script = receipt_script(f"motif_scan_{wildcards.set}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(set_outdir, f"motif_scan_{wildcards.set}.sh")
            cmd = [
                "python", params.script,
                "-m", str(input.motif_file),
                "-r", str(input.regions),
                "-f", str(input.fasta),
                "-o", set_outdir,
                "--sample", wildcards.set,
                "-t", str(params.pwm_threshold),
                "--threads", str(threads),
                "-l", log_path,
            ]
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during motif_scan for {wildcards.set}: {e}\n")
            raise RuntimeError(f"Error occurred during motif_scan for {wildcards.set}: {e}\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"motif scan for set {wildcards.set} finished at "
                f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} (elapsed {elapsed:.1f}s)")


rule motif_sites:
    """Combine per-set motif sites into one BED6 + meta table."""
    input:
        sites = expand(outdir + "/motif_scan/{set}/{set}.motif_sites.bed",
                       set=list(config.get("regions") or [])),
        motif_file = lambda wildcards: _require((config.get("genome") or {}).get("motif_file"),
                                                "genome.motif_file", "motif"),
        fai = lambda wildcards: (config.get("genome") or {}).get("fai") or [],
    output:
        bed = outdir + "/motif_scan/motif_sites_combined.bed",
        meta = outdir + "/motif_scan/motif_sites_combined.meta.tsv",
    log:
        logdir + "/motif/motif_sites.log"
    threads: 1
    benchmark: logdir + "/motif/motif_sites.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "motif_sites", input_size=input_size_mb(input), attempt=attempt).get("mem_mb", 4000),
    conda:
        "motif.yaml"
    container:
        sif("motif.yaml", "motif_sites")
    params:
        script = ROOT_DIR + "/modules/motif/bin/combine_motif_sites.py",
        names_json = json.dumps(config.get("Params", {}).get("motif", {}).get("motif_sites", {}).get("names", {}) or {}),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("motif_sites", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start motif site combine at {current_time}")
            site_outdir = os.path.dirname(str(output.bed))
            script = receipt_script(f"motif_sites_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(site_outdir, "motif_sites.sh")
            os.makedirs(site_outdir, exist_ok=True)
            cmd = [
                "python", params.script,
                "-i", *[str(x) for x in input.sites],
                "-s", *[str(s) for s in config.get("regions")],
                "-m", str(input.motif_file),
                "-o", site_outdir,
                "--prefix", "motif_sites_combined",
                "--names-json", str(params.names_json),
                "-l", log_path,
            ]
            if input.fai:
                cmd += ["-f", str(input.fai)]
            rule_logger.info("Executing: " + " ".join(shlex.quote(str(x)) for x in cmd))
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during motif_sites: {e}\n")
            raise RuntimeError(f"Error occurred during motif_sites: {e}\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"motif sites combine finished at "
                f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} (elapsed {elapsed:.1f}s)")


rule motif_result:
    """Aggregate per-set motif sites and the combined site table."""
    input:
        _result_inputs,
