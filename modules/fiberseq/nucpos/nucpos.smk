include: "../../common/common.smk"


indir = config.get("indir") or "common/4_elements"
outdir = config.get("outdir") or "fiberseq_analysis/nucpos"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
ROOT_DIR = config.get("ROOT_DIR") or "."
env = config.get("env", {})
genome_cfg = config.get("genome", {})
formats = config.get("Params", {}).get("fiberseq_nucpos", {}).get("nucpos_run", {}).get("formats") or ["pdf"]

rule nucpos_run:
    """Nucleosome positioning/phasing around TSS anchors."""
    input:
        gtf = lambda wildcards: _require(genome_cfg.get("gtf"), "genome.gtf", "fiberseq_nucpos"),
        nuc = indir + "/{sample_id}/{sample_id}.nuc.bed.gz",
    output:
        per_anchor = outdir + "/{sample_id}/{sample_id}.nuc_offset_per_anchor.tsv",
        summary = outdir + "/{sample_id}/{sample_id}.nuc_offset_summary.tsv",
        plots = [outdir + "/{sample_id}/{sample_id}.nucpos." + fmt
                 for fmt in formats],
    log:
        logdir + "/{sample_id}/nucpos_run.log"
    threads: rule_res("nucpos").get("threads", 4)
    benchmark: logdir + "/{sample_id}/nucpos_run.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "nucpos", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 6000),
    conda:
        "../fiberseq.yaml"
    container:
        sif("../fiberseq.yaml", "nucpos_run")
    params:
        script = ROOT_DIR + "/modules/fiberseq/bin/nucpos.py",
        upstream = config.get("Params", {}).get("fiberseq_nucpos", {}).get("nucpos_run", {}).get("upstream_nucs", 5),
        downstream = config.get("Params", {}).get("fiberseq_nucpos", {}).get("nucpos_run", {}).get("downstream_nucs", 5),
        min_fibers = config.get("Params", {}).get("fiberseq_nucpos", {}).get("nucpos_run", {}).get("min_fibers", 10),
        formats = formats,
        dpi = config.get("Params", {}).get("fiberseq_nucpos", {}).get("nucpos_run", {}).get("dpi", 300),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("nucpos_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start nucpos for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.per_anchor))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"nucpos_run_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"nucpos_run_{wildcards.sample_id}.sh")
            cmd = [
                "python", params.script,
                "-g", str(input.gtf),
                "--anchor", "tss",
                "-u", str(input.nuc),
                "-o", sample_outdir,
                "--sample", wildcards.sample_id,
                "-5", str(params.upstream),
                "-3", str(params.downstream),
                "-i", str(params.min_fibers),
                "-l", log_path,
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\n")
                f.write("set -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during nucpos_run for {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during nucpos_run for {wildcards.sample_id}: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"nucpos for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule nucpos_result:
    input:
        summary = expand(outdir + "/{sample_id}/{sample_id}.nuc_offset_summary.tsv",
                         sample_id=samples),
        plots = expand(outdir + "/{sample_id}/{sample_id}.nucpos.{fmt}",
                       sample_id=samples, fmt=formats),
