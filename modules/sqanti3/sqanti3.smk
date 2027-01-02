include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
params_sq3 = config.get("Params", {}).get("sqanti3", {}) or {}
prefix = params_sq3.get("prefix") or "sqanti3"
transcripts_gtf = config.get("transcripts_gtf")
ref_gtf = (config.get("genome", {}) or {}).get("gtf")
ref_fasta = (config.get("genome", {}) or {}).get("fasta")

if not transcripts_gtf:
    raise ValueError("sqanti3 module requires 'transcripts_gtf' in config")
if not ref_gtf:
    raise ValueError("sqanti3 module requires 'genome.gtf' in config")
if not ref_fasta:
    raise ValueError("sqanti3 module requires 'genome.fasta' in config")


rule sqanti3_qc:
    input:
        transcripts = transcripts_gtf,
        ref_gtf = ref_gtf,
        ref_fasta = ref_fasta,
    output:
        classification = f"{outdir}/{prefix}_classification.txt",
        corrected_gtf = f"{outdir}/{prefix}_corrected.gtf",
        corrected_fasta = f"{outdir}/{prefix}_corrected.fasta",
        junctions = f"{outdir}/{prefix}_junctions.txt",
    log:
        logdir + "/sqanti3_qc.log",
    threads: rule_res("sqanti3_qc").get("threads", 8)
    benchmark: logdir + "/sqanti3_qc.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "sqanti3_qc", input_size=input_size_mb(input), attempt=attempt).get("mem_mb", 32000),
    conda:
        "sqanti3.yaml"
    container:
        sif("sqanti3.yaml", "sqanti3_qc")
    params:
        sqanti3 = config.get("Procedure", {}).get("sqanti3") or "sqanti3_qc.py",
        outdir = outdir,
        prefix = prefix,
        report = params_sq3.get("report") or "html",
        include_ORF = bool(params_sq3.get("include_ORF", False)),
        lenient = bool(params_sq3.get("lenient", False)),
        extra = params_sq3.get("extra") or "",
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("sqanti3_qc", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start SQANTI3 QC at {current_time}")
            out_dir = str(output.classification).rsplit("/", 1)[0]
            os.makedirs(out_dir, exist_ok=True)
            script = receipt_script(f"sqanti3_qc_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(out_dir, "sqanti3_qc.sh")
            home_dir = os.path.join(out_dir, ".sqanti3_home")
            os.makedirs(home_dir, exist_ok=True)
            cmd = [
                params.sqanti3,
                "--isoforms", input.transcripts,
                "--refGTF", input.ref_gtf,
                "--refFasta", input.ref_fasta,
                "-o", params.prefix,
                "-d", params.outdir,
                "-t", str(threads),
                "--report", params.report,
            ]
            if params.include_ORF:
                cmd.append("--include_ORF")
            if params.lenient:
                cmd.append("--lenient")
            if params.extra:
                cmd.extend(params.extra.split())
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export HOME={home_dir}\n")
                f.write(f"export XDG_CONFIG_HOME={home_dir}/.config\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during SQANTI3 QC: {e}")
            raise RuntimeError(f"Error during SQANTI3 QC: {e}\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(
                f"SQANTI3 QC finished at {time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                f"(elapsed {elapsed:.1f}s)")


rule sqanti3_result:
    input:
        classification = f"{outdir}/{prefix}_classification.txt",
        corrected_gtf = f"{outdir}/{prefix}_corrected.gtf",
        corrected_fasta = f"{outdir}/{prefix}_corrected.fasta",
        junctions = f"{outdir}/{prefix}_junctions.txt",
