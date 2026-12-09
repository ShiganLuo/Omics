include: "../common/common.smk"

indir = config.get('indir', "input")
outdir = config.get('outdir', "output")
logdir = config.get('logdir', "log")
def get_input_for_samtools_dedup(wildcards):
    sample_id = wildcards.sample_id
    suffix = config.get("bam_substring", "")
    suffix_str = f".{suffix}" if suffix else ""
    input_bam = f"{indir}/{sample_id}/{sample_id}{suffix_str}.bam"
    return input_bam
rule samtools_dedup:
    input:
        bam = get_input_for_samtools_dedup
    output:
        bam = outdir + "/{sample_id}/{sample_id}.dedup.bam",
        bai = outdir + "/{sample_id}/{sample_id}.dedup.bam.bai",
    log:
        logdir + "/{sample_id}/samtools_dedup.log"
    threads: rule_res("samtools_dedup").get("threads", 12)
    benchmark: logdir + "/{sample_id}/samtools_dedup.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "samtools_dedup", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "igv.yaml"
    container:
        sif("igv.yaml", "samtools_dedup")
    params:
        samtools = config.get('Procedure',{}).get('samtools') or 'samtools'
    run:
        log_path = str(log)
        rule_logger = setup_logger("dedup",log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start rule dedup for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.join(outdir, wildcards.sample_id)
            os.makedirs(sample_outdir, exist_ok=True)
            script_path = receipt_script(f"samtools_dedup_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"samtools_dedup.sh")
            cmd = [
                params.samtools, "sort",
                "-n",
                "-@", str(threads),
                input.bam, "|",
                params.samtools, "fixmate",
                "-m", "-", "-", "|",
                params.samtools, "sort",
                "-@", str(threads),
                "-", "|",
                params.samtools, "markdup",
                "-r", 
                "-@", str(threads),
                "-",
                output.bam, "&&",
                params.samtools, "index",
                "-@", str(threads),
                output.bam
            ]
            success_echo = f'echo "dedup for sample {wildcards.sample_id} successfully completed !"'
            with open(script_path,"w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
                f.write(success_echo + "\n")
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"samtools dedup failed: {e}\n")
            raise RuntimeError(f"samtools dedup failed: {e}\n")
            

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"samtools_dedup finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule wig:
    input:
        bam = outdir + "/{sample_id}/{sample_id}.dedup.bam",
        bai = outdir + "/{sample_id}/{sample_id}.dedup.bam.bai"
    output:
        bigwig = outdir + "/{sample_id}/{sample_id}.bigwig"
    log:
        log = logdir + "/{sample_id}/wig.log"
    conda:
        "igv.yaml"
    container:
        sif("igv.yaml", "wig")
    threads: rule_res("wig").get("threads", 12)
    benchmark: logdir + "/{sample_id}/wig.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "wig", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 8000),
    params:
        binSize= config.get('Params',{}).get('bamCoverage',{}).get('binSize') or 50,
        bamCoverage = config.get('Procedure',{}).get('bamCoverage') or 'bamCoverage',
        normalizeUsing = config.get("Params", {}).get("bamCoverage", {}).get("wig", {}).get("normalizeUsing", "CPM") or "CPM",
        offset = config.get('Params', {}).get('bamCoverage',{}).get('offset') or None,
        extendReads = config.get('Params', {}).get('bamCoverage',{}).get('extendReads') or False
    run:
        log_path = str(log)
        rule_logger = setup_logger("wig",log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start rule wig for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.join(outdir, wildcards.sample_id)
            os.makedirs(sample_outdir, exist_ok=True)
            script_path = receipt_script(f"bamCoverage_wig_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"bamCoverage_wig.sh")
            cmd = [
                params.bamCoverage,
                "--numberOfProcessors", str(threads),
                "--binSize", str(params.binSize),
                "--normalizeUsing", params.normalizeUsing,
                "-b", input.bam,
                "-o", output.bigwig
            ]
            if isinstance(params.extendReads, bool):
                if params.extendReads:
                    cmd += ["--extendReads"]
            elif isinstance(params.extendReads, int) and params.extendReads > 0:
                cmd += ["--extendReads", str(params.extendReads)]
            if params.offset:
                cmd += ["--Offset", params.offset]
            with open(script_path,"w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"bamCoverage wig failed: {e}\n")
            raise RuntimeError(f"bamCoverage wig failed: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"rule wig for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule igv_result:
    input:
        bigwig = outdir + "/{sample_id}/{sample_id}.bigwig"
