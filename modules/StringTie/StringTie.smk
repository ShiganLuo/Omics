include: "../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples") or []
sample_groups = config.get("sample_groups") or {}
ROOT_DIR = config.get("ROOT_DIR") or "."

_formats = config.get("Params", {}).get("StringTie", {}).get("formats") or ["png"]
if isinstance(_formats, str):
    _formats = [_formats]
_dpi_stringtie = int(config.get("Params", {}).get("StringTie", {}).get("dpi") or 300)

rule stringTie:
    input:
        bam = indir + "/{sample_id}/{sample_id}.bam"
    output:
        gtf = outdir + "/raw/{sample_id}/{sample_id}.gtf"
    log:
        logdir + "/{sample_id}/stringTie.log"
    params:
        gtf = config.get('genome', {}).get('gtf'),
        stringtie = config.get("Procedure", {}).get("stringtie") or "stringtie"
    threads: rule_res("stringTie").get("threads", 5)
    benchmark: logdir + "/{sample_id}/stringTie.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "stringTie", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "StringTie.yaml"
    container:
        sif("StringTie.yaml", "stringTie")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="stringTie_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start stringTie run for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"stringTie_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(os.path.dirname(str(output.gtf)), "stringTie.sh")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            cmd = [params.stringtie, "-o", output.gtf, input.bam, "-G", params.gtf, "-p", str(threads)]
            with open(script, 'w') as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(' '.join(cmd) + '\n')
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during stringTie run for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred during stringTie run for sample {wildcards.sample_id}: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"stringTie run for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule TEChimericTranscripts:
    input:
        gtf = outdir + "/raw/{sample_id}/{sample_id}.gtf"
    output:
        txt = outdir + "/raw/{sample_id}/{sample_id}_TE_chimeric_transcripts.txt"
    log:
        logdir + "/{sample_id}/TEChimericTranscripts.log"
    params:
        te_gtf = config.get('genome', {}).get('TE_gtf'),
        TEChimericTranscripts = ROOT_DIR + "/modules/StringTie/bin/TEChimericTranscripts.py"
    threads: rule_res("TEChimericTranscripts").get("threads", 5)
    benchmark: logdir + "/{sample_id}/TEChimericTranscripts.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "TEChimericTranscripts", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "StringTie.yaml"
    container:
        sif("StringTie.yaml", "TEChimericTranscripts")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="TEChimericTranscripts_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d.%H:%M:%S", time.localtime())
            rule_logger.info(f"Start TEChimericTranscripts run for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"TEChimericTranscripts_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(os.path.dirname(str(list(output)[0])), "TEChimericTranscripts.sh")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            cmd = f"python {params.TEChimericTranscripts} -s {input.gtf} -t {params.te_gtf} -o {output.txt} >> {log} 2>&1"
            with open(script, 'w') as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(cmd + "\n")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during TEChimericTranscripts for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred during TEChimericTranscripts for sample {wildcards.sample_id}: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"TEChimericTranscripts run for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule TEChimericPlot:
    input:
        txts = expand(outdir + "/raw/{sample_id}/{sample_id}_TE_chimeric_transcripts.txt", sample_id=samples)
    output:
        group_stack = [outdir + "/TE_chimeric/TE_chimeric_group_stacked." + fmt for fmt in _formats],
        type_top = [outdir + "/TE_chimeric/TE_chimeric_te_type_top." + fmt for fmt in _formats],
        type_by_group = [outdir + "/TE_chimeric/TE_chimeric_te_type_by_group." + fmt for fmt in _formats],
        sample_summary = outdir + "/TE_chimeric/TE_chimeric_sample_summary.tsv",
        group_summary = outdir + "/TE_chimeric/TE_chimeric_group_summary.tsv",
        te_type_counts = outdir + "/TE_chimeric/TE_chimeric_te_type_counts.tsv",
        canonical_metrics = outdir + "/TE_chimeric/TE_chimeric_canonical_metrics.tsv",
        family_metrics = outdir + "/TE_chimeric/TE_chimeric_family_metrics.tsv",
        structure = [outdir + "/TE_chimeric/TE_chimeric_structure." + fmt for fmt in _formats]
    log:
        logdir + "/../group/stringtie/TEChimericPlot.log"
    params:
        TEChimericPlot = ROOT_DIR + "/modules/StringTie/bin/TEChimericPlot.py",
        formats = _formats,
        dpi = _dpi_stringtie,
    threads: rule_res("TEChimericPlot").get("threads", 1)
    benchmark: logdir + "/../group/stringtie/TEChimericPlot.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "TEChimericPlot", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "StringTie.yaml"
    container:
        sif("StringTie.yaml", "TEChimericPlot")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="TEChimericPlot_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d.%H:%M:%S", time.localtime())
            script = receipt_script(f"TEChimericPlot_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            rule_logger.info(f"Start TEChimericPlot run at {current_time}")
            group_tsv = outdir + "/TE_chimeric/sample_groups.tsv"
            with open(group_tsv, 'w') as f:
                f.write("sample\tgroup\n")
                for group, sample_list in sample_groups.items():
                    for sample_id in sample_list:
                        f.write(f"{sample_id}\t{group}\n")
            cmd = [
                "python", params.TEChimericPlot,
                "-i", os.path.join(outdir,"raw"),
                "-g", group_tsv,
                "-o", f"{outdir}/TE_chimeric/TE_chimeric"
            ]
            for fmt in params.formats:
                cmd += ["--format", str(fmt)]
            cmd += ["--dpi", str(params.dpi)]
            with open(script, 'w') as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(' '.join(cmd) + "\n")
            plain_script = os.path.join(outdir, "TE_chimeric", "TEChimericPlot.sh")
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during TEChimericPlot: {e}")
            raise RuntimeError(f"Error occurred during TEChimericPlot: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"TEChimericPlot run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule stringTieMerge:
    input:
        gtfs = expand(outdir + "/raw/{sample_id}/{sample_id}.gtf",sample_id=samples)
    output:
        gtf = outdir + "/stringtie_merged.gtf"
    log:
        logdir + "/../group/stringtie/stringTieMerge.log"
    threads: rule_res("stringTieMerge").get("threads", 1)
    benchmark: logdir + "/../group/stringtie/stringTieMerge.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "stringTieMerge", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 32000),
    params:
        gtf = config.get('genome', {}).get('gtf'),
        stringtie = config.get("Procedure", {}).get("stringtie") or "stringtie"
    conda:
        "StringTie.yaml"
    container:
        sif("StringTie.yaml", "stringTieMerge")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger(logger_name="stringTieMerge_run", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start stringTieMerge run at {current_time}")
            script = receipt_script(f"stringTieMerge_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"stringTieMerge.sh")
            cmd = [params.stringtie, "--merge"] + list(input.gtfs) + ["-o", output.gtf, "-G", params.gtf]
            with open(script, 'w') as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(' '.join(cmd) + '\n')
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during stringTieMerge: {e}")
            raise RuntimeError(f"Error occurred during stringTieMerge: {e}\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"stringTieMerge run finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
