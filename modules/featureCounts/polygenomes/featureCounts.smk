include: "../../common/common.smk"
indir = config.get("indir") or "output"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "./"
genome_paired_samples = config.get("genome_paired_samples", {})
genome_single_samples = config.get("genome_single_samples", {})

def get_bams_for_featureCounts_single(wildcards):
    logger.debug(f"[get_bams_for_featureCounts_single] called with wildcards: {wildcards}")
    bams = []
    for sample_id in genome_single_samples.get(wildcards.genome, []):
        bams.append(f"{indir}/{wildcards.genome}/{sample_id}/{sample_id}.bam")
    if len(bams) == 0:
        raise ValueError(f"rule featureCounts_single_noMultiple: no single-end BAMs for genome {wildcards.genome}")
    gtf = config.get("genome",{}).get("references",{}).get(wildcards.genome,{}).get("gtf")
    if not gtf or not os.path.exists(gtf):
        raise ValueError(f"rule featureCounts_single_noMultiple: GTF file for genome {wildcards.genome} not found in config or does not exist: {gtf}")
    in_dict = {
        "bams": bams,
        "gtf": gtf
    }
    return in_dict

rule featureCounts_single_noMultiple:
    input:
        unpack(get_bams_for_featureCounts_single)
    output:
        outfile = maybe_temp(outdir + "/{genome}/{genome}_single_featureCounts.tsv", "featureCounts")
    log:
        logdir + "/{genome}/featureCounts_single_noMultiple.log"
    conda: 
        "../featureCounts.yaml"
    container:
        sif("../featureCounts.yaml", "featureCounts_single_noMultiple")
    threads: rule_res("featureCounts_single_noMultiple").get("threads", 10)
    benchmark: logdir + "/{genome}/featureCounts_single_noMultiple.benchmark.tsv",
    resources:
        mem_mb=rule_res("featureCounts_single_noMultiple").get("mem_mb", 8000),
    params:
        featureCounts = config.get('Procedure',{}).get('featureCounts') or 'featureCounts',
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("featureCounts_single_noMultiple", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start featureCounts_single_noMultiple at {current_time}")
            script = receipt_script(f"featureCounts_single_noMultiple_{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(os.path.dirname(output.outfile), f"featureCounts_single_noMultiple.sh")
            os.makedirs(os.path.dirname(output.outfile), exist_ok=True)
            bams_str = " ".join(input.bams)
            cmd = [
                params.featureCounts,
                "-T", str(threads),
                "-t", "exon",
                "-g", "gene_id",
                "-a", str(input.gtf),
                "-o", str(output.outfile),
                bams_str
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"featureCounts_single_noMultiple failed: {e}\n")
            raise RuntimeError(f"featureCounts_single_noMultiple failed: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"featureCounts_single_noMultiple finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_bams_for_featureCounts_paired(wildcards):
    logger.debug(f"[get_bams_for_featureCounts_paired] called with wildcards: {wildcards}")
    bams = []
    for sample_id in genome_paired_samples.get(wildcards.genome, []):
        bams.append(f"{indir}/{wildcards.genome}/{sample_id}/{sample_id}.bam")
    if len(bams) == 0:
        raise ValueError(f"rule featureCounts_paired_noMultiple: no paired-end BAMs for genome {wildcards.genome}")
    gtf =  config.get("genome", {}).get("references", {}).get(wildcards.genome, {}).get("gtf")
    if not gtf or not os.path.exists(gtf):
        raise ValueError(f"rule featureCounts_paired_noMultiple: GTF file for genome {wildcards.genome} not found in config or does not exist: {gtf}")
    in_dict = {
        "bams": bams,
        "gtf": gtf
    }
    return in_dict

rule featureCounts_paired_noMultiple:
    input:
        unpack(get_bams_for_featureCounts_paired)
    output:
        outfile = maybe_temp(outdir + "/{genome}/{genome}_paired_featureCounts.tsv", "featureCounts"),
    log:
        logdir + "/{genome}/featureCounts_paired_noMultiple.log"
    conda:
        "../featureCounts.yaml"
    container:
        sif("../featureCounts.yaml", "featureCounts_paired_noMultiple")
    threads: rule_res("featureCounts_paired_noMultiple").get("threads", 10)
    benchmark: logdir + "/{genome}/featureCounts_paired_noMultiple.benchmark.tsv",
    resources:
        mem_mb=rule_res("featureCounts_paired_noMultiple").get("mem_mb", 8000),
    params:
        featureCounts = config.get('Procedure',{}).get('featureCounts') or 'featureCounts',
        M = config.get("Params",{}).get("featureCounts",{}).get("M") or False,
        O = config.get("Params",{}).get("featureCounts",{}).get("O") or False,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("featureCounts_paired_noMultiple", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start featureCounts_paired_noMultiple at {current_time}")
            script = receipt_script(f"featureCounts_paired_noMultiple_{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(os.path.dirname(output.outfile), f"featureCounts_paired_noMultiple.sh")
            os.makedirs(os.path.dirname(output.outfile), exist_ok=True)
            bams_str = " ".join(input.bams)
            cmd = [
                params.featureCounts,
                "-T", str(threads),
                "-B", 
                "-p",
                "--countReadPairs",
                "-t", "exon",
                "-g", "gene_id",
                "-a", str(input.gtf),
                "-o", str(output.outfile)
            ]
            if params.M:
                cmd.append("-M")
            if params.O:
                cmd.append("-O")
            cmd.append(bams_str)
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"featureCounts_paired_noMultiple failed: {e}\n")
            raise RuntimeError(f"featureCounts_paired_noMultiple failed: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"featureCounts_paired_noMultiple finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_input_for_featureCounts_merge(wildcards):
    """Resolve merge inputs based on which sample layouts exist for this genome."""
    logger.debug(f"[get_input_for_featureCounts_merge] called with wildcards: {wildcards}")
    inputs = {}
    if genome_paired_samples.get(wildcards.genome):
        inputs["paired"] = outdir + f"/{wildcards.genome}/{wildcards.genome}_paired_featureCounts.tsv"
    if genome_single_samples.get(wildcards.genome):
        inputs["single"] = outdir + f"/{wildcards.genome}/{wildcards.genome}_single_featureCounts.tsv"
    if not inputs:
        raise ValueError(f"No PE or SE samples for genome {wildcards.genome}, cannot build featureCounts input")
    return inputs

rule featureCounts_merge:
    """Merge PE and/or SE featureCounts output into a single count matrix.

    Input adapts dynamically via input function:
    - PE only → copy PE output as merged
    - SE only → copy SE output as merged
    - PE + SE → merge by Geneid column
    """
    input:
        unpack(get_input_for_featureCounts_merge)
    output:
        merged = outdir + "/{genome}/{genome}_featureCounts.tsv"
    log:
        logdir + "/{genome}/featureCounts_merge.log"
    benchmark: logdir + "/{genome}/featureCounts_merge.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "featureCounts_merge", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("featureCounts_merge", log_file=log_path)
        start_ts = time.time()
        try:
            rule_logger.info(f"Start featureCounts merge for {wildcards.genome}")
            os.makedirs(os.path.dirname(output.merged), exist_ok=True)
            import pandas as pd
            has_paired = hasattr(input, 'paired') and input.paired
            has_single = hasattr(input, 'single') and input.single
            if has_paired and has_single:
                df_pe = pd.read_csv(input.paired, sep="\t", comment='#')
                df_pe.columns = [re.sub(r'.*\/([^\/]+)\.[^.]+$', r'\1', c) if '/' in c else c for c in df_pe.columns]
                df_se = pd.read_csv(input.single, sep="\t", comment='#')
                df_se.drop(columns=['Chr', 'Start', 'End', 'Strand', 'Length'], inplace=True, errors='ignore')
                df_se.columns = [re.sub(r'.*\/([^\/]+)\.[^.]+$', r'\1', c) if '/' in c else c for c in df_se.columns]
                df_merged = pd.merge(df_pe, df_se, on='Geneid')
                df_merged.to_csv(output.merged, sep="\t", index=False)
                rule_logger.info(f"PE+SE merged: {df_merged.shape[0]} genes × {df_merged.shape[1] - 6} samples")
            elif has_paired:
                shutil.copy2(input.paired, output.merged)
                rule_logger.info(f"PE-only: copied {input.paired} → {output.merged}")
            elif has_single:
                shutil.copy2(input.single, output.merged)
                rule_logger.info(f"SE-only: copied {input.single} → {output.merged}")
        except Exception as e:
            rule_logger.error(f"featureCounts merge failed: {e}\n")
            raise RuntimeError(f"featureCounts merge failed: {e}\n")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"featureCounts_merge finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule featureCounts_results:
    input:
        merged = outdir + "/{genome}/{genome}_featureCounts.tsv"

    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "featureCounts_results", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
