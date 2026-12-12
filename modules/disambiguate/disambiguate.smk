include: "../common/common.smk"

from typing import List
indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
ROOT_DIR = config.get("ROOT_DIR") or "."
paired_samples =  config.get("paired_samples", [])
single_samples = config.get("single_samples", [])
genome_pairs: List[str] = config.get("genome_pairs", [])
genomeA, genomeB = genome_pairs

def get_inputFile_for_ngs_disambiguate(wildcards):
    logger.info(f"[get_inputFile_for_ngs_disambiguate] called with wildcards: {wildcards}")
    return {
        "bamA": f"{indir}/{genomeA}/{wildcards.sample_id}/{wildcards.sample_id}.bam",
        "bamB": f"{indir}/{genomeB}/{wildcards.sample_id}/{wildcards.sample_id}.bam"
    }

rule ngs_disambiguate:
    input:
        bamA = lambda wc: get_inputFile_for_ngs_disambiguate(wc)["bamA"],
        bamB = lambda wc: get_inputFile_for_ngs_disambiguate(wc)["bamB"]
    output:
        raw_bamA = maybe_temp(outdir + "/{sample_id}/{sample_id}.disambiguatedSpeciesA.bam", "disambiguate"),
        raw_bamB = maybe_temp(outdir + "/{sample_id}/{sample_id}.disambiguatedSpeciesB.bam", "disambiguate"),
        raw_ambiguousA = maybe_temp(outdir + "/{sample_id}/{sample_id}.ambiguousSpeciesA.bam", "disambiguate"),
        raw_ambiguousB = maybe_temp(outdir + "/{sample_id}/{sample_id}.ambiguousSpeciesB.bam", "disambiguate"),
        summary = outdir + "/{sample_id}/{sample_id}_summary.tsv"
    params:
        bamA_sortN = maybe_temp(outdir + "/{sample_id}/{sample_id}.bamA.sortN.bam", "disambiguate"),
        bamB_sortN = maybe_temp(outdir + "/{sample_id}/{sample_id}.bamB.sortN.bam", "disambiguate"),
        outdir = lambda wc: f"{outdir}/{wc.sample_id}",
        aligner = config.get("Params", {}).get("ngs_disambiguate", {}).get("aligner") or "hisat2",
        ngs_disambiguate = config.get("Procedure", {}).get("ngs_disambiguate") or "ngs_disambiguate",
        samtools = config.get("Procedure", {}).get("samtools") or "samtools"
    threads: rule_res("ngs_disambiguate").get("threads", 4)
    benchmark: logdir + "/{sample_id}/ngs_disambiguate.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "ngs_disambiguate", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "disambiguate.yaml"
    container:
        sif("disambiguate.yaml", "ngs_disambiguate")
    log:
        logdir + "/{sample_id}/ngs_disambiguate.log"
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("ngs_disambiguate", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start ngs_disambiguate for sample {wildcards.sample_id} at {current_time}")
            script = receipt_script(f"ngs_disambiguate_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(params.outdir, f"ngs_disambiguate.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"{params.samtools} sort -n -@ {threads} -o {params.bamA_sortN} {input.bamA}\n")
                f.write(f"{params.samtools} sort -n -@ {threads} -o {params.bamB_sortN} {input.bamB}\n")
                f.write(f"\n")
                f.write(f"{params.ngs_disambiguate} \\\n")
                f.write(f"    -s {wildcards.sample_id} \\\n")
                f.write(f"    -o {params.outdir} \\\n")
                f.write(f"    -a {params.aligner} \\\n")
                f.write(f"    {params.bamA_sortN} \\\n")
                f.write(f"    {params.bamB_sortN}\n")
                f.write(f"rm -f {params.bamA_sortN} {params.bamB_sortN}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during ngs_disambiguate for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"ngs_disambiguate for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule disambiguate_sort_rename:
    input:
        summary = outdir + "/{sample_id}/{sample_id}_summary.tsv",
        raw_bamA = outdir + "/{sample_id}/{sample_id}.disambiguatedSpeciesA.bam",
        raw_bamB = outdir + "/{sample_id}/{sample_id}.disambiguatedSpeciesB.bam",
        raw_ambiguousA = outdir + "/{sample_id}/{sample_id}.ambiguousSpeciesA.bam",
        raw_ambiguousB = outdir + "/{sample_id}/{sample_id}.ambiguousSpeciesB.bam"
    output:
        clean_bamA = outdir + "/{sample_id}/{sample_id}" + f".disambiguatedSpecies_{genome_pairs[0]}.bam",
        clean_bamB = outdir + "/{sample_id}/{sample_id}" + f".disambiguatedSpecies_{genome_pairs[1]}.bam",
        ambiguous_bamA = outdir + "/{sample_id}/{sample_id}" + f".ambiguousSpecies_{genome_pairs[0]}.bam",
        ambiguous_bamB = outdir + "/{sample_id}/{sample_id}" + f".ambiguousSpecies_{genome_pairs[1]}.bam",
        clean_summary = outdir + "/{sample_id}/{sample_id}_summary_renamed.tsv"
    params:
        samtools = config.get("Procedure", {}).get("samtools") or "samtools",
        speciesA = genome_pairs[0],
        speciesB = genome_pairs[1]
    threads: rule_res("disambiguate_sort_rename").get("threads", 4)
    benchmark: logdir + "/{sample_id}/sort_rename.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "disambiguate_sort_rename", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "disambiguate.yaml"
    container:
        sif("disambiguate.yaml", "disambiguate_sort_rename")
    log:
        logdir + "/{sample_id}/sort_rename.log"
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("disambiguate_sort_rename", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start disambiguate_sort_rename for sample {wildcards.sample_id} at {current_time}")
            outdir_sample = os.path.dirname(str(output.clean_bamA))
            script = receipt_script(f"sort_rename_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir_sample, f"sort_rename.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"sed '1s/unique species A pairs/unique species {params.speciesA} pairs/; \\\n")
                f.write(f"    1s/unique species B pairs/unique species {params.speciesB} pairs/' {input.summary} > {output.clean_summary}\n")
                f.write(f"{params.samtools} sort -@ {threads} -o {output.clean_bamA} {input.raw_bamA}\n")
                f.write(f"{params.samtools} sort -@ {threads} -o {output.clean_bamB} {input.raw_bamB}\n")
                f.write(f"\n")
                f.write(f"{params.samtools} sort -@ {threads} -o {output.ambiguous_bamA} {input.raw_ambiguousA}\n")
                f.write(f"{params.samtools} sort -@ {threads} -o {output.ambiguous_bamB} {input.raw_ambiguousB}\n")
                f.write(f"\n")
                f.write(f"{params.samtools} index {output.clean_bamA}\n")
                f.write(f"{params.samtools} index {output.clean_bamB}\n")
                f.write(f"rm -f {input.summary}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during disambiguate_sort_rename for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"disambiguate_sort_rename for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule disambiguate_report:
    input:
        reports = expand(outdir + "/{sample_id}/{sample_id}_summary_renamed.tsv", sample_id=paired_samples + single_samples)
    output:
        report = outdir + "/disambiguate_qc.tsv"
    params:
        combine_script = ROOT_DIR + "/modules/disambiguate/bin/combineDisambiguateQC.py"
    log:
        logdir + "/disambiguate_report.log"
    conda:
        "disambiguate.yaml"
    container:
        sif("disambiguate.yaml", "disambiguate_report")
    threads: rule_res("disambiguate_report").get("threads", 1)
    benchmark: logdir + "/disambiguate_report.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "disambiguate_report", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("disambiguate_report", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start disambiguate_report at {current_time}")
            report_dir = os.path.dirname(str(output.report))
            script = receipt_script(f"disambiguate_report_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(report_dir, f"disambiguate_report.sh")
            reports_str = " ".join(input.reports)
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"python {params.combine_script} \\\n")
                f.write(f"    -i {reports_str} \\\n")
                f.write(f"    -o {output.report}\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during disambiguate_report: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"disambiguate_report finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule ngs_disambiguate_result:
    input:
        bamA = lambda wc: f"{outdir}/{wc.sample_id}/{wc.sample_id}.disambiguatedSpecies_{genome_pairs[0]}.bam",
        bamB = lambda wc: f"{outdir}/{wc.sample_id}/{wc.sample_id}.disambiguatedSpecies_{genome_pairs[1]}.bam"
