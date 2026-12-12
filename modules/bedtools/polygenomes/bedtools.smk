include: "../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

rule iCLIP_bedtools:
    input:
        bam = indir + "/{sample_id}.dedup.bam",
        bai = indir + "/{sample_id}.dedup.bam.bai",
        chromosome_sizes = lambda wildcards: config['genome'][wildcards.genome]['chrom_sizes']
    output:
        bed = outdir + "/{genome}/{sample_id}/{sample_id}.bed",
        plus_bedgraph = outdir + "/{genome}/{sample_id}/{sample_id}.plus.bw",
        minus_bedgraph = outdir + "/{genome}/{sample_id}/{sample_id}.minus.bw"
    log:
        log = logdir + "/{genome}/{sample_id}/bedtools.log"
    threads: rule_res("iCLIP_bedtools").get("threads", 4)
    benchmark: logdir + "/{genome}/{sample_id}/bedtools.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "iCLIP_bedtools", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../bedtools.yaml"
    container:
        sif("../bedtools.yaml", "iCLIP_bedtools")
    params:
        bedtools = config.get('Procedure',{}).get('bedtools') or 'bedtools',
        bedGraphToBigWig = config.get('Procedure',{}).get('bedGraphToBigWig') or 'bedGraphToBigWig'
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("iCLIP_bedtools", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start iCLIP bedtools for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.bed))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"iCLIP_bedtools_{wildcards.genome}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"iCLIP_bedtools.sh")
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(f"sample_name=$(basename {output.bed} .bed)\n")
                f.write(f"outdir=$(dirname {output.bed})\n")
                f.write(f"{params.bedtools} bamtobed -i {input.bam} > {output.bed} 2>> {log}\n")
                f.write(f"\n")
                f.write(f"{params.bedtools} shift -m 1 -p -1 -i {output.bed} -g {input.chromosome_sizes} > ${{outdir}}/${{sample_name}}.shifted.bed 2>> {log}\n")
                f.write(f"{params.bedtools} genomecov -bg -strand + -5 -scale 1000000 -i ${{outdir}}/${{sample_name}}.shifted.bed -g {input.chromosome_sizes} > ${{outdir}}/${{sample_name}}.plus.bedgraph 2>> {log}\n")
                f.write(f"{params.bedtools} genomecov -bg -strand - -5 -scale 1000000 -i ${{outdir}}/${{sample_name}}.shifted.bed -g {input.chromosome_sizes} > ${{outdir}}/${{sample_name}}.minus.bedgraph 2>> {log}\n")
                f.write(f"export LC_COLLATE=C\n")
                f.write(f"sort -k1,1 -k2,2n ${{outdir}}/${{sample_name}}.plus.bedgraph > ${{outdir}}/${{sample_name}}.plus.sorted.bedgraph 2>> {log}\n")
                f.write(f"sort -k1,1 -k2,2n ${{outdir}}/${{sample_name}}.minus.bedgraph > ${{outdir}}/${{sample_name}}.minus.sorted.bedgraph 2>> {log}\n")
                f.write(f"{params.bedGraphToBigWig} ${{outdir}}/${{sample_name}}.plus.sorted.bedgraph {input.chromosome_sizes} ${{outdir}}/${{sample_name}}.plus.bw 2>> {log}\n")
                f.write(f"{params.bedGraphToBigWig} ${{outdir}}/${{sample_name}}.minus.sorted.bedgraph {input.chromosome_sizes} ${{outdir}}/${{sample_name}}.minus.bw 2>> {log}\n")
                f.write(f"rm ${{outdir}}/${{sample_name}}.shifted.bed ${{outdir}}/${{sample_name}}.plus.bedgraph ${{outdir}}/${{sample_name}}.minus.bedgraph ${{outdir}}/${{sample_name}}.plus.sorted.bedgraph ${{outdir}}/${{sample_name}}.minus.sorted.bedgraph\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during iCLIP bedtools for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"iCLIP bedtools for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
