include: "../common/common.smk"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
indir = config.get("indir") or "input"
peaks_indir = config.get("peaks_indir", "peaks")

samples = config.get("samples", [])

bam_suffix = config.get("Params", {}).get("frip_score", {}).get("frip_score", {}).get("bam_suffix", "sorted_markdup")

rule frip_score:
    """
    Calculate Fraction of Reads in Peaks (FRiP) for ChIP-seq samples.
    
    FRiP = reads_in_peaks / total_mapped_reads
    
    Uses bedtools intersect to count reads overlapping peaks,
    and samtools flagstat to get total mapped reads.
    """
    input:
        bam = indir + "/{sample_id}/{sample_id}." + bam_suffix + ".bam",
        peak = peaks_indir + "/{sample_id}/{sample_id}_peaks.narrowPeak"
    output:
        frip = outdir + "/{sample_id}/{sample_id}.FRiP.txt"
    log:
        logdir + "/{sample_id}/frip_score.log"
    benchmark: logdir + "/{sample_id}/frip_score.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "frip_score", input_size=input_size_named(input, 'bam'),
            attempt=attempt).get("mem_mb", 16000),
    params:
        bedtools = config.get("Procedure", {}).get("bedtools") or "bedtools",
        samtools = config.get("Procedure", {}).get("samtools") or "samtools"
    conda:
        "frip_score.yaml"
    container:
        sif("frip_score.yaml", "frip_score")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("frip_score", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start FRiP score calculation for sample {wildcards.sample_id} at {current_time}")
            
            sample_outdir = os.path.dirname(str(output.frip))
            script = receipt_script(f"frip_score_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"frip_score.sh")
            
            script_content = f"""#!/bin/bash
set -euo pipefail

BAM="{input.bam}"
PEAK="{input.peak}"
OUT="{output.frip}"
SAMPLE_ID="{wildcards.sample_id}"
BEDTOOLS="{params.bedtools}"
SAMTOOLS="{params.samtools}"

# Count reads in peaks using bedtools intersect
READS_IN_PEAKS=$($BEDTOOLS intersect -a $BAM -b $PEAK -u | $SAMTOOLS view -c -)

# Get total mapped reads from samtools flagstat
TOTAL_MAPPED=$($SAMTOOLS flagstat $BAM | grep 'mapped (' | grep -v "primary" | head -1 | awk '{{print $1}}')

# Calculate FRiP score
if [ "$TOTAL_MAPPED" -eq 0 ]; then
    FRIP="0.000000"
else
    FRIP=$(awk "BEGIN {{printf \\"%.6f\\", $READS_IN_PEAKS / $TOTAL_MAPPED}}")
fi

# Write output: sample_id\\tfrip_score
echo -e "${{SAMPLE_ID}}\\t${{FRIP}}" > $OUT

echo "FRiP score calculation for sample {wildcards.sample_id} successfully completed!"
echo "Reads in peaks: $READS_IN_PEAKS"
echo "Total mapped reads: $TOTAL_MAPPED"
echo "FRiP score: $FRIP"
"""
            with open(script, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(script_content)
            
            rule_logger.info(f"Executing script: {script}")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
            rule_logger.info(f"FRiP score calculation for sample {wildcards.sample_id} completed successfully")
            
        except Exception as e:
            rule_logger.error(f"Error occurred during FRiP score calculation for sample {wildcards.sample_id}: {e}")
            raise RuntimeError(f"Error occurred: 2, you can check the log file for more details.")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"FRiP score calculation for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")

rule frip_score_result:
    """
    Result aggregation rule for subworkflow use rule import.
    """
    input:
        frip = outdir + "/{sample_id}/{sample_id}.FRiP.txt"
