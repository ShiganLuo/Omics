include: "../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
fai_index = config.get("genome", {}).get("fai_index")
dict_index = config.get("genome", {}).get("dict_index")
fasta = config.get("genome", {}).get("fasta")
targets = config.get("genome", {}).get("targets")
known_sites = config.get("genome", {}).get("known_sites")
interval = config.get("genome", {}).get("interval")
germline_resource = config.get("genome", {}).get("germline_resource")
panel_of_normals = config.get("Params", {}).get("gatk", {}).get("Mutect2", {}).get("panel_of_normals")
strain_resource_src = config.get("genome", {}).get("strain_resource")
pair_strains = config.get("pair_strains") or {}

def get_input_somaticMutect2(wildcards):
    """
    This function determines the appropriate input BAM file for the HaplotypeCaller step based on the presence of known_sites and interval parameters.
    If both known_sites and interval are provided, it assumes that BQSR has been performed and uses the BQSR-corrected BAM file. Otherwise, it falls back to using the MarkDuplicates BAM file. 
    It also checks for the presence of the corresponding index files and includes them as input if they exist.
    """
    in_dict = {}

    if known_sites and interval:
        logger.debug(f"Using known_sites: {known_sites} and interval: {interval}")
        include: "../gatk_bqsr/gatk_bqsr.smk"
        in_dict["normal_bam"] = f"{indir}/{wildcards.normal_sample_id}/{wildcards.normal_sample_id}.sorted_markdup.bqsr.bam"
        in_dict["experimental_bam"] = f"{indir}/{wildcards.experimental_sample_id}/{wildcards.experimental_sample_id}.sorted_markdup.bqsr.bam"
    else:
        logger.debug("No known_sites or interval specified in config, proceeding without them.")
        in_dict["normal_bam"] = f"{indir}/{wildcards.normal_sample_id}/{wildcards.normal_sample_id}.sorted_markdup.bam"
        in_dict["experimental_bam"] = f"{indir}/{wildcards.experimental_sample_id}/{wildcards.experimental_sample_id}.sorted_markdup.bam"

    if fai_index and dict_index:
        logger.debug(f"Using provided fai_index: {fai_index} and dict_index: {dict_index}")
        in_dict["fai"] = fai_index
        in_dict["dict"] = dict_index
        in_dict["fasta"] = fasta
    else:
        logger.debug("No fai_index or dict_index specified in config, using rule to generate them.")
        in_dict["fai"] = f"{indir}/index/genome.fa.fai"
        in_dict["dict"] = f"{indir}/index/genome.dict"
        in_dict["fasta"] = f"{indir}/index/genome.fa"
    return in_dict

rule somaticMutect2:
    input:
       unpack(get_input_somaticMutect2),
       targets = lambda wildcards: [targets] if targets else [],
       germline_resource = lambda wildcards: (
           [outdir + "/germline_strain/" + pair_strains[wildcards.experimental_sample_id] + ".vcf.gz"]
           if (strain_resource_src and pair_strains.get(wildcards.experimental_sample_id)) else
           ([germline_resource] if germline_resource else [])
       ),
       panel_of_normals = lambda wildcards: [panel_of_normals] if panel_of_normals else [],
    output:
        vcf = maybe_temp(outdir + "/{normal_sample_id}_vs_{experimental_sample_id}/{normal_sample_id}_vs_{experimental_sample_id}.vcf.gz", "gatk_somatic"),
        stats = maybe_temp(outdir + "/{normal_sample_id}_vs_{experimental_sample_id}/{normal_sample_id}_vs_{experimental_sample_id}.vcf.gz.stats", "gatk_somatic")
    log:
        logdir + "/gatk/{normal_sample_id}_{experimental_sample_id}/{normal_sample_id}_{experimental_sample_id}_mutect2.log"
    conda:
        "../gatk.yaml"
    container:
        sif("../gatk.yaml", "somaticMutect2")
    params:
        javaOptions = config.get("Params", {}).get("gatk", {}).get("somaticMutect2", {}).get("javaOptions", "-Xmx30g"),
        gatk = config.get("Procedure", {}).get("gatk") or "gatk",
        tmp_dir = config.get("Params", {}).get("gatk", {}).get("somaticMutect2", {}).get("tmp-dir") or tmp_dir_root()
    threads: rule_res("somaticMutect2").get("threads", 10)
    benchmark: logdir + "/gatk/{normal_sample_id}_{experimental_sample_id}/{normal_sample_id}_{experimental_sample_id}_mutect2.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "somaticMutect2", input_size=input_size_named(input, 'vcf'),
            attempt=attempt).get("mem_mb", 32000),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger(logger_name="somaticMutect2", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start somaticMutect2 for normal sample {wildcards.normal_sample_id} and experimental sample {wildcards.experimental_sample_id} at {current_time}")
            script = receipt_script(f"somaticMutect2_{wildcards.normal_sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            sample_outdir = os.path.dirname(output.vcf)
            plain_script = os.path.join(sample_outdir, "somaticMutect2.sh")
            cmd = [
                params.gatk, "Mutect2",
                "--java-options", params.javaOptions,
                "-R", input.fasta,
                "-I", input.normal_bam,
                "-I", input.experimental_bam,
                "-normal", wildcards.normal_sample_id,
                "-O", output.vcf,
                "--native-pair-hmm-threads", str(threads)
            ]
            if input.targets:
                cmd.extend(["-L", str(input.targets[0])])
            if input.germline_resource:
                cmd.extend(["--germline-resource", str(input.germline_resource[0])])
            if input.panel_of_normals:
                cmd.extend(["--pon", str(input.panel_of_normals[0])])
            if params.tmp_dir:
                cmd.extend(["--tmp-dir", params.tmp_dir])
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error during somaticMutect2 execution: {str(e)}")
            raise RuntimeError(f"Error occurred while running somaticMutect2 for normal sample {wildcards.normal_sample_id} and experimental sample {wildcards.experimental_sample_id}: {e}, you can check the log file {log_path} for more details.")



        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"somaticMutect2 for normal sample {wildcards.normal_sample_id} and experimental sample {wildcards.experimental_sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
def get_strain_for_pair(wildcards):
    """Resolve the strain name for a pair's tumor (experimental) sample."""
    strain = pair_strains.get(wildcards.experimental_sample_id)
    if not strain:
        raise ValueError(
            f"gatk_somatic: no strain in pair_strains for sample "
            f"'{wildcards.experimental_sample_id}'; fill the meta strain column "
            "or unset genome.strain_resource to use the all-strain resource."
        )
    return strain


def contig_alias_map(fai_index, auto_map_path, manual_map_path=None):
    """Derive a contig alias map from the reference .fai so any naming style
    (Ensembl 1/MT, GENCODE chr1/chrM, UCSC) resolves to the reference's own
    names. A manual map file next to the source VCF, if present, overrides.
    Returns the map path, or None when nothing needs renaming."""
    if manual_map_path and os.path.exists(manual_map_path):
        return manual_map_path
    if not fai_index or not os.path.exists(str(fai_index)):
        return None
    aliases = {}
    with open(str(fai_index)) as fh:
        for line in fh:
            ref = line.split("\t", 1)[0].strip()
            if not ref:
                continue
            if ref.startswith("chr"):
                core = ref[3:]
                if core:
                    aliases.setdefault(core, ref)
            else:
                aliases.setdefault("chr" + ref, ref)
    for name in ("M", "MT"):
        for ref in ("chrM", "chrMT", "M", "MT"):
            if ref in aliases.values():
                aliases.setdefault(name, ref)
    aliases = {k: v for k, v in aliases.items() if k != v}
    if not aliases:
        return None
    with open(auto_map_path, "w") as fh:
        for k in sorted(aliases):
            fh.write(f"{k}\t{aliases[k]}\n")
    return auto_map_path


rule germline_resource_strain:
    """Build a strain-specific germline resource (variants carried by one strain).

    Filters the full-genotype source VCF (one sample column per strain, e.g.
    MGP REL-2112) down to sites where the given strain carries an ALT allele;
    AF becomes that strain's allele dosage (0.5 het / 1.0 hom). Sites-only
    output, bgzip+tabix, ready as --germline-resource. Contig naming is
    aligned to the reference via a map derived from the reference .fai
    (covers Ensembl/GENCODE/UCSC styles alike); a contig_rename.txt next to
    the source VCF overrides the derived map when present.
    """
    input:
        src = lambda wildcards: _require(strain_resource_src, "genome.strain_resource", "gatk_somatic"),
    output:
        vcf = outdir + "/germline_strain/{strain}.vcf.gz",
    log:
        logdir + "/gatk/germline_strain_{strain}.log",
    threads: rule_res("germline_resource_strain").get("threads", 2)
    benchmark: logdir + "/gatk/germline_strain_{strain}.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "germline_resource_strain", input_size=input_size_named(input, 'vcf'),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../gatk.yaml"
    container:
        sif("../gatk.yaml", "germline_resource_strain")
    params:
        strain = lambda wildcards: wildcards.strain,
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("germline_resource_strain", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start germline resource build for strain {wildcards.strain} at {current_time}")
            script = receipt_script(f"germline_resource_strain_{wildcards.strain}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            sample_outdir = os.path.dirname(str(output.vcf))
            os.makedirs(sample_outdir, exist_ok=True)
            plain_script = os.path.join(sample_outdir, f"germline_resource_strain_{wildcards.strain}.sh")
            strain_expr = shlex.quote('GT[0]="alt"')
            rename_map = contig_alias_map(fai_index,
                                          os.path.join(sample_outdir, "contig_rename.auto.txt"),
                                          os.path.join(os.path.dirname(str(input.src)), "contig_rename.txt"))
            cmd = [
                "bcftools", "view", "-s", params.strain,
                "-i", strain_expr, "-Ou", str(input.src), "|",
                "bcftools", "+fill-tags", "-Ou", "--", "-t", "AF", "|",
                "bcftools", "annotate", "-x", "FORMAT", "-Ou", "|",
            ]
            if rename_map:
                cmd += ["bcftools", "annotate", "--rename-chrs", rename_map, "-Ou", "|"]
                rule_logger.info(f"Contig rename map applied: {rename_map}")
            cmd += [
                "bcftools", "view", "-G", "-Oz", "-o", str(output.vcf),
                "&&", "bcftools", "index", "-t", "-f", str(output.vcf),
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
            rule_logger.error(f"Error occurred during germline resource build for strain {wildcards.strain}: {e}")
            raise RuntimeError(f"Error occurred during germline resource build for strain {wildcards.strain}: {e}, you can check the log file {log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"germline resource build for strain {wildcards.strain} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule filterMutectCalls:
    """Apply GATK FilterMutectCalls to a raw Mutect2 VCF (per pair).

    Turns the unfiltered somatic VCF into the filtered one: germline (via the
    germline resource recorded in the raw header), panel of normals, orientation
    bias and statistical filters land in the FILTER column. When strain-aware
    filtering is configured (genome.strain_resource + pair strain), the
    strain-specific resource is re-attached with --germline-resource so the
    germline prior matches the strain actually being analyzed.
    """
    input:
        raw_vcf = lambda wildcards: f"{outdir}/{wildcards.normal_sample_id}_vs_{wildcards.experimental_sample_id}/{wildcards.normal_sample_id}_vs_{wildcards.experimental_sample_id}.vcf.gz",
        raw_stats = lambda wildcards: f"{outdir}/{wildcards.normal_sample_id}_vs_{wildcards.experimental_sample_id}/{wildcards.normal_sample_id}_vs_{wildcards.experimental_sample_id}.vcf.gz.stats",
        fai = lambda wildcards: fai_index if fai_index else f"{indir}/index/genome.fa.fai",
        dict = lambda wildcards: dict_index if dict_index else f"{indir}/index/genome.dict",
        fasta = lambda wildcards: fasta if (fasta and dict_index) else f"{indir}/index/genome.fa",
    output:
        vcf = outdir + "/{normal_sample_id}_vs_{experimental_sample_id}/{normal_sample_id}_vs_{experimental_sample_id}.filtered.vcf.gz",
    log:
        logdir + "/gatk/{normal_sample_id}_{experimental_sample_id}/{normal_sample_id}_{experimental_sample_id}_filterMutectCalls.log",
    threads: rule_res("filterMutectCalls").get("threads", 2)
    benchmark: logdir + "/gatk/{normal_sample_id}_{experimental_sample_id}/{normal_sample_id}_{experimental_sample_id}_filterMutectCalls.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "filterMutectCalls", input_size=input_size_named(input, 'vcf'),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../gatk.yaml"
    container:
        sif("../gatk.yaml", "filterMutectCalls")
    params:
        gatk = config.get("Procedure", {}).get("gatk") or "gatk",
        javaOptions = config.get("Params", {}).get("gatk", {}).get("filterMutectCalls", {}).get("javaOptions", "-Xmx8g"),
        tmp_dir = config.get("Params", {}).get("gatk", {}).get("filterMutectCalls", {}).get("tmp-dir") or tmp_dir_root(),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("filterMutectCalls", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start FilterMutectCalls for {wildcards.normal_sample_id} vs {wildcards.experimental_sample_id} at {current_time}")
            script = receipt_script(f"filterMutectCalls_{wildcards.experimental_sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            sample_outdir = os.path.dirname(str(output.vcf))
            plain_script = os.path.join(sample_outdir, f"filterMutectCalls_{wildcards.experimental_sample_id}.sh")
            cmd = [
                params.gatk, "FilterMutectCalls",
                "--java-options", params.javaOptions,
                "-R", str(input.fasta),
                "-V", str(input.raw_vcf),
                "-O", str(output.vcf),
            ]
            if params.tmp_dir:
                cmd += ["--tmp-dir", params.tmp_dir]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during filterMutectCalls for {wildcards.experimental_sample_id}: {e}")
            raise RuntimeError(f"Error occurred during filterMutectCalls for {wildcards.experimental_sample_id}: {e}, you can check the log file {log_path} for more details.")


        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"FilterMutectCalls for {wildcards.normal_sample_id} vs {wildcards.experimental_sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
_design_pairs = config.get("design_pairs") or []
rule gatk_somatic_result:
    """Result aggregation rule for subworkflow use rule import."""

    input:
        filtered = [
            f"{outdir}/{p['control']}_vs_{p['experimental']}/{p['control']}_vs_{p['experimental']}.filtered.vcf.gz"
            for p in _design_pairs
        ],
