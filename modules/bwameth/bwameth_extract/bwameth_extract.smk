include: "../../common/common.smk"

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
bam_dir = config.get("bam_dir") or indir
bam_suffix = config.get("bam_suffix") or ""
fasta = config.get("genome", {}).get("fasta")
if not fasta:
    raise ValueError(
        "bwameth_extract module requires 'genome.fasta' in config. "
        "Please provide a valid reference genome FASTA path."
    )
contexts = config.get("Params", {}).get("bwameth_extract", {}).get("contexts") or ["CpG"]


rule bwameth_extract:
    """Per-sample methylation extraction (MethylDackel) into Bismark-style
    6-column coverage files plus a per-context summary table."""
    input:
        bam = bam_dir + "/{sample_id}/{sample_id}" + bam_suffix + ".bam",
        fasta = fasta,
    output:
        cov = outdir + "/{sample_id}/{sample_id}" + bam_suffix + ".bismark.cov.gz",
        extra_cov = [
            outdir + "/{sample_id}/{sample_id}" + bam_suffix + "." + ctx + ".bismark.cov.gz"
            for ctx in contexts if ctx != "CpG"
        ],
        summary = outdir + "/{sample_id}/{sample_id}" + bam_suffix + ".cytosine_context_summary.txt",
    log:
        logdir + "/{sample_id}/bwameth_extract.log"
    threads: rule_res("bwameth_extract").get("threads", 4)
    benchmark: logdir + "/{sample_id}/bwameth_extract.benchmark.tsv"
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "bwameth_extract", input_size=input_size_named(input, "bam"),
            attempt=attempt).get("mem_mb", 16000),
    conda:
        "../bwameth.yaml"
    container:
        sif("../bwameth.yaml", "bwameth_extract")
    params:
        methyldackel = config.get("Procedure", {}).get("methyldackel") or "MethylDackel",
        fasta = fasta,
        ignore = config.get("Params", {}).get("bwameth_extract", {}).get("ignore", 0),
        extra_args = config.get("Params", {}).get("bwameth_extract", {}).get("extra_args"),
    run:
        log_path = str(log)
        open(log_path, "a").close()
        rule_logger = setup_logger("bwameth_extract", log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start bwameth_extract for sample {wildcards.sample_id} at {current_time}")
            sample_outdir = os.path.dirname(str(output.cov))
            os.makedirs(sample_outdir, exist_ok=True)
            script = receipt_script(f"bwameth_extract_{wildcards.sample_id}_{current_time}.sh")
            plain_script = os.path.join(sample_outdir, f"bwameth_extract_{wildcards.sample_id}.sh")
            prefix = os.path.join(sample_outdir, f"{wildcards.sample_id}{bam_suffix}")
            cmd = [params.methyldackel, "extract", "--mergeContext", "-@", str(threads)]
            if "CHG" in contexts:
                cmd.append("--CHG")
            if "CHH" in contexts:
                cmd.append("--CHH")
            if params.ignore:
                four = ",".join([str(params.ignore)] * 4)
                cmd += ["--nOT", four, "--nOB", four, "--nCTOT", four, "--nCTOB", four]
            if params.extra_args:
                cmd += params.extra_args.split()
            cmd += ["-o", prefix, params.fasta, str(input.bam)]
            extra_paths = [str(p) for p in output.extra_cov]
            cov_paths = {}
            for ctx in contexts:
                if ctx == "CpG":
                    cov_paths[ctx] = str(output.cov)
                else:
                    cov_paths[ctx] = [p for p in extra_paths if p.endswith(f".{ctx}.bismark.cov.gz")][0]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(f"export OMP_NUM_THREADS={threads}\n")
                f.write(f"export OPENBLAS_NUM_THREADS={threads}\n")
                f.write(f"export MKL_NUM_THREADS={threads}\n")
                f.write(f"export NUMBA_NUM_THREADS={threads}\n")
                f.write(f"export VECLIB_MAXIMUM_THREADS={threads}\n")
                f.write(" ".join(shlex.quote(str(c)) for c in cmd) + "\n")
                for ctx in contexts:
                    src = f"{prefix}_{ctx}.bedGraph"
                    dst = cov_paths[ctx]
                    f.write("sed '1{/^track/d}' " + shlex.quote(src)
                            + " | gzip -c > " + shlex.quote(dst) + "\n")
                f.write("printf '#source\\tcontext\\ttotal\\tmethylated\\tunmethylated\\tpercent_methylated\\n' > "
                        + shlex.quote(str(output.summary)) + "\n")
                for ctx in contexts:
                    dst = cov_paths[ctx]
                    awk = (r"""{m+=$5; u+=$6} END{total=m+u; """
                           r"""printf "bwameth\t%s\t%d\t%d\t%d\t%.4f\n", c, total, m, u, """
                           r"""(total>0 ? 100*m/total : 0)}""")
                    f.write("zcat " + shlex.quote(dst) + " | awk -v c=" + ctx
                            + " " + shlex.quote(awk) + " >> " + shlex.quote(str(output.summary)) + "\n")
                for ctx in contexts:
                    f.write("rm -f " + shlex.quote(f"{prefix}_{ctx}.bedGraph") + "\n")
            rule_logger.info("Executing: " + " ".join(cmd))
            os.makedirs(os.path.dirname(plain_script), exist_ok=True)
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"Error occurred during bwameth_extract for sample {wildcards.sample_id}: {e}\n")
            raise RuntimeError(f"Error occurred during bwameth_extract for sample {wildcards.sample_id}: {e}, you can check the log file {log_path} for more details.\n")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"bwameth_extract for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")


rule bwameth_extract_result:
    input:
        cov = expand(outdir + "/{s}/{s}" + bam_suffix + ".bismark.cov.gz", s=samples),
        extra_cov = expand(
            outdir + "/{s}/{s}" + bam_suffix + ".{ctx}.bismark.cov.gz",
            s=samples, ctx=[c for c in contexts if c != "CpG"],
        ) if [c for c in contexts if c != "CpG"] else [],
        summary = expand(
            outdir + "/{s}/{s}" + bam_suffix + ".cytosine_context_summary.txt",
            s=samples,
        ),
