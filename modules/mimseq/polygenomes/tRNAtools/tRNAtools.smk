include: "../../../common/common.smk"

ROOT_DIR = config.get("ROOT_DIR") or "."

indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"

_bin_dir = os.path.join(ROOT_DIR, "modules", "mimseq", "bin")
if _bin_dir not in sys.path:
    sys.path.insert(0, _bin_dir)
from serialize import load_tRNA_state

def get_tRNAtools_input(wildcards):
    """Return input files for tRNAtools based on species configuration."""
    species = config.get("Params", {}).get("mimseq", {}).get("mimseq_tRNAtools", {}).get("species", "")
    if species:
        return {}
    else:
        return {
            "trnas": config["genome"][wildcards.genome].get("trnas", ""),
            "trnaout": config["genome"][wildcards.genome].get("trnaout", ""),
        }

rule mimseq_tRNAtools:
    """Parse tRNA sequences, generate SNP index and GSNAP indices."""
    input:
        unpack(get_tRNAtools_input)
    output:
        state_dir = directory(outdir + "/{genome}/state"),
    log:
        logdir + "/{genome}/mimseq_tRNAtools.log"
    params:
        script = os.path.join(ROOT_DIR, "modules", "mimseq", "bin", "tRNAtools", "run.py"),
        mimseq = config.get("Procedure", {}).get("mimseq") or "mimseq",
        species = config.get("Params", {}).get("mimseq", {}).get("mimseq_tRNAtools", {}).get("species", ""),
        name = config.get("Params", {}).get("mimseq", {}).get("mimseq_tRNAtools", {}).get("name", "tRNAseq"),
        cluster_id = config.get("Params", {}).get("mimseq", {}).get("mimseq_tRNAtools", {}).get("cluster_id", 0.97),
        double_cca = config.get("Params", {}).get("mimseq", {}).get("mimseq_tRNAtools", {}).get("double_cca", False),
        posttrans = config.get("Params", {}).get("mimseq", {}).get("mimseq_tRNAtools", {}).get("posttrans_mod_off", False),
        pretrnas = config.get("Params", {}).get("mimseq", {}).get("mimseq_tRNAtools", {}).get("pretRNAs", False),
        local_mod = config.get("Params", {}).get("mimseq", {}).get("mimseq_tRNAtools", {}).get("local_modomics", False),
        mito_trnas = lambda wildcards: config["genome"][wildcards.genome].get("mito_trnas", ""),
        plastid_trnas = lambda wildcards: config["genome"][wildcards.genome].get("plastid_trnas", ""),
        modifications = os.path.join(ROOT_DIR, "modules", "mimseq", "mimseq", "modifications"),
        data_dir = config.get("Params", {}).get("mimseq", {}).get("mimseq_tRNAtools", {}).get("data_dir", "") or os.path.join(
            ROOT_DIR, "modules", "mimseq", "mimseq", "data"),
    threads: rule_res("mimseq_tRNAtools").get("threads", 4)
    benchmark: logdir + "/{genome}/mimseq_tRNAtools.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "mimseq_tRNAtools", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "../../mimseq.yaml"
    container:
        sif("../../mimseq.yaml", "mimseq_tRNAtools")
    run:
        log_path = str(log)
        rule_logger = setup_logger("mimseq_tRNAtools", log_file=log_path)
        open(log_path, "a").close()
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            script_path = receipt_script(f"mimseq_tRNAtools_{wildcards.genome}_{current_time}.sh")
            plain_script = os.path.join(outdir, wildcards.genome, f"mimseq_tRNAtools.sh")

            cmd = [
                "python", params.script,
                "--modifications", params.modifications,
                "--name", params.name,
                "--out", outdir + f"/{wildcards.genome}/",
                "--species", params.species,
                "--data-dir", params.data_dir,
                "--threads", str(threads),
                "--cluster-id", str(params.cluster_id),
            ]
            if hasattr(input, "trnas") and input.trnas:
                cmd += ["--trnas", input.trnas]
            if hasattr(input, "trnaout") and input.trnaout:
                cmd += ["--trnaout", input.trnaout]
            if params.mito_trnas:
                cmd += ["--mito-trnas", params.mito_trnas]
            if params.plastid_trnas:
                cmd += ["--plastid-trnas", params.plastid_trnas]
            if params.double_cca:
                cmd += ["--double-cca"]
            if params.posttrans:
                cmd += ["--posttrans"]
            if params.pretrnas:
                cmd += ["--pretrnas"]
            if params.local_mod:
                cmd += ["--local-mod"]
            if config.get("Params", {}).get("mimseq", {}).get("mimseq_tRNAtools", {}).get("snp_tolerance", True):
                cmd += ["--snp-tolerance"]
            if config.get("Params", {}).get("mimseq", {}).get("mimseq_tRNAtools", {}).get("cluster", True):
                cmd += ["--cluster"]

            with open(script_path, "w") as f:
                f.write("#!/usr/bin/env bash\nset -euo pipefail\n")
                f.write(" ".join(cmd) + "\n")
            shutil.copyfile(script_path, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            raise

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"mimseq_tRNAtools finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule mimseq_tRNAtools_result:
    """Result rule for tRNAtools module."""
    input:
        state_dir = outdir + "/{genome}/state",