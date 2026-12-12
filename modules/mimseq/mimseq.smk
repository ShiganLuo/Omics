include: "../common/common.smk"


ROOT_DIR = config.get("ROOT_DIR") or "."
indir = config.get("indir") or "input"
outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "log"
samples = config.get("samples", [])
meta = config.get("meta", "")

_bin_dir = os.path.join(ROOT_DIR, "modules", "mimseq", "bin")
if _bin_dir not in sys.path:
    sys.path.insert(0, _bin_dir)
from utils import extract_condition

rule mimseq_prepare_sample_data:
    """Prepare sample_data.tsv for mimseq."""
    input:
        meta = meta,
    output:
        sample_data = maybe_temp(outdir + "/sample_data.tsv", "mimseq"),
    log:
        logdir + "/mimseq_prepare_sample_data.log"
    benchmark: logdir + "/mimseq_prepare_sample_data.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "mimseq_prepare_sample_data", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),
    conda:
        "mimseq.yaml"
    container:
        sif("mimseq.yaml", "mimseq_prepare_sample_data")
    run:
        log_path = str(log)
        rule_logger = setup_logger("mimseq_prepare_sample_data", log_file=log_path)
        open(log_path, "a").close()
        start_ts = time.time()
        try:
            sample_condition_dict = extract_condition(input.meta)
            os.makedirs(outdir, exist_ok=True)

            with open(output.sample_data, "w") as f:
                for sample_id in samples:
                    if sample_id not in sample_condition_dict:
                        raise ValueError(f"Sample {sample_id} not found in metadata file {input.meta}.")
                    design = sample_condition_dict[sample_id]
                    f.write(f"{os.path.join(indir, sample_id, f'{sample_id}.single.fq.gz')}\t{design}\n")

        except Exception as e:
            raise

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"mimseq_prepare_sample_data finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
include: "tRNAtools/tRNAtools.smk"
include: "align/align.smk"
include: "clusters/clusters.smk"
include: "mods/mods.smk"
include: "coverage/coverage.smk"
include: "deseq/deseq.smk"

rule mimseq_all:
    """Run all mimseq modules in sequence."""
    input:
        deseq_done = outdir + "/deseq.done",

    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "mimseq_all", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 8000),

rule mimseq_result:
    """Aggregate mimseq outputs as dependency endpoint."""
    input:
        outdir = outdir + "/deseq.done",
    output:
        touch(outdir + "/mimseq.done"),
