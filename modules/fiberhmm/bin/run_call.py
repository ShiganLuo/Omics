#!/usr/bin/env python3
"""Run fiberhmm-call with per-run numba/matplotlib cache dirs + thread env.

All command arguments are assembled as a Python list and passed to
subprocess.run; the rule receipt therefore contains a single `python`
command (plus the standard thread exports).
"""
import argparse
import os
import subprocess
import tempfile


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-bam", required=True)
    ap.add_argument("--output-bam", required=True)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--enzyme", default="hia5")
    ap.add_argument("--seq", default="pacbio")
    ap.add_argument("--min-read-length", type=int, default=1000)
    ap.add_argument("--min-mapq", type=int, default=0)
    ap.add_argument("--region-parallel", action="store_true")
    ap.add_argument("--region-size", type=int, default=10000000)
    ap.add_argument("--skip-scaffolds", action="store_true")
    ap.add_argument("--prob-threshold", type=int, default=None)
    ap.add_argument("--legacy-tags", action="store_true")
    a = ap.parse_args()

    cache_root = tempfile.mkdtemp(prefix="fiberhmm_call_")
    env = dict(os.environ)
    env["FIBERHMM_NO_UPDATE_CHECK"] = "1"
    env["NUMBA_CACHE_DIR"] = os.path.join(cache_root, "numba")
    env["MPLCONFIGDIR"] = os.path.join(cache_root, "mpl")
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMBA_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[key] = str(a.threads)
    os.makedirs(env["NUMBA_CACHE_DIR"], exist_ok=True)
    os.makedirs(env["MPLCONFIGDIR"], exist_ok=True)

    cmd = [
        "fiberhmm-call",
        "-i", a.input_bam,
        "-o", a.output_bam,
        "--enzyme", a.enzyme,
        "--seq", a.seq,
        "-c", str(a.threads),
        "--min-read-length", str(a.min_read_length),
        "--min-mapq", str(a.min_mapq),
    ]
    if a.region_parallel:
        cmd += ["--region-parallel", "--region-size", str(a.region_size)]
    if a.skip_scaffolds:
        cmd += ["--skip-scaffolds"]
    if a.prob_threshold is not None:
        cmd += ["--prob-threshold", str(a.prob_threshold)]
    if a.legacy_tags:
        cmd += ["--legacy-tags"]
    print("Executing: " + " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, env=env)


if __name__ == "__main__":
    main()
