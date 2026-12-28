#!/usr/bin/env python3
"""Run fiberhmm-extract and bgzip the four BED12 tracks.

Commands are assembled as Python argument lists (subprocess.run) so the
rule receipt carries a single `python` invocation; tracks are bgzipped via
bgzip (empty tracks become valid empty bgzf files), and the intermediate
uncompressed BEDs are removed after compression.
"""
import argparse
import os
import subprocess
import tempfile

TRACK_TYPES = ("nucleosome", "msp", "tf", "m6a")
TRACK_FLAGS = {
    "nucleosome": "--nucleosome",
    "msp": "--msp",
    "tf": "--tf",
    "m6a": "--m6a",
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-bam", required=True)
    ap.add_argument("--tracks-dir", required=True)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--min-tq", type=int, default=50)
    ap.add_argument("--min-mapq", type=int, default=0)
    ap.add_argument("--prob-threshold", type=int, default=None)
    ap.add_argument("--block-scores", action="store_true")
    a = ap.parse_args()

    cache_root = tempfile.mkdtemp(prefix="fiberhmm_extract_")
    env = dict(os.environ)
    env["FIBERHMM_NO_UPDATE_CHECK"] = "1"
    env["NUMBA_CACHE_DIR"] = os.path.join(cache_root, "numba")
    env["MPLCONFIGDIR"] = os.path.join(cache_root, "mpl")
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMBA_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        env[key] = str(a.threads)
    os.makedirs(env["NUMBA_CACHE_DIR"], exist_ok=True)
    os.makedirs(env["MPLCONFIGDIR"], exist_ok=True)
    os.makedirs(a.tracks_dir, exist_ok=True)

    cmd = [
        "fiberhmm-extract",
        "-i", a.input_bam,
        "-o", a.tracks_dir,
        "-c", str(a.threads),
        "--bed-only",
        "--min-tq", str(a.min_tq),
        "--min-mapq", str(a.min_mapq),
    ]
    for track in TRACK_TYPES:
        cmd.append(TRACK_FLAGS[track])
    if a.prob_threshold is not None:
        cmd += ["--prob-threshold", str(a.prob_threshold)]
    if a.block_scores:
        cmd += ["--block-scores"]
    print("Executing: " + " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, env=env)

    # fiberhmm-extract names tracks <input-bam-stem>_<track>.bed
    stem = os.path.splitext(os.path.basename(a.input_bam))[0]
    for track in TRACK_TYPES:
        bed = os.path.join(a.tracks_dir, f"{stem}_{track}.bed")
        gz = bed + ".gz"
        has_bed = os.path.exists(bed) and os.path.getsize(bed) > 0
        if has_bed:
            bgzip_cmd = ["bgzip", "-@", str(a.threads), "-f", "-c", bed]
        else:
            bgzip_cmd = ["bgzip", "-f", "-c", "/dev/null"]
        with open(gz, "wb") as out:
            subprocess.run(bgzip_cmd, stdout=out, check=True, env=env)
        if has_bed:
            os.remove(bed)


if __name__ == "__main__":
    main()
