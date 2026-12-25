#!/usr/bin/env python
"""Homologous recombination deficiency (HRD) scoring from tumor-normal BAMs.

Three subcommands implement the sequenza-utils -> scarHRD workflow:

* ``gc``: reference GC-content wiggle (``sequenza-utils gc_wiggle``) for one
  genome, shared by every tumor-normal pair.
* ``score``: allele-specific copy-number profile from a matched normal/tumor
  BAM pair (``sequenza-utils bam2seqz | sequenza-utils seqz_binning``) and
  the genomic-scar HRD scores (HRD-LOH, telomeric allelic imbalance, LST,
  HRD-sum) from scarHRD via ``bin/run_scarhrd.r``.
* ``summary``: merge the per-sample HRD tables into one cross-sample TSV.

Usage:
    python3 hrd.py gc --fasta GRCm39.fa --window 50 -o gc/gc50.wig.gz
    python3 hrd.py score --normal-bam E14-1.bam --tumor-bam TLSCS-1.bam \
        --fasta GRCm39.fa --fai GRCm39.fa.fai --gc gc/gc50.wig.gz \
        --reference mouse --sample TLSCS-1 -o stability/hrd/TLSCS-1 \
        --window 50 --min-loh-mb 15 --threads 8
    python3 hrd.py summary --tables stability/hrd/S1/S1_hrd.tsv \
        stability/hrd/S2/S2_hrd.tsv --pairs '{"TLSCS-1": "E14-1"}' \
        -o stability/hrd/hrd_summary.tsv
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
from pathlib import Path
from typing import IO, List, Optional, Sequence

from LogUtil import setup_logger

HRD_COLUMNS = [
    "sample", "hrd_loh", "telomeric_ai", "lst", "hrd_sum",
    "ploidy", "cellularity", "avg_depth_ratio",
]
SUMMARY_COLUMNS = ["sample", "normal"] + HRD_COLUMNS[1:]
CANONICAL_CHROM_RE = re.compile(r"^(?:chr)?(\d{1,2}|[Xx])$")
AUTOSOME_LIMIT = {"mouse": 19, "grch37": 22, "grch38": 22}
REFERENCE_CHOICES = ("grch38", "grch37", "mouse")

logger = setup_logger("HRD", stream=sys.stdout)


class EngineError(RuntimeError):
    """Raised when a stage fails; the message carries the fix hint."""


def run_checked(cmd: Sequence[str], description: str, log_handle: Optional[IO] = None) -> None:
    """Run a command, raising EngineError with the stderr tail on failure.

    Parameters
    ----------
    cmd : Sequence[str]
        Command and arguments.
    description : str
        Human-readable stage name used in log and error messages.
    log_handle : Optional[IO], default=None
        Destination for the subprocess stderr (None keeps it inherited).
    """
    logger.info("%s: %s" % (description, " ".join(str(x) for x in cmd)))
    result = subprocess.run(
        [str(x) for x in cmd],
        stdout=subprocess.DEVNULL,
        stderr=log_handle if log_handle is not None else None,
    )
    if result.returncode != 0:
        tail = ""
        if log_handle is not None:
            log_handle.flush()
            log_handle.seek(0)
            tail = log_handle.read()[-2000:]
        raise EngineError(
            "%s failed with exit code %s. stderr tail:\n%s"
            % (description, result.returncode, tail)
        )


def run_checked_quiet(cmd: Sequence[str], description: str, log_handle: IO) -> None:
    """Run a command whose invocation was already logged, failing with stderr tail."""
    result = subprocess.run(
        [str(x) for x in cmd], stdout=subprocess.DEVNULL, stderr=log_handle
    )
    if result.returncode != 0:
        log_handle.flush()
        log_handle.seek(0)
        tail = log_handle.read()[-2000:]
        raise EngineError(
            "%s failed with exit code %s. stderr tail:\n%s"
            % (description, result.returncode, tail)
        )


def derive_chroms(fai_path: str, reference: str) -> List[str]:
    """Derive the primary chromosome list (autosomes + X) from a FASTA index.

    Canonical contigs only (``chr1`` spec: optionally prefixed, numeric up to
    the reference's autosome count, or X); alternative scaffolds, M/MT and Y
    are excluded, matching the chromosome universe scarHRD's preprocessing
    keeps (it drops X/Y internally, X is kept because sequenza models it).

    Parameters
    ----------
    fai_path : str
        Path to the FASTA ``.fai`` index.
    reference : str
        One of ``grch38``, ``grch37``, ``mouse``.

    Returns
    -------
    List[str]
        Chromosome names in the FASTA in natural order (1..N, X).
    """
    limit = AUTOSOME_LIMIT.get(reference, 22)
    entries = []
    with open(fai_path) as fh:
        for line in fh:
            if not line.strip():
                continue
            name = line.split("\t")[0]
            match = CANONICAL_CHROM_RE.match(name)
            if not match:
                continue
            token = match.group(1).upper()
            if token == "X":
                rank = limit + 1
            else:
                number = int(token)
                if number < 1 or number > limit:
                    continue
                rank = number
            entries.append((rank, name))
    if not entries:
        raise EngineError(
            "No canonical chromosomes (1..%d/X) found in %s; pass --chroms "
            "explicitly or check the reference FASTA/index naming." % (limit, fai_path)
        )
    entries.sort()
    return [name for _, name in entries]


def gzip_file(source: Path, target: Path) -> None:
    """Gzip-compress *source* into *target* in 1 MB chunks."""
    with open(source, "rb") as src, gzip.open(target, "wb") as dst:
        shutil.copyfileobj(src, dst, length=1024 * 1024)
    source.unlink()


def command_gc(args: argparse.Namespace) -> None:
    """Build the GC-content wiggle with sequenza-utils gc_wiggle."""
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(out_path.suffix + ".tmp") if out_path.name.endswith(".gz") \
        else out_path
    cmd = [
        args.sequenza_utils, "gc_wiggle",
        "-f", args.fasta,
        "-w", str(args.window),
        "-o", str(tmp_path),
    ]
    run_checked(cmd, "sequenza-utils gc_wiggle")
    if out_path.name.endswith(".gz"):
        gzip_file(tmp_path, out_path)
    if not out_path.is_file() or out_path.stat().st_size == 0:
        raise EngineError(
            "gc_wiggle produced no output at %s; check --fasta and --window." % out_path
        )
    logger.info("GC wiggle written: %s (%d bytes)" % (out_path, out_path.stat().st_size))


def stream_stdout_to_gzip(stream: IO[bytes], target: Path) -> None:
    """Copy a binary stream into a gzip-compressed target file in 1 MB chunks."""
    with gzip.open(target, "wb") as writer:
        while True:
            chunk = stream.read(1024 * 1024)
            if not chunk:
                break
            writer.write(chunk)


def feed_split_seqz(split_files: Sequence[Path], stream: IO[bytes],
                    errors: List[str]) -> None:
    """Write bam2seqz per-chromosome seqz files into a stream as one seqz.

    bam2seqz --parallel writes one file per chromosome, each repeating the
    seqz header; seqz_binning expects a single seqz stream, so the shared
    header is written once and each split file is removed right after it is
    copied to bound temporary disk usage.
    """
    expected_header = None
    try:
        for path in split_files:
            with open(path, "rb") as fh:
                header = fh.readline()
                if expected_header is None:
                    expected_header = header
                    stream.write(header)
                elif header != expected_header:
                    errors.append(
                        "bam2seqz split file header mismatch in %s" % path
                    )
                    return
                shutil.copyfileobj(fh, stream, length=1024 * 1024)
            path.unlink(missing_ok=True)
    except Exception as exc:  # noqa: BLE001 — reported to the main thread
        errors.append("feeding seqz_binning input failed: %s" % exc)
    finally:
        try:
            stream.close()
        except OSError:
            pass


def parallel_split_files(raw_prefix: Path, raw_suffix: str,
                         chroms: Sequence[str]) -> List[Path]:
    """Resolve the per-chromosome seqz files written by bam2seqz --parallel."""
    files = []
    for chrom in chroms:
        token = str(chrom).replace(":", "_").replace("-", "_")
        path = raw_prefix.parent / ("%s_%s%s" % (raw_prefix.name, token, raw_suffix))
        if not path.is_file():
            raise EngineError(
                "bam2seqz --parallel output missing for chromosome %s: %s"
                % (chrom, path)
            )
        files.append(path)
    return files


def run_bam_to_seqz(
    normal_bam: str,
    tumor_bam: str,
    fasta: str,
    gc_wig: str,
    chroms: Sequence[str],
    window: int,
    threads: int,
    sequenza_utils: str,
    seqz_out: Path,
    stage_log: Path,
    workdir: Path,
) -> None:
    """Run bam2seqz -> seqz_binning and gzip-stream the binned seqz output.

    bam2seqz --parallel requires >=2 chromosomes and a real output prefix and
    writes one seqz file per chromosome; that path concatenates the split
    files on the fly into seqz_binning stdin. The serial path pipes bam2seqz
    stdout straight into seqz_binning.
    """
    use_parallel = threads > 1 and len(chroms) >= 2
    bam2seqz = [
        sequenza_utils, "bam2seqz",
        "-gc", gc_wig,
        "-F", fasta,
        "-n", normal_bam,
        "-t", tumor_bam,
        "-C", *[str(c) for c in chroms],
    ]
    raw_seqz = workdir / "bam2seqz_raw.seqz"
    if use_parallel:
        bam2seqz += ["--parallel", str(threads), "-o", str(raw_seqz)]
    logger.info("sequenza-utils bam2seqz: %s" % " ".join(bam2seqz))
    seqz_out.parent.mkdir(parents=True, exist_ok=True)
    with open(stage_log, "w") as stage_log_handle:
        if use_parallel:
            run_checked_quiet(bam2seqz, "sequenza-utils bam2seqz", stage_log_handle)
            split_files = parallel_split_files(
                raw_seqz.with_suffix(""), raw_seqz.suffix, chroms
            )
            binning = [sequenza_utils, "seqz_binning", "-s", "-", "-w", str(window)]
            logger.info("sequenza-utils seqz_binning: %s" % " ".join(binning))
            p = subprocess.Popen(
                binning, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                stderr=stage_log_handle,
            )
            assert p.stdin is not None and p.stdout is not None
            errors: List[str] = []
            feeder = threading.Thread(
                target=feed_split_seqz, args=(split_files, p.stdin, errors)
            )
            feeder.start()
            stream_stdout_to_gzip(p.stdout, seqz_out)
            p.stdout.close()
            bin_rc = p.wait()
            feeder.join()
            bam_rc = 0
            if errors:
                raise EngineError("; ".join(errors))
        else:
            binning = [sequenza_utils, "seqz_binning", "-s", "-", "-w", str(window)]
            logger.info("sequenza-utils seqz_binning: %s" % " ".join(binning))
            p1 = subprocess.Popen(
                bam2seqz, stdout=subprocess.PIPE, stderr=stage_log_handle
            )
            p2 = subprocess.Popen(
                binning, stdin=p1.stdout, stdout=subprocess.PIPE, stderr=stage_log_handle
            )
            assert p1.stdout is not None and p2.stdout is not None
            p1.stdout.close()
            stream_stdout_to_gzip(p2.stdout, seqz_out)
            p2.stdout.close()
            bin_rc = p2.wait()
            bam_rc = p1.wait()
    if bin_rc != 0 or bam_rc != 0:
        stage_log_handle = open(stage_log)
        tail = stage_log_handle.read()[-2000:]
        stage_log_handle.close()
        raise EngineError(
            "bam2seqz -> seqz_binning failed (bam2seqz=%s, seqz_binning=%s). "
            "stderr tail:\n%s" % (bam_rc, bin_rc, tail)
        )
    if not seqz_out.is_file() or seqz_out.stat().st_size == 0:
        raise EngineError("seqz_binning produced no output at %s." % seqz_out)


def run_scarhrd_helper(
    seqz_path: Path,
    reference: str,
    sample: str,
    hrd_out: Path,
    min_loh_mb: float,
    chr_in_names: bool,
    tmpdir: Path,
    rscript: str,
) -> None:
    """Call bin/run_scarhrd.r for one seqz file and validate its TSV."""
    helper = Path(__file__).resolve().parent / "run_scarhrd.r"
    cmd = [
        rscript, str(helper),
        "--seqz", str(seqz_path),
        "--reference", reference,
        "--sample", sample,
        "--out", str(hrd_out),
        "--min-loh-mb", str(min_loh_mb),
        "--chr-in-names", "true" if chr_in_names else "false",
        "--tmpdir", str(tmpdir),
    ]
    run_checked(cmd, "scarHRD scar_score")
    if not hrd_out.is_file():
        raise EngineError("scarHRD helper did not write %s." % hrd_out)
    with open(hrd_out) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    if header != HRD_COLUMNS:
        raise EngineError(
            "scarHRD helper header mismatch in %s: %s (expected %s)."
            % (hrd_out, header, HRD_COLUMNS)
        )


def bam_has_index(bam: str) -> bool:
    """Return whether a BAM index exists (`.bam.bai` or `<stem>.bai`)."""
    stem = bam[:-4] if bam.endswith(".bam") else bam
    for candidate in (bam + ".bai", bam + ".csi", stem + ".bai", stem + ".csi"):
        if os.path.isfile(candidate):
            return True
    return False


def command_score(args: argparse.Namespace) -> None:
    """Run seqz generation + scarHRD scoring for one tumor-normal pair."""
    for key in ("normal_bam", "tumor_bam", "fasta", "fai", "gc"):
        path = getattr(args, key)
        if not os.path.isfile(path):
            raise EngineError("Input %s not found: %s" % (key.replace("_", " "), path))
    for label, bam in (("normal", args.normal_bam), ("tumor", args.tumor_bam)):
        if not bam_has_index(bam):
            raise EngineError(
                "Missing BAM index for %s BAM: %s (run samtools index; expected "
                "<bam>.bai or <bam stem>.bai next to the BAM)." % (label, bam)
            )
    chroms = list(args.chroms) if args.chroms else derive_chroms(args.fai, args.reference)
    chr_in_names = all(str(c).startswith("chr") for c in chroms)
    logger.info(
        "Sample %s: %d chromosomes (%s .. %s), chr.in.names=%s"
        % (args.sample, len(chroms), chroms[0], chroms[-1], chr_in_names)
    )
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for stale in outdir.glob("hrd_*"):
        if stale.is_dir():
            shutil.rmtree(stale, ignore_errors=True)
    seqz_path = outdir / ("%s.seqz.gz" % args.sample)
    hrd_path = outdir / ("%s_hrd.tsv" % args.sample)
    tmpdir = Path(tempfile.mkdtemp(prefix="hrd_", dir=str(outdir)))
    try:
        run_bam_to_seqz(
            normal_bam=args.normal_bam,
            tumor_bam=args.tumor_bam,
            fasta=args.fasta,
            gc_wig=args.gc,
            chroms=chroms,
            window=args.window,
            threads=args.threads,
            sequenza_utils=args.sequenza_utils,
            seqz_out=seqz_path,
            stage_log=tmpdir / "bam2seqz.log",
            workdir=tmpdir,
        )
        run_scarhrd_helper(
            seqz_path=seqz_path,
            reference=args.reference,
            sample=args.sample,
            hrd_out=hrd_path,
            min_loh_mb=args.min_loh_mb,
            chr_in_names=chr_in_names,
            tmpdir=tmpdir / "scarhrd",
            rscript=args.rscript,
        )
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    logger.info("HRD table written: %s" % hrd_path)


def command_summary(args: argparse.Namespace) -> None:
    """Merge per-sample HRD tables into the cross-sample summary TSV."""
    pairs = json.loads(args.pairs) if args.pairs else {}
    rows = []
    for table in args.tables:
        with open(table) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                sample = row.get("sample", "")
                row["normal"] = pairs.get(sample, "")
                rows.append(row)
    rows.sort(key=lambda r: r.get("sample", ""))
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=SUMMARY_COLUMNS, delimiter="\t",
            extrasaction="ignore", lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    logger.info("HRD summary written: %s (%d samples)" % (out_path, len(rows)))


def build_parser() -> argparse.ArgumentParser:
    """Build the CLI parser with the three subcommands."""
    parser = argparse.ArgumentParser(
        description="HRD genomic-scar scoring (sequenza-utils + scarHRD)."
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    gc_parser = subparsers.add_parser("gc", help="Build the reference GC wiggle.")
    gc_parser.add_argument("-f", "--fasta", required=True, help="Reference FASTA.")
    gc_parser.add_argument("-w", "--window", type=int, default=50, help="Window size in bp (50).")
    gc_parser.add_argument("-o", "--out", required=True, help="Output wiggle path (.wig or .wig.gz).")
    gc_parser.add_argument("-u", "--sequenza-utils", default="sequenza-utils",
                           help="sequenza-utils executable (from the hrd SIF).")
    gc_parser.add_argument("-l", "--log", default=None, help="Optional log file path.")
    gc_parser.set_defaults(func=command_gc)

    score_parser = subparsers.add_parser("score", help="Score one tumor-normal pair.")
    score_parser.add_argument("-n", "--normal-bam", required=True, help="Normal BAM.")
    score_parser.add_argument("-t", "--tumor-bam", required=True, help="Tumor BAM.")
    score_parser.add_argument("-f", "--fasta", required=True, help="Reference FASTA.")
    score_parser.add_argument("-x", "--fai", required=True, help="Reference FASTA .fai index.")
    score_parser.add_argument("-g", "--gc", required=True, help="GC wiggle from the gc subcommand.")
    score_parser.add_argument("-R", "--reference", required=True, choices=REFERENCE_CHOICES,
                              help="scarHRD reference build name.")
    score_parser.add_argument("-s", "--sample", required=True, help="Tumor sample id (output stem).")
    score_parser.add_argument("-o", "--outdir", required=True, help="Per-sample output directory.")
    score_parser.add_argument("-w", "--window", type=int, default=50, help="seqz binning window (50).")
    score_parser.add_argument("-m", "--min-loh-mb", type=float, default=15.0,
                              help="Minimum LOH segment length in Mb for HRD-LOH (15).")
    score_parser.add_argument("-C", "--chroms", nargs="*", default=None,
                              help="Chromosome names (default: derived from --fai).")
    score_parser.add_argument("-T", "--threads", type=int, default=4,
                              help="Threads for sequenza-utils bam2seqz (4).")
    score_parser.add_argument("-u", "--sequenza-utils", default="sequenza-utils",
                              help="sequenza-utils executable (from the hrd SIF).")
    score_parser.add_argument("-r", "--rscript", default="Rscript",
                              help="Rscript executable (from the hrd SIF).")
    score_parser.add_argument("-l", "--log", default=None, help="Optional log file path.")
    score_parser.set_defaults(func=command_score)

    summary_parser = subparsers.add_parser("summary", help="Merge per-sample HRD tables.")
    summary_parser.add_argument("-i", "--tables", nargs="+", required=True,
                                help="Per-sample HRD TSV files.")
    summary_parser.add_argument("-p", "--pairs", default="{}",
                                help="JSON object tumor -> normal sample id.")
    summary_parser.add_argument("-o", "--out", required=True, help="Output summary TSV.")
    summary_parser.add_argument("-l", "--log", default=None, help="Optional log file path.")
    summary_parser.set_defaults(func=command_summary)
    return parser


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Parse arguments, configure logging, and run the selected subcommand."""
    parser = build_parser()
    args = parser.parse_args(argv)
    global logger
    logger = setup_logger("HRD", log_file=args.log, stream=sys.stdout)
    try:
        args.func(args)
    except EngineError as exc:
        logger.error(str(exc))
        sys.exit(1)


if __name__ == "__main__":
    main()
