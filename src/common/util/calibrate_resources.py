#!/usr/bin/env python
"""Benchmark calibration loop (see docs/resource-balancing-proposal.md §6):
benchmark tsv -> resource_history.tsv -> resources_suggest.tsv -> (--apply) config.

Usage (from a workflow output directory or its parent):
    python src/common/util/calibrate_resources.py --root OUTDIR [--root OUTDIR2 ...] \
        [--history PATH] [--config config/X.json] [--apply]
    Multiple projects may pass --root repeatedly; observations merge into one
    history. The history table location is given by the caller via --history
    (no default shared path; required when more than one --root is passed).

Behaviour (see docs/resource-balancing-proposal.md §6):
  §6.1 Collection: scan all benchmark outputs under --root, i.e.
     `**/benchmarks/*.tsv` or the actual Omics layout
     `**/*.benchmark.tsv` / `**/*.benchmark.txt` (snakemake `benchmark:`
     output; columns s / h:m:s / max_rss / max_vms, max_rss in MB). One row
     per job attempt is appended to --history (append-only; defaults to
     <root>/resource_history.tsv, pass the same shared path explicitly to
     accumulate across runs). Duplicate rows are deduplicated by content key,
     so re-running calibration does not append twice.
     Rule names: the benchmark file name is the rule name; module file names
     that differ from the config resource key are mapped through
     RULE_ALIASES/SUFFIX_ALIASES. PE/SE rules sharing one benchmark file name
     (bowtie2_align/trimming) are attributed row by row via the raw.json
     sample layout; unattributable rows are dropped and counted (never
     guessed).
     Size (§6.2, needed for the fit, same metric as runtime rule_res
     input_size): prefer the job's real input files in `.snakemake/metadata`
     (benchmark path linked to the metadata log path by same stem with
     swapped suffix, fallback to (log stem, sample) match), summed per
     bam / fastq; otherwise fall back to the `common/1_raw_data/<sample>/`
     input-link sizes; if still unavailable leave empty - such rows take no
     part in the scale fit (never guessed). sample_count records the run's
     sample count. Two columns input_size_mb / size_metric are added to the
     history table (older tables are migrated automatically; old rows stay
     empty).
  §6.3 Suggestion: for static rules, history max_rss p90 x safety factor
     (default 1.3). For rules with a scale, the calibration target is the
     whole curve mem = A + B*size: robust affine fit a + b*size (OOM censored
     points only raise, never lower it), safety factor applied to the fitted
     curve, then recomputed at an equal-valued reference point:
     ref_input_size = median observed size, base_mem_mb = A + B*ref,
     fixed_frac = A / base.
     Thresholds for touching fixed_frac/ref: n >= MIN_POINTS, >= 2 distinct
     sizes, span >= --fit-min-span (default 3x; slope is unidentifiable in a
     narrow band). Below threshold, normalize the old scale shape and
     calibrate base only.
  Output --out (default <root>/resources_suggest.tsv): rule, n,
     observed_p90_mb, suggest_mb, prev_declared_mb, delta_pct, note, the
     scale fit block (fit_size_metric, fit_n, size_min/max_mb, fit_a_mb,
     fit_b_mb_per_mb, suggest_ref_input_size_mb, suggest_fixed_frac,
     prev_ref_input_size_mb, prev_fixed_frac, curve_delta_max_pct), plus io
     columns io_n, observed_io_p90_mb_s, suggest_io_bandwidth_mb_s,
     io_delta_pct (design §10.1: io weight = p90((io_in+io_out)/s), +-30%
     damping, suggestions only for manual merge) and the io size-normalized
     fit columns io_fit_a_mb_s / io_fit_b_mb_s_per_mb (§8.3 data for rules
     whose input spans orders of magnitude, suggestions only).
  --io-probe (off by default): measure sustainable_disk_bandwidth_mb_s
     (design §10.2), preferring fio/hdparm when installed and falling back
     to a built-in 256 MB benchmark; result written to <probe-dir>/io_probe.json.
  --apply: write suggested values back to resources.<rule>.mem_mb in
     --config, and when the fit qualifies also scale.ref_input_size /
     scale.fixed_frac (default is suggestions only, no write).
     Guardrails: changing an existing mem declaration needs n >= MIN_POINTS
     and +-30% per step; a rule missing from config resources is created at
     n >= 1 (anchored on the first real dataset, family aggregate names
     excluded, first write un-damped); scale updates/creations need a
     qualifying fit and the new curve within +-30% of the old one at every
     observed size (including ref), bisecting back toward the old curve when
     not; at OOM censored points the new curve must stay >= censored rss x
     safety factor; a new scale gets provisional min/max of 0.5x/4x base
     (flagged in the table for manual review); values are rounded and
     unchanged values are not rewritten. Every write-back is a reversible
     config change whose evidence is auditable in the tsv.
"""
import argparse
import csv
import datetime
import glob
import json
import logging
import os
import re
import shutil
import subprocess
import sys
import time

logger = logging.getLogger(__name__)

DEFAULT_SAFETY = 1.3
DAMPING = 0.30
MIN_POINTS = 3
SCALE_FIT_MIN_SPAN = 3.0
SCALE_NEW_MIN_MEM_FRAC = 0.5
SCALE_NEW_MAX_MEM_FRAC = 4.0
RAW_INDEX_SUFFIXES = (".pbi", ".idx", ".tbi", ".fai", ".gzi", ".crai",
                      ".csi", ".bai", ".dict")

RULE_ALIASES = {
    "hisat2_build": "hisat2_index",
    "RNAseq_report": "generate_report",
    "gsva": "function_gsva",
    "cutadapt_paired": "trimming_Paired",
    "cutadapt_single": "trimming_Single",
    "bwa_mem2-alignment": "bwaMem2_alignment",
    "flagstat": "bam_flagstat",
    "haplotypeCaller": "HaplotypeCaller",
    "haplotypeCaller-filtered": "filterHaplotypeCallerVcf",
    "DR_report": "generate_report",
    "telogator2": "telogator2_run",
    "fire_auto": "fiber_cluster",
    "msp_auto": "fiber_cluster",
}
SUFFIX_ALIASES = {
    ".go_kegg": "function_go_kegg",
    ".gsea": "function_gsea",
    ".manhattan": "DESeq2_TElocal_manhattan",
    ".locus_box": "DESeq2_TElocal_locus_boxplot",
    ".subfamily_bar": "DESeq2_TElocal_subfamily_bar",
    ".TEcount": "DESeq2_TEcount",
    ".TElocal": "DESeq2_TElocal",
}
LAYOUT_ALIASES = {
    "trimming": ("trimming_Paired", "trimming_Single"),
    "bowtie2_align": ("bowtie2_align_paired", "bowtie2_align_single"),
}

HIST_HEADER = ["run_id", "ts", "rule", "attempt", "seconds", "max_rss_mb",
               "io_mb_s", "censored", "source", "input_size_mb", "size_metric",
               "size_src"]


def parse_hms(v):
    """Convert a snakemake benchmark 'h:m:s' value to seconds.

    Args:
        v: h:m:s string, or any colon-separated numeric string.

    Returns:
        Seconds as float, or None when the value cannot be parsed.
    """
    try:
        parts = [float(x) for x in str(v).split(":")]
    except ValueError:
        return None
    s = 0.0
    for p in parts:
        s = s * 60 + p
    return s


def load_raw_json(root):
    """Parse raw.json, trying <root>/raw.json and <root>/common/raw.json.

    Args:
        root: workflow output root directory.

    Returns:
        Parsed JSON dict, or {} when no readable file is found.
    """
    for cand in ("raw.json", os.path.join("common", "raw.json")):
        p = os.path.join(root, cand)
        if not os.path.exists(p):
            continue
        try:
            with open(p) as fh:
                return json.load(fh)
        except (OSError, ValueError):
            return {}
    return {}


def load_sample_layout(root):
    """Read per-sample sequencing layout from raw.json.

    Args:
        root: workflow output root directory.

    Returns:
        {sample_id: "paired" | "single"}; {} when raw.json is unreadable
        (unattributable rows are dropped).
    """
    wf = (load_raw_json(root).get("Params") or {}).get("workflow") or {}
    layout = {}
    for sids in (wf.get("genome_paired_samples") or {}).values():
        for sid in sids or []:
            layout[str(sid)] = "paired"
    for sids in (wf.get("genome_single_samples") or {}).values():
        for sid in sids or []:
            layout[str(sid)] = "single"
    return layout


def load_sample_meta(root):
    """Collect sample ids and raw input sizes for a run.

    Sample ids come from sample_params.samples / workflow.samples /
    genome_*_samples. Raw input sizes come from the input links under
    common/1_raw_data/<sample>/ (fallback: exact file name/path match in
    raw.json raw_files); samples without usable sizes are omitted, never
    guessed.

    Args:
        root: workflow output root directory.

    Returns:
        Tuple (sample_ids, n_samples, raw_sizes) where raw_sizes maps
        sample -> {"bam_mb", "fastq_mb"} (MB, None when zero).
    """
    raw = load_raw_json(root)
    sp = raw.get("sample_params") or {}
    wf = (raw.get("Params") or {}).get("workflow") or {}
    ids = []
    for sids in (sp.get("samples"), wf.get("samples")):
        for sid in sids or []:
            if str(sid) not in ids:
                ids.append(str(sid))
    for key in ("genome_paired_samples", "genome_single_samples"):
        for sids in (wf.get(key) or {}).values():
            for sid in sids or []:
                if str(sid) not in ids:
                    ids.append(str(sid))
    raw_sizes = {}
    raw_dir = os.path.join(root, "common", "1_raw_data")
    if os.path.isdir(raw_dir):
        for sid in ids:
            sd = os.path.join(raw_dir, sid)
            if not os.path.isdir(sd):
                continue
            sums = _sum_files(os.path.join(sd, f) for f in os.listdir(sd)
                             if not f.lower().endswith(RAW_INDEX_SUFFIXES))
            if sums:
                raw_sizes[sid] = sums
    if len(raw_sizes) < len(ids):
        files = [f for f in (sp.get("raw_files") or wf.get("raw_files") or []) if f]
        for sid in ids:
            if sid in raw_sizes:
                continue
            mine = [f for f in files
                    if sid in os.path.basename(f) or sid in f.split(os.sep)]
            sums = _sum_files(mine)
            if sums:
                raw_sizes[sid] = sums
    return ids, len(ids), raw_sizes


def _classify_input(path):
    """Classify an input file as "bam", "fastq" or "other" by file name.

    Args:
        path: input file path.

    Returns:
        One of "bam", "fastq", "other".
    """
    name = os.path.basename(path).lower()
    if name.endswith(".bam"):
        return "bam"
    for ext in (".fastq", ".fq"):
        for comp in ("", ".gz", ".bz2"):
            if name.endswith(ext + comp):
                return "fastq"
    return "other"


def _sum_files(paths):
    """Sum BAM and FASTQ input sizes in MB over the given paths.

    Args:
        paths: iterable of file paths (missing files are skipped).

    Returns:
        {"bam_mb", "fastq_mb"} in MB with a zero total recorded as None, or
        None when none of the files could be stat'ed.
    """
    bam = fastq = 0.0
    seen = 0
    for p in paths:
        try:
            sz = os.path.getsize(p)
        except OSError:
            continue
        seen += 1
        cls = _classify_input(p)
        if cls == "bam":
            bam += sz / 1e6
        elif cls == "fastq":
            fastq += sz / 1e6
    if not seen:
        return None
    return {"bam_mb": bam or None, "fastq_mb": fastq or None}


def load_job_inputs(root):
    """Map benchmark paths to the real input sizes of the job (.snakemake/metadata).

    Args:
        root: workflow output root directory.

    Returns:
        Tuple (by_log, by_stem). ``by_log`` keys are absolute log paths with
        the .benchmark.tsv/.benchmark.txt suffix; ``by_stem`` keys are
        (log file stem, sample id in path). Values are {"bam_mb", "fastq_mb"}.
        A key pointing at different inputs for different jobs is set to None
        (ambiguous, never guessed).
    """
    by_log = {}
    by_stem = {}
    ids, _, _ = load_sample_meta(root)
    meta_dir = os.path.join(root, ".snakemake", "metadata")
    for mf in glob.glob(os.path.join(meta_dir, "*")):
        try:
            with open(mf) as fh:
                meta = json.load(fh)
        except (OSError, ValueError):
            continue
        inputs = meta.get("input") or []
        if isinstance(inputs, dict):
            inputs = [v for vs in inputs.values()
                      for v in (vs if isinstance(vs, list) else [vs])]
        sums = _sum_files(str(p) for p in inputs if p)
        if not sums:
            continue
        for lp in meta.get("log") or []:
            lp = str(lp)
            if not lp.endswith(".log"):
                continue
            stem = os.path.basename(lp)[:-4]
            key = (stem, sample_from_path(lp, ids))
            if key in by_stem and by_stem[key] != sums:
                by_stem[key] = None
            else:
                by_stem.setdefault(key, sums)
            for suf in (".benchmark.tsv", ".benchmark.txt"):
                k = os.path.abspath(lp[:-4] + suf)
                if k in by_log and by_log[k] != sums:
                    by_log[k] = None
                else:
                    by_log.setdefault(k, sums)
    return by_log, by_stem


def sample_from_path(path, layout):
    """Find the sample id present in a benchmark source path.

    Path components are matched exactly against the sample names from
    raw.json.

    Args:
        path: benchmark source path.
        layout: iterable of known sample ids.

    Returns:
        Matching sample id, or None.
    """
    for part in path.split(os.sep):
        if part in layout:
            return part
    return None


def resolve_rule(base, path, layout):
    """Resolve a benchmark file name to a config resource key.

    Args:
        base: benchmark file name without extension.
        path: full benchmark path (used for sample attribution).
        layout: sample id -> paired/single mapping.

    Returns:
        Tuple (rule_key, why); (None, reason) when the row cannot be
        attributed. ``why`` is "family" for family-aggregate names and ""
        otherwise.
    """
    if base in RULE_ALIASES:
        return RULE_ALIASES[base], ""
    if base in LAYOUT_ALIASES:
        paired, single = LAYOUT_ALIASES[base]
        sid = sample_from_path(path, layout)
        if sid is None:
            return None, f"unattributable {base} row (no sample in path / raw.json)"
        return (paired if layout[sid] == "paired" else single), ""
    for suf, key in SUFFIX_ALIASES.items():
        if base.endswith(suf):
            return key, ""
    parts = path.split(os.sep)
    seg = None
    for i in range(len(parts) - 1):
        if parts[i] == "group" and i + 1 < len(parts) - 1:
            seg = parts[i + 1]
            break
    if "_vs_" in base and seg:
        return seg, "family"
    if seg and base == seg:
        return base, "family"
    return base, ""


def _row_size(metric, sums, tsv, ids, raw_sizes, n_samples, size_src):
    """Resolve the input size of one benchmark row.

    Args:
        metric: declared size metric (e.g. "bam_mb", "fastq_mb",
            "sample_count"), or None to pick the larger of bam/fastq.
        sums: job input sizes from metadata, or None.
        tsv: benchmark path (used to attribute a sample for raw sizes).
        ids: known sample ids.
        raw_sizes: sample id -> {"bam_mb", "fastq_mb"} from raw input links.
        n_samples: sample count of the run.
        size_src: source tag of ``sums``.

    Returns:
        Tuple (input_size_mb, size_metric, size_src); (None, "", "") when no
        size is available.
    """
    if metric == "sample_count":
        return (n_samples, "sample_count", "job_input") if n_samples else (None, "", "")
    src = size_src
    if sums is None:
        sums = raw_sizes.get(sample_from_path(tsv, ids)) or {}
        src = "raw" if sums else ""
    bam = (sums or {}).get("bam_mb")
    fastq = (sums or {}).get("fastq_mb")
    if metric == "bam_mb":
        return (bam, "bam_mb", src) if bam else (None, "", "")
    if metric == "fastq_mb":
        return (fastq, "fastq_mb", src) if fastq else (None, "", "")
    if bam and fastq:
        return (bam, "bam_mb", src) if bam >= fastq else (fastq, "fastq_mb", src)
    if bam:
        return bam, "bam_mb", src
    if fastq:
        return fastq, "fastq_mb", src
    return None, "", ""


def read_benchmarks(root, declared=None):
    """Collect benchmark observations from all benchmark outputs under root.

    Accepts both layouts: benchmarks/<rule>.tsv and the Omics log layout
    <...>/<rule>.benchmark.tsv(.txt) (snakemake ``benchmark:`` output).
    io_mb_s = (io_in + io_out) / wall seconds (design §8.3); None when the tsv
    has no io columns (old benchmarks) so zeros never fake "no I/O".
    size/size_metric = per-row input size in the rule's scale metric
    (design §6.2, same metric as runtime input_size; size_src =
    job_input/raw/"" is the provenance tag); metric is the rule's declared
    scale.size_metric when present, otherwise the larger of bam/fastq in the
    job inputs; rows without a size get size=None and are never guessed.

    Args:
        root: workflow output root directory.
        declared: config resources mapping used to read declared size_metric.

    Returns:
        List of tuples (rule, attempt, seconds, max_rss_mb, io_mb_s, size,
        size_metric, size_src, source).
    """
    rows = []
    dropped = 0
    declared = declared or {}
    layout = load_sample_layout(root)
    ids, n_samples, raw_sizes = load_sample_meta(root)
    by_log, by_stem = load_job_inputs(root)
    seen_files = set()
    tsvs = []
    for pat in ("**/benchmarks/*.tsv", "**/*.benchmark.tsv", "**/*.benchmark.txt"):
        for tsv in sorted(glob.glob(os.path.join(root, pat), recursive=True)):
            if tsv not in seen_files:
                seen_files.add(tsv)
                tsvs.append(tsv)
    for tsv in tsvs:
        base = os.path.basename(tsv)
        if base.endswith(".benchmark.tsv"):
            base = base[:-len(".benchmark.tsv")]
        elif base.endswith(".benchmark.txt"):
            base = base[:-len(".benchmark.txt")]
        else:
            base = base[:-4]
        oom_marker = os.path.join(os.path.dirname(tsv), base + ".OOM")
        censored_all = os.path.exists(oom_marker)
        sums = by_log.get(os.path.abspath(tsv))
        size_src = "job_input" if sums else ""
        if sums is None:
            sums = by_stem.get((base, sample_from_path(tsv, ids)))
            size_src = "job_input" if sums else ""
        try:
            with open(tsv, newline="") as fh:
                for rec in csv.DictReader(fh, delimiter="\t"):
                    attempt = 1
                    rule, _why = resolve_rule(base, tsv, layout)
                    if rule is None:
                        dropped += 1
                        continue
                    secs = parse_hms(rec.get("s") or rec.get("h:m:s"))
                    try:
                        rss_mb = float(rec.get("max_rss", 0) or 0)
                    except ValueError:
                        rss_mb = 0.0
                    if "io_in" in rec or "io_out" in rec:
                        try:
                            io_mb = float(rec.get("io_in") or 0) + float(rec.get("io_out") or 0)
                        except ValueError:
                            io_mb = 0.0
                        io_rate = (io_mb / secs) if (secs and secs > 0) else None
                    else:
                        io_rate = None
                    metric = ((declared.get(rule) or {}).get("scale") or {}).get("size_metric")
                    size, size_label, src = _row_size(
                        metric, sums, tsv, ids, raw_sizes, n_samples, size_src)
                    rows.append((rule, 1 if not censored_all else 2, secs, rss_mb,
                                 io_rate, size, size_label, src, tsv))
        except OSError:
            continue
    if dropped:
        logger.warning("dropped %d unattributable benchmark row(s) (never guessed)", dropped)
    return rows


def percentile(vals, q):
    """Nearest-rank quantile of vals.

    Args:
        vals: iterable of numbers (must be non-empty for a value).
        q: quantile in [0, 1].

    Returns:
        The selected value, or None when vals is empty.
    """
    if not vals:
        return None
    xs = sorted(vals)
    k = max(0, min(len(xs) - 1, int(round(q * (len(xs) - 1)))))
    return xs[k]


def fit_affine(xs, ys):
    """Least-squares fit of a + b*x.

    Args:
        xs: x values.
        ys: y values, same length as xs.

    Returns:
        Tuple (a, b), or None when fewer than two points or a degenerate x
        spread makes the fit impossible.
    """
    n = len(xs)
    if n < 2:
        return None
    sx = sum(xs)
    sy = sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    denom = n * sxx - sx * sx
    if denom == 0:
        return None
    b = (n * sxy - sx * sy) / denom
    a = (sy - b * sx) / n
    return a, b


def curve_ok(a, b, xs, old_a, old_b):
    """Check the new curve stays within [0.7, 1.3]x the old one at every x.

    Args:
        a, b: new curve intercept and slope.
        xs: guardrail x values.
        old_a, old_b: old curve intercept and slope.

    Returns:
        True when the guardrail holds at every x.
    """
    for x in xs:
        y = a + b * x
        old = old_a + old_b * x
        if old > 0 and not (0.7 * old - 1 <= y <= 1.3 * old + 1):
            return False
    return True


def blend_curve(a_new, b_new, old_a, old_b, xs):
    """Bisect the largest keep in [0, 1] whose blended curve passes the guardrail.

    The blended curve is keep*new + (1-keep)*old.

    Args:
        a_new, b_new: proposed curve intercept and slope.
        old_a, old_b: current curve intercept and slope.
        xs: guardrail x values.

    Returns:
        Tuple (a, b, keep): the blended curve and its keep factor.
    """
    if curve_ok(a_new, b_new, xs, old_a, old_b):
        return a_new, b_new, 1.0
    lo, hi = 0.0, 1.0
    for _ in range(20):
        mid = (lo + hi) / 2
        a = old_a + mid * (a_new - old_a)
        b = old_b + mid * (b_new - old_b)
        if curve_ok(a, b, xs, old_a, old_b):
            lo = mid
        else:
            hi = mid
    keep = lo
    return old_a + keep * (a_new - old_a), old_b + keep * (b_new - old_b), keep


def detect_indent(text):
    """Detect the JSON indentation width used in a config file.

    Args:
        text: raw config file text.

    Returns:
        Indent width in spaces (default 2 when undetectable), preserved on
        write-back.
    """
    m = re.search(r"\n( +)\"", text)
    return len(m.group(1)) if m else 2


def apply_to_config(config_path, applies):
    """Write suggestions back into config's resources section.

    Parameters
    ----------
    config_path : str
        Path of the workflow config JSON.
    applies : dict
        {rule: {"mem_mb", "scale", "create_scale"}} updates to apply.

    Returns
    -------
    None
    """
    with open(config_path) as fh:
        text = fh.read()
    cfg = json.loads(text)
    res = cfg.setdefault("resources", {})
    for rule in sorted(applies):
        upd = applies[rule]
        entry = res.setdefault(rule, {})
        if upd.get("mem_mb") is not None:
            entry["mem_mb"] = upd["mem_mb"]
        sc = upd.get("scale")
        if sc:
            if upd.get("create_scale"):
                entry["scale"] = dict(sc)
            else:
                entry.setdefault("scale", {}).update(sc)
    indent = detect_indent(text)
    out = json.dumps(cfg, indent=indent, ensure_ascii=False)
    if text.endswith("\n"):
        out += "\n"
    with open(config_path, "w") as fh:
        fh.write(out)


def _median(vals):
    """Median of a non-empty list of numbers."""
    xs = sorted(vals)
    n = len(xs)
    return xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2.0


def _majority_metric(pts):
    """Most frequent non-empty size metric among fit points ("" when none)."""
    counts = {}
    for _x, _r, _c, label, _io, _src in pts:
        if label:
            counts[label] = counts.get(label, 0) + 1
    return max(counts, key=counts.get) if counts else ""


def probe_disk_bandwidth(probe_dir, size_mb=256, rounds=3):
    """Measure sustainable_disk_bandwidth_mb_s on the disk holding probe_dir.

    Prefers ready-made Linux tools (decided 2026-11-27): fio sequential
    write+read, then hdparm (read-only upper bound), then a built-in 256 MB
    write+read fallback. Each round takes the slower of write/read (mixed
    read/write metric) and 3 rounds take the median. The probe itself writes
    to disk, so enable it manually when the host is idle.

    Args:
        probe_dir: directory on the target filesystem.
        size_mb: probe file size in MB.
        rounds: number of build-in fallback rounds.

    Returns:
        Tuple (mb_s, method).
    """
    fn = os.path.join(probe_dir, ".io_probe.bin")

    def _cleanup():
        """Remove the temporary probe file if it exists."""
        try:
            os.remove(fn)
        except OSError:
            pass

    if shutil.which("fio"):
        rates = []
        try:
            for rw in ("write", "read"):
                out = subprocess.run(
                    ["fio", "--name=io_probe", f"--filename={fn}",
                     f"--size={size_mb}M", f"--rw={rw}", "--bs=1M",
                     "--ioengine=psync", "--direct=1", "--numjobs=1",
                     "--output-format=json"],
                    capture_output=True, text=True, check=True)
                data = json.loads(out.stdout)
                rates.append(data["jobs"][0][rw]["bw_bytes"] / 1e6)
            _cleanup()
            return min(rates), "fio(write+read)"
        except (subprocess.CalledProcessError, KeyError, ValueError, OSError,
                IndexError) as e:
            logger.warning("io-probe: fio failed (%s), falling back", e)
            _cleanup()

    if shutil.which("hdparm"):
        try:
            st_dev = os.stat(probe_dir).st_dev
            dev_dir = os.path.realpath(
                f"/sys/dev/block/{os.major(st_dev)}:{os.minor(st_dev)}")
            devname = None
            with open(os.path.join(dev_dir, "uevent")) as fh:
                for line in fh:
                    if line.startswith("DEVNAME="):
                        devname = line.strip().split("=", 1)[1]
                        break
            if devname:
                out = subprocess.run(["hdparm", "-t", f"/dev/{devname}"],
                                     capture_output=True, text=True, check=True)
                m = re.search(r"=\s*([\d.]+)\s*MB/sec", out.stdout)
                if m:
                    return float(m.group(1)), "hdparm(read-only upper bound)"
        except (subprocess.CalledProcessError, OSError, ValueError) as e:
            logger.warning("io-probe: hdparm failed (%s), falling back", e)

    rates = []
    block = os.urandom(1 << 20)
    try:
        for _ in range(rounds):
            t0 = time.monotonic()
            with open(fn, "wb") as fh:
                for _ in range(size_mb):
                    fh.write(block)
                fh.flush()
                os.fsync(fh.fileno())
            w_rate = size_mb / max(time.monotonic() - t0, 1e-9)
            t0 = time.monotonic()
            with open(fn, "rb") as fh:
                while fh.read(1 << 20):
                    pass
            r_rate = size_mb / max(time.monotonic() - t0, 1e-9)
            rates.append(min(w_rate, r_rate))
    finally:
        _cleanup()
    return _median(rates), "builtin(write+read, 256MB x3 median)"


def _content_key(rule, attempt, rss, secs, src):
    """Deduplication key of one benchmark observation."""
    return (rule, str(attempt), f"{rss:.0f}", f"{secs:.1f}" if secs else "", src)


def main(argv=None):
    """CLI entry point of the benchmark calibration loop.

    Args:
        argv: argument list; None uses sys.argv[1:].

    Returns:
        Exit code 0 on success, 1 when no benchmark rows are found.
    """
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s - %(levelname)s - %(message)s")
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", action="append", default=None, dest="roots", metavar="ROOT",
                    help="workflow output root directory (benchmarks are found "
                         "recursively); repeatable for multiple projects "
                         "(--root A --root B), observations merge into one history")
    ap.add_argument("--history", default=None,
                    help="accumulated history table (append-only; default "
                         "<root>/resource_history.tsv for a single --root; "
                         "required when accumulating across projects, its "
                         "location is chosen by the caller, no shared default)")
    ap.add_argument("--out", default=None,
                    help="suggestion table output (default <root>/resources_suggest.tsv)")
    ap.add_argument("--safety", type=float, default=DEFAULT_SAFETY,
                    help="safety factor (default 1.3)")
    ap.add_argument("--fit-min-span", type=float, default=SCALE_FIT_MIN_SPAN,
                    help="minimum size span required to change fixed_frac/"
                         "ref_input_size (default 3x; the slope is unidentifiable "
                         "in a narrow band, below threshold only base is calibrated)")
    ap.add_argument("--config", default=None,
                    help="workflow config json; its declared values fill the prev columns")
    ap.add_argument("--apply", action="store_true",
                    help="write the suggestions back to resources.<rule>.mem_mb in "
                         "--config, plus scale.ref_input_size / scale.fixed_frac when "
                         "the fit qualifies "
                         f"(guardrails: n<{MIN_POINTS} untouched, +-30%% damping, "
                         "rounded, no-op writes skipped)")
    ap.add_argument("--no-append", action="store_true",
                    help="produce suggestions without appending to the history")
    ap.add_argument("--io-probe", action="store_true",
                    help="measure sustainable_disk_bandwidth_mb_s (design §10.2, off "
                         "by default; prefers fio/hdparm and falls back to a built-in "
                         "256MB benchmark; it writes to disk, run manually when idle)")
    ap.add_argument("--probe-dir", default=None,
                    help="directory for --io-probe (default: the first --root)")
    args = ap.parse_args(argv)

    roots = args.roots or ["."]

    if args.io_probe:
        probe_dir = os.path.abspath(args.probe_dir or roots[0])
        mb_s, method = probe_disk_bandwidth(probe_dir)
        logger.info("io-probe: sustainable_disk_bandwidth_mb_s = %.0f (%s; dir=%s)",
                    mb_s, method, probe_dir)
        try:
            with open(os.path.join(probe_dir, "io_probe.json"), "w") as fh:
                json.dump({"sustainable_disk_bandwidth_mb_s": mb_s,
                           "method": method, "dir": probe_dir,
                           "ts": datetime.datetime.now().isoformat(timespec="seconds")},
                          fh, indent=2)
        except OSError:
            pass
    if args.history is None:
        if len(roots) > 1:
            ap.error("multiple --root requires an explicit --history "
                     "(the history location is chosen by the caller, no shared default)")
        args.history = os.path.join(roots[0], "resource_history.tsv")
    if args.out is None:
        args.out = os.path.join(roots[0], "resources_suggest.tsv")
    if args.apply and not args.config:
        ap.error("--apply requires --config")

    declared = {}
    if args.config and os.path.exists(args.config):
        with open(args.config) as fh:
            declared = (json.load(fh).get("resources") or {})

    rows = []
    for r in roots:
        got = read_benchmarks(r, declared)
        if not got:
            logger.warning("no benchmark tsv under %s", r)
        rows += got
    if not rows:
        logger.error("no benchmark tsv under any --root (run once with benchmarks enabled first)")
        return 1

    new_history = 0
    if not args.no_append:
        exists = os.path.exists(args.history)
        seen = set()
        if exists:
            with open(args.history, newline="") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                old_rows = list(reader)
                old_header = reader.fieldnames or []
            if old_header != HIST_HEADER:
                with open(args.history, "w", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=HIST_HEADER, delimiter="\t")
                    w.writeheader()
                    for rec in old_rows:
                        w.writerow({k: rec.get(k, "") for k in HIST_HEADER})
            for rec in old_rows:
                try:
                    seen.add(_content_key(rec["rule"], rec.get("attempt", "1"),
                                          float(rec["max_rss_mb"]),
                                          float(rec["seconds"]) if rec.get("seconds") else None,
                                          rec.get("source") or ""))
                except (ValueError, KeyError):
                    continue
        run_id = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        with open(args.history, "a", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            if not exists:
                w.writerow(HIST_HEADER)
            ts = datetime.datetime.now().isoformat(timespec="seconds")
            for rule, attempt, secs, rss_mb, io_rate, size, size_label, _src, src in rows:
                key = _content_key(rule, attempt, rss_mb, secs, src)
                if key in seen:
                    continue
                w.writerow([run_id, ts, rule, attempt,
                            f"{secs:.1f}" if secs else "", f"{rss_mb:.0f}",
                            f"{io_rate:.1f}" if io_rate is not None else "",
                            "1" if attempt > 1 else "0", src,
                            f"{size:.1f}" if size is not None else "", size_label,
                            _src])
                new_history += 1
        logger.info("history: appended %d rows -> %s", new_history, args.history)

    hist = {}
    family_rules = set()
    root_layouts = [(r, load_sample_layout(r)) for r in roots]

    def layout_for(src):
        """History rows attribute samples via the layout of the root they came from."""
        for r, lay in root_layouts:
            if src.startswith(r) or src.startswith(os.path.abspath(r)):
                return lay
        return {}

    if os.path.exists(args.history):
        with open(args.history, newline="") as fh:
            for rec in csv.DictReader(fh, delimiter="\t"):
                try:
                    rss = float(rec["max_rss_mb"])
                except (ValueError, KeyError):
                    continue
                censored = (rec.get("censored") == "1")
                rule, why = resolve_rule(rec["rule"], rec.get("source") or "",
                                         layout_for(rec.get("source") or ""))
                if rule is None:
                    continue
                if why == "family":
                    family_rules.add(rule)
                hist.setdefault(rule, {"all": [], "censored": [], "io": [], "pts": []})
                (hist[rule]["censored"] if censored else hist[rule]["all"]).append(rss)
                raw_io = rec.get("io_mb_s")
                io_val = None
                if raw_io not in (None, ""):
                    try:
                        io_val = float(raw_io)
                    except ValueError:
                        io_val = None
                if io_val is not None and not censored:
                    hist[rule]["io"].append(io_val)
                size = None
                if rec.get("input_size_mb") not in (None, ""):
                    try:
                        size = float(rec["input_size_mb"])
                    except ValueError:
                        size = None
                if size is not None:
                    hist[rule]["pts"].append(
                        (size, rss, censored, rec.get("size_metric") or "", io_val,
                         rec.get("size_src") or ""))

    out_rows = []
    applies = {}
    for rule in sorted(hist):
        obs = hist[rule]["all"]
        cen = hist[rule]["censored"]
        pts = hist[rule]["pts"]
        n_ok = len(obs)
        n_cen = len(cen)
        if n_ok == 0 and n_cen == 0:
            continue
        note = []
        low_n = n_ok + n_cen < MIN_POINTS
        entry = declared.get(rule) if isinstance(declared.get(rule), dict) else {}
        sc = entry.get("scale") if isinstance(entry.get("scale"), dict) else None
        prev = entry.get("mem_mb")
        prev_num = isinstance(prev, (int, float))
        p90 = percentile(obs, 0.90) if n_ok else max(cen)
        scale_rows = {"fit_size_metric": "", "fit_n": 0, "size_min_mb": "",
                      "size_max_mb": "", "fit_a_mb": "", "fit_b_mb_per_mb": "",
                      "suggest_ref_input_size_mb": "", "suggest_fixed_frac": "",
                      "prev_ref_input_size_mb": "", "prev_fixed_frac": "",
                      "curve_delta_max_pct": ""}

        metric = (sc or {}).get("size_metric") or _majority_metric(pts)
        pts_m = [p for p in pts if p[3] == metric]
        excluded = len([p for p in pts if p[3] and p[3] != metric])
        if excluded:
            note.append(f"{excluded} row(s) size metric differs from target metric "
                        f"({metric}); excluded from fit")
        src_counts = {}
        for p in pts_m:
            src_counts[p[5]] = src_counts.get(p[5], 0) + 1
        if len(src_counts) > 1:
            fit_src = "job_input" if src_counts.get("job_input") \
                else max(src_counts, key=src_counts.get)
            note.append("mixed size sources ("
                        + "/".join(f"{k or 'unknown'}:{v}" for k, v in src_counts.items())
                        + f"), fit uses {fit_src or 'unknown'} only")
        else:
            fit_src = next(iter(src_counts), "")
        pts_m = [p for p in pts_m if p[5] == fit_src] or pts_m
        fit_pts = [p for p in pts_m if not p[2]]
        xs = [p[0] for p in fit_pts]
        ys = [p[1] for p in fit_pts]
        distinct = sorted(set(xs))
        span = (max(distinct) / min(distinct)) if len(distinct) >= 2 and min(distinct) > 0 else 1.0
        fit = fit_affine(xs, ys) if len(xs) >= 2 else None
        fit_ready = bool(fit) and len(fit_pts) >= MIN_POINTS and len(distinct) >= 2 \
            and span >= args.fit_min_span
        floor_pts = [(p[0], p[1] * args.safety) for p in pts_m if p[2]]
        a = b = None
        A_raw = B_raw = 0.0
        if fit:
            a, b = max(fit[0], 0.0), max(fit[1], 0.0)
            A_raw, B_raw = a * args.safety, b * args.safety
            for x, floor in floor_pts:
                deficit = floor - (A_raw + B_raw * x)
                if deficit > 0:
                    A_raw += deficit
                    note.append(f"censored floor applied at size {x:.0f}")
            scale_rows["fit_size_metric"] = metric
            scale_rows["fit_n"] = len(fit_pts)
            scale_rows["size_min_mb"] = f"{min(distinct):.0f}"
            scale_rows["size_max_mb"] = f"{max(distinct):.0f}"
            scale_rows["fit_a_mb"] = f"{a:.0f}"
            scale_rows["fit_b_mb_per_mb"] = f"{b:.5f}"

        def curve_delta(a, b, guard_xs, old_a, old_b):
            """Largest percentage delta between two curves over guard_xs."""
            deltas = [100.0 * ((a + b * x) / (old_a + old_b * x) - 1)
                      for x in guard_xs if (old_a + old_b * x) > 0]
            return f"{max(deltas, key=abs):+.0f}" if deltas else ""

        suggest = None
        scale_upd = None
        create_scale = False
        damped_value = True
        if sc and not prev_num:
            note.append("scale present but no mem_mb declared; skipping curve "
                        "calibration (static suggestion only)")
        if sc and prev_num:
            base_old = float(prev)
            ref_old = float(sc.get("ref_input_size") or 0)
            frac_old = float(sc.get("fixed_frac") or 0)
            scale_rows["prev_ref_input_size_mb"] = f"{ref_old:.0f}" if ref_old else ""
            scale_rows["prev_fixed_frac"] = f"{frac_old:.3f}"
            if fit_ready:
                old_a = base_old * frac_old
                old_b = base_old * (1 - frac_old) / ref_old if ref_old > 0 else 0.0
                guard_xs = list(distinct) + ([ref_old] if ref_old > 0 else [])
                A, B, keep = blend_curve(A_raw, B_raw, old_a, old_b, guard_xs)
                if keep < 1.0:
                    note.append(f"scale fit damped to {keep:.0%} keep (curve guardrail +-30%)")
                unmet = [(x, f) for x, f in floor_pts if A + B * x < f - 1]
                if unmet:
                    note.append(f"censored floor not met ({len(unmet)} point(s), "
                                f"unreachable within +-30% guardrail; relax after "
                                f"consecutive same-direction runs)")
                ref_new = _median(xs)
                base_new = max(A + B * ref_new, 1.0)
                frac_new = min(max(A / base_new, 0.0), 1.0)
                suggest = base_new
                scale_upd = {"ref_input_size": int(round(ref_new)),
                             "fixed_frac": round(frac_new, 3)}
                scale_rows["suggest_ref_input_size_mb"] = f"{ref_new:.0f}"
                scale_rows["suggest_fixed_frac"] = f"{frac_new:.3f}"
                scale_rows["curve_delta_max_pct"] = curve_delta(A, B, guard_xs, old_a, old_b)
                damped_value = False
            else:
                factor = (lambda x: frac_old + (1 - frac_old) * x / ref_old) \
                    if ref_old > 0 else (lambda x: 1.0)
                vals = [rss / max(factor(x), 1e-9) for x, rss, _c, _m, _io, _s in fit_pts]
                if vals:
                    suggest = percentile(vals, 0.90) * args.safety
                if floor_pts:
                    floor = max(f / max(factor(x), 1e-9) for x, f in floor_pts)
                    if suggest is None or floor > suggest:
                        suggest = floor
                        note.append(f"censored floor applied ({n_cen} oom rows)")
                note.append(f"scale shape kept (span {span:.2f}x < {args.fit_min_span:.0f}x "
                            f"or fit points {len(fit_pts)}<{MIN_POINTS}: base only)")
        else:
            if n_ok:
                suggest = p90 * args.safety
            else:
                suggest = p90 * args.safety
                note.append(f"censored-only ({n_cen} oom rows), lower-bound suggestion")
            if n_cen:
                floor = max(cen) * args.safety
                if floor > suggest:
                    suggest = floor
                    note.append(f"censored floor applied ({n_cen} oom rows)")
            if fit_ready and not sc:
                old_a = float(prev) if prev_num else 0.0
                guard_xs = list(distinct)
                A, B, keep = blend_curve(A_raw, B_raw, old_a, 0.0, guard_xs)
                if prev_num and keep < 1.0:
                    note.append(f"scale fit damped to {keep:.0%} keep (curve guardrail +-30%)")
                unmet = [(x, f) for x, f in floor_pts if A + B * x < f - 1]
                if unmet:
                    note.append(f"censored floor not met ({len(unmet)} point(s), "
                                f"unreachable within +-30% guardrail; relax after "
                                f"consecutive same-direction runs)")
                ref_new = _median(xs)
                base_new = max(A + B * ref_new, 1.0)
                base_i = int(round(base_new))
                frac_new = min(max(A / base_new, 0.0), 1.0)
                suggest = base_new
                metric_label = metric if metric in ("bam_mb", "fastq_mb", "sample_count") \
                    else "bam_mb"
                scale_upd = {
                    "size_metric": metric_label,
                    "ref_input_size": int(round(ref_new)),
                    "fixed_frac": round(frac_new, 3),
                    "min_mem_mb": int(round(base_i * SCALE_NEW_MIN_MEM_FRAC)),
                    "max_mem_mb": int(round(base_i * SCALE_NEW_MAX_MEM_FRAC)),
                }
                create_scale = True
                scale_rows["suggest_ref_input_size_mb"] = f"{ref_new:.0f}"
                scale_rows["suggest_fixed_frac"] = f"{frac_new:.3f}"
                if prev_num:
                    scale_rows["curve_delta_max_pct"] = curve_delta(A, B, guard_xs, old_a, 0.0)
                note.append("scale not configured, fit qualifies (--apply creates the "
                            "scale; min/max provisionally 0.5x/4x base, review manually)")
                damped_value = False
            elif pts_m:
                note.append("scale not configured; fit insufficient (span/point "
                            "thresholds), static mem only")
        if suggest is None:
            suggest = float(prev) if prev_num else 0.0

        if prev_num:
            if low_n:
                note.append(f"insufficient points({n_ok + n_cen}<{MIN_POINTS}), suggestion informational")
            if damped_value:
                bounded = min(max(suggest, prev * (1 - DAMPING)), prev * (1 + DAMPING))
                if abs(bounded - suggest) > 1:
                    note.append("damped ±30%")
                    suggest = bounded
            delta = 100.0 * (suggest - prev) / prev
        else:
            delta = None
            if declared:
                if rule in family_rules:
                    note.append("family aggregate (not a rule key; not applied)")
                else:
                    note.append("not in config resources (--apply creates an entry)")
                    if low_n:
                        note.append(f"insufficient points({n_ok + n_cen}<{MIN_POINTS}), "
                                    f"single-point anchor")
        io_obs = hist[rule]["io"]
        io_n = len(io_obs)
        io_p90_raw = percentile(io_obs, 0.90) if io_obs else None
        io_suggest = None
        io_delta = None
        if io_p90_raw is not None:
            io_suggest = float(io_p90_raw)
            prev_io = entry.get("io_bandwidth_mb_s")
            if isinstance(prev_io, (int, float)) and not isinstance(prev_io, bool) \
                    and prev_io > 0:
                io_bounded = min(max(io_suggest, prev_io * (1 - DAMPING)),
                                 prev_io * (1 + DAMPING))
                if abs(io_bounded - io_suggest) > 1e-6:
                    note.append("io damped ±30%")
                    io_suggest = float(io_bounded)
                io_delta = 100.0 * (io_suggest - prev_io) / prev_io
            if io_n < MIN_POINTS:
                note.append(f"insufficient io points({io_n}<{MIN_POINTS}), informational")
        io_pairs = [(p[0], p[4]) for p in fit_pts if p[4] is not None]
        io_fit = fit_affine([p[0] for p in io_pairs], [p[1] for p in io_pairs])
        row = {
            "rule": rule, "n_ok": n_ok, "n_censored": n_cen,
            "observed_p90_mb": f"{p90:.0f}",
            "suggest_mb": f"{suggest:.0f}",
            "prev_declared_mb": prev if prev else "",
            "delta_pct": f"{delta:+.0f}" if delta is not None else "",
        }
        row.update(scale_rows)
        row.update({
            "io_n": io_n,
            "observed_io_p90_mb_s": f"{io_p90_raw:.0f}" if io_p90_raw is not None else "",
            "suggest_io_bandwidth_mb_s": f"{io_suggest:.0f}" if io_suggest is not None else "",
            "io_delta_pct": f"{io_delta:+.0f}" if io_delta is not None else "",
            "io_fit_a_mb_s": f"{io_fit[0]:.2f}" if io_fit else "",
            "io_fit_b_mb_s_per_mb": f"{io_fit[1]:.5f}" if io_fit else "",
            "note": "; ".join(note),
        })
        out_rows.append(row)
        if args.apply:
            new_mb = int(round(suggest))
            upd = {}
            if prev_num:
                if n_ok + n_cen >= MIN_POINTS and new_mb != int(prev):
                    upd["mem_mb"] = new_mb
            elif rule not in family_rules:
                upd["mem_mb"] = new_mb
            if scale_upd and rule not in family_rules \
                    and (rule in declared or "mem_mb" in upd):
                upd["scale"] = scale_upd
                upd["create_scale"] = create_scale
            if upd:
                applies[rule] = upd

    if out_rows:
        with open(args.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(out_rows)
        logger.info("suggest: %d rules -> %s", len(out_rows), args.out)
    else:
        logger.info("no rules with usable history")

    if args.apply:
        apply_to_config(args.config, applies)
        for rule in sorted(applies):
            upd = applies[rule]
            old = declared.get(rule, {}).get("mem_mb")
            if upd.get("mem_mb") is not None:
                logger.info("apply: %s %s -> %s", rule, old if old else "(new)", upd["mem_mb"])
            if upd.get("scale"):
                kind = "new" if upd.get("create_scale") else "update"
                logger.info("apply: %s scale(%s) -> %s", rule, kind, upd["scale"])
        logger.info("apply: %d rules written -> %s (n<%d untouched %d rows)",
                    len(applies), args.config, MIN_POINTS,
                    sum(1 for r in out_rows if "insufficient" in r["note"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
