"""Common utilities for all modules.

This file is included by modules to provide shared utilities.
Usage:
    include: "../common/common.smk"

Then you can use:
    - setup_logger: Create and configure a logger
    - _require: Validate a required config input, naming the JSON key to fill
    - time, shutil, os, sys, json, csv: Standard library modules
    - ROOT_DIR: Project root directory from config
    - sif: Resolve SIF container path for a conda env YAML
"""

import sys
import hashlib
import os
import time
import shutil
import tempfile
from snakemake.logging import logger
import subprocess
import shlex
import re
import json
import csv
ROOT_DIR = config.get("ROOT_DIR") or "."

OUTDIR_ROOT = config.get("OUTDIR_ROOT") or "output"
RECEIPT_DIR = os.path.join(OUTDIR_ROOT, "log", "cmd")
os.makedirs(RECEIPT_DIR, exist_ok=True)

SCRIPT_ONLY = os.environ.get("OMICS_SCRIPT_ONLY", "") == "1"


def receipt_basename(name: str) -> str:
    """Cap a receipt file basename at 240 bytes: rule+counter+contrast+cell+set
    tokens can exceed NAME_MAX (255) and fail with ENAMETOOLONG. Over-long
    names keep a readable prefix and gain a sha1 tail hash of the full name,
    which is deterministic and collision-safe."""
    if len(name.encode()) <= 240:
        return name
    stem, ext = os.path.splitext(name)
    digest = hashlib.sha1(name.encode()).hexdigest()[:10]
    keep = 240 - len(ext) - len(digest) - 1
    return f"{stem[:keep]}_{digest}{ext}"


def receipt_script(name: str) -> str:
    """On-disk path for the timestamped log/cmd receipt backup, atomically
    claimed to prevent same-name collisions.

    The backup filename carries only rule + sample + timestamp (seconds);
    parallel jobs launched within the same second (different counters /
    upstream paths sharing the same basename, e.g. 4 copies of
    star_align_<sample>_<ts>.sh) collide on one path: the later writer's
    open("w") truncates the earlier writer's file, and shutil.copyfile(script,
    plain_script) then copies the truncated empty content into the in-tree
    official receipt (observed in practice: a 0-byte delivered receipt + a
    lost backup copy). Here an empty placeholder file is created atomically
    with O_CREAT|O_EXCL; on collision the basename gains a _1/_2 suffix, so
    every job owns a unique backup file and the truncate/copy race is
    eliminated. The collision suffix appears only on genuine collisions;
    normal runs keep the plain filename.
    """
    name = receipt_basename(name)
    path = os.path.join(RECEIPT_DIR, name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    stem, ext = os.path.splitext(path)
    candidate, i = path, 0
    while True:
        try:
            fd = os.open(candidate, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.close(fd)
            return candidate
        except FileExistsError:
            i += 1
            candidate = f"{stem}_{i}{ext}"


def script_only_touch(out):
    """Test mode: write placeholder outputs so the snakemake job can "succeed"
    through the whole DAG.

    Without placeholder touches every job fails with MissingOutputException,
    all downstream jobs are skipped, and receipts only cover the DAG root
    rules (observed: 4/55). Constraints: only create missing outputs (never
    touch an existing real output or pollute its mtime); register every
    created placeholder in the <OUTDIR_ROOT>/log/cmd/.script_only_placeholders
    manifest, which run.py deletes after snakemake finishes, leaving the real
    output tree with zero residue.
    """
    if not SCRIPT_ONLY:
        return
    manifest = os.path.join(RECEIPT_DIR, ".script_only_placeholders")
    created = []
    items = [out] if isinstance(out, str) else list(out)
    for f in items:
        f = str(f)
        if f.endswith("/") or "." not in os.path.basename(f.rstrip("/")):
            if not os.path.exists(f):
                os.makedirs(f, exist_ok=True)
                created.append(f)
        elif not os.path.exists(f):
            d = os.path.dirname(f)
            if d:
                os.makedirs(d, exist_ok=True)
            open(f, "a").close()
            created.append(f)
    if created:
        with open(manifest, "a") as fh:
            fh.write("\n".join(created) + "\n")

_src_dir = os.path.join(ROOT_DIR, "src")
if _src_dir not in sys.path:
    sys.path.insert(0, _src_dir)

try:
    from download.LogUtil import setup_logger
except ImportError as e:
    raise ImportError(
        f"Failed to import download.LogUtil.setup_logger. "
        f"Please ensure:\n"
        f"1. ROOT_DIR is set correctly in config (current: {ROOT_DIR})\n"
        f"2. Directory exists: {_src_dir}\n"
        f"3. File exists: {os.path.join(_src_dir, 'download', 'LogUtil.py')}\n"
        f"Original error: {e}"
    )

def maybe_temp(path, mod_key):
    """Mark path as temp according to Params.<mod_key>.keep_intermediates (default: keep)."""
    keep = config.get("Params", {}).get(mod_key, {}).get("keep_intermediates", True)
    return path if keep is not False else temp(path)


def tmp_dir_root():
    """
    run.py guarantees this path is visible under the same name inside the
    container (tmp_dir is bind-mounted; /tmp is bound by default), so rules
    can place outTmpDir / TMP_DIR / samtools -T prefixes directly under it.
    """
    return config.get("tmp_dir") or "/tmp"

def job_tmp_dir(subdir, *parts):
    """Unique per-job temp dir under tmp_dir_root() (design §9).

    Flattens the absolute path of ``parts`` into a single directory name so
    concurrent jobs never share one --outTmpDir. STAR 2.7.x creates only the
    leaf directory and dies with "could not make temporary directory" both
    when the leaf already exists and when its parents are missing; the
    calling rule must therefore rmtree the leaf and makedirs its parent
    right before running STAR.
    """
    flat = os.path.abspath(os.path.join(*parts)).lstrip(os.sep).replace(os.sep, "_")
    return os.path.join(tmp_dir_root(), subdir, flat)



def _require(value, key, tool=""):
    """Return a configured input path or fail naming the JSON key to fill.

    ``key`` is the dotted config JSON key to set (e.g. ``genome.gtf``);
    ``tool`` optionally tags the error message with the module name.
    """
    if not value:
        who = f" for {tool}" if tool else ""
        raise ValueError(
            f"Missing reference file{who}: set '{key}' in the "
            f"workflow config JSON, then rerun."
        )
    return value



def _clamp_res_value(key, value, caps):
    """Clamp one resource value against the host budget (resource-balancing-proposal §3/§8.5 clamp).

    Only ``mem_mb``, ``threads`` and ``io_bandwidth_mb_s`` are clamped; every
    other key, and every value that fits the budget, passes through unchanged —
    rule semantics are preserved. ``caps`` comes from ``config["resource_caps"]``
    injected by run.py (the per-process budget share); empty caps disable
    clamping (standalone run_module.py runs keep today's behaviour).
    """
    if not caps or isinstance(value, bool) or not isinstance(value, (int, float)):
        return value
    if key == "mem_mb" and caps.get("mem_mb"):
        cap = int(caps["mem_mb"] * 0.8)
    elif key == "threads" and caps.get("cpus"):
        cap = int(caps["cpus"])
    elif key == "io_bandwidth_mb_s" and caps.get("disk_bandwidth_budget_mb_s"):
        # Design §8.5: a job whose declared value >= the global budget can
        # never satisfy the packing condition; clamp to the budget value
        cap = int(caps["disk_bandwidth_budget_mb_s"])
    else:
        return value
    if value > cap:
        logger.warning(
            f"rule_res: {key}={value} exceeds host budget "
            f"(resource_caps={caps}), clamped to {cap}")
        return cap
    return value


def _resource_caps_from_env():
    """resource_caps fallback from the OMICS_RESOURCE_CAPS environment var.

    Snakemake module configs are hand-assembled per module and carry no
    resource_caps; run.py's CmdUtil exports OMICS_RESOURCE_CAPS from the
    workflow configfile so module rules clamp against the same per-process
    budget. Absent or invalid -> no clamping (run_module.py behaviour).
    """
    raw = os.environ.get("OMICS_RESOURCE_CAPS")
    if not raw:
        return {}
    try:
        import json
        caps = json.loads(raw)
        return caps if isinstance(caps, dict) else {}
    except ValueError:
        return {}


def input_size_mb(input_files):
    """Sum of input file sizes in MB (resource-balancing-proposal §4 size metric, settled: byte count).

    ``input_files`` is a snakemake InputFiles instance (or any iterable of
    paths). Returns None when no file exists / total is 0 so callers fall
    back to the static value — never 0 (0 would crush mem_mb to min).
    """
    total = 0
    try:
        for f in input_files or []:
            try:
                total += os.path.getsize(str(f))
            except (OSError, TypeError):
                pass
    except TypeError:
        return None
    return total / 1e6 if total > 0 else None


def input_size_named(input_files, key):
    """Size in MB of the named input *key* when present, else of all inputs.

    Rules whose input block is positional (no named keys) would raise
    AttributeError on input.<key>; fall back to the whole input list so the
    byte-sum metric still applies.
    """
    try:
        sub = getattr(input_files, key)
    except AttributeError:
        sub = input_files
    return input_size_mb(sub)


_VALID_METRICS = ("fastq_mb", "bam_mb", "sample_count")


def sample_count():
    """Number of samples in the run (B.2 sample_count metric, for aggregate rules).

    Counts distinct sample ids across the metadata forms set by run.py
    (genome_paired_samples / genome_single_samples / samples). Returns None
    when no sample metadata is present so callers fall back to static values.
    """
    ids = set()
    for key in ("genome_paired_samples", "genome_single_samples"):
        for _, entries in (config.get(key) or {}).items():
            try:
                for pair in entries:
                    for s in (pair if isinstance(pair, (list, tuple)) else [pair]):
                        if s:
                            ids.add(str(s))
            except TypeError:
                pass
    for s in config.get("samples") or []:
        ids.add(str(s))
    return len(ids) if ids else None


def _validate_scale(name, scale):
    """Reject invalid scale blocks early (dry-run parse time, B.6)."""
    if not isinstance(scale, dict):
        raise ValueError(f"resources.{name}.scale must be a dict, got {type(scale).__name__}")
    missing = [k for k in ("size_metric", "ref_input_size", "fixed_frac",
                           "min_mem_mb", "max_mem_mb") if k not in scale]
    if missing:
        raise ValueError(f"resources.{name}.scale missing required keys: {missing}")
    if scale["size_metric"] not in _VALID_METRICS:
        raise ValueError(f"resources.{name}.scale.size_metric must be one of {_VALID_METRICS}")
    if not (0 <= float(scale["fixed_frac"]) <= 1):
        raise ValueError(f"resources.{name}.scale.fixed_frac must be in [0,1], got {scale['fixed_frac']}")
    if not (int(scale["min_mem_mb"]) <= int(scale["max_mem_mb"])):
        raise ValueError(f"resources.{name}.scale: min_mem_mb > max_mem_mb")
    if float(scale["ref_input_size"]) <= 0:
        raise ValueError(f"resources.{name}.scale.ref_input_size must be > 0")


def _validate_io_weight(name, value):
    """Reject invalid io_bandwidth_mb_s (design §8.6: <0 or non-integer raises; the named key points at the rule)."""
    if isinstance(value, bool) or not isinstance(value, (int, float)) \
            or float(value) != int(value) or int(value) < 0:
        raise ValueError(
            f"resources.{name}.io_bandwidth_mb_s must be a non-negative "
            f"integer (MB/s), got {value!r}")
    return int(value)


def _scaled_mem_mb(name, merged, input_size):
    """Two-stage scaling from resource-balancing-proposal §4.3: fixed overhead + data-dependent term.

    mem = base × (fixed_frac + (1 − fixed_frac) × input_size / ref_input_size)
    """
    scale = merged.get("scale")
    if not scale or input_size is None:
        return None
    _validate_scale(name, scale)
    base = float(merged.get("mem_mb", 0))
    if base <= 0:
        return None
    ref = float(scale["ref_input_size"])
    frac = float(scale["fixed_frac"])
    val = base * (frac + (1.0 - frac) * float(input_size) / ref)
    return int(min(max(val, int(scale["min_mem_mb"])), int(scale["max_mem_mb"])))


class _RuleRes(dict):
    """dict with host-clamped mem_mb/threads on access.

    Clamping happens in get()/__getitem__ rather than only at merge time so
    call-site fallbacks — rule_res(x).get("mem_mb", 32000) — cannot bypass
    the clamp and revive the P3 "job larger than budget" deadlock.
    """

    def __init__(self, caps):
        super().__init__()
        self._caps = caps

    def get(self, key, default=None):
        return _clamp_res_value(key, super().get(key, default), self._caps)

    def __getitem__(self, key):
        return _clamp_res_value(key, super().__getitem__(key), self._caps)


def rule_res(name, input_size=None, attempt=1):
    """Resolve resources for rule *name* from config["resources"].

    Four steps, order fixed (§4; clamp MUST be last so scaled/attempt
    values cannot bypass the host budget):
      1) static merge: resources.default < resources[name];
      2) scale: when a ``scale`` block is configured AND input_size is given,
         mem_mb follows the fixed-cost + data term formula (§4.3);
      3) attempt escalation: attempt>1 doubles mem_mb (§5, 2**(attempt-1));
      4) host clamp via config["resource_caps"] / OMICS_RESOURCE_CAPS.

    Callers that pass no input_size skip step 2 and behave exactly like
    today — the 279 existing call sites need no change.

    Usage in a rule:
        threads: rule_res("track_run").get("threads", 4)
        resources:
            mem_mb = lambda wildcards, input, attempt: rule_res(
                "track_run", input_size=input_size_mb(input),
                attempt=attempt).get("mem_mb", 65000),
        # scaled pilot rules additionally pass input_size=input_size_mb(input)
    """
    res_cfg = config.get("resources") or {}
    merged = _RuleRes(config.get("resource_caps") or _resource_caps_from_env())
    merged.update(res_cfg.get("default") or {})
    merged.update(res_cfg.get(name) or {})
    if "io_bandwidth_mb_s" in merged:
        merged["io_bandwidth_mb_s"] = _validate_io_weight(
            name, merged["io_bandwidth_mb_s"])

    scaled = _scaled_mem_mb(name, merged, input_size)
    if scaled is not None:
        merged["mem_mb"] = scaled
    if attempt and int(attempt) > 1 and merged.get("mem_mb"):
        merged["mem_mb"] = int(merged["mem_mb"]) * (2 ** (int(attempt) - 1))
    return merged


_REPORTER_MZ = [
    114.1276, 115.1247, 116.1217, 117.1189, 118.1345, 119.1316, 121.1344,
    126.1277, 127.1248, 127.1311, 128.1281, 128.1344, 129.1312, 129.1375,
    130.1345, 131.1379, 132.1412, 133.1382, 134.1416, 134.1446, 135.1416,
]


def check_reporter_ions(mzml_path, max_spectra=400):
    """Scan an mzML for isobaric reporter ions (sampled across the whole file).

    Returns ``(has_reporters, detail)``. A file counts as labelled when at
    least 3 sampled MS2 spectra carry >= 3 peaks within 20 ppm of known
    TMT/iTRAQ reporter m/z values. Spectra are reservoir-sampled over the
    ENTIRE file: early-gradient MS2 are often contaminant spectra without
    reporters even in labelled runs, so sampling only the head of the file
    yields false 'unlabelled' verdicts. Arrays that cannot be decoded with
    the standard library (e.g. numpress) are skipped rather than failing.

    Parameters
    ----------
    mzml_path : str
        mzML file to scan (indexed or plain).
    max_spectra : int
        Size of the reservoir sample of MS2 spectra.

    Returns
    -------
    tuple
        (bool, str) — whether reporter ions were found, plus a detail line.
    """
    import base64
    import random
    import struct
    import zlib
    import xml.etree.ElementTree as ET

    rng = random.Random(1)
    reservoir = []
    total_ms2 = 0
    for _, el in ET.iterparse(mzml_path, events=("end",)):
        if el.tag.endswith("spectrum"):
            mslevel = None
            mz_raw = b""
            mz_is_64bit = True
            for node in el.iter():
                if node.tag.endswith("cvParam"):
                    acc = node.get("accession")
                    if acc == "MS:1000511":
                        mslevel = node.get("value")
            for bda in el.iter():
                if not bda.tag.endswith("binaryDataArray"):
                    continue
                is_mz = False
                is_64bit = True
                raw = b""
                for sub in bda:
                    if sub.tag.endswith("cvParam"):
                        acc = sub.get("accession")
                        if acc == "MS:1000514":
                            is_mz = True
                        elif acc == "MS:1000521":
                            is_64bit = False
                    elif sub.tag.endswith("binary"):
                        txt = sub.text or ""
                        try:
                            raw = zlib.decompress(base64.b64decode(txt))
                        except Exception:
                            try:
                                raw = base64.b64decode(txt)
                            except Exception:
                                raw = b""
                if is_mz:
                    mz_raw = raw
                    mz_is_64bit = is_64bit
            el.clear()
            try:
                is_ms2 = mslevel is not None and int(float(mslevel)) == 2
            except (TypeError, ValueError):
                is_ms2 = False
            if not is_ms2 or not mz_raw:
                continue
            total_ms2 += 1
            item = (mz_raw, mz_is_64bit)
            if len(reservoir) < max_spectra:
                reservoir.append(item)
            else:
                j = rng.randrange(total_ms2)
                if j < max_spectra:
                    reservoir[j] = item

    checked = 0
    hit_spectra = 0
    total_hits = 0
    for mz_raw, is_64bit in reservoir:
        checked += 1
        try:
            fmt = "<%dd" if is_64bit else "<%df"
            size = 8 if is_64bit else 4
            n = len(mz_raw) // size
            mzs = struct.unpack(fmt % n, mz_raw[:n * size])
        except Exception:
            continue
        hits = 0
        for rm in _REPORTER_MZ:
            tol = rm * 20e-6
            for mz in mzs:
                if abs(mz - rm) <= tol:
                    hits += 1
                    break
        total_hits += hits
        if hits >= 3:
            hit_spectra += 1
    detail = (
        f"{hit_spectra}/{checked} sampled MS2 spectra carry reporter-mass "
        f"peaks ({total_hits} reporter-mass peaks in total, {total_ms2} MS2 in file)"
    )
    return hit_spectra >= 3, detail


_ENV_MAP = config.get("env", {})


def sif(yaml_filename: str, rule_name: str = "") -> str:
    """Resolve the SIF container path for a conda env YAML.

    Priority (specific over general, explicit config over filesystem):

    1. ``config["env"][<rule_name>]`` — explicit per-rule mapping
    2. ``config["env"][<yaml_stem>]`` — explicit module-level mapping,
       where ``yaml_stem`` is the YAML filename without extension
       (e.g. ``star.yaml`` -> ``star``)
    3. ``<env_dir>/<rule_name>/<yaml_stem>.sif`` — per-rule container
       directory, used only when the file exists on disk
    4. ``<env_dir>/<module_dir>/<yaml_stem>.sif`` — module-level
       fallback, where ``module_dir`` is ``workflow.basedir``'s basename
       and ``env_dir`` comes from ``config["env"]["env_dir"]``

    Parameters
    ----------
    yaml_filename : str
        The conda YAML filename (same value passed to ``conda:`` in a rule).
    rule_name : str, optional
        Name of the enclosing rule. Enables the per-rule container lookup
        (steps 1 and 3). Empty string disables per-rule resolution.

    Returns
    -------
    str
        Path to the ``.sif`` file.

    Notes
    -----
    Call sites pass the rule name explicitly, e.g.::

        container: sif("star.yaml", "star_align")
    """
    stem = os.path.splitext(os.path.basename(yaml_filename))[0]
    logger.debug(f"stem:{stem}, yaml_filename: {yaml_filename}, rule_name: {rule_name}")
    logger.debug(f"_ENV_MAP: {_ENV_MAP}")

    if rule_name and rule_name in _ENV_MAP:
        return _ENV_MAP[rule_name]

    if stem in _ENV_MAP:
        return _ENV_MAP[stem]

    env_dir = _ENV_MAP.get("env_dir")
    if not env_dir:
        raise ValueError(
            f"SIF path for '{stem}' (rule '{rule_name}') not found in "
            f"config['env'] and no 'env_dir' fallback set. Please add "
            f"'\"{rule_name}\": \"/path/to/{stem}.sif\"' or "
            f"'\"{stem}\": \"/path/to/{stem}.sif\"' or "
            f"'\"env_dir\": \"/path/to/env\"' to the 'env' section of your config."
        )

    if rule_name:
        rule_sif = os.path.join(env_dir, rule_name, f"{stem}.sif")
        if os.path.isfile(rule_sif):
            return rule_sif

    module_dir = os.path.basename(workflow.basedir)
    fallback_sif = os.path.join(env_dir, module_dir, f"{stem}.sif")
    if not os.path.isfile(fallback_sif):
        logger.warning(
            f"sif(): fallback container '{fallback_sif}' (stem '{stem}', rule "
            f"'{rule_name}') does not exist on disk — jobs using it will fail at "
            f"container start. Likely a yaml-stem vs config['env'] key mismatch."
        )
    return fallback_sif



_COMPARISON_CODINGS = ("consecutive", "vs_ref", "all_pairs", "helmert")

# design JSON 只有 v2 一种形状(与 src/common/util/MetaUtil.py::normalize_design
# 同语义;旧的逐组织平铺形状已废弃,解析直接拒收):
#   {groups, comparisons: {<tissue>: {<对比名>: entry}}, overlap?, tests?}
DESIGN_V2_KEYS = ("groups", "comparisons", "overlap", "tests")


def _unwrap_design(design):
    """拆掉 design 文件的单键外壳 {"design": {...}}(样例文件形状)。"""
    if not isinstance(design, dict) or "design" not in design:
        return design
    inner = design.get("design")
    if isinstance(inner, dict) and not [k for k in design
                                        if k != "design"
                                        and not str(k).startswith("_")]:
        return inner
    return design


def design_is_v2(design):
    """形状判别:v2 有顶层 groups/overlap/tests,或 comparisons 按组织嵌套;
    非 v2(逐组织平铺的旧形状)返回 False,由 normalize_design 拒收。"""
    design = _unwrap_design(design)
    if not isinstance(design, dict):
        return False
    if any(k in design for k in ("groups", "overlap", "tests")):
        return True
    cmps = design.get("comparisons")
    if isinstance(cmps, dict) and cmps:
        return all(isinstance(v, dict)
                   and all(isinstance(e, dict) for e in v.values())
                   for v in cmps.values())
    return False


def normalize_design(design):
    """归一化 design(v2 唯一合法形状)→ (scopes, overlap)。

    scopes = {tissue: {groups, comparisons, tests}}:只带该组织 comparisons
    实际引用到的组(组样本同 tissue、tissue = comparisons 嵌套键,由调用方既有的
    scope 校验把关)。overlap 顶层原样透传。旧的逐组织平铺形状直接 raise。
    """
    design = _unwrap_design(design)
    if design is None:
        design = {}
    if not isinstance(design, dict):
        raise ValueError("design: entry must be an object")
    if not design_is_v2(design):
        raise ValueError(
            f"design: 只支持 design v2 形状 {list(DESIGN_V2_KEYS)} —— "
            "groups 平铺全局、comparisons 按组织嵌套 "
            "{<tissue>: {<对比名>: entry}}、顶层 overlap;"
            "旧的逐组织平铺形状 {<tissue>: {groups, comparisons}} 已废弃")

    unknown = [k for k in design if k not in DESIGN_V2_KEYS
               and not str(k).startswith("_")]
    if unknown:
        raise ValueError(
            f"design: unknown top-level key(s) {sorted(unknown)} — design v2 只有 "
            f"{list(DESIGN_V2_KEYS)}(`_` 前缀为注释位);组织写进 "
            "comparisons 的嵌套键,不要再平铺 scope")
    groups = design.get("groups") or {}
    if not isinstance(groups, dict):
        raise ValueError("design.groups: must be an object {组名: [sample_id, ...]}")
    comparisons = design.get("comparisons") or {}
    if not isinstance(comparisons, dict):
        raise ValueError(
            "design.comparisons: must be an object {<tissue>: {<对比名>: entry}}")
    overlap = design.get("overlap") or {}
    if not isinstance(overlap, dict):
        raise ValueError(
            "design.overlap: must be an object {analysis 名: [派生对比串, ...]}")
    tests = design.get("tests")
    scopes = {}
    for tissue, block in comparisons.items():
        if str(tissue).startswith("_"):
            continue
        if not isinstance(block, dict):
            raise ValueError(f"design.comparisons.{tissue}: entry must be an object")
        entries = {k: v for k, v in block.items() if not str(k).startswith("_")}
        if not entries:
            raise ValueError(
                f"design.comparisons.{tissue}: no comparison entry — "
                "每个 tissue 键至少登记一条对比")
        used = []
        for entry in entries.values():
            if not isinstance(entry, dict):
                continue  # 交给对比层报 "entry must be an object"
            names = entry.get("groups")
            if isinstance(names, (list, tuple)):
                for n in names:
                    if isinstance(n, str) and n and n not in used:
                        used.append(n)
        scopes[str(tissue)] = {
            "groups": {n: groups[n] for n in used if n in groups},
            "comparisons": entries,
            "tests": tests,
        }
    return scopes, overlap


def _pairwise_pairs(names, ref, coding):
    """coding → [(派生名, 参照组, 检验组, 参照组列表, 检验组列表)];与 MetaUtil 一致。"""
    if coding == "consecutive":
        return [(f"{names[i]}_vs_{names[i + 1]}", names[i], names[i + 1],
                 [names[i]], [names[i + 1]])
                for i in range(len(names) - 1)]
    if coding == "vs_ref":
        r = ref or names[0]
        return [(f"{r}_vs_{n}", r, n, [r], [n]) for n in names if n != r]
    if coding == "all_pairs":
        return [(f"{names[i]}_vs_{names[j]}", names[i], names[j],
                 [names[i]], [names[j]])
                for i in range(len(names)) for j in range(i + 1, len(names))]
    return [(f"prev_mean_vs_{names[k]}", "prev_mean", names[k],
             list(names[:k]), [names[k]]) for k in range(1, len(names))]


def _derived_keys(registry, comparisons):
    """一个 scope 全部合法派生对比串 `<对比名>.<ref_vs_test>`(容错:坏 entry 跳过)。"""
    keys = set()
    for cname, entry in comparisons.items():
        if str(cname).startswith("_") or not isinstance(entry, dict):
            continue
        names = entry.get("groups") or []
        if (not isinstance(names, (list, tuple)) or len(names) < 2
                or any(n not in registry for n in names)):
            continue
        coding = entry.get("coding") or "consecutive"
        if coding not in _COMPARISON_CODINGS:
            continue
        for dname, *_ in _pairwise_pairs(names, entry.get("ref") or None, coding):
            keys.add(f"{cname}.{dname}")
    return keys


def check_design_overlap(overlap, scopes):
    """校验 design 顶层 overlap 块(analysis → 派生对比串列表)并原样返回。

    每个成员必须解析为本 design 派生出的 `<对比名>.<ref_vs_test>`;失败
    fail fast,错误信息带全部合法派生名。
    """
    overlap = overlap or {}
    legal = set()
    for block in scopes.values():
        legal |= _derived_keys(block.get("groups") or {},
                               block.get("comparisons") or {})
    ordered = sorted(legal)
    checked = {}
    for aname, members in overlap.items():
        if str(aname).startswith("_"):
            continue
        where = f"design.overlap.{aname}"
        if not isinstance(members, (list, tuple)) or not members:
            raise ValueError(
                f"{where}: needs a non-empty list of derived contrast "
                "strings `<对比名>.<ref_vs_test>`")
        bad = [m for m in members
               if not isinstance(m, str) or m not in legal]
        if bad:
            raise ValueError(
                f"{where}: member(s) {bad} are not derived contrasts of this "
                f"design — legal derived contrasts ({len(ordered)}): {ordered}")
        checked[str(aname)] = list(members)
    return checked


def comparison_design(design_source, tissue, view, tissue_samples=None):
    """Expand sample_params.design into per-tissue wire JSON (pure function, no disk writes).

    Parameters
    ----------
    design_source : dict
        Full sample_params.design,design v2 唯一形状:
        {groups(平铺全局), comparisons: {tissue: {对比名: entry}}, overlap?}
        —— tissue 键取自 comparisons 的嵌套键(= 样本 tissue 属性)。
    tissue : str
        Tissue key (samples do not overlap across tissues; group names may
        be reused across tissues).
    view : str
        ``"pairwise"`` — multi-group entries are expanded by coding into
        pairwise group_pairs entries (consumed by pseudobulk-style
        differential analysis; DE has no multi-group object, so the sequence
        must be expanded); ``"native"`` — pairwise entries map to
        group_pairs; multi-group entries with an explicit
        ``coding="vs_ref"`` keep the ordered groups shape as-is (ONE sccoda
        model, first group = baseline; consumed by sccoda stacked bar
        charts); multi-group entries with any other coding
        (consecutive / all_pairs / helmert, the design default is
        consecutive) are expanded into pairwise entries exactly like the
        pairwise view — sccoda then runs one pairwise model per derived
        contrast, honouring the design's coding semantics.
    tissue_samples : dict, optional
        {tissue: [sample_id, ...]}; when provided, verifies that each
        group's samples belong to that tissue.

    Returns
    -------
    dict
        {contrast_key: entry}. In the pairwise view the key is
        ``"{contrast_name}.{derived_name}"`` (derived name =
        ``"{ref}_vs_{test}"`` in every coding; the helmert ref side is a
        synthetic ``prev_mean`` group with samples = the merged
        samples of all preceding groups); in the native view the key is
        the contrast name (2-group entries and explicit ``vs_ref``
        multi-group entries) or ``"{contrast_name}.{derived_name}"``
        (multi-group entries expanded by coding). The key drives output
        naming (da_sccoda_{key}, DEG directories).

    Raises
    ------
    ValueError
        Semantic errors: missing design entry, references to unregistered
        group names, samples shared between groups, samples outside the
        tissue, a multi-group entry with coding=vs_ref whose ref is not
        the first group (native), colliding derived keys, etc.
    """
    if view not in ("pairwise", "native"):
        raise ValueError(f"comparison_design: unknown view {view!r}")
    scopes, overlap = normalize_design(design_source)
    if tissue not in scopes:
        raise ValueError(
            f"comparison_design: sample_params.design has no entry for "
            f"tissue '{tissue}' — available: {sorted(scopes)}")
    block = scopes.get(tissue) or {}
    registry = block.get("groups") or {}
    comparisons = block.get("comparisons") or {}
    gpath = "design.groups"
    cpath = f"design.comparisons.{tissue}"
    if not registry:
        raise ValueError(
            f"comparison_design: {cpath} references no group registered in "
            f"{gpath} — register the group(s) there "
            "(group_name: [sample_id, ...])")


    for gname, samples in registry.items():
        where = f"{gpath}.{gname}"
        if not isinstance(samples, (list, tuple)) or not samples:
            raise ValueError(f"{where}: needs a non-empty sample list")
        if any(not isinstance(s, str) or not s for s in samples):
            raise ValueError(f"{where}: every sample must be a non-empty str")
        if len(set(samples)) != len(samples):
            raise ValueError(f"{where}: duplicate sample in group: {samples}")
        if tissue_samples is not None:
            known = set(tissue_samples.get(tissue) or [])
            outside = [s for s in samples if s not in known]
            if outside:
                raise ValueError(
                    f"{where}: samples not belonging to tissue '{tissue}': "
                    f"{outside}")

    def resolve(names):
        out = []
        for n in names:
            out.extend(registry[n])
        return out

    result = {}
    for cname, entry in comparisons.items():
        if str(cname).startswith("_"):
            continue
        where = f"{cpath}.{cname}"
        if not isinstance(entry, dict):
            raise ValueError(f"{where}: entry must be an object")
        names = entry.get("groups") or []
        if not isinstance(names, (list, tuple)) or len(names) < 2:
            raise ValueError(
                f"{where}: 'groups' needs an ordered list of >= 2 group names")
        if any(not isinstance(n, str) or not n for n in names):
            raise ValueError(f"{where}: every group name must be a non-empty str")
        if len(set(names)) != len(names):
            raise ValueError(f"{where}: duplicate group name in {list(names)}")
        unknown = [n for n in names if n not in registry]
        if unknown:
            raise ValueError(
                f"{where}: groups not registered in {gpath}: "
                f"{unknown}")
        ref = entry.get("ref") or None
        if ref is not None and ref not in names:
            raise ValueError(f"{where}: ref '{ref}' is not one of {list(names)}")
        coding = entry.get("coding") or "consecutive"
        if coding not in _COMPARISON_CODINGS:
            raise ValueError(
                f"{where}: unknown coding {coding!r} — valid: "
                f"{list(_COMPARISON_CODINGS)}")

        seen = {}
        for n in names:
            for s in registry[n]:
                if s in seen:
                    raise ValueError(
                        f"{where}: sample '{s}' claimed by both '{seen[s]}' "
                        f"and '{n}'")
                seen[s] = n

        if view == "native":
            if len(names) == 2:
                ctrl = ref or names[0]
                test = names[1] if ctrl == names[0] else names[0]
                result[cname] = {
                    "control_group_name": ctrl,
                    "experimental_group_name": test,
                    "control_samples": resolve([ctrl]),
                    "experimental_samples": resolve([test]),
                }
            elif coding == "vs_ref":
                if ref is not None and ref != names[0]:
                    raise ValueError(
                        f"{where}: multi-group entry with coding=vs_ref "
                        f"goes to sccoda as ONE model (first column is the "
                        f"baseline) so ref must be the first group — got "
                        f"ref='{ref}', first='{names[0]}'; to compare "
                        f"against a different baseline, use consecutive / "
                        f"all_pairs / helmert codings instead (they expand "
                        f"into pairwise runs)")
                result[cname] = {
                    "groups": [{"name": n, "samples": resolve([n])}
                               for n in names],
                }
            else:
                for dname, ctrl, test, ctrl_names, test_names in (
                        _pairwise_pairs(names, ref, coding)):
                    key = f"{cname}.{dname}"
                    if key in result:
                        raise ValueError(
                            f"{cpath}: derived contrast '{key}' collides "
                            f"with an earlier entry — rename the contrast or "
                            f"the group to resolve the duplicate derived "
                            f"contrast")
                    result[key] = {
                        "control_group_name": ctrl,
                        "experimental_group_name": test,
                        "control_samples": resolve(ctrl_names),
                        "experimental_samples": resolve(test_names),
                    }
            continue

        pairs = _pairwise_pairs(names, ref, coding)

        for dname, ctrl, test, ctrl_names, test_names in pairs:
            key = f"{cname}.{dname}"
            if key in result:
                raise ValueError(
                    f"{cpath}: derived contrast '{key}' collides "
                    f"with an earlier entry — rename the contrast or the "
                    f"group to resolve the duplicate derived contrast")
            result[key] = {
                "control_group_name": ctrl,
                "experimental_group_name": test,
                "control_samples": resolve(ctrl_names),
                "experimental_samples": resolve(test_names),
            }
    check_design_overlap(overlap, scopes)
    return result


def write_compare_design(design_source, tissue, view, out_path,
                         tissue_samples=None):
    """comparison_design + write the wire JSON file to disk ({tissue: {contrast: entry}}).

    Returns out_path (matching the compare_design.json convention used by
    the sccoda assembly).
    """
    import json
    design = comparison_design(design_source, tissue, view,
                              tissue_samples=tissue_samples)
    with open(out_path, "w") as f:
        json.dump({tissue: design}, f, indent=2, ensure_ascii=False)
    return out_path


def parse_unit_alias(path):
    """unit_alias.tsv -> {(counter, tissue, alias_contrast): canonical_contrast}.

    The map lists shared-anchor contrasts (one contrast registered under
    several comparison keys) so downstream rules reuse the canonical unit's
    outputs instead of recomputing identical results. Missing file = empty
    map (no aliasing).
    """
    out = {}
    if not path or not os.path.isfile(path):
        return out
    with open(path) as fh:
        for ln in fh:
            if not ln.strip() or ln.startswith("counter"):
                continue
            counter, tissue, alias, canonical = ln.rstrip("\n").split("\t")
            out[(counter, tissue, alias)] = canonical
    return out


def design_comparisons(design_source, organism_samples=None):
    """sample_params.design -> {organism: {contrast_name: entry}} (pairwise-expanded).

    The entry shape matches DESeq2 group_pairs; the contrast name is
    "{control_group_name}_vs_{experimental_group_name}" (same name and shape
    as the node.py outbound registration); sample names are restored to
    display names (the |data_type suffix of samples_dict keys is stripped);
    the organism is taken from the first sample on the test side
    (organism_samples registry), falling back to "UNKNOWN" when unregistered.
    Multi-group entries are expanded by coding; colliding derived keys raise
    an error.
    """
    scopes, _ = normalize_design(design_source)
    result = {}
    for scope in scopes:
        for entry in comparison_design(design_source, scope, "pairwise").values():
            exp_samples = entry["experimental_samples"]
            org = "UNKNOWN"
            for o, ids in (organism_samples or {}).items():
                if exp_samples and exp_samples[0] in ids:
                    org = o
                    break
            out = {
                "control_group_name": entry["control_group_name"],
                "experimental_group_name": entry["experimental_group_name"],
                "control_samples": [s.split("|", 1)[0]
                                    for s in entry["control_samples"]],
                "experimental_samples": [s.split("|", 1)[0] for s in exp_samples],
            }
            name = (f"{out['control_group_name']}"
                    f"_vs_{out['experimental_group_name']}")
            bucket = result.setdefault(org, {})
            if name in bucket and bucket[name] != out:
                raise ValueError(
                    f"design_comparisons: derived contrast '{name}' collides "
                    "across entries/scopes — rename the contrast or the "
                    "group to resolve the duplicate derived contrast")
            bucket[name] = out
    return result