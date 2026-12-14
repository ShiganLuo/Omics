#!/usr/bin/env python3
"""Standalone invocation of a single Omics module.

A module (modules/<name>/) is an independent unit with its own config JSON
(modules/<name>/**/<name>.json), own Snakefile, and its own inputs — it has
nothing to do with a workflow's meta.tsv. This script runs one module
directly:

    python run_module.py --module cutadapt \
        --config modules/cutadapt/cutadapt.json \
        -o /path/to/run_dir -t 8 --sdm apptainer

What it borrows from run.py's design (per request):
    - server-aware path switching: module JSON paths referencing a foreign
      server's Database dir (SERVER_DATABASE_DIR in node.py) are rewritten to
      the current server's;
    - container bind-path auto-collection (run.py::_collect_bind_paths) and
      --singularity-args merging (run.py::_merge_singularity_args);
    - mem_mb auto-detection and conda/apptainer backend handling identical to
      run.py's build_snakemake_cmd().

What it does NOT do: no meta.tsv parsing, no workflow dispatch, no rule-all
DAG of a whole workflow. The module's own Snakefile is the entrypoint and its
config JSON is the sole configuration (edit it, or override keys with dotted
--key.value args).

Target selection: most module Snakefiles have no `rule all` (their first rule
carries wildcards, which snakemake rejects as a default target). Without
--until/--target, this script expands each rule's output paths (evaluated with
outdir bound, wildcards kept as placeholders) and substitutes --samples values
for {sample_id}, passing the concrete files as targets. Use --rules to limit
which rules contribute targets, --until for a rule-level cutoff, or --target
for a single file.

Input convention: module JSONs describe inputs relative to `indir`
(e.g. cutadapt expects indir/<sample>/<sample>_1.fq.gz). Point `indir` at
your data (dotted override or edit the JSON) and `outdir` at the run dir.
"""
from __future__ import annotations

import argparse
import logging
import os
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Any, Dict, List, Optional

ROOT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT_DIR)

from node import (  # noqa: E402
    SERVER_DATABASE_DIR, _detect_current_server_db, _replace_server_paths,
    run_tmp_namespace,
)
from run import (  # noqa: E402
    _cleanup_script_only_placeholders,
    _collect_bind_paths,
    _detect_singularity,
    _detect_total_mem_mb,
    _merge_singularity_args,
    _prefix_forcerun_targets,
    clean_run_temp,
)
from src.common.util.CmdUtil import _run_cmd  # noqa: E402
from src.common.util.SchemaValidatorUtil import SchemaValidator  # noqa: E402
from src.common.util.LogUtil import setup_logger  # noqa: E402
from src.common.util.SchemaValidatorUtil import smart_cast  # noqa: E402

logger = setup_logger("run_module", level=logging.DEBUG)




def parse_args(argv: List[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(__doc__ or "").splitlines()[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("-m","--module", default=None,
                        help="module name; smk/json auto-discovered under "
                             "modules/<name>/. Optional when --snakefile is "
                             "given (module inferred from the path).")
    parser.add_argument("--config", default=None,
                        help="module config JSON (default: auto-discovered "
                             "next to the snakefile)")
    parser.add_argument("--snakefile", default=None,
                        help="module Snakefile override (e.g. "
                             "modules/star/star.smk for the single-genome "
                             "variant instead of the default polygenomes/ one). "
                             "Implies --module (inferred from the path under "
                             "modules/); its sibling <stem>.json is used as "
                             "the config unless --config is given.")
    parser.add_argument("-o", "--outdir", default=None,
                        help="run/output directory (overrides config outdir; "
                             "default: ./<module>_run, redirected to a system "
                             "temp dir when it would land inside the repo)")
    parser.add_argument("--clean-temp", action="store_true",
                        help="clean the run's temp namespace, old-layout tmp "
                             "dirs, and container/tool cache dirs, then exit")
    parser.add_argument("-i", "--indir", default=None,
                        help="input directory (overrides config indir)")
    parser.add_argument("-t", "--threads", type=int, default=8)
    parser.add_argument("--until", default=None,
                        help="stop after this rule (snakemake --until; its "
                             "upstream is built automatically)")
    parser.add_argument("--target", default=None,
                        help="build this output file/rule instead of `all`")
    parser.add_argument("--forcerun", type=str, nargs="+", default=None,
        help="force re-run specific rules or files; a bare RULE name runs ALL "
             "jobs of that rule (wildcards filled automatically when no "
             "--target is given), format: RULE, RULE:wildcard=value, or "
             "/path/to/file, e.g. --forcerun function_pseudobulk_set_locus_overview")
    parser.add_argument("--forcerun-downstream", type=str, nargs="+",
        default=None,
        help="force re-run these rules/files AND continue through their "
             "downstream dependents (the whole module runs unless --target "
             "scopes it; unlike --forcerun which stops at the named rules)")
    parser.add_argument("--samples", nargs="+", default=None,
                        help="sample_id wildcard values; expands the module's "
                             "per-sample rules into concrete targets so a "
                             "module without `rule all` is runnable directly")
    parser.add_argument("--rules", nargs="+", default=None,
                        help="restrict to these rule(s) (module-local names); "
                             "default: every wildcarded per-sample rule")
    parser.add_argument("--genome", default=None,
                        help="restrict to this genome wildcard value")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--list-rules", action="store_true",
                        help="list the module's rules and exit")
    parser.add_argument("--sdm", action="store_const", const="apptainer", default=None,
                        help="apptainer SIF backend (recommended)")
    parser.add_argument("--conda-prefix", default=None)
    parser.add_argument("--conda-frontend", choices=["conda", "mamba"], default="mamba")
    parser.add_argument("--singularity-args", default=None)
    parser.add_argument("--rerun-trigger", nargs="+",
                        default=["code", "input", "mtime", "params", "software-env"])
    parser.add_argument("--mem-mb", type=int, default=None, dest="mem_mb")
    parser.add_argument("--no-schema-validate", dest="schema_validate",
                        action="store_false", default=True,
                        help="skip module config schema validation")
    parser.add_argument("--snakemake-args", nargs=argparse.REMAINDER, default=[])
    parser.add_argument("--test", nargs="?", const="dag", default=None,
                        choices=["dag", "shell"], metavar="MODE",
                        help="test mode with built-in fixtures; module via -m: "
                             "dag = only build the DAG; shell = execute "
                             "run-block code and write each rule's shell "
                             "receipt without running tools. Default MODE: dag")
    parser.add_argument("--log", default=None)
    args, unknown = parser.parse_known_args(argv)
    extra: Dict[str, Any] = {}
    i = 0
    while i < len(unknown):
        arg = unknown[i]
        if arg.startswith("--"):
            key = arg[2:]
            if "=" in key:
                k, v = key.split("=", 1)
                extra[k] = v
            else:
                if i + 1 < len(unknown) and not unknown[i + 1].startswith("--"):
                    extra[key] = unknown[i + 1]
                    i += 1
                else:
                    extra[key] = True
        i += 1
    args.extra_args = extra
    return args


def discover_module_files(module: str,
                          snakefile_override: Optional[str] = None) -> tuple[str, str]:
    """Locate (snakefile, config_json) for a module.

    Default snakefile: modules/<m>/**/<m>.smk, preferring polygenomes/ (the
    variant every multi-genome subworkflow imports); the module-root copy is
    the single-genome legacy variant. With --snakefile, that exact file is
    used instead.

    The config JSON travels WITH the snakefile: sibling <stem>.json in the
    same directory (polygenomes/star.smk -> polygenomes/star.json,
    star.smk -> star.json). Only --config overrides this binding.
    """
    module_dir = os.path.join(ROOT_DIR, "modules", module)
    if not os.path.isdir(module_dir):
        raise SystemExit(f"Module not found: {module_dir}")

    if snakefile_override:
        snakefile = os.path.normpath(os.path.join(ROOT_DIR, snakefile_override)) \
            if not os.path.isabs(snakefile_override) else snakefile_override
        if not os.path.isfile(snakefile):
            raise SystemExit(f"--snakefile not found: {snakefile}")
        stem = os.path.splitext(os.path.basename(snakefile))[0]
        sibling_json = os.path.join(os.path.dirname(snakefile), f"{stem}.json")
        config = sibling_json if os.path.isfile(sibling_json) else None
        if config is None:
            raise SystemExit(
                f"No config JSON next to {snakefile} "
                f"(expected {sibling_json}); pass --config explicitly.")
        return snakefile, config

    def _includes_resolve(smk: str) -> bool:
        """True when every include: in the smk resolves to an existing file."""
        base = os.path.dirname(smk)
        for inc in re.findall(r'^include:\s*["\']([^"\']+)', open(smk).read(), re.M):
            if not os.path.isfile(os.path.normpath(os.path.join(base, inc))):
                return False
        return True

    def _all_smks() -> List[str]:
        hits: List[str] = []
        for root, _dirs, files in os.walk(module_dir):
            for f in files:
                if f.endswith(".smk"):
                    hits.append(os.path.join(root, f))
        return sorted(hits, key=len)

    def _pick(candidates: List[str]) -> Optional[str]:
        for h in candidates:
            if "polygenomes" in h and _includes_resolve(h):
                return h
        for h in candidates:
            if _includes_resolve(h):
                return h
        return None

    module_base = os.path.basename(module)
    exact = [h for h in _all_smks() if os.path.basename(h) == f"{module_base}.smk"]
    chosen = _pick(exact)
    if chosen is None:
        # no exact-name smk resolves (e.g. fibertools: only polygenomes/fibertools.smk
        # exists but its include path is broken) — fall back to the module's other
        # entry-point smks (fibertools_prepare.smk / fibertools_analysis.smk).
        def _same_module(basename: str) -> bool:
            stem = os.path.splitext(basename)[0]
            norm = lambda s: s.replace("-", "_")
            return (norm(stem).startswith(norm(module_base) + "_")
                    or norm(stem) == norm(module_base))

        others = [h for h in _all_smks() if _same_module(os.path.basename(h))]
        chosen = _pick(others)
        if chosen is None:
            raise SystemExit(
                f"No runnable {module}*.smk under {module_dir}: "
                f"all candidates have unresolvable include paths.")
    snakefile = chosen
    stem = os.path.splitext(os.path.basename(snakefile))[0]
    config = os.path.join(os.path.dirname(snakefile), f"{stem}.json")
    if not os.path.isfile(config):
        raise SystemExit(f"Config not found next to snakefile: {config}")
    return snakefile, config


def load_module_config(config_path: str, module: str) -> Dict[str, Any]:
    """Load the module JSON with run.py-parity fixes.

    - server database path migration (node.py helpers)
    - ROOT_DIR + env: guarantee `env.env_dir` so sif() resolves SIFs even when
      the module JSON lacks an env section
    """
    import json
    with open(config_path, "r", encoding="utf-8") as f:
        cfg: Dict[str, Any] = json.load(f)

    cfg["ROOT_DIR"] = ROOT_DIR

    env = cfg.setdefault("env", {})
    if not env.get("env_dir"):
        for db_dir in SERVER_DATABASE_DIR.values():
            candidate = os.path.join(db_dir, "env")
            if os.path.isdir(candidate):
                env["env_dir"] = candidate
                break
    env_dir = env.get("env_dir")
    if env_dir:
        module_root = os.path.join(ROOT_DIR, "modules", module)
        for root, _dirs, files in os.walk(module_root):
            for fname in files:
                if fname.endswith(".yaml"):
                    stem = os.path.splitext(fname)[0]
                    env.setdefault(stem, os.path.join(env_dir, module, f"{stem}.sif"))

    current_db = _detect_current_server_db()
    if current_db is not None:
        foreign_dirs = sorted(
            (d for d in SERVER_DATABASE_DIR.values() if d != current_db),
            key=len, reverse=True,
        )
        if foreign_dirs:
            _replace_server_paths(cfg, foreign_dirs, current_db)
    return cfg


def apply_overrides(cfg: Dict[str, Any], extra: Dict[str, Any]) -> None:
    """Apply dotted --key.value overrides (smart_cast, like run.py).

    Comma-separated values become lists: --genome_paired_samples.GRCm39=S1,S2
    """
    for key, value in extra.items():
        if isinstance(value, str) and "," in value:
            value = value.split(",")
        if "." in key:
            d = cfg
            keys = key.split(".")
            for k in keys[:-1]:
                d = d.setdefault(k, {})
            leaf = keys[-1]
            samples_context = any("sample" in k for k in keys[:-1]) or \
                re.search(r"samples?(_\w+)?$", leaf)
            if isinstance(value, str) and samples_context:
                value = [value]
            d[leaf] = smart_cast(value)
        else:
            cfg[key] = smart_cast(value)


RULE_RE = re.compile(r"rule\s+(\w+)\s*:(.*?)(?=\nrule\s|\Z)", re.S)


class _Wildcards:
    """Duck-typed wildcards for eval(): attribute access returns '{name}'."""

    def __getattr__(self, name: str) -> str:
        return "{" + name + "}"


def _expand(pattern: str, **kwargs) -> List[str]:
    """snakemake expand() 的最小等价(笛卡尔积 + {name} 替换),供输出表达式
    求值使用;通配符格式符等高级语义不支持,不影响目标展开。"""
    import itertools
    keys = list(kwargs)
    value_lists = [kwargs[k] if isinstance(kwargs[k], (list, tuple))
                   else [kwargs[k]] for k in keys]
    out = []
    for combo in itertools.product(*value_lists):
        p = pattern
        for k, v in zip(keys, combo):
            p = p.replace("{" + k + "}", str(v))
        out.append(p)
    return out or [pattern]


def _module_source(snakefile: str, _seen: Optional[set] = None) -> str:
    """模块 .smk 的模块级源码:include: 按文本语义展开(相对被包含文件解析),
    rule/checkpoint 体剔除,只留全局区(config 读取、指令派生名、input 函数),
    供 _module_namespace 逐节点执行。"""
    seen: set = _seen if _seen is not None else set()
    path = os.path.abspath(snakefile)
    if path in seen:
        return ""
    seen.add(path)
    out_lines: List[str] = []
    in_rule = False
    skip_block = False
    with open(path, encoding="utf-8") as f:
        for line in f.read().splitlines(keepends=True):
            if in_rule:
                if line.strip() == "" or line.lstrip().startswith("#") \
                        or line[:1] in (" ", "\t"):
                    continue
                in_rule = False
            if skip_block:
                # module-level directive body (wildcard_constraints: ...)
                if line.strip() == "" or line[:1] in (" ", "\t"):
                    continue
                skip_block = False
            inc = re.match(r"^include\s*:\s*[\"']([^\"']+)[\"']", line)
            if inc:
                for base in (os.path.dirname(path), ROOT_DIR):
                    cand = os.path.normpath(os.path.join(base, inc.group(1)))
                    if os.path.isfile(cand):
                        chunk = _module_source(cand, seen)
                        out_lines.append(chunk if chunk.endswith("\n") else chunk + "\n")
                        break
                continue
            if re.match(r"^(rule|checkpoint)\s+\w+\s*:", line):
                in_rule = True
                continue
            if re.match(r"^(wildcard_constraints|localrules|ruleorder|report|"
                        r"group|order|prefix|tabu|cache|profile|"
                        r"containerized|conda_env)\s*:", line):
                skip_block = True
                continue
            out_lines.append(line)
    return "".join(out_lines)


def _module_namespace(snakefile: str, config: Dict[str, Any]) -> Dict[str, Any]:
    """输出表达式求值用的模块全局命名空间:按文本顺序逐节点执行模块级源码
    (include 链先展开),派生名(_out_suffix、expand 列表)与 common.smk 助手
    (maybe_temp、_require)和 parse 期同义。单节点失败只跳过该节点。"""
    ns: Dict[str, Any] = {"config": config, "os": os, "expand": _expand}
    try:
        import ast
        tree = ast.parse(_module_source(snakefile))
    except Exception as e:  # noqa: BLE001 — 无法解析则退回无全局(旧行为)
        logger.debug("module globals not evaluable for %s: %s", snakefile, e)
        return ns
    for node in tree.body:
        try:
            exec(compile(ast.Module(body=[node], type_ignores=[]),
                         snakefile, "exec"), ns)
        except Exception:  # noqa: BLE001 — 单节点失败不拖垮其余全局
            continue
    return ns


def _eval_output_exprs(body: str, outdir: str,
                       config: Optional[Dict[str, Any]] = None,
                       module_globals: Optional[Dict[str, Any]] = None) -> List[str]:
    """Evaluate a rule's output: entries with outdir bound; wildcards stay as
    '{name}' placeholders via a duck-typed wildcards object. Module-level
    derived names resolve through module_globals; config carries the real
    effective config so config.get() in output exprs matches parse time."""
    exprs: List[str] = []
    env: Dict[str, Any] = dict(module_globals or {})
    env.update({"outdir": outdir, "wildcards": _Wildcards(), "os": os,
                "config": config or {},
                "directory": lambda x: x, "protected": lambda x: x,
                "ancient": lambda x: x, "temp": lambda x: x,
                "touch": lambda x: x, "report": lambda x: x})
    payload = re.sub(r"^\s*output:\s*", "", body)
    for stmt in _split_output_stmts(payload):
        stmt = stmt.strip().rstrip(",")
        if not stmt:
            continue
        if re.match(r"^\w+\s*=\s*", stmt):
            stmt = re.sub(r"^\w+\s*=\s*", "", stmt)
        try:
            value = eval(stmt, env)
            if isinstance(value, (list, tuple)):
                exprs.extend(str(v) for v in value)
            else:
                exprs.append(str(value))
        except Exception:  # noqa: BLE001 — complex expressions are skipped
            continue
    return exprs


def _split_output_stmts(payload: str) -> List[str]:
    """Split output entries on top-level commas (respecting quotes/brackets)."""
    stmts: List[str] = []
    depth = 0
    quote = None
    cur = []
    for ch in payload:
        if quote:
            cur.append(ch)
            if ch == quote:
                quote = None
            continue
        if ch in "\"'":
            quote = ch
            cur.append(ch)
            continue
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        elif ch == "," and depth == 0:
            stmts.append("".join(cur))
            cur = []
            continue
        cur.append(ch)
    if cur:
        stmts.append("".join(cur))
    return stmts


WRAPPER_TEMPLATE = """# Auto-generated by run_module.py — include the module as-is and add the
# missing wildcard-free default target. The module smk is NOT modified.
include: "{snakefile}"

rule all:
    input:
{inputs}
"""


def default_targets(snakefile: str, config_path: str, outdir: str,
                    samples: List[str], rules: Optional[List[str]],
                    sample_genomes: Optional[Dict[str, List[str]]] = None,
                    args_genome: Optional[str] = None) -> List[str]:
    """Concrete output patterns for the module's terminal rules.

    Collects each rule's output expressions (evaluated with outdir bound,
    wildcards kept as '{name}' placeholders); per-sample patterns expand to one
    pattern per sample. These become the wrapper's `rule all` inputs — snakemake
    resolves them at DAG-build time with real wildcard values, so input
    functions see concrete wildcards (unlike positional-file targets).
    """
    text = open(snakefile).read()
    genome_values = _genome_values_from_config(config_path)
    import json
    try:
        with open(config_path) as f:
            config = json.load(f)
    except Exception:  # noqa: BLE001 — 配置不可读时按空配置求值
        config = {}
    module_globals = _module_namespace(snakefile, config)
    patterns: List[str] = []
    panel_inputs: List[str] = []
    for m in RULE_RE.finditer(text):
        rule, body = m.group(1), m.group(2)
        if rules and rule not in rules:
            continue
        out_m = re.search(r"\boutput:\s*(.*?)(?=\n\s{4}\w+:|\Z)", body, re.S)
        if not out_m:
            # input-only panel rule (<mod>_result): its concrete inputs ARE the
            # deliverables, kept as a fallback for modules whose rules are all
            # wildcarded beyond sample_id/genome (e.g. {analysis} panels).
            in_m = re.search(r"\binput:\s*(.*?)(?=\n\s{4}\w+:|\Z)", body, re.S)
            if in_m:
                for path in _eval_output_exprs(in_m.group(1), outdir, config,
                                               module_globals):
                    if not re.search(r"\{(\w+)(?:,[^}]*)?\}", path) \
                            and path not in panel_inputs:
                        panel_inputs.append(path)
            continue
        for path in _eval_output_exprs(out_m.group(1), outdir, config,
                                       module_globals):
            wcs = re.findall(r"\{(\w+)(?:,[^}]*)?\}", path)
            if "sample_id" in wcs:
                if not samples:
                    logger.warning("rule %s output needs --samples; skipped", rule)
                    continue
                for s in samples:
                    genomes = sample_genomes.get(s, []) if sample_genomes else genome_values
                    genomes = [g for g in genomes if not args_genome or g == args_genome]
                    if "genome" in wcs:
                        for g in genomes:
                            patterns.append(path
                                            .replace("{sample_id}", s)
                                            .replace("{genome}", g))
                    else:
                        patterns.append(path.replace("{sample_id}", s))
            elif "genome" in wcs:
                for g in genome_values:
                    patterns.append(path.replace("{genome}", g))
            elif not wcs:
                patterns.append(path)
    if not patterns:
        patterns = panel_inputs
    return sorted(set(patterns))


def _genome_values_from_config(config_path: str) -> List[str]:
    """Genome wildcard values: union of genome_paired/single_samples keys,
    restricted to genomes with a real fasta reference when any is configured
    (template placeholders like 'path/to/genome.fa' don't count). Falls back
    to nested `genome.<G>` dict keys — the module-level polygenomes config
    shape carries the genome axis there instead of the subworkflow keys."""
    import json
    with open(config_path) as f:
        cfg = json.load(f)
    values = set()
    for key in ("genome_paired_samples", "genome_single_samples"):
        values.update((cfg.get(key) or {}).keys())
    if not values:
        # 模块级 config 的 genome 轴:值为「标量参数块」的键即 genome 名
        # ({GRCh38: {fasta}},或 {reference: {GRCh38: {fasta}}} 递归下钻)
        def _collect_axis(node: Any) -> None:
            for k, v in (node or {}).items():
                if not isinstance(v, dict):
                    continue
                if v and all(not isinstance(x, dict) for x in v.values()):
                    values.add(k)
                else:
                    _collect_axis(v)

        _collect_axis(cfg.get("genome") or {})

    refs = (cfg.get("genome") or {}).get("references") or {}
    if refs:
        usable = {g for g, ref in refs.items()
                  if isinstance(ref, dict) and ref.get("fasta")
                  and os.path.isfile(ref["fasta"])}
        if usable:
            values &= usable
    return sorted(values)


def _sample_genomes_from_config(config_path: str) -> Dict[str, List[str]]:
    """{sample_id -> [genome, ...]} from genome_paired/single_samples."""
    import json
    with open(config_path) as f:
        cfg = json.load(f)
    mapping: Dict[str, List[str]] = {}
    for key in ("genome_paired_samples", "genome_single_samples"):
        for genome, samples in (cfg.get(key) or {}).items():
            for s in samples or []:
                mapping.setdefault(s, []).append(genome)
    return mapping


def write_wrapper(snakefile: str, patterns: List[str], outdir: str) -> str:
    """Write the wrapper Snakefile with rule all: input: <patterns>.

    Each pattern is emitted as a Python string whose {wildcards} are expanded
    by snakemake's expand() inside rule all — using str.format semantics via
    an f-string so runtime wildcards are already concrete per DAG job.
    """
    wrapper_dir = os.path.join(outdir, ".run_module")
    os.makedirs(wrapper_dir, exist_ok=True)
    wrapper = os.path.join(wrapper_dir, "all.smk")
    lines = []
    for p in patterns:
        escaped = p.replace('"', '\\"')
        lines.append(f'        expand("{escaped}"),')
    body = WRAPPER_TEMPLATE.format(snakefile=snakefile, inputs="\n".join(lines))
    with open(wrapper, "w", encoding="utf-8") as f:
        f.write(body)
    return wrapper


def _enumerate_rule_instances(snakefile: str, config_path: str, rule: str,
                              logger: logging.Logger) -> List[Dict[str, str]]:
    """Enumerate every DAG job of a rule via a dry-run probe (mirrors run.py).

    Runs ``snakemake --dry-run --until R --forcerun R`` against the wrapper
    (its ``rule all`` is the probe's default target) and parses each job
    block's ``wildcards:`` line. Forced jobs are listed even when up to date,
    so all wildcard instances of the rule appear.
    """
    if shutil.which("snakemake") is None:
        raise RuntimeError(
            "snakemake not found on PATH (needed to expand rule targets)")
    probe = [
        "snakemake", "-s", snakefile, "--configfile", config_path,
        "--cores", "1", "--rerun-triggers=mtime", "--dry-run",
        "--until", rule, "--forcerun", rule,
    ]
    probe_cwd = tempfile.mkdtemp(prefix="run_module_probe_")
    try:
        result = subprocess.run(probe, capture_output=True, text=True,
                                cwd=probe_cwd)
    finally:
        shutil.rmtree(probe_cwd, ignore_errors=True)
    out = (result.stdout or "") + "\n" + (result.stderr or "")
    if result.returncode != 0:
        raise RuntimeError(
            f"target expansion probe failed for rule '{rule}' "
            f"(rc={result.returncode}):\n{out[-3000:]}")
    instances: List[Dict[str, str]] = []
    for block in re.findall(rf"(?ms)^rule {re.escape(rule)}:\n(.*?)(?=^\S|\Z)",
                            out):
        inst: Dict[str, str] = {}
        m = re.search(r"(?m)^\s+wildcards: (.*)$", block)
        if m and m.group(1).strip():
            for pair in m.group(1).strip().split(", "):
                key, sep, value = pair.partition("=")
                if not sep or not re.fullmatch(r"\w+", key):
                    raise RuntimeError(
                        f"cannot parse probe wildcards for rule '{rule}': "
                        f"{m.group(1)!r}")
                inst[key] = value
        instances.append(inst)
    if not instances:
        raise ValueError(
            f"rule '{rule}' has no jobs in the current DAG — check the rule "
            f"name (run_module --list-rules) and the module config")
    return instances


def _expand_wildcard_rule_targets(targets: List[str], wf_name: str,
                                  wrapper: str, config_path: str,
                                  logger: logging.Logger) -> List[str]:
    """Expand bare rule names into rule:wildcard=value targets (mirrors run.py).

    Snakemake rejects a wildcarded rule as a CLI target ("Target rules may
    not contain wildcards"), so a bare wildcarded rule name is expanded into
    concrete ``rule:wildcard=value`` specs (one per DAG job of the rule,
    wildcards filled automatically) before it becomes a target. File paths,
    explicit specs, ``all`` and rules without wildcards pass through
    untouched. Order is preserved, duplicates removed.
    """
    if not targets:
        return targets
    expanded: List[str] = []
    for t in targets:
        if (":" in t or "=" in t or "/" in t or t == "all"
                or os.path.exists(t)):
            expanded.append(t)
            continue
        instances = _enumerate_rule_instances(wrapper, config_path, t, logger)
        wildcarded = [inst for inst in instances if inst]
        if not wildcarded:
            expanded.append(t)
            continue
        for inst in wildcarded:
            expanded.append(
                t + ":" + ",".join(
                    f'{k}="{v}"' if "," in v else f"{k}={v}"
                    for k, v in sorted(inst.items())))
        logger.info(
            "[%s] Expanded bare rule '%s' into %d wildcard targets: %s",
            wf_name, t, len(wildcarded), expanded[-len(wildcarded):])
    seen = set()
    deduped = []
    for t in expanded:
        if t not in seen:
            seen.add(t)
            deduped.append(t)
    return deduped


def build_cmd(wrapper: str, config_path: str, args: argparse.Namespace,
              mem_mb: Optional[int],
              cfg: Optional[Dict[str, Any]] = None,
              forcerun: Optional[List[str]] = None,
              forcerun_downstream: Optional[List[str]] = None) -> List[str]:
    """Assemble the snakemake command (mirrors run.py::build_snakemake_cmd).

    *wrapper* is the generated Snakefile that includes the module and defines
    `rule all`; the module smk itself is never modified. *cfg* provides the
    run temp namespace for the container `tmp_dir:/tmp` mapping.
    """
    use_singularity = args.sdm is not None or _detect_singularity(args.snakemake_args)
    cmd = [
        "snakemake", "-s", wrapper,
        "--configfile", config_path,
        "--cores", str(args.threads),
        "--rerun-triggers", *args.rerun_trigger,
    ]
    if mem_mb:
        cmd += ["--resources", f"mem_mb={mem_mb}"]
    if os.environ.get("OMICS_SCRIPT_ONLY", "") == "1":
        pass
        cmd += ["--forceall", "--keep-going"]
    elif args.dry_run:
        pass
    elif not use_singularity:
        if not args.conda_prefix:
            raise SystemExit("--conda-prefix is required when not using --sdm apptainer")
        cmd += ["--conda-prefix", args.conda_prefix, "--use-conda",
                "--conda-frontend", args.conda_frontend]
    else:
        cmd += ["--sdm", "apptainer"]
        singularity_args = _merge_singularity_args(
            _collect_bind_paths(config_path), args.singularity_args,
            tmp_dir=(cfg or {}).get("tmp_dir"),
        )
        if singularity_args:
            cmd += ["--singularity-args", singularity_args]
    if args.dry_run:
        cmd.append("--dry-run")
    if args.list_rules:
        cmd.append("--list-rules")
    if args.until:
        cmd += ["--until", args.until]
    if args.target:
        cmd.append(args.target)
    if forcerun or forcerun_downstream:
        forced = list(forcerun or []) + list(forcerun_downstream or [])
        plain_targets = [t for t in forced if not (":" in t and "=" in t)]
        wildcard_targets = [t for t in forced if ":" in t and "=" in t]
        if forcerun_downstream and not args.target:
            cmd.append("all")
        elif plain_targets and not args.target:
            cmd.extend(plain_targets)
        if plain_targets:
            cmd += ["--forcerun", *plain_targets]
        if wildcard_targets:
            cmd += ["--target-jobs", *wildcard_targets, "--force"]
    cmd += args.snakemake_args
    return cmd


TEST_PATH_INFRA_KEYS = {"indir", "outdir", "logdir", "logdir_combine",
                        "ROOT_DIR", "OUTDIR_ROOT"}


def _is_template_value(v: Any) -> bool:
    """模板占位值(如 'path/to/gtf_file.gtf')视为待填字段,测试模式可替换。"""
    return isinstance(v, str) and v.strip().strip("/").startswith("path/to")


def inject_test_paths(cfg: Dict[str, Any], schema_path: str, test_data: str) -> None:
    """schema 驱动的测试路径注入(测试模式用):空值或 'path/to/...' 模板的
    路径字段(genome.fasta、index 前缀、顶层 gtf 等)用 assests/test/data 下的
    占位补齐,已有真实值优先不覆盖。基础设施键(indir/outdir/logdir/ROOT_DIR
    等)不注入。"""
    if not os.path.isfile(schema_path):
        return
    try:
        gen = SchemaValidator()
        gen._schema_dir = os.path.dirname(schema_path)
        tp = gen.generate_test_paths(test_data, "GRCm39")
        for key, val in tp.items():
            if "." not in key:
                if key in TEST_PATH_INFRA_KEYS:
                    continue
                if not cfg.get(key) or _is_template_value(cfg.get(key)):
                    cfg[key] = val
                continue
            parts = key.split(".")
            node = cfg
            for part in parts[:-1]:
                child = node.get(part)
                if not isinstance(child, dict):
                    if child:
                        break
                    child = {}
                    node[part] = child
                node = child
            else:
                leaf = parts[-1]
                if not node.get(leaf) or _is_template_value(node.get(leaf)):
                    node[leaf] = val
    except Exception as e:
        logger.debug(f"test-path injection skipped: {e}")


def _create_missing_input_placeholders(exc: BaseException,
                                       allowed_roots: List[str]) -> List[str]:
    """从 snakemake 的 MissingInputException 输出解析缺失输入文件并创建空占位
    (测试模式专用)。只创建 allowed_roots 之下的文件,其余跳过并告警,避免在
    仓库目录里落占位垃圾。返回本次创建的路径列表。"""
    cause = getattr(exc, "__cause__", None)
    text = "".join(getattr(cause, attr, "") or ""
                   for attr in ("stderr", "stdout"))
    if "MissingInputException" not in text:
        return []
    missing: List[str] = []
    in_block = False
    for line in text.splitlines():
        stripped = line.strip()
        if stripped.startswith("affected files:"):
            in_block = True
            continue
        if in_block:
            if line[:1] in (" ", "\t") and stripped:
                missing.append(stripped)
            else:
                in_block = False
    roots = [os.path.abspath(r) for r in allowed_roots if r]
    created: List[str] = []
    for m in missing:
        p = m if os.path.isabs(m) else os.path.normpath(os.path.join(ROOT_DIR, m))
        if not any(p == r or p.startswith(r + os.sep) for r in roots):
            logger.warning("missing input outside test roots, not touched: %s", p)
            continue
        d = os.path.dirname(p)
        if d:
            os.makedirs(d, exist_ok=True)
        if not os.path.exists(p):
            open(p, "a").close()
            created.append(p)
    return created


def _run_cmd_with_test_inputs(cmd: List[str], allowed_roots: List[str],
                              max_rounds: int = 5) -> str:
    """测试模式的 snakemake 执行:MissingInputException 时自动创建占位输入后
    重跑,直到 DAG 通过或不再有可建占位(原异常照抛)。"""
    for round_no in range(max_rounds):
        try:
            return _run_cmd(cmd, cwd=ROOT_DIR)
        except RuntimeError as e:
            created = _create_missing_input_placeholders(e, allowed_roots)
            if not created or round_no == max_rounds - 1:
                raise
            logger.info("test input placeholders created (round %d): %d file(s)",
                        round_no + 1, len(created))
    raise RuntimeError("unreachable")


def _test_sample_ids(cfg: Dict[str, Any]) -> List[str]:
    """测试模式的目标样本 ID:优先取模块 config 自己的样本键(兼容 samples
    dict/list 与 pairs dict),没有则回退通用占位名。"""
    ids: List[str] = []
    s = cfg.get("samples")
    if isinstance(s, dict):
        ids = [str(k) for k in s]
    elif isinstance(s, list):
        ids = [str(x) for x in s]
    p = cfg.get("pairs")
    if isinstance(p, dict):
        ids = ids + [str(k) for k in p if str(k) not in ids]
    return ids or ["TestSample1", "TestSample2"]


def infer_module_from_snakefile(snakefile: str) -> str:
    """Module name = the path component right after modules/ in the snakefile
    path. modules/star/polygenomes/star.smk -> star;
    modules/gatk/polygenomes/gatk_prepare.smk -> gatk.
    """
    parts = os.path.normpath(snakefile).split(os.sep)
    if "modules" in parts:
        i = parts.index("modules")
        if i + 1 < len(parts):
            return parts[i + 1]
    raise SystemExit(f"Cannot infer module name from snakefile: {snakefile}")


def _default_outdir_outside_repo(cand: str, module: str) -> str:
    """Redirect a default run dir that would land inside the repo to a temp dir.

    The default ``./<module>_run`` resolves against the CWD; running from the
    repo tree would scatter run dirs into the source tree. An explicit -o or
    config outdir is honored as given.

    Args:
        cand: Resolved default run dir (absolute).
        module: Module name, used for the temp dir prefix.

    Returns:
        cand unchanged when it lies outside the repo, else a fresh system
        temp dir.
    """
    root = os.path.dirname(os.path.abspath(__file__))
    if cand != root and not cand.startswith(root + os.sep):
        return cand
    cand = tempfile.mkdtemp(prefix=f"omics_{module.replace('/', '_')}_run_")
    logger.info(
        "default run dir ./<module>_run would land inside the repo; "
        "using %s instead (pass -o to choose a run dir)", cand)
    return cand


def main(argv: List[str] | None = None) -> None:
    args = parse_args(argv)
    if args.test == "shell":
        if args.dry_run:
            raise SystemExit("--test shell cannot combine with --dry-run")
        os.environ["OMICS_SCRIPT_ONLY"] = "1"
    elif args.test == "dag":
        args.dry_run = True
    if not args.module and not args.snakefile:
        raise SystemExit("--module or --snakefile is required")
    if not args.module:
        sf_abs = args.snakefile if os.path.isabs(args.snakefile) \
            else os.path.normpath(os.path.join(ROOT_DIR, args.snakefile))
        args.module = infer_module_from_snakefile(sf_abs)
        logger.info("module inferred from --snakefile: %s", args.module)
    module = args.module

    snakefile, config_path = discover_module_files(module, args.snakefile)
    logger.info("module=%s snakefile=%s config=%s", module, snakefile, config_path)

    cfg = load_module_config(config_path, module)
    if getattr(args, "config", None):
        import json as _json

        def _deep_merge(base, over):
            for k, v in (over or {}).items():
                if isinstance(v, dict) and isinstance(base.get(k), dict):
                    _deep_merge(base[k], v)
                else:
                    base[k] = v
            return base

        with open(args.config, "r", encoding="utf-8") as f:
            _deep_merge(cfg, _json.load(f))
        logger.info("user config merged: %s", args.config)
    apply_overrides(cfg, args.extra_args)

    schema_path = os.path.splitext(config_path)[0] + ".schema.json"
    schema_errors: List[str] = []
    if args.schema_validate and os.path.isfile(schema_path):
        import json as _json
        schema = _json.load(open(schema_path))
        schema_validator = SchemaValidator()
        schema_validator._schema = schema
        schema_errors = schema_validator.validate(cfg)
        if args.test is not None:
            for e in [e for e in schema_errors
                      if e.startswith("Required field is empty")]:
                logger.info(f"[schema] {e} (test mode: unfilled template, ignored)")
            schema_errors = [e for e in schema_errors
                             if not e.startswith("Required field is empty")]
        if schema_errors:
            for e in schema_errors:
                logger.error(f"[schema] {e}")
            raise SystemExit(
                f"Module config failed schema validation ({schema_path}): "
                f"{len(schema_errors)} error(s). Fix the config or pass "
                "--no-schema-validate to skip.")
    else:
        logger.info("schema validation skipped for %s (no schema file or flag)", schema_path)

    outdir = os.path.abspath(args.outdir or cfg.get("outdir") or f"{module}_run")
    if not args.outdir and not cfg.get("outdir"):
        outdir = _default_outdir_outside_repo(outdir, module)
    if args.outdir or not cfg.get("outdir"):
        cfg["outdir"] = outdir
    if args.indir:
        cfg["indir"] = os.path.abspath(args.indir)
    logdir = cfg.get("logdir") or os.path.join(outdir, "log")
    if not os.path.isabs(logdir):
        logdir = os.path.join(outdir, logdir)
    cfg["logdir"] = logdir
    for key in list(cfg):
        if "logdir" in key and key != "logdir":
            v = cfg.get(key)
            if isinstance(v, str) and v and not os.path.isabs(v):
                cfg[key] = os.path.join(outdir, v)
    # schema-declared logdir-family keys must never fall back to a module's
    # relative default (which snakemake would resolve against the repo root,
    # since the harness runs it with cwd=ROOT_DIR): fill absolute when absent
    # or blank.
    if schema_path and os.path.isfile(schema_path):
        import json as _json
        try:
            with open(schema_path) as fh:
                _schema = _json.load(fh)
        except ValueError:
            _schema = {}

        def _logdir_keys(node):
            if isinstance(node, dict):
                for k, v in node.items():
                    if isinstance(k, str) and "logdir" in k:
                        yield k
                    yield from _logdir_keys(v)

        for key in sorted(set(_logdir_keys(_schema))):
            v = cfg.get(key)
            if isinstance(v, str) and v:
                continue
            cfg[key] = os.path.join(outdir, "log")
    os.makedirs(cfg["outdir"], exist_ok=True)
    os.makedirs(cfg["logdir"], exist_ok=True)
    cfg["OUTDIR_ROOT"] = outdir
    # run temp namespace (temp-space-cleanup-hardening): cfg["tmp_dir"] holds
    # the user-visible root; rules read the run-unique namespace under it.
    tmp_root = cfg.get("tmp_dir") or "/tmp"
    if not os.path.isabs(tmp_root):
        tmp_root = os.path.join(outdir, tmp_root)
    cfg["tmp_root"] = tmp_root
    cfg["tmp_dir"] = run_tmp_namespace(tmp_root, outdir)
    os.makedirs(cfg["tmp_dir"], exist_ok=True)
    if args.clean_temp:
        clean_run_temp(outdir, logger, include_caches=True, legacy_ok=True,
                       cfg=cfg)
        raise SystemExit(0)
    if args.test is not None:
        test_data = os.path.join(ROOT_DIR, "assests", "test", "data")
        if not args.indir and not os.path.isdir(cfg.get("indir") or ""):
            cfg["indir"] = os.path.join(test_data, "fastq")
        if cfg["indir"] == os.path.join(test_data, "fastq"):
            for s in ("TestSample1", "TestSample2"):
                d = os.path.join(cfg["indir"], s)
                os.makedirs(d, exist_ok=True)
                for name in (f"{s}_1.fq.gz", f"{s}_2.fq.gz", f"{s}.single.fq.gz"):
                    p = os.path.join(d, name)
                    if not os.path.exists(p):
                        open(p, "a").close()
        inject_test_paths(cfg, schema_path, test_data)

    import json
    effective_config = os.path.join(outdir, f"{module}.config.json")
    os.makedirs(os.path.dirname(effective_config), exist_ok=True)
    with open(effective_config, "w", encoding="utf-8") as f:
        json.dump(cfg, f, indent=2, ensure_ascii=False)
    logger.info("effective config: %s", effective_config)

    mem_mb = args.mem_mb or _detect_total_mem_mb()

    wrapper = None
    if not args.target and not args.until and not args.list_rules:
        target_samples = args.samples
        if not target_samples and args.test is not None:
            target_samples = _test_sample_ids(cfg)
        patterns = default_targets(snakefile, effective_config, cfg["outdir"],
                                   target_samples, args.rules,
                                   _sample_genomes_from_config(effective_config),
                                   args.genome)
        if not patterns:
            raise SystemExit(
                "No output patterns generated. Pass --samples (for per-sample "
                "rules) and/or --rules to select outputs, or use "
                "--until/--target.")
        wrapper = write_wrapper(snakefile, patterns, cfg["outdir"])
        logger.info("wrapper: %s (patterns: %d)", wrapper, len(patterns))

    forcerun_targets = None
    if args.forcerun:
        prefixed = _prefix_forcerun_targets(args.forcerun, module)
        forcerun_targets = (
            _expand_wildcard_rule_targets(prefixed, module, wrapper,
                                          effective_config, logger)
            if wrapper else prefixed)
    forcerun_downstream_targets = (
        _prefix_forcerun_targets(args.forcerun_downstream, module)
        if args.forcerun_downstream else None)
    cmd = build_cmd(wrapper or snakefile, effective_config, args, mem_mb,
                    cfg=cfg, forcerun=forcerun_targets,
                    forcerun_downstream=forcerun_downstream_targets)
    logger.info("%s", cmd)
    try:
        if args.test is not None:
            test_roots = [outdir, os.path.join(ROOT_DIR, "assests", "test", "data")]
            if cfg.get("indir"):
                test_roots.append(cfg["indir"])
            _run_cmd_with_test_inputs(cmd, test_roots)
        else:
            _run_cmd(cmd, cwd=ROOT_DIR)
    finally:
        if os.environ.get("OMICS_SCRIPT_ONLY", "") == "1":
            _cleanup_script_only_placeholders(outdir)
    # success path only (exceptions propagate): clean the run temp namespace.
    clean_run_temp(outdir, logger, cfg=cfg)


if __name__ == "__main__":
    main()
