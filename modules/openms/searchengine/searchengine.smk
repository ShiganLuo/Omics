include: "../../common/common.smk"
comet = config.get("Procedure", {}).get("comet") or "CometAdapter"
msgf = config.get("Procedure", {}).get("msgf") or "MSGFPlusAdapter"
sage = config.get("Procedure", {}).get("sage") or "SageAdapter"

outdir = config.get("outdir") or "output"
logdir = config.get("logdir") or "logs"
samples = config.get("samples", [])
mzML_dir = config.get("mzML_dir", "data/mzml")
decoy_dir = config.get("decoy_dir", "data/decoy_database")


_engine_comet = config.get("Params", {}).get("search_engine", {}).get("search_engine_comet", {}).get("engine", "comet")
_engine_msgf = config.get("Params", {}).get("search_engine", {}).get("search_engine_msgf", {}).get("engine", "msgf")
_engine_sage = config.get("Params", {}).get("search_engine", {}).get("search_engine_sage", {}).get("engine", "sage")

decoy_fasta = config.get("genome", {}).get("decoy_fasta")

def get_input_for_search_engine(wildcards):
    in_dict = {}
    in_dict["mzml"] = mzML_dir + f"/{wildcards.sample_id}/{wildcards.sample_id}.mzML"
    if decoy_fasta and os.path.exists(decoy_fasta):
        in_dict["fasta"] = decoy_fasta
    else:
        in_dict["fasta"] = decoy_dir + "/genome_decoy.fasta"
    return in_dict
        

_MOD_DEFAULTS = {
    "tmt": ["Carbamidomethyl (C)"],
    "lfq": ["Carbamidomethyl (C)"],
    "dia": ["Carbamidomethyl (C)"],
}
_VAR_MOD_DEFAULTS = {
    "tmt": ["TMTpro (N-term)", "TMTpro (K)", "Oxidation (M)"],
    "lfq": ["Oxidation (M)"],
    "dia": ["Oxidation (M)"],
}
_LABEL_TOKENS = ("tmt", "itraq")

def _normalize_label_mods(fixed, variable, method):
    """Force isobaric label mods into the variable-modification list, first.

    Ordering matters: when another variable mod (e.g. Oxidation (M)) is
    listed BEFORE the N-terminal label mod, CometAdapter silently drops the
    label mod and the search degrades to a no-label control (verified:
    13/40 known PSMs recovered with the label mod first vs 0/40 otherwise).
    """
    fixed = [str(m) for m in (fixed or [])]
    variable = [str(m) for m in (variable or [])]
    moved = [m for m in fixed if any(t in m.lower() for t in _LABEL_TOKENS)]
    if moved:
        fixed = [m for m in fixed if m not in moved]
        variable += [m for m in moved if m not in variable]
        logger.warning(
            "[search_engine] isobaric label mods must be VARIABLE for Comet "
            f"(fixed ones are silently ignored): moved {moved} to "
            "variable_modifications"
        )
    if method == "tmt" and not any(
        t in m.lower() for t in _LABEL_TOKENS for m in fixed + variable
    ):
        variable += ["TMTpro (N-term)", "TMTpro (K)"]
        logger.warning(
            "[search_engine] quantification_method='tmt' but no label mods "
            "configured: adding TMTpro (N-term)/(K) as variable modifications"
        )
    label = [m for m in variable if any(t in m.lower() for t in _LABEL_TOKENS)]
    other = [m for m in variable if m not in label]
    return fixed, label + other

_quant_method = (config.get("Params", {}).get("workflow", {}).get("quantification_method") or "").lower()

_fixed_comet, _variable_comet = _normalize_label_mods(
    config.get("Params", {}).get("search_engine", {}).get("comet", {}).get("search_engine_comet", {}).get("fixed_modifications", _MOD_DEFAULTS.get(_quant_method, ["Carbamidomethyl (C)"])),
    config.get("Params", {}).get("search_engine", {}).get("comet", {}).get("search_engine_comet", {}).get("variable_modifications", _VAR_MOD_DEFAULTS.get(_quant_method, ["Oxidation (M)"])),
    _quant_method,
)
_fixed_msgf, _variable_msgf = _normalize_label_mods(
    config.get("Params", {}).get("search_engine", {}).get("msgf", {}).get("search_engine_msgf", {}).get("fixed_modifications", _MOD_DEFAULTS.get(_quant_method, ["Carbamidomethyl (C)"])),
    config.get("Params", {}).get("search_engine", {}).get("msgf", {}).get("search_engine_msgf", {}).get("variable_modifications", _VAR_MOD_DEFAULTS.get(_quant_method, ["Oxidation (M)"])),
    _quant_method,
)
_fixed_sage, _variable_sage = _normalize_label_mods(
    config.get("Params", {}).get("search_engine", {}).get("sage", {}).get("search_engine_sage", {}).get("fixed_modifications", _MOD_DEFAULTS.get(_quant_method, ["Carbamidomethyl (C)"])),
    config.get("Params", {}).get("search_engine", {}).get("sage", {}).get("search_engine_sage", {}).get("variable_modifications", _VAR_MOD_DEFAULTS.get(_quant_method, ["Oxidation (M)"])),
    _quant_method,
)
_expect_comet = any("tmt" in str(m).lower() or "itraq" in str(m).lower() for m in list(_fixed_comet) + list(_variable_comet))
_expect_msgf = any("tmt" in str(m).lower() or "itraq" in str(m).lower() for m in list(_fixed_msgf) + list(_variable_msgf))
_expect_sage = any("tmt" in str(m).lower() or "itraq" in str(m).lower() for m in list(_fixed_sage) + list(_variable_sage))

def _assert_label_matches_data(mzml_path, fixed_mods, variable_mods, expect_reporters):
    """Fail when isobaric label mods are configured but spectra carry no reporters."""
    if not expect_reporters:
        return
    has_reporters, detail = check_reporter_ions(str(mzml_path))
    if not has_reporters:
        raise ValueError(
            f"isobaric label modifications ({fixed_mods + variable_mods}) are "
            f"configured but {mzml_path} shows no TMT/iTRAQ reporter ions "
            f"({detail}). The spectra are NOT isobarically labelled: set "
            f"Params.workflow.quantification_method to 'lfq' (or provide "
            f"fixed_modifications without label mods) — searching labelled "
            f"peptide masses against unlabelled spectra yields only noise."
        )

rule search_engine_comet:
    input:
        unpack(get_input_for_search_engine)
    output:
        idxml = outdir + "/{sample_id}/{sample_id}_comet.idXML"
    log:
        logdir + "/{sample_id}/search_engine_comet.log"
    threads: rule_res("search_engine_comet").get("threads", 4)
    benchmark: logdir + "/{sample_id}/search_engine_comet.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "search_engine_comet", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "../openms.yaml"
    container:
        sif("../openms.yaml", "search_engine_comet")
    params:
        comet = comet,
        engine = _engine_comet,
        precursor_mass_tolerance = config.get("Params", {}).get("search_engine", {}).get("comet", {}).get("search_engine_comet", {}).get("precursor_mass_tolerance", 20),
        fragment_mass_tolerance = config.get("Params", {}).get("search_engine", {}).get("comet", {}).get("search_engine_comet", {}).get("fragment_mass_tolerance", 0.02),
        fragment_bin_offset = config.get("Params", {}).get("search_engine", {}).get("comet", {}).get("search_engine_comet", {}).get("fragment_bin_offset", 0),
        unmatched_action = config.get("Params", {}).get("search_engine", {}).get("comet", {}).get("search_engine_comet", {}).get("unmatched_action", "remove"),
        fixed_modifications = _fixed_comet,
        variable_modifications = _variable_comet
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("search_engine_comet",log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start Comet search (engine={params.engine}) for sample {wildcards.sample_id} at {current_time}")
            _assert_label_matches_data(input.mzml, _fixed_comet, _variable_comet, _expect_comet)
            script = receipt_script(f"comet_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/comet.sh")
            cmd = [
                params.comet,
                "-in", input.mzml,
                "-out", output.idxml,
                "-database", input.fasta,
                "-threads", str(threads),
                "-precursor_mass_tolerance", str(params.precursor_mass_tolerance),
                "-fragment_mass_tolerance", str(params.fragment_mass_tolerance),
                "-fragment_bin_offset", str(params.fragment_bin_offset)
            ]
            if params.unmatched_action:
                cmd += ["-PeptideIndexing:unmatched_action", str(params.unmatched_action)]
            for mod in params.fixed_modifications:
                cmd += ["-fixed_modifications", str(mod)]
            for mod in params.variable_modifications:
                cmd += ["-variable_modifications", str(mod)]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"rule search_engine_comet was call failed,error: {e}")
            raise RuntimeError(f"rule search_engine_comet was call failed,error: {e}")
        

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"Comet search (engine={params.engine}) for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule search_engine_msgf:
    input:
        unpack(get_input_for_search_engine)
    output:
        idxml = outdir + "/{sample_id}/{sample_id}_msgf.idXML"
    log:
        logdir + "/{sample_id}/search_engine_msgf.log"
    threads: rule_res("search_engine_msgf").get("threads", 4)
    benchmark: logdir + "/{sample_id}/search_engine_msgf.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "search_engine_msgf", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "../openms.yaml"
    container:
        sif("../openms.yaml", "search_engine_msgf")
    params:
        msgf = msgf,
        engine = _engine_msgf,
        precursor_mass_tolerance = config.get("Params", {}).get("search_engine", {}).get("msgf", {}).get("search_engine_msgf", {}).get("precursor_mass_tolerance", 20),
        fragment_mass_tolerance = config.get("Params", {}).get("search_engine", {}).get("msgf", {}).get("search_engine_msgf", {}).get("fragment_mass_tolerance", 0.02),
        isotope_error_range = config.get("Params", {}).get("search_engine", {}).get("msgf", {}).get("search_engine_msgf", {}).get("isotope_error_range", "0,1")
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("search_engine_msgf",log_file = log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start MSGF+ search (engine={params.engine}) for sample {wildcards.sample_id} at {current_time}")
            _assert_label_matches_data(input.mzml, _fixed_msgf, _variable_msgf, _expect_msgf)
            script = receipt_script(f"msgf_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/msgf.sh")
            cmd = [
                params.msgf,
                "-in", input.mzml,
                "-out", output.idxml,
                "-database", input.fasta,
                "-threads", str(threads),
                "-precursor_mass_tolerance", str(params.precursor_mass_tolerance),
                "-fragment_mass_tolerance", str(params.fragment_mass_tolerance),
                "-isotope_error_range", params.isotope_error_range
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"rule search_engine_msgf was call failed,error: {e}")
            raise RuntimeError(f"rule search_engine_msgf was call failed,error: {e}")

        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"MSGF+ search (engine={params.engine}) for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
rule search_engine_sage:
    input:
        unpack(get_input_for_search_engine)
    output:
        idxml = outdir + "/{sample_id}/{sample_id}_sage.idXML"
    log:
        logdir + "/{sample_id}/search_engine_sage.log"
    threads: rule_res("search_engine_sage").get("threads", 4)
    benchmark: logdir + "/{sample_id}/search_engine_sage.benchmark.tsv",
    resources:
        mem_mb = lambda wildcards, input, attempt: rule_res(
            "search_engine_sage", input_size=input_size_mb(input),
            attempt=attempt).get("mem_mb", 32000),
    conda:
        "../openms.yaml"
    container:
        sif("../openms.yaml", "search_engine_sage")
    params:
        sage = sage,
        engine = _engine_sage,
        precursor_mass_tolerance = config.get("Params", {}).get("search_engine", {}).get("sage", {}).get("search_engine_sage", {}).get("precursor_mass_tolerance", 20),
        fragment_mass_tolerance = config.get("Params", {}).get("search_engine", {}).get("sage", {}).get("search_engine_sage", {}).get("fragment_mass_tolerance", 0.02)
    run:
        log_path = str(log)
        open(log_path, 'a').close()
        rule_logger = setup_logger("search_engine_sage",log_file=log_path)
        start_ts = time.time()
        try:
            current_time = time.strftime("%Y%m%d_%H%M%S", time.localtime())
            rule_logger.info(f"Start Sage search (engine={params.engine}) for sample {wildcards.sample_id} at {current_time}")
            _assert_label_matches_data(input.mzml, _fixed_sage, _variable_sage, _expect_sage)
            script = receipt_script(f"sage_{wildcards.sample_id}_{current_time}.sh")
            os.makedirs(os.path.dirname(script), exist_ok=True)
            plain_script = os.path.join(outdir, f"{wildcards.sample_id}/sage.sh")
            cmd = [
                params.sage,
                "-in", input.mzml,
                "-out", output.idxml,
                "-database", input.fasta,
                "-threads", str(threads),
                "-precursor_mass_tolerance", str(params.precursor_mass_tolerance),
                "-fragment_mass_tolerance", str(params.fragment_mass_tolerance)
            ]
            with open(script, "w") as f:
                f.write("#!/bin/bash\nset -euo pipefail\n")
                f.write(" ".join(shlex.quote(str(x)) for x in cmd) + "\n")
            shutil.copyfile(script, plain_script)
            if SCRIPT_ONLY:
                script_only_touch(output)
            else:
                shell(f"bash {plain_script} >> {log_path} 2>&1")
        except Exception as e:
            rule_logger.error(f"rule search_engine_sage was call failed,error: {e}")
            raise RuntimeError(f"rule search_engine_sage was call failed,error: {e}")
        finally:
            elapsed = time.time() - start_ts
            rule_logger.info(f"Sage search (engine={params.engine}) for sample {wildcards.sample_id} finished at "
                             f"{time.strftime('%Y%m%d_%H%M%S', time.localtime())} "
                             f"(elapsed {elapsed:.1f}s)")
