#!/usr/bin/env python
"""Ensembl VEP annotation engine (one VCF -> annotated VCF or tab).

Standalone capability module: annotates a VCF with Ensembl VEP using the
offline cache (``--everything --pick --per_gene --offline``) or a custom
GTF/FASTA pair (VEP ``--gtf``/``--fasta`` mode, cache bypassed). Missing
species/assembly caches under the cache root are installed automatically
with ``vep_install -a cf``; the check requires a ``<version>_<assembly>``
subdirectory under ``<cache_root>/<species>``.
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from LogUtil import setup_logger  # noqa: E402

logger = setup_logger("Vep", stream=sys.stdout)

VALID_FORMATS = ("vcf", "tab")


class VEPAnnotator:
    """Offline-cache / custom-GTF Ensembl VEP annotation.

    Parameters
    ----------
    vep_cache_dir : str, optional
        Root directory of the VEP cache (``~`` is expanded).
    species : str, optional
        VEP species name, e.g. ``mus_musculus``.
    assembly : str, optional
        Assembly name as known to the cache, e.g. ``GRCm39``.
    custom_gtf : str, optional
        Sorted, bgzipped, tabix-indexed GTF/GFF for a custom genome; when
        set, VEP runs in ``--gtf`` mode and the cache is bypassed.
    custom_fasta : str, optional
        Genome FASTA matching ``custom_gtf`` (required with it).
    """

    def __init__(self, vep_cache_dir: str = "~/.vep",
                 species: str = "mus_musculus",
                 assembly: str = "GRCm39",
                 custom_gtf: str = None,
                 custom_fasta: str = None):
        self.vep_cache_dir = str(Path(vep_cache_dir).expanduser().resolve())
        self.species = species
        self.assembly = assembly
        self.custom_gtf = custom_gtf
        self.custom_fasta = custom_fasta
        self._vep_release = None
        self._vep_release_checked = False
        os.makedirs(self.vep_cache_dir, exist_ok=True)
        logger.debug(f"VEP cache root: {self.vep_cache_dir}")

    def _run_cmd(self, cmd):
        """Run an external command; log output, raise on failure."""
        logger.info("Running: " + " ".join(cmd))
        if shutil.which(cmd[0]) is None:
            raise RuntimeError(
                f"Command not found: {cmd[0]!r}; install it and put it on $PATH")
        try:
            result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        except subprocess.CalledProcessError as exc:
            logger.error(f"Command failed with exit code {exc.returncode}")
            logger.error(f"STDOUT:\n{exc.stdout or '[empty]'}")
            logger.error(f"STDERR:\n{exc.stderr or '[empty]'}")
            raise RuntimeError(f"Command execution failed: {' '.join(cmd)}") from exc
        if result.stdout:
            logger.debug(f"Command output:\n{result.stdout}")
        return result.stdout

    def vep_annotation_install(self):
        """Download and install the configured species/assembly VEP cache."""
        self._run_cmd([
            "vep_install", "-a", "cf",
            "-s", self.species,
            "-y", self.assembly,
            "-c", self.vep_cache_dir,
        ])

    def vep_release(self):
        """Return the installed VEP cache release (e.g. ``"116"``), or None.

        Parsed from ``vep --help`` (``ensembl-vep : 116.3``); the cache
        version directory prefix is the release (``116_GRCh38``).
        """
        if self._vep_release_checked:
            return self._vep_release
        self._vep_release_checked = True
        try:
            res = subprocess.run(
                ["vep", "--help"], check=False, capture_output=True,
                text=True, timeout=120)
            out = (res.stdout or "") + (res.stderr or "")
        except Exception as exc:
            logger.warning(f"Could not determine VEP release from vep --help: {exc}")
            return None
        match = re.search(r"ensembl-vep\s*:\s*(\d+)\.", out)
        if match:
            self._vep_release = match.group(1)
        else:
            logger.warning(
                "Could not parse ensembl-vep version from vep --help; "
                "cache version will not be checked against the VEP binary")
        return self._vep_release

    def _cache_version_dirs(self):
        """Return ``<version>_<assembly>`` cache dir names for the species."""
        species_cache = Path(self.vep_cache_dir) / self.species
        if not species_cache.is_dir():
            return []
        suffix = f"_{self.assembly}"
        out = []
        for entry in species_cache.iterdir():
            if not entry.is_dir() or not entry.name.endswith(suffix):
                continue
            prefix = entry.name[:-len(suffix)]
            if prefix.isdigit():
                out.append(entry.name)
        return sorted(out)

    def cache_available(self) -> bool:
        """True when the assembly cache matching the VEP release exists."""
        if self.custom_gtf:
            return True
        dirs = self._cache_version_dirs()
        release = self.vep_release()
        if release:
            return f"{release}_{self.assembly}" in dirs
        return bool(dirs)

    def annotate(self, in_vcf: str, outfile: str, result_format: str = "vcf"):
        """Annotate one VCF; output format is ``vcf`` or ``tab``."""
        if result_format not in VALID_FORMATS:
            raise ValueError(
                f"Unsupported VEP output format: {result_format!r}; "
                f"valid: {', '.join(VALID_FORMATS)}")
        if self.custom_gtf:
            if not self.custom_fasta:
                raise ValueError(
                    "custom_fasta is required together with custom_gtf for "
                    "VEP custom annotation mode")
            cmd = [
                "vep", "-i", in_vcf, "-o", outfile,
                "--gtf", self.custom_gtf,
                "--fasta", self.custom_fasta,
                "--format", "vcf", f"--{result_format}", "--force_overwrite",
                "--everything", "--pick", "--per_gene",
            ]
        else:
            if not self.cache_available():
                logger.warning(
                    f"VEP cache for {self.species}/{self.assembly} not found "
                    f"under {self.vep_cache_dir}; attempting install")
                self.vep_annotation_install()
                if not self.cache_available():
                    raise RuntimeError(
                        f"VEP cache for {self.species}/{self.assembly} still "
                        f"missing under {self.vep_cache_dir} after vep_install")
            cmd = [
                "vep", "-i", in_vcf, "-o", outfile,
                "--cache", "--dir_cache", self.vep_cache_dir,
                "--species", self.species,
                "--assembly", self.assembly,
                "--format", "vcf", f"--{result_format}", "--force_overwrite",
                "--everything", "--pick", "--per_gene", "--offline",
            ]
            release = self.vep_release()
            if release:
                cmd += ["--cache_version", release]
        self._run_cmd(cmd)
        logger.info(f"VEP annotation finished: {outfile}")
        return outfile


def main(argv=None):
    """CLI entry point for one VCF annotation."""
    parser = argparse.ArgumentParser(
        description="Ensembl VEP annotation (offline cache or custom GTF/FASTA).")
    parser.add_argument("-i", "--vcf", required=True, help="input VCF path")
    parser.add_argument("-o", "--out", required=True,
                        help="annotated output path")
    parser.add_argument("-f", "--format", choices=VALID_FORMATS, default="vcf",
                        help="VEP output format (default: vcf)")
    parser.add_argument("-c", "--vep-cache", default="~/.vep",
                        help="VEP cache root directory (default: ~/.vep)")
    parser.add_argument("-s", "--species", default=None,
                        help="VEP species name (required in cache mode)")
    parser.add_argument("-y", "--assembly", default=None,
                        help="assembly name (required in cache mode)")
    parser.add_argument("--custom-gtf", default=None,
                        help="sorted bgzipped tabix-indexed GTF/GFF for a custom "
                             "genome (VEP --gtf mode; bypasses the cache)")
    parser.add_argument("--custom-fasta", default=None,
                        help="genome FASTA matching --custom-gtf (required with it)")
    parser.add_argument("-l", "--log", default=None,
                        help="optional log file path (default: stdout only)")
    parser.add_argument("-w", "--overwrite", action="store_true",
                        help="overwrite an existing output file")
    args = parser.parse_args(argv)
    if not args.custom_gtf and (not args.species or not args.assembly):
        parser.error("-s/--species and -y/--assembly are required in cache "
                     "mode (or use --custom-gtf/--custom-fasta) — never guess")

    global logger
    if args.log:
        log_file = Path(args.log)
        log_file.parent.mkdir(parents=True, exist_ok=True)
        logger = setup_logger("Vep", log_file=str(log_file), stream=sys.stdout)
    if os.path.exists(args.out) and not args.overwrite:
        logger.info(f"{args.out} exists; keeping it (use -w/--overwrite to redo)")
        return
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    annotator = VEPAnnotator(
        vep_cache_dir=args.vep_cache,
        species=args.species,
        assembly=args.assembly,
        custom_gtf=args.custom_gtf,
        custom_fasta=args.custom_fasta,
    )
    annotator.annotate(args.vcf, args.out, result_format=args.format)


if __name__ == "__main__":
    main()
