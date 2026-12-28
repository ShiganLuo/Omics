#!/usr/bin/env python
"""Cache-based Ensembl VEP annotation wrapper for mutation-burden inputs.

Wraps the ``vep`` command-line tool: offline cache annotation of a VCF
(``--everything --pick --per_gene``). When the species/assembly cache is
missing under the cache root it is downloaded automatically with
``vep_install``; custom genomes can bypass the Ensembl cache entirely via
``--custom-gtf`` / ``--custom-fasta`` (VEP ``--gtf``/``--fasta`` mode),
mirroring ``modules/sv/bin/utils/VEP_SV.py``. Used by ``burden.py`` to
annotate filtered somatic VCFs before TMB counting.

Ported from ``genome-stability/index/burden/vep/vep_ann.py`` and reworked
for repository house style (parameterized CLI, English documentation,
shared LogUtil logging).

Usage:
    python vep_ann.py -i in.vcf -o out.vep.vcf -c ~/.vep \\
        -s mus_musculus -y GRCm39
"""

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path
from LogUtil import setup_logger  # noqa: E402

logger = setup_logger("VepAnn", stream=sys.stdout)


class VEP_Annotation:
    """Cache-based Ensembl VEP annotation of VCF files.

    Parameters
    ----------
    vep_cache_dir : str
        Root directory of the VEP cache (``~`` is expanded).
    species : str
        VEP species name, e.g. ``mus_musculus``.
    assembly : str
        Assembly name as known to the cache, e.g. ``GRCm39``.
    custom_gtf : str, optional
        Sorted, bgzipped, tabix-indexed GTF/GFF for a custom genome. When
        set, VEP runs in ``--gtf`` mode and the Ensembl cache
        (species/assembly/vep_install) is bypassed entirely.
    custom_fasta : str, optional
        Genome FASTA matching *custom_gtf* (required with it; VEP needs it
        for HGVS/indel handling in custom mode).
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
        os.makedirs(self.vep_cache_dir, exist_ok=True)
        logger.debug(f"VEP cache root: {self.vep_cache_dir}")

    def _run_cmd(self, cmd):
        """Run an external command; log output, raise on failure.

        Raises RuntimeError with the captured stdout/stderr when the
        command exits non-zero, and a clear message when the binary is
        missing from $PATH.

        Args:
            cmd: argv list (cmd[0] is the executable).

        Returns:
            str: the command's stdout.
        """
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

    def _cache_available(self) -> bool:
        """Return True when an assembly cache dir exists (or custom mode).

        The Ensembl installer unpacks caches as
        ``<cache_root>/<species>/<version>_<assembly>``; a species directory
        that exists but lacks a matching ``*_<assembly>`` subdirectory (e.g.
        an interrupted download or another assembly only) counts as missing
        so the cache is re-installed.
        """
        if self.custom_gtf:
            return True
        species_cache = Path(self.vep_cache_dir) / self.species
        if not species_cache.is_dir():
            return False
        suffix = f"_{self.assembly}"
        return any(
            entry.is_dir() and entry.name.endswith(suffix)
            for entry in species_cache.iterdir()
        )

    def annotate_sv_vep(self, in_vcf: str, outfile: str,
                        result_format: str = "vcf"):
        """Annotate a VCF with VEP (offline cache; everything + pick per gene).

        Uses the custom annotation source (``--gtf`` + ``--fasta``) when a
        custom genome was configured; otherwise falls back to the Ensembl
        cache, installing it first when the species/assembly cache
        directory is missing. Output format follows ``result_format``
        (``vcf`` or ``tab``).

        Args:
            in_vcf: input VCF path (plain or gzipped).
            outfile: output path for the annotated result.
            result_format: VEP output format flag (default: vcf).

        Returns:
            str: the output path.
        """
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
            if not self._cache_available():
                logger.warning(
                    f"VEP cache for {self.species}/{self.assembly} not found "
                    f"under {self.vep_cache_dir}; attempting install")
                self.vep_annotation_install()
                if not self._cache_available():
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
        self._run_cmd(cmd)
        logger.info(f"VEP annotation finished: {outfile}")
        return outfile


def main(argv=None):
    """CLI entry point: annotate one VCF and write the annotated output."""
    parser = argparse.ArgumentParser(
        description="Cache-based Ensembl VEP annotation of a VCF.")
    parser.add_argument("-i", "--vcf", required=True, help="input VCF path")
    parser.add_argument("-o", "--out", required=True,
                        help="annotated output path")
    parser.add_argument("-c", "--vep-cache", default="~/.vep",
                        help="VEP cache root directory (default: ~/.vep)")
    parser.add_argument("-s", "--species", default="mus_musculus",
                        help="VEP species name (default: mus_musculus)")
    parser.add_argument("-y", "--assembly", default="GRCm39",
                        help="assembly name (default: GRCm39)")
    parser.add_argument("--custom-gtf", default=None,
                        help="sorted bgzipped tabix-indexed GTF/GFF for custom "
                             "genomes (bypasses the Ensembl cache)")
    parser.add_argument("--custom-fasta", default=None,
                        help="genome FASTA matching --custom-gtf (required with it)")
    parser.add_argument("-l", "--log", default=None,
                        help="optional log file path (default: stdout only)")
    args = parser.parse_args(argv)

    global logger
    if args.log:
        log_file = Path(args.log)
        log_file.parent.mkdir(parents=True, exist_ok=True)
        logger = setup_logger("VepAnn", log_file=str(log_file), stream=sys.stdout)
    analysis = VEP_Annotation(
        vep_cache_dir=args.vep_cache,
        species=args.species,
        assembly=args.assembly,
        custom_gtf=args.custom_gtf,
        custom_fasta=args.custom_fasta,
    )
    analysis.annotate_sv_vep(args.vcf, args.out)


if __name__ == "__main__":
    main()
