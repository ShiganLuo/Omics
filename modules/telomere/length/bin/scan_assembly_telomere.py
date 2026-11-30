#!/usr/bin/env python3
"""Scan assembly contig ends for telomeric repeats.

Approach A: For each contig in a hifiasm assembly, scan the first/last N bp
for contiguous telomeric repeat (CCCTAA/TTAGGG) stretches that TOUCH the
contig end (an internal tract is an ITS / break artifact, not a telomere).
With --ref_fasta, contig-end subtelomeric flanks are anchored to the
reference with minimap2: flanks mapping near a reference chromosome end are
confirmed chromosome ends (arm-assigned), internal hits are flagged as
possible ITS breaks, and per-arm lengths are compared against the reference
when --ref_arm_tsv (from reference_telomere_annot.py) is given.

This is the recommended approach for mouse telomeres (30-150kb) where HiFi
reads (~15-25kb) cannot span the full telomere.

Usage:
    python scan_assembly_telomere.py --fasta assembly.fa --output results/
    python scan_assembly_telomere.py --fasta assembly.fa --output results/ --scan_length 100000
"""
from __future__ import annotations

import argparse
import csv
import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional
try:
    from .LogUtil import setup_logger
    from .plot_util import normalize_formats, save_fig
except ImportError:
    from LogUtil import setup_logger
    from plot_util import normalize_formats, save_fig

import matplotlib.pyplot as plt

logger = setup_logger("scan_assembly_telomere", stream=sys.stdout)



TEL_MOTIF_FWD = "CCCTAA"
TEL_MOTIF_REV = "TTAGGG"
DEFAULT_SCAN_LENGTH = 50_000
DEFAULT_MIN_TEL_FRAC = 0.5
DEFAULT_WINDOW_SIZE = 200
DEFAULT_STEP_SIZE = 50
DEFAULT_END_FLANK = 100
DEFAULT_FLANK_LEN = 20_000
DEFAULT_ANCHOR_WINDOW = 2_000_000


@dataclass
class ContigTelomere:
    """Telomere measurement for one end of a contig."""
    contig: str
    contig_length: int
    end: str
    tel_start: int
    tel_end: int
    tel_length: int
    tel_motif: str
    supporting_windows: int
    total_windows_scanned: int
    # reference anchoring (empty/unset without --ref_fasta)
    ref_tname: str = ""
    ref_tlen: int = 0
    ref_dist_to_end: int = -1
    anchor_class: str = ""  # terminal / internal_hit / unanchored
    arm_id: str = ""        # e.g. chr1:5end
    ref_tel_length: int = -1


def find_telomeric_region(seq: str, scan_from_start: bool,
                          scan_length: int, window_size: int,
                          step_size: int, min_tel_frac: float,
                          end_flank: int = DEFAULT_END_FLANK
                          ) -> tuple[int, int, str, int, int]:
    """Find the longest terminal telomeric region in a sequence segment.

    Only clusters touching the contig end (within ``end_flank`` bp) count as
    telomeres; an internal tract inside the scan window is an ITS / break
    artifact, not a chromosome end.

    Args:
        seq: DNA sequence (uppercased)
        scan_from_start: if True, scan from 5' end; if False, scan from 3' end
        scan_length: bp to scan
        window_size: sliding window size
        step_size: step size for sliding window
        min_tel_frac: minimum fraction of telomeric bases in a window
        end_flank: max distance from the contig end for a terminal tract

    Returns:
        (tel_start, tel_end, motif, supporting_windows, total_windows)
        Positions are relative to the scanned segment.
    """
    n = len(seq)
    scan_len = min(scan_length, n)

    if scan_from_start:
        segment = seq[:scan_len]
    else:
        segment = seq[n - scan_len:]

    seg_len = len(segment)

    tel_positions = []
    for m in re.finditer(r"(CCCTAA|TTAGGG)", segment):
        tel_positions.append((m.start(), m.end()))

    if not tel_positions:
        return (0, 0, "", 0, 0)

    clusters = []
    current_cluster = [tel_positions[0]]
    for pos in tel_positions[1:]:
        if pos[0] - current_cluster[-1][1] < 30:
            current_cluster.append(pos)
        else:
            clusters.append(current_cluster)
            current_cluster = [pos]
    clusters.append(current_cluster)

    # only tracts touching the contig end are telomeres (see docstring)
    terminal_clusters = []
    for cluster in clusters:
        c_start, c_end = cluster[0][0], cluster[-1][1]
        if scan_from_start and c_start <= end_flank:
            terminal_clusters.append(cluster)
        elif not scan_from_start and seg_len - c_end <= end_flank:
            terminal_clusters.append(cluster)

    best_cluster = None
    best_tel_bases = 0
    for cluster in terminal_clusters:
        tel_bases = sum(e - s for s, e in cluster)
        if tel_bases > best_tel_bases:
            best_tel_bases = tel_bases
            best_cluster = cluster

    if best_cluster is None:
        return (0, 0, "", 0, 0)

    cluster_start = best_cluster[0][0]
    cluster_end = best_cluster[-1][1]
    cluster_len = cluster_end - cluster_start

    ccctaa_count = 0
    ttaggg_count = 0
    for m in re.finditer(r"CCCTAA", segment[cluster_start:cluster_end]):
        ccctaa_count += 1
    for m in re.finditer(r"TTAGGG", segment[cluster_start:cluster_end]):
        ttaggg_count += 1
    motif = TEL_MOTIF_FWD if ccctaa_count >= ttaggg_count else TEL_MOTIF_REV

    supporting = 0
    total_windows = 0
    for start in range(0, seg_len - window_size + 1, step_size):
        window = segment[start:start + window_size]
        tel_count = window.count("CCCTAA") + window.count("TTAGGG")
        tel_frac = (tel_count * 6) / window_size
        total_windows += 1
        if tel_frac >= min_tel_frac:
            supporting += 1

    if not scan_from_start:
        tel_start = n - scan_len + cluster_start
        tel_end = n - scan_len + cluster_end
    else:
        tel_start = cluster_start
        tel_end = cluster_end

    return (tel_start, tel_end, motif, supporting, total_windows)


def scan_assembly(fasta_path: str, scan_length: int,
                  window_size: int, step_size: int,
                  min_tel_frac: float,
                  end_flank: int = DEFAULT_END_FLANK
                  ) -> tuple[list[ContigTelomere], dict]:
    """Scan all contigs in an assembly for telomeric repeats at ends.

    Returns (results, contigs) where contigs maps name -> uppercase sequence
    (needed downstream for reference anchoring flanks).
    """
    results = []

    contigs = {}
    current_name = None
    current_seq = []

    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_name is not None:
                    contigs[current_name] = "".join(current_seq).upper()
                current_name = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
    if current_name is not None:
        contigs[current_name] = "".join(current_seq).upper()

    logger.info(f"Scanning {len(contigs)} contigs for telomeric repeats "
          f"(scan_length={scan_length}bp, window={window_size}bp, step={step_size}bp)")

    for name, seq in contigs.items():
        contig_len = len(seq)

        tel5_start, tel5_end, motif5, sup5, tot5 = find_telomeric_region(
            seq, scan_from_start=True, scan_length=scan_length,
            window_size=window_size, step_size=step_size, min_tel_frac=min_tel_frac,
            end_flank=end_flank
        )
        tel5_len = tel5_end - tel5_start

        tel3_start, tel3_end, motif3, sup3, tot3 = find_telomeric_region(
            seq, scan_from_start=False, scan_length=scan_length,
            window_size=window_size, step_size=step_size, min_tel_frac=min_tel_frac,
            end_flank=end_flank
        )
        tel3_len = tel3_end - tel3_start

        if tel5_len > 100 or sup5 >= 3:
            results.append(ContigTelomere(
                contig=name, contig_length=contig_len, end="5prime",
                tel_start=tel5_start, tel_end=tel5_end, tel_length=tel5_len,
                tel_motif=motif5, supporting_windows=sup5, total_windows_scanned=tot5
            ))

        if tel3_len > 100 or sup3 >= 3:
            results.append(ContigTelomere(
                contig=name, contig_length=contig_len, end="3prime",
                tel_start=tel3_start, tel_end=tel3_end, tel_length=tel3_len,
                tel_motif=motif3, supporting_windows=sup3, total_windows_scanned=tot3
            ))

    logger.info(f"Found {len(results)} contig ends with telomeric signal")
    return results, contigs


def parse_ref_labels(ref_fasta: str) -> dict:
    """Map reference seqname (FASTA first token) -> chromosome label (chrN)."""
    labels = {}
    with open(ref_fasta) as f:
        for line in f:
            if line.startswith(">"):
                header = line[1:].strip()
                name = header.split()[0]
                m = re.search(r"chromosome\s+([A-Za-z0-9]+)", header)
                labels[name] = f"chr{m.group(1)}" if m else name
    return labels


def load_ref_arm_lengths(ref_arm_tsv: str) -> dict:
    """arm_id -> reference telomere length (reference_telomere_annot.py TSV)."""
    lengths = {}
    with open(ref_arm_tsv) as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, None)
        if not header:
            return lengths
        arm_i = header.index("arm_id") if "arm_id" in header else 0
        len_i = header.index("tel_length") if "tel_length" in header else 4
        for row in reader:
            if len(row) > max(arm_i, len_i):
                try:
                    lengths[row[arm_i]] = int(row[len_i])
                except ValueError:
                    pass
    return lengths


def anchor_to_reference(results: list[ContigTelomere], contigs: dict,
                        ref_fasta: str, output_dir: Path,
                        minimap2_bin: str = "minimap2", threads: int = 8,
                        anchor_window: int = DEFAULT_ANCHOR_WINDOW,
                        flank_len: int = DEFAULT_FLANK_LEN,
                        ref_arm_tsv: str = "") -> None:
    """Anchor contig-end subtelomeric flanks to the reference (minimap2 PAF).

    Classifies each reported contig end:
      terminal     - flank maps within ``anchor_window`` of a reference
                     chromosome end -> real chromosome end, arm assigned
      internal_hit - flank maps to an internal locus -> possible ITS break /
                     false positive
      unanchored   - no alignment -> subtelomere absent or divergent in ref
    Fills the anchor fields of each ContigTelomere in place.
    """
    if not results:
        return
    labels = parse_ref_labels(ref_fasta)
    ref_lengths = load_ref_arm_lengths(ref_arm_tsv) if ref_arm_tsv else {}

    flank_fa = output_dir / "anchor_flanks.fa"
    with open(flank_fa, "w") as f:
        for r in results:
            seq = contigs[r.contig]
            if r.end == "5prime":
                fs, fe = r.tel_end, min(len(seq), r.tel_end + flank_len)
            else:
                fs, fe = max(0, r.tel_start - flank_len), r.tel_start
            if fe - fs < 500:
                continue
            f.write(f">{r.contig}|{r.end}\n{seq[fs:fe]}\n")
    logger.info(f"Wrote: {flank_fa}")

    paf_path = output_dir / "anchor_flanks.paf"
    cmd = [minimap2_bin, "-x", "asm5", "-t", str(threads),
           "--secondary=no", ref_fasta, str(flank_fa)]
    logger.info("Anchoring: " + " ".join(cmd))
    with open(paf_path, "w") as out:
        proc = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"minimap2 failed (rc={proc.returncode}): "
                           f"{proc.stderr[-2000:]}")
    logger.info(f"Wrote: {paf_path}")

    best = {}
    with open(paf_path) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 12:
                continue
            qname = cols[0]
            tname, tlen = cols[5], int(cols[6])
            ts, te = int(cols[7]), int(cols[8])
            nmatch, alen = int(cols[9]), int(cols[10])
            cur = best.get(qname)
            if cur is None or (nmatch, alen) > (cur[4], cur[5]):
                best[qname] = (tname, tlen, ts, te, nmatch, alen)

    for r in results:
        hit = best.get(f"{r.contig}|{r.end}")
        if hit is None:
            r.anchor_class = "unanchored"
            continue
        tname, tlen, ts, te = hit[0], hit[1], hit[2], hit[3]
        r.ref_tname, r.ref_tlen = tname, tlen
        d5, d3 = ts, tlen - te
        r.ref_dist_to_end = min(d5, d3)
        if r.ref_dist_to_end <= anchor_window:
            r.anchor_class = "terminal"
            end = "5end" if d5 <= d3 else "3end"
            r.arm_id = f"{labels.get(tname, tname)}:{end}"
            r.ref_tel_length = ref_lengths.get(r.arm_id, -1)
        else:
            r.anchor_class = "internal_hit"

    n_term = sum(r.anchor_class == "terminal" for r in results)
    n_int = sum(r.anchor_class == "internal_hit" for r in results)
    logger.info(f"Anchoring: {n_term} terminal / {n_int} internal_hit / "
                f"{len(results) - n_term - n_int} unanchored")


def plot_telomere_length(results: list[ContigTelomere], sample_name: str,
                         out_base: str,
                         formats: Optional[List[str]] = None,
                         dpi: int = 300) -> List[str]:
    """Figure 2: assembly contig-end telomere length distribution (multi-format).

    Panels: (1) histogram of telomere length across contig ends. With
    reference anchoring: (2) per-arm sample-vs-reference (grey bars =
    reference, dots = sample contig ends) and (3) sample-vs-reference scatter
    (y=x diagonal = telomere fully spanned). Without anchoring, falls back to
    the per-contig-end length scatter.
    """
    if not results:
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.text(0.5, 0.5, "no telomeric regions detected at contig ends",
                ha="center", va="center")
        ax.set_axis_off()
        fig.suptitle(f"Assembly telomere length — {sample_name}", fontsize=12)
        written = save_fig(fig, out_base, formats, dpi=dpi)
        plt.close(fig)
        return written
    sig = [r for r in results if r.tel_length >= 1000]
    show = sig if sig else results
    lengths = [r.tel_length for r in show]

    anchored = [r for r in results if r.anchor_class == "terminal"]
    n_cols = 3 if anchored else 2
    fig, axes = plt.subplots(1, n_cols, figsize=(5.2 * n_cols, 4.6))

    ax = axes[0]
    if lengths:
        ax.hist(lengths, bins=40, color="#4C9F70", edgecolor="none")
    ax.set_xlabel("Telomere length (bp)")
    ax.set_ylabel("Contig ends")
    ax.set_title(f"Telomere length distribution\n(ends >= 1kb, n={len(sig)})")

    if anchored:
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch

        by_arm = {}
        for r in anchored:
            by_arm.setdefault(r.arm_id, []).append(r)
        arms = sorted(by_arm)
        ax = axes[1]
        ax.bar(range(len(arms)),
               [by_arm[a][0].ref_tel_length for a in arms],
               color="0.82", edgecolor="0.6", width=0.65, zorder=2)
        for i, a in enumerate(arms):
            for r in by_arm[a]:
                ax.scatter(i, r.tel_length, s=30, zorder=3, edgecolors="white",
                           linewidths=0.5,
                           c="#3C6E9F" if r.end == "5prime" else "#C0504D",
                           marker="o" if r.end == "5prime" else "^")
        ax.set_xticks(range(len(arms)))
        ax.set_xticklabels(arms, rotation=90, fontsize=7)
        ax.set_ylabel("Telomere length (bp)")
        n_sig_arm = sum(r.tel_length >= 1000 for r in anchored)
        ax.set_title(f"Per-arm: sample vs reference\n"
                     f"(n={len(anchored)} anchored ends, {n_sig_arm} >= 1kb)",
                     pad=28)
        ax.legend(handles=[
            Patch(facecolor="0.82", edgecolor="0.6", label="reference"),
            Line2D([], [], marker="o", ls="", color="#3C6E9F", label="sample 5' end"),
            Line2D([], [], marker="^", ls="", color="#C0504D", label="sample 3' end"),
        ], fontsize=8, frameon=False, ncol=3, loc="lower center",
            bbox_to_anchor=(0.5, 1.0))

        ax = axes[2]
        pts = [(r.ref_tel_length, r.tel_length, r.end) for r in anchored
               if r.ref_tel_length >= 0]
        if pts:
            lim = max(max(p[0], p[1]) for p in pts) * 1.12
            ax.plot([0, lim], [0, lim], color="0.6", lw=1, ls="--", zorder=1)
            for ref_l, tel_l, end in pts:
                ax.scatter(ref_l, tel_l, s=30, zorder=3, edgecolors="white",
                           linewidths=0.5,
                           c="#3C6E9F" if end == "5prime" else "#C0504D",
                           marker="o" if end == "5prime" else "^")
            ax.set_xlim(0, lim)
            ax.set_ylim(0, lim)
        ax.set_xlabel("Reference telomere length (bp)")
        ax.set_ylabel("Sample telomere length (bp)")
        ax.set_title("Sample vs reference\n(on diagonal = fully spanned)")
    else:
        ax = axes[1]
        colors = {"5prime": "#3C6E9F", "3prime": "#C0504D"}
        marks = {"5prime": "o", "3prime": "^"}
        for end in ("5prime", "3prime"):
            xs = [i for i, r in enumerate(show) if r.end == end]
            ys = [r.tel_length for r in show if r.end == end]
            if xs:
                ax.scatter(xs, ys, s=12, c=colors.get(end, "gray"),
                           marker=marks.get(end, "o"), label=end, alpha=0.7)
        ax.set_xlabel("Contig end index")
        ax.set_ylabel("Telomere length (bp)")
        ax.set_title(f"Per-contig-end telomere length\n(5' vs 3')")
        ax.legend()

    fig.suptitle(f"Assembly telomere length — {sample_name}", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    written = save_fig(fig, out_base, formats, dpi=dpi)
    plt.close(fig)
    return written


def write_results(results: list[ContigTelomere], sample_name: str,
                  output_dir: Path, scan_length: int,
                  formats: Optional[List[str]] = None,
                  dpi: int = 300):
    """Write results to TSV and summary files."""
    output_dir.mkdir(parents=True, exist_ok=True)

    detail_path = output_dir / f"{sample_name}_assembly_telomere.tsv"
    with open(detail_path, "w") as f:
        f.write("contig\tcontig_length\tend\ttel_start\ttel_end\t"
                "tel_length\ttel_motif\tsupporting_windows\ttotal_windows\t"
                "ref_tname\tref_dist_to_end\tanchor_class\tarm_id\tref_tel_length\n")
        for r in results:
            f.write(f"{r.contig}\t{r.contig_length}\t{r.end}\t"
                    f"{r.tel_start}\t{r.tel_end}\t{r.tel_length}\t"
                    f"{r.tel_motif}\t{r.supporting_windows}\t{r.total_windows_scanned}\t"
                    f"{r.ref_tname}\t{r.ref_dist_to_end}\t{r.anchor_class}\t"
                    f"{r.arm_id}\t{r.ref_tel_length}\n")
    logger.info(f"Wrote: {detail_path}")

    stats_path = output_dir / f"{sample_name}_assembly_telomere_stats.txt"
    with open(stats_path, "w") as f:
        f.write(f"Sample: {sample_name}\n")
        f.write(f"Method: Assembly contig end scanning (scan_length={scan_length}bp)\n\n")

        f.write(f"Total contig ends with telomeric signal: {len(results)}\n\n")

        sig_results = [r for r in results if r.tel_length >= 1000]
        f.write(f"Contig ends with telomere >= 1kb: {len(sig_results)}\n\n")

        if sig_results:
            import numpy as np
            lengths = np.array([r.tel_length for r in sig_results])

            f.write("=== Telomere Length Statistics (>= 1kb) ===\n")
            f.write(f"  Count:   {len(lengths)}\n")
            f.write(f"  Mean:    {np.mean(lengths):.0f} bp\n")
            f.write(f"  Median:  {np.median(lengths):.0f} bp\n")
            f.write(f"  Std:     {np.std(lengths):.0f} bp\n")
            f.write(f"  Min:     {np.min(lengths):.0f} bp\n")
            f.write(f"  Max:     {np.max(lengths):.0f} bp\n")
            f.write(f"  Q25:     {np.percentile(lengths, 25):.0f} bp\n")
            f.write(f"  Q75:     {np.percentile(lengths, 75):.0f} bp\n\n")

            prime5 = [r for r in sig_results if r.end == "5prime"]
            prime3 = [r for r in sig_results if r.end == "3prime"]

            if prime5:
                arr5 = np.array([r.tel_length for r in prime5])
                f.write("=== 5' End Telomere Length ===\n")
                f.write(f"  Count:   {len(arr5)}\n")
                f.write(f"  Mean:    {np.mean(arr5):.0f} bp\n")
                f.write(f"  Median:  {np.median(arr5):.0f} bp\n\n")

            if prime3:
                arr3 = np.array([r.tel_length for r in prime3])
                f.write("=== 3' End Telomere Length ===\n")
                f.write(f"  Count:   {len(arr3)}\n")
                f.write(f"  Mean:    {np.mean(arr3):.0f} bp\n")
                f.write(f"  Median:  {np.median(arr3):.0f} bp\n\n")

            f.write("=== Length Distribution ===\n")
            thresholds = [0, 1000, 5000, 10000, 20000, 50000, 100000, 200000]
            for i in range(len(thresholds) - 1):
                lo, hi = thresholds[i], thresholds[i + 1]
                count = sum(1 for r in sig_results if lo <= r.tel_length < hi)
                f.write(f"  {lo:>8,} - {hi:>8,} bp:  {count}\n")
            count = sum(1 for r in sig_results if r.tel_length >= thresholds[-1])
            f.write(f"  >{thresholds[-1]:>7,} bp:  {count}\n")

            f.write("\n=== Top 20 Longest Telomeres ===\n")
            f.write(f"{'Contig':<20} {'End':<8} {'Length':>10} {'Motif':<8} {'Windows':>8}\n")
            for r in sorted(sig_results, key=lambda x: x.tel_length, reverse=True)[:20]:
                f.write(f"{r.contig:<20} {r.end:<8} {r.tel_length:>10,} "
                        f"{r.tel_motif:<8} {r.supporting_windows:>5}/{r.total_windows_scanned}\n")
        else:
            f.write("No significant telomeric regions found at contig ends.\n")
            f.write("This may indicate:\n")
            f.write("  - Assembly did not span telomeric regions\n")
            f.write("  - Telomeres are too short for detection\n")
            f.write("  - Contigs are internal (no chromosome ends)\n")

        if any(r.anchor_class for r in results):
            anchored = [r for r in results if r.anchor_class == "terminal"]
            internal = [r for r in results if r.anchor_class == "internal_hit"]
            unanchored = [r for r in results if r.anchor_class == "unanchored"]
            f.write("\n=== Reference Anchoring ===\n")
            f.write(f"  Terminal-anchored:  {len(anchored):>6}"
                    f"  (flank maps near a reference chromosome end)\n")
            f.write(f"  Internal hit:       {len(internal):>6}"
                    f"  (possible ITS break / false positive)\n")
            f.write(f"  Unanchored:         {len(unanchored):>6}"
                    f"  (subtelomere absent or divergent in reference)\n")
            if anchored:
                f.write("\n=== Per-Arm Sample vs Reference (terminal-anchored) ===\n")
                f.write(f"{'Arm':<14} {'Contig':<16} {'End':<8} "
                        f"{'Sample':>8} {'Ref':>8} {'Diff':>8}\n")
                for r in sorted(anchored, key=lambda x: (x.arm_id, x.end)):
                    ref_s = f"{r.ref_tel_length:,}" if r.ref_tel_length >= 0 else "n/a"
                    diff_s = (f"{r.tel_length - r.ref_tel_length:+,}"
                              if r.ref_tel_length >= 0 else "n/a")
                    f.write(f"{r.arm_id:<14} {r.contig:<16} {r.end:<8} "
                            f"{r.tel_length:>8,} {ref_s:>8} {diff_s:>8}\n")
            if internal:
                f.write("\n=== Internal Hits (possible ITS breaks, not arm-assigned) ===\n")
                for r in internal:
                    f.write(f"  {r.contig} {r.end}: tel={r.tel_length:,}bp, flank maps to "
                            f"{r.ref_tname} ({r.ref_dist_to_end:,} bp from chromosome end)\n")

    logger.info(f"Wrote: {stats_path}")

    with open(stats_path) as f:
        logger.info(f.read())

    plot_base = str(output_dir / f"{sample_name}_assembly_telomere_length")
    for _p in plot_telomere_length(results, sample_name, plot_base, formats,
                                   dpi=dpi):
        logger.info(f"Wrote: {_p}")


def main():
    global logger
    parser = argparse.ArgumentParser(
        description="Scan assembly contig ends for telomeric repeats")
    parser.add_argument("-f", "--fasta", required=True,
                        help="Input assembly FASTA file")
    parser.add_argument("-s", "--sample_name", required=True,
                        help="Sample name for output files")
    parser.add_argument("-o", "--output_dir", default="results",
                        help="Output directory")
    parser.add_argument("-L", "--scan_length", type=int, default=DEFAULT_SCAN_LENGTH,
                        help=f"bp to scan from each contig end (default: {DEFAULT_SCAN_LENGTH})")
    parser.add_argument("-w", "--window_size", type=int, default=DEFAULT_WINDOW_SIZE,
                        help=f"Sliding window size (default: {DEFAULT_WINDOW_SIZE})")
    parser.add_argument("-e", "--step_size", type=int, default=DEFAULT_STEP_SIZE,
                        help=f"Step size for sliding window (default: {DEFAULT_STEP_SIZE})")
    parser.add_argument("-t", "--min_tel_frac", type=float, default=DEFAULT_MIN_TEL_FRAC,
                        help=f"Minimum telomeric fraction in window (default: {DEFAULT_MIN_TEL_FRAC})")
    parser.add_argument("-E", "--end_flank", type=int, default=DEFAULT_END_FLANK,
                        help=f"Max distance from contig end for a terminal tract "
                             f"(default: {DEFAULT_END_FLANK})")
    parser.add_argument("-r", "--ref_fasta", default="",
                        help="Reference FASTA for contig-end anchoring (minimap2)")
    parser.add_argument("--ref_arm_tsv", default="",
                        help="reference_telomere_annot.py per-arm TSV, for "
                             "sample-vs-reference comparison")
    parser.add_argument("--minimap2", default="minimap2",
                        help="minimap2 executable (default: minimap2 on PATH)")
    parser.add_argument("--threads", type=int, default=8,
                        help="Threads for minimap2 anchoring (default: 8)")
    parser.add_argument("--anchor_window", type=int, default=DEFAULT_ANCHOR_WINDOW,
                        help=f"Max distance from a reference chromosome end for a "
                             f"terminal anchor (default: {DEFAULT_ANCHOR_WINDOW})")
    parser.add_argument("--flank_len", type=int, default=DEFAULT_FLANK_LEN,
                        help=f"Subtelomeric flank length to anchor "
                             f"(default: {DEFAULT_FLANK_LEN})")
    parser.add_argument("-l", "--log", default="",
                        help="Optional log file path (default: log to stdout only)")
    parser.add_argument("-F", "--format", action="append", dest="formats", metavar="FMT",
                        help="Output figure format(s), repeatable (default: png)")
    parser.add_argument("--dpi", type=int, default=300,
                        help="Figure dpi for raster formats (default: 300)")
    args = parser.parse_args()

    if args.log:
        Path(args.log).parent.mkdir(parents=True, exist_ok=True)
        logger = setup_logger("scan_assembly_telomere", log_file=args.log, stream=sys.stdout)

    results, contigs = scan_assembly(
        args.fasta,
        scan_length=args.scan_length,
        window_size=args.window_size,
        step_size=args.step_size,
        min_tel_frac=args.min_tel_frac,
        end_flank=args.end_flank
    )
    if args.ref_fasta:
        anchor_to_reference(
            results, contigs, args.ref_fasta, Path(args.output_dir),
            minimap2_bin=args.minimap2, threads=args.threads,
            anchor_window=args.anchor_window, flank_len=args.flank_len,
            ref_arm_tsv=args.ref_arm_tsv)
    write_results(results, args.sample_name, Path(args.output_dir),
                  args.scan_length, args.formats, dpi=args.dpi)


if __name__ == "__main__":
    main()