#!/usr/bin/env python3
"""Score read-assembled alleles against the full HERV-K provirus.

For every assembled allele window (query) this aligns the window to the
full provirus reference (5'LTR - int - 3'LTR) with blastn, walks every HSP
in subject coordinates and grades each gene span with the same rules as
modules/provirus/bin/assess_orf.py:

  aligned_cov   = fraction of the gene span covered by an aligned locus base
  frameshift    = alignment gap run (insertion or deletion) whose length is
                  not a multiple of 3, anchored at a subject position
  premature stop= in-frame TAA/TAG/TGA in the locus sequence, read in the
                  reading frame of the gene span, counted only up to the
                  first frameshift inside the span

Orientation: blastn prints qseq on the query plus strand and sseq on the
subject strand that aligns to it, so a hit with sstart > send runs from
sstart down to send and the locus base on the subject plus strand is the
complement of the printed query base. Both are handled explicitly here.

The two LTR copies in the reference are identical, so an LTR hit cannot be
assigned to 5' or 3' by subject coordinates alone; each LTR hit cluster is
assigned by its query position relative to the int alignment.

Usage:
  score_allele_structure.py --query-fasta S1.windows.fa
      [--query-fasta S2.windows.fa] --alleles-tsv S1.windows.tsv
      [--alleles-tsv S2.windows.tsv] --ref-fasta full_provirus.fa
      --gene-map full_provirus.gene_map.tsv --out-query allele_windows.fa
      --out-blast allele_windows_vs_provirus.blast.tsv
      --out-tsv provirus_allele_structure.tsv
      --out-blocks provirus_allele_blocks.tsv
      [--blast-sif PREFIX] [--blast-extra "-word_size 7 ..."]
"""
import argparse
import csv
import logging
import os
import shlex
import subprocess
import sys
from typing import Dict, List, Optional, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _provirus_fasta import read_fasta, write_fasta  # noqa: E402

STOPS = {"TAA", "TAG", "TGA"}
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
INT_GENES = ("gag", "pro", "pol", "env")
STRUCTURE_HEADER = ("sample", "contig", "allele_window", "window_len_bp",
                    "gene", "full_provirus_span", "block_len_bp",
                    "aligned_cov", "premature_stops_pre_fs",
                    "frameshift_events", "grade", "status", "hsp_pident",
                    "hsp_aln_len", "strand_vs_provirus", "ltr_side_ambiguous")
BLOCKS_HEADER = ("sample", "contig", "allele_window", "query_start",
                 "query_end", "subject_start", "subject_end", "strand",
                 "pident", "length", "bitscore", "region", "ltr_side",
                 "ltr_local_span")


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("score_allele_structure")


def load_gene_map(path: str) -> Tuple[Dict[str, Tuple[int, int]], int, int]:
    """Return int-gene spans (0-based half-open, full-provirus coords),
    the LTR length and the total reference length."""
    spans: Dict[str, Tuple[int, int]] = {}
    ltr_len = total = 0
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                if line.startswith("#"):
                    k, _, v = line[1:].partition(":")
                    if k.strip() == "ltr_len":
                        ltr_len = int(v.strip())
                    if k.strip() == "total_len":
                        total = int(v.strip())
                continue
            if line.startswith("gene\t"):
                continue
            p = line.split("\t")
            if p[0] in INT_GENES:
                spans[p[0]] = (int(p[1]), int(p[2]))
    if not spans or not ltr_len or not total:
        raise RuntimeError(f"incomplete gene map {path}")
    return spans, ltr_len, total


def run_blast(query: str, subject: str, out_path: str, blast_sif: str,
              extra: str) -> None:
    cmd = (f"{blast_sif} blastn -task blastn "
           f"-query {shlex.quote(query)} -subject {shlex.quote(subject)} "
           f"-evalue 1e-5 -max_hsps 200 {extra} "
           "-outfmt '6 qseqid sseqid pident length qstart qend sstart send "
           "qseq sseq bitscore'")
    with open(out_path, "w") as out:
        subprocess.run(cmd, shell=True, check=True, stdout=out)


def parse_hsps(path: str) -> Dict[str, List[List[str]]]:
    hsps: Dict[str, List[List[str]]] = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 11:
                continue
            hsps.setdefault(f[0], []).append(f)
    return hsps


def walk_hsp(f: List[str]) -> Tuple[Dict[int, str], List[Tuple[int, int]],
                                    int, int, int, int, bool]:
    """Walk one HSP; return subject-position -> locus base (subject plus
    strand, 0-based positions), frameshift gap runs, alignment length,
    query start/end, subject start/end and the minus-strand flag."""
    qstart, qend = int(f[4]), int(f[5])
    sstart, send = int(f[6]), int(f[7])
    minus = sstart > send
    step = -1 if minus else 1
    qseq, sseq = f[8].upper(), f[9].upper()
    cov: Dict[int, str] = {}
    gaps: List[Tuple[int, int]] = []
    cs = sstart
    in_gap = False
    gap_start = 0
    gap_len = 0
    for qb, sb in zip(qseq, sseq):
        if qb == "-" or sb == "-":
            if not in_gap:
                in_gap, gap_start, gap_len = True, cs - 1, 0
            gap_len += 1
            if sb != "-":
                cs += step
        else:
            if in_gap:
                gaps.append((gap_start, gap_len))
                in_gap = False
            base = qb.translate(COMP) if minus else qb
            cov.setdefault(cs - 1, base)
            cs += step
    if in_gap:
        gaps.append((gap_start, gap_len))
    return cov, gaps, int(f[3]), qstart, qend, sstart, send, minus


def grade(cov: float, stops: int, fs: int) -> str:
    if cov < 0.80:
        return "uncalled"
    if stops == 0 and fs == 0:
        return "intact"
    if stops > 0:
        return "disrupted"
    return "frameshifted"


def status_of(cov: float, g: str) -> str:
    if cov < 0.2:
        return "absent"
    if cov < 0.8:
        return "partial"
    return {"uncalled": "partial"}.get(g, g)


def score_gene(bs: int, be: int, cov_pos: Dict[int, str],
               fs_gaps: List[Tuple[int, int]], ref: str) -> Tuple[float, int,
                                                                 int]:
    """Coverage, premature stops and frameshift events for one gene span."""
    block_len = be - bs
    covered = sum(1 for p in range(bs, be) if p in cov_pos)
    cov = covered / block_len
    fs_in = sum(1 for gs, _ in fs_gaps if bs <= gs < be)
    up_len = sum(gl for gs, gl in fs_gaps if gs < bs)
    if up_len % 3 != 0:
        fs_in += 1
    first_fs = min((gs for gs, _ in fs_gaps if bs <= gs < be), default=be)
    if up_len % 3 != 0:
        first_fs = bs
    stops = 0
    for p in range(bs, min(be, first_fs) - 2, 3):
        if ref[p:p + 3] in STOPS:
            continue
        lc = "".join(cov_pos.get(p + k, "N") for k in range(3))
        if lc in STOPS:
            stops += 1
    return cov, stops, fs_in


def merge_intervals(iv: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    out: List[Tuple[int, int]] = []
    for lo, hi in sorted(iv):
        if out and lo <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], hi))
        else:
            out.append((lo, hi))
    return out


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Score read-assembled alleles against a full provirus.")
    parser.add_argument("--query-fasta", action="append", required=True,
                        help="Allele windows FASTA, one per sample "
                             "(repeatable).")
    parser.add_argument("--ref-fasta", required=True,
                        help="Full provirus reference FASTA (one record).")
    parser.add_argument("--gene-map", required=True,
                        help="Full provirus gene map TSV with "
                             "'# key: value' metadata.")
    parser.add_argument("--alleles-tsv", action="append", required=True,
                        help="Allele window TSV (sample/contig/window "
                             "columns), one per sample (repeatable).")
    parser.add_argument("--out-query", required=True,
                        help="Merged allele windows FASTA written as the "
                             "blastn query.")
    parser.add_argument("--out-blast", required=True,
                        help="blastn hit table of the windows against the "
                             "reference.")
    parser.add_argument("--out-tsv", required=True,
                        help="Per-allele gene structure TSV.")
    parser.add_argument("--out-blocks", required=True,
                        help="Per-allele aligned block TSV.")
    parser.add_argument("--blast-sif", default="",
                        help="Command prefix providing blastn (empty when "
                             "blastn is on PATH).")
    parser.add_argument("--blast-extra", default="",
                        help="Extra blastn parameters, e.g. '-word_size 7 "
                             "-reward 1 -penalty -1 -gapopen 3 -gapextend 1'.")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger = setup_logging()
    args = build_parser().parse_args(argv)

    ref = list(read_fasta(args.ref_fasta).values())[0]
    spans, ltr_len, total = load_gene_map(args.gene_map)
    meta: Dict[str, Dict[str, str]] = {}
    for path in args.alleles_tsv:
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                rid = (f"{r['sample']}|{r['contig']}|"
                       f"{r['window_start']}-{r['window_end']}")
                meta[rid] = r
    queries: Dict[str, str] = {}
    for path in args.query_fasta:
        queries.update(read_fasta(path))
    write_fasta(args.out_query, queries)
    if not queries:
        logger.warning("no allele windows to score; writing header-only tables")
        open(args.out_blast, "w").close()
        with open(args.out_tsv, "w") as fh:
            fh.write("\t".join(STRUCTURE_HEADER) + "\n")
        with open(args.out_blocks, "w") as fh:
            fh.write("\t".join(BLOCKS_HEADER) + "\n")
        return
    run_blast(args.out_query, args.ref_fasta, args.out_blast,
              args.blast_sif, args.blast_extra)
    hsps = parse_hsps(args.out_blast)

    int_lo, int_hi = ltr_len, total - ltr_len
    rows: List[List[str]] = []
    blocks: List[Dict[str, object]] = []
    for rid in queries:
        m = meta.get(rid, {})
        sample = m.get("sample", rid.split("|")[0])
        contig = m.get("contig", rid.split("|")[1])
        parsed: List[Dict[str, object]] = []
        for f in hsps.get(rid, []):
            cov, gaps, length, qs, qe, ss, se, minus = walk_hsp(f)
            parsed.append({"f": f, "cov": cov, "gaps": gaps, "length": length,
                           "qlo": min(qs, qe), "qhi": max(qs, qe),
                           "slo": min(ss, se), "shi": max(ss, se),
                           "minus": minus, "bits": float(f[10]),
                           "side": "", "ltr_only": False})
        # the two LTR copies are identical, so blastn reports an LTR hit
        # against either copy; keep the best hit per query region and drop
        # hits that repeat a query stretch already covered by a better one
        parsed.sort(key=lambda h: -h["bits"])
        accepted: List[Dict[str, object]] = []
        for h in parsed:
            span = h["qhi"] - h["qlo"] + 1
            keep = True
            for g in accepted:
                ov = max(0, min(h["qhi"], g["qhi"])
                         - max(h["qlo"], g["qlo"]) + 1)
                if ov / min(span, g["qhi"] - g["qlo"] + 1) > 0.5:
                    keep = False
                    break
            if keep:
                accepted.append(h)

        cov_pos: Dict[int, str] = {}
        fs_gaps: List[Tuple[int, int]] = []
        pident_sum = aln_len = 0
        int_q: List[Tuple[int, int]] = []
        strands: List[bool] = []
        for h in accepted:
            f = h["f"]
            pident_sum += float(f[2]) * h["length"]
            aln_len += h["length"]
            for p, b in h["cov"].items():
                cov_pos.setdefault(p, b)
            fs_gaps.extend(h["gaps"])
            strands.append(h["minus"])
            if h["shi"] <= int_lo or h["slo"] > int_hi:
                h["ltr_only"] = True
            else:
                int_q.append((h["qlo"], h["qhi"]))
        fs_gaps = [g for g in fs_gaps if g[1] % 3 != 0]
        pident = pident_sum / aln_len if aln_len else 0.0
        minus_major = sum(strands) > len(strands) / 2

        # LTR coverage: hits that carry int sequence are read by subject
        # coordinate; hits lying inside one LTR copy are placed by collinearity
        # with the int alignment, because the two copies are identical
        ltr_cov = {"5'LTR": set(), "3'LTR": set()}
        ambiguous = 0
        for h in accepted:
            if h["ltr_only"]:
                continue
            for p in h["cov"]:
                if p < int_lo:
                    ltr_cov["5'LTR"].add(p)
                elif p >= int_hi:
                    ltr_cov["3'LTR"].add(p - int_hi)
        int_lo_q = min((q[0] for q in int_q), default=None)
        int_hi_q = max((q[1] for q in int_q), default=None)
        for h in accepted:
            if not h["ltr_only"]:
                continue
            if int_lo_q is None:
                side, ambiguous = "both", 1
            elif h["qhi"] < int_lo_q:
                side = "3'LTR" if minus_major else "5'LTR"
            elif h["qlo"] > int_hi_q:
                side = "5'LTR" if minus_major else "3'LTR"
            else:
                side, ambiguous = "both", 1
            local = [p if h["slo"] <= int_lo else p - int_hi
                     for p in h["cov"]]
            for t in (["5'LTR", "3'LTR"] if side == "both" else [side]):
                ltr_cov[t].update(local)
            h["side"] = side

        for h in accepted:
            f = h["f"]
            region = ("5'LTR" if h["shi"] <= int_lo else
                      "3'LTR" if h["slo"] > int_hi else "int")
            local_lo = local_hi = ""
            if region == "5'LTR":
                local_lo, local_hi = h["slo"], h["shi"]
            elif region == "3'LTR":
                local_lo, local_hi = h["slo"] - int_hi, h["shi"] - int_hi
            blocks.append({"sample": sample, "contig": contig, "rid": rid,
                           "qlo": h["qlo"], "qhi": h["qhi"],
                           "slo": h["slo"], "shi": h["shi"],
                           "strand": "minus" if h["minus"] else "plus",
                           "pident": f[2], "length": h["length"],
                           "bitscore": f[10], "region": region,
                           "side": h["side"], "local_lo": local_lo,
                           "local_hi": local_hi})

        for name in INT_GENES:
            if name not in spans:
                continue
            bs, be = spans[name]
            cov, stops, fs = score_gene(bs, be, cov_pos, fs_gaps, ref)
            g = grade(cov, stops, fs)
            rows.append([sample, contig, rid, str(len(queries[rid])), name,
                         f"{bs}-{be}", str(be - bs), f"{cov:.3f}",
                         str(stops), str(fs), g, status_of(cov, g),
                         f"{pident:.1f}", str(aln_len),
                         "minus" if minus_major else "plus", str(ambiguous)])
        for side, lo in (("5'LTR", 0), ("3'LTR", int_hi)):
            cov = len(ltr_cov[side]) / ltr_len
            rows.append([sample, contig, rid, str(len(queries[rid])), side,
                         f"{lo}-{lo + ltr_len}", str(ltr_len), f"{cov:.3f}",
                         "-", "-", "-",
                         "present" if cov >= 0.2 else "absent",
                         f"{pident:.1f}", str(aln_len),
                         "minus" if minus_major else "plus", str(ambiguous)])

    with open(args.out_tsv, "w") as fh:
        fh.write("\t".join(STRUCTURE_HEADER) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    with open(args.out_blocks, "w") as fh:
        fh.write("\t".join(BLOCKS_HEADER) + "\n")
        for b in blocks:
            fh.write("\t".join(str(x) for x in [
                b["sample"], b["contig"], b["rid"], b["qlo"], b["qhi"],
                b["slo"], b["shi"], b["strand"], b["pident"], b["length"],
                b["bitscore"], b["region"], b["side"],
                f"{b['local_lo']}-{b['local_hi']}"
                if b["local_lo"] != "" else "-"]) + "\n")
    logger.info(f"alleles={len(queries)} rows={len(rows)} "
                f"blocks={len(blocks)}")


if __name__ == "__main__":
    main()
