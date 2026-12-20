#!/usr/bin/env python3
"""Grade consensus ORF blocks per provirus locus.

Per locus: concatenate its int-family annotation segments (rmsk, mm10
coordinates), align to the family consensus from the te library, and
grade every consensus ORF block (>=300 bp, + strand frames):
intact (cov>=0.95, 0 premature stops, 0 frameshift gaps), disrupted
(>=1 premature stop), frameshifted (>=1 non-3n gap, no stops),
uncalled (cov<0.80).
"""
import argparse
import logging
import os
import subprocess
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

STOPS = {"TAA", "TAG", "TGA"}

logger = logging.getLogger("assess_orf")

Segment = Tuple[str, int, int, str]
Block = Tuple[int, int, int]


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("assess_orf")


def load_fai(fasta: str) -> Dict[str, Tuple[int, int, int, int]]:
    """Read the .fai index as name -> (length, offset, linebases, linewidth)."""
    index: Dict[str, Tuple[int, int, int, int]] = {}
    with open(fasta + ".fai") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            index[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
    return index


def fetch(index: Dict[str, Tuple[int, int, int, int]], fasta: str,
          chrom: str, start0: int, end0: int) -> str:
    """Fetch 0-based half-open [start0, end0) sequence, uppercased."""
    length, offset, linebases, linewidth = index[chrom]
    start0 = max(0, start0)
    end0 = min(length, end0)
    seq: List[str] = []
    with open(fasta, "rb") as fh:
        pos = start0
        while pos < end0:
            line_start = offset + (pos // linebases) * linewidth
            within = pos % linebases
            take = min(linebases - within, end0 - pos)
            fh.seek(line_start + within)
            seq.append(fh.read(take).decode("ascii"))
            pos += take
    return "".join(seq).upper()


def extract_consensus(te_lib: str, consensus_id: str) -> str:
    """Extract the named consensus sequence from the te library fasta."""
    name: Optional[str] = None
    cur: List[str] = []
    cons: Optional[str] = None
    with open(te_lib) as fh:
        for line in fh:
            if line.startswith(">"):
                if name == consensus_id:
                    cons = "".join(cur)
                    break
                name = line[1:].split()[0]
                cur = []
            else:
                if name == consensus_id:
                    cur.append(line.strip())
        if cons is None and name == consensus_id:
            cons = "".join(cur)
    if not cons:
        raise RuntimeError(f"consensus {consensus_id} not found in {te_lib}")
    return cons


def find_orf_blocks(cons: str) -> List[Block]:
    """Find + strand ORF blocks (>=300 bp, no stop codons) in the consensus."""
    blocks: List[Block] = []
    for f in range(3):
        codons = [(i, cons[i:i + 3]) for i in range(f, len(cons) - 2, 3)]
        run_start = 0
        for j, (i, c) in enumerate(codons):
            if c in STOPS:
                if codons[run_start][1] != STOPS and (i - codons[run_start][0]) >= 300:
                    blocks.append((f, codons[run_start][0], i + 3))
                run_start = j + 1
        if run_start < len(codons):
            i_end = codons[-1][0] + 3
            if codons[run_start][1] != STOPS and (i_end - codons[run_start][0]) >= 300:
                blocks.append((f, codons[run_start][0], i_end))
    blocks.sort(key=lambda b: b[1])
    return blocks


def load_loci(path: str) -> List[Dict[str, str]]:
    """Load loci rows from the loci TSV."""
    loci: List[Dict[str, str]] = []
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            loci.append(dict(zip(h, line.rstrip("\n").split("\t"))))
    return loci


def load_int_segments(rmsk_gtf: str, int_family: str,
                      loci: List[Dict[str, str]]) -> Dict[str, List[Segment]]:
    """Scan the rmsk GTF for int-family segments overlapping each locus span.

    Returns locus_id -> [(chrom, start, end, copy_id)] with 1-based
    inclusive coordinates, sorted by start.
    """
    spans = {L["locus_id"]: (L["chrom_mmul10"], int(L["span_start"]),
                             int(L["span_end"])) for L in loci}
    segs: Dict[str, List[Segment]] = {lid: [] for lid in spans}
    with open(rmsk_gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            if int_family not in line:
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attrs = parse_attrs(f[8])
            if attrs.get("gene_id") != int_family:
                continue
            chrom = f[0][3:] if f[0].startswith("chr") else f[0]
            s, e = int(f[3]), int(f[4])
            # assign to the locus with the LARGEST overlap, not the first
            # hit: adjacent solo loci can share 1-2 bp of span overlap and
            # a first-match break starves one locus to an empty sequence
            best_lid, best_ov = None, 0
            for lid, (lc, ls, le) in spans.items():
                if chrom != lc:
                    continue
                ov = min(e, le) - max(s, ls) + 1
                if ov > best_ov:
                    best_lid, best_ov = lid, ov
            if best_lid is not None:
                segs[best_lid].append((chrom, s, e,
                                       attrs.get("transcript_id", "")))
    for lid in segs:
        segs[lid].sort(key=lambda x: x[1])
    return segs


def parse_attrs(s: str) -> Dict[str, str]:
    """Parse a GTF attribute string into a key/value dict."""
    attrs: Dict[str, str] = {}
    for part in s.strip().split(";"):
        part = part.strip()
        if " " in part:
            k, v = part.split(" ", 1)
            attrs[k] = v.strip().strip('"')
    return attrs


def write_int_concat(segs: Dict[str, List[Segment]], mm10_fasta: str,
                     out_fa: str) -> int:
    """Write per-locus concatenated int sequences; return locus count.

    Loci whose contig is absent from the annotation fasta index (random
    contigs under a different naming scheme) are skipped.
    """
    index = load_fai(mm10_fasta)
    written = 0
    skipped: List[str] = []
    empty: List[str] = []
    with open(out_fa, "w") as fh:
        for lid in sorted(segs):
            parts = sorted(segs[lid], key=lambda x: x[1])
            if any(c not in index for c, _s, _e, _cid in parts):
                skipped.append(lid)
                continue
            seq = "".join(fetch(index, mm10_fasta, c, s - 1, e)
                          for c, s, e, _ in parts)
            if not seq:
                empty.append(lid)
                continue
            fh.write(f">{lid} int_concat {len(seq)}bp "
                     f"{'+'.join(p[3] for p in parts)}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")
            written += 1
    if skipped:
        logger.warning(
            f"skipped {len(skipped)} locus/loci on contigs absent from "
            f"the annotation fasta index: {skipped[:5]}")
    if empty:
        logger.warning(
            f"skipped {len(empty)} locus/loci with no int sequence: "
            f"{empty[:5]}")
    return written


def _blast_prefix(blast_sif: str) -> str:
    """Command prefix for blast tools: apptainer wrap when a SIF is given,
    plain PATH lookup otherwise (the engine may already run inside a
    blast-capable container, where nested apptainer would fail)."""
    if blast_sif:
        return f"apptainer exec --bind /data/16T {blast_sif} "
    return ""


def run_makeblastdb(cons_fa: str, db: str, blast_sif: str) -> None:
    """Build a nucleotide blast db from the consensus fasta inside the blast SIF."""
    cmd = (_blast_prefix(blast_sif) +
           f"makeblastdb -in {cons_fa} -dbtype nucl -out {db}")
    subprocess.run(cmd, shell=True, check=True, cwd="/data/16T/luosg",
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def run_blastn(int_fa: str, db: str, blast_sif: str, out_path: str) -> None:
    """Blast locus int-concats against the consensus db; write tabular hits."""
    cmd = (_blast_prefix(blast_sif) +
           f"blastn -task blastn -query {int_fa} -db {db} "
           "-evalue 1e-5 -num_alignments 50 "
           "-outfmt '6 qseqid sseqid pident length qstart qend sstart send "
           "qseq sseq bitscore'")
    with open(out_path, "w") as out:
        subprocess.run(cmd, shell=True, check=True, cwd="/data/16T/luosg",
                       stdout=out)


def load_hsps(blast_out: str) -> Dict[str, List[List[str]]]:
    """Parse blast tabular output into query -> HSP field lists."""
    hsps: Dict[str, List[List[str]]] = defaultdict(list)
    with open(blast_out) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            hsps[f[0]].append(f)
    return hsps


def grade(cov: float, stops: int, fs: int) -> str:
    """Grade an ORF block from coverage, premature stops and frameshift events."""
    if cov < 0.80:
        return "uncalled"
    if stops == 0 and fs == 0:
        return "intact"
    if stops > 0:
        return "disrupted"
    return "frameshifted"


def score_locus(hsp_list: List[List[str]],
                blocks: List[Tuple[str, int, int, int]],
                cons: str) -> List[List[str]]:
    """Score every named consensus block for one locus from its HSPs.

    blocks: [(name, frame, start, end)] — de novo ORF blocks (named
    ORF1..ORFn) plus optional gene-map spans (named by gene).
    """
    cov_pos: Dict[int, str] = {}
    fs_gaps: List[Tuple[int, int]] = []
    pident_sum = 0.0
    aln_len = 0
    for f in hsp_list:
        pident_sum += float(f[2]) * int(f[3])
        aln_len += int(f[3])
        qseq, sseq = f[8], f[9]
        cs = int(f[6])
        in_gap = False
        gap_start = 0
        gap_len = 0
        for qb, sb in zip(qseq, sseq):
            if qb == "-" or sb == "-":
                if not in_gap:
                    in_gap = True
                    gap_start = cs
                    gap_len = 0
                gap_len += 1
                if sb != "-":
                    cs += 1
            else:
                if in_gap:
                    fs_gaps.append((gap_start, gap_len))
                    in_gap = False
                cov_pos.setdefault(cs, qb)
                cs += 1
        if in_gap:
            fs_gaps.append((gap_start, gap_len))
    fs_gaps = [g for g in fs_gaps if g[1] % 3 != 0]
    pident = pident_sum / aln_len if aln_len else 0.0
    rows: List[List[str]] = []
    for name, bf, bs, be in blocks:
        block_len = be - bs
        covered = [p for p in range(bs, be) if p in cov_pos]
        cov = len(covered) / block_len
        fs_in = sum(1 for gs, gl in fs_gaps if bs <= gs < be)
        up_len = sum(gl for gs, gl in fs_gaps if gs < bs)
        if up_len % 3 != 0:
            fs_in += 1
        first_fs = min((gs for gs, gl in fs_gaps if bs <= gs < be),
                       default=be)
        if up_len % 3 != 0:
            first_fs = bs
        stops = 0
        for p in range(bs, min(be, first_fs) - 2, 3):
            cc = cons[p:p + 3]
            if cc in STOPS:
                continue
            lc = "".join(cov_pos.get(p + k, "N") for k in range(3))
            if lc in STOPS:
                stops += 1
        rows.append([name, f"{bs}-{be}", str(block_len),
                     f"{cov:.2f}", str(stops), str(fs_in),
                     grade(cov, stops, fs_in), f"{pident:.1f}", str(aln_len)])
    return rows


def load_gene_blocks(path: str) -> List[Tuple[str, int, int, int]]:
    """Load gene-map spans as extra named blocks (gene rows only)."""
    out: List[Tuple[str, int, int, int]] = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#") \
                    or line.startswith("gene\t"):
                continue
            parts = line.split("\t")
            if len(parts) >= 4 and parts[2].strip().isdigit():
                name = parts[0].strip()
                if parts[1].strip() not in ("", "-"):
                    out.append((name, 0, int(parts[2]), int(parts[3])))
    if not out:
        raise RuntimeError(f"no gene spans in gene map {path}")
    return out


def write_tsv(path: str, rows: List[List[str]]) -> None:
    """Write the ORF completeness TSV."""
    with open(path, "w") as fh:
        fh.write("locus_id\torf_block\tconsensus_span\tblock_len_bp\t"
                 "aligned_cov\tpremature_stops_pre_fs\tframeshift_events\tgrade\t"
                 "hsp_pident\thsp_aln_len\n")
        for row in rows:
            fh.write("\t".join(map(str, row)) + "\n")


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Grade consensus ORF blocks per provirus locus.")
    parser.add_argument("--loci-tsv", required=True,
                        help="Loci TSV written by load_loci.")
    parser.add_argument("--rmsk-gtf", required=True,
                        help="RepeatMasker TE GTF.")
    parser.add_argument("--te-lib", required=True,
                        help="TE consensus library fasta.")
    parser.add_argument("--consensus-id", required=True,
                        help="Consensus sequence id in the te library.")
    parser.add_argument("--int-family", required=True,
                        help="Internal family gene_id (e.g. HERVK-int).")
    parser.add_argument("--mm10-fasta", required=True,
                        help="mm10 reference fasta (with .fai index).")
    parser.add_argument("--out-tsv", required=True,
                        help="Output ORF completeness TSV.")
    parser.add_argument("--tmpdir", required=True,
                        help="Scratch directory for consensus, int-concats and blast db.")
    parser.add_argument("--gene-map", default=None,
                        help="Optional gene-map TSV (gene rows with consensus "
                             "spans); scored as extra per-gene rows.")
    parser.add_argument("--blast-sif", default="",
                        help="Apptainer SIF providing makeblastdb/blastn.")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger = setup_logging()
    args = build_parser().parse_args(argv)
    args.tmpdir = os.path.abspath(args.tmpdir)
    os.makedirs(args.tmpdir, exist_ok=True)
    cons_fa = os.path.join(args.tmpdir, "consensus.fa")
    int_fa = os.path.join(args.tmpdir, "loci_int_concat.fa")
    blast_out = os.path.join(args.tmpdir, "int_concat_vs_consensus.tsv")
    db = os.path.join(args.tmpdir, "blastdb", "consensus")
    os.makedirs(os.path.dirname(db), exist_ok=True)
    cons = extract_consensus(args.te_lib, args.consensus_id)
    with open(cons_fa, "w") as fh:
        fh.write(f">{args.consensus_id}\n")
        for i in range(0, len(cons), 80):
            fh.write(cons[i:i + 80] + "\n")
    blocks = [(f"ORF{i}", f, s0, e0) for i, (f, s0, e0)
              in enumerate(find_orf_blocks(cons), 1)]
    if args.gene_map:
        gene_blocks = load_gene_blocks(args.gene_map)
        blocks = blocks + gene_blocks
        logger.info(f"gene map: {len(gene_blocks)} gene blocks added")
    logger.info(f"consensus: {len(cons)} bp; blocks: {len(blocks)}")
    loci = load_loci(args.loci_tsv)
    segs = load_int_segments(args.rmsk_gtf, args.int_family, loci)
    n = write_int_concat(segs, args.mm10_fasta, int_fa)
    logger.info(f"{n} concatenated int sequences -> {int_fa}")
    run_makeblastdb(cons_fa, db, args.blast_sif)
    run_blastn(int_fa, db, args.blast_sif, blast_out)
    hsps = load_hsps(blast_out)
    logger.info(f"HSPs: {sum(len(v) for v in hsps.values())} for {len(hsps)} loci")
    rows: List[List[str]] = []
    for lid in sorted(segs):
        if lid not in hsps:
            rows.append([lid, "-", "-", "-", "-", "-", "-", "no_hsp", "-", "-"])
            continue
        for r in score_locus(hsps[lid], blocks, cons):
            rows.append([lid] + r)
    write_tsv(args.out_tsv, rows)
    logger.info(f"wrote {args.out_tsv} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
