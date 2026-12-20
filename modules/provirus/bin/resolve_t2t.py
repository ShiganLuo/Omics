#!/usr/bin/env python3
"""Resolve T2T coordinates for provirus loci via flank megablast.

Extracts flank sequences from the mm10 fasta, builds a T2T blast db,
megablasts the flanks, derives the T2T provirus span between the inner
edges of the two flank hits, and cross-checks lifted-bed element counts.
"""
import argparse
import logging
import os
import subprocess
from collections import defaultdict
from typing import Any, Dict, List, Optional, Tuple

Hit = Dict[str, Any]


def setup_logging() -> logging.Logger:
    """Configure and return the module logger."""
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s")
    return logging.getLogger("resolve_t2t")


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


def extract_flanks(flanks_bed: str, mm10_fasta: str, out_fa: str) -> int:
    """Extract flank sequences from the mm10 fasta into out_fa; return count."""
    index = load_fai(mm10_fasta)
    out: List[str] = []
    skipped: List[str] = []
    with open(flanks_bed) as fh:
        for line in fh:
            chrom, s, e, name, _sc, strand = line.rstrip("\n").split("\t")
            if chrom not in index:
                skipped.append(name)
                continue
            seq = fetch(index, mm10_fasta, chrom, int(s), int(e))
            if len(seq) != int(e) - int(s):
                raise RuntimeError(f"length mismatch {name}")
            out.append(f">{name} chr{chrom}:{s}-{e}\n{seq}\n")
    with open(out_fa, "w") as fh:
        fh.writelines(out)
    return len(out), len(skipped)


def _blast_prefix(blast_sif: str) -> str:
    """Command prefix for blast tools: apptainer wrap when a SIF is given,
    plain PATH lookup otherwise (the engine may already run inside a
    blast-capable container, where nested apptainer would fail)."""
    if blast_sif:
        return f"apptainer exec --bind /data/16T {blast_sif} "
    return ""

def run_makeblastdb(t2t_fasta: str, db: str, blast_sif: str) -> None:
    """Build a nucleotide blast db from the T2T fasta inside the blast SIF."""
    cmd = (_blast_prefix(blast_sif) +
           f"makeblastdb -in {t2t_fasta} -dbtype nucl -out {db}")
    subprocess.run(cmd, shell=True, check=True, cwd="/data/16T/luosg",
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def run_megablast(flank_fa: str, db: str, blast_sif: str, threads: int,
                  out_path: str) -> None:
    """Megablast flanks against the T2T db; write tabular hits to out_path."""
    cmd = (_blast_prefix(blast_sif) +
           f"blastn -task megablast -query {flank_fa} -db {db} "
           f"-max_target_seqs 20 -max_hsps 1 -evalue 1e-10 -num_threads {threads} "
           "-outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend "
           "sstart send evalue bitscore'")
    with open(out_path, "w") as out:
        subprocess.run(cmd, shell=True, check=True, cwd="/data/16T/luosg",
                       stdout=out)


def load_hits(blast_out: str) -> Dict[str, List[Hit]]:
    """Parse blast tabular output into query -> hit dicts."""
    hits: Dict[str, List[Hit]] = defaultdict(list)
    with open(blast_out) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            q = f[0]
            hits[q].append({
                "sseqid": f[1], "pident": float(f[2]), "length": int(f[3]),
                "qstart": int(f[6]), "qend": int(f[7]),
                "sstart": int(f[8]), "send": int(f[9]),
                "bitscore": float(f[11])})
    return hits


def load_qlens(flank_fa: str) -> Dict[str, int]:
    """Read flank fasta query lengths as name -> length."""
    qlens: Dict[str, int] = {}
    name = ""
    with open(flank_fa) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                qlens[name] = 0
            else:
                qlens[name] += len(line.strip())
    return qlens


def load_loci(path: str) -> List[Dict[str, str]]:
    """Load loci rows from the loci TSV."""
    loci: List[Dict[str, str]] = []
    with open(path) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            loci.append(dict(zip(h, line.rstrip("\n").split("\t"))))
    return loci


def load_lifted(path: str) -> Dict[str, List[Tuple[str, int, int, str]]]:
    """Load lifted-bed elements grouped by chromosome, sorted."""
    lifted_by_chrom: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            lifted_by_chrom[f[0]].append((f[0], int(f[1]), int(f[2]), f[3]))
    for c in lifted_by_chrom:
        lifted_by_chrom[c].sort()
    return lifted_by_chrom


def best_unique(hits: Dict[str, List[Hit]], qlens: Dict[str, int],
                qname: str) -> Tuple[Optional[Hit], str]:
    """Best hit plus uniqueness flags; require >=90% query coverage."""
    hs = sorted(hits.get(qname, []), key=lambda x: -x["bitscore"])
    hs = [x for x in hs if x["length"] >= 0.9 * qlens[qname]]
    if not hs:
        return None, "no_hit"
    best = hs[0]
    others = [x for x in hs[1:] if x["sseqid"] != best["sseqid"]]
    same_chrom_far = [x for x in hs[1:]
                      if x["sseqid"] == best["sseqid"]
                      and abs(x["sstart"] - best["sstart"]) > 10000]
    uniq = not others and not same_chrom_far
    return best, ("unique" if uniq else "multi")


def inner_edge(hit: Hit, side: str) -> int:
    """T2T coordinate of the flank edge facing the provirus.

    side 'L': inner edge corresponds to the query's end (qend);
    side 'R': inner edge corresponds to the query's start (qstart).
    For plus hits qstart->sstart, qend->send; minus hits qstart->send, qend->sstart.
    """
    plus = hit["sstart"] <= hit["send"]
    if side == "L":
        return hit["send"] if plus else hit["sstart"]
    return hit["sstart"] if plus else hit["send"]


def resolve_spans(loci: List[Dict[str, str]], hits: Dict[str, List[Hit]],
                  qlens: Dict[str, int],
                  lifted: Optional[Dict[str, List[Tuple[str, int, int, str]]]],
                  int_family: str,
                  ltr_families: List[str]) -> List[List[str]]:
    """Resolve T2T spans per locus and cross-check lifted-bed element counts."""
    fam_set = set(ltr_families) | {int_family}
    rows: List[List[str]] = []
    for L in loci:
        lid = L["locus_id"]
        span10 = int(L["span_bp"])
        bl, fl = best_unique(hits, qlens, f"{lid}_L")
        br, fr = best_unique(hits, qlens, f"{lid}_R")
        status = f"L:{fl};R:{fr}"
        t2t_chrom = "NA"
        t2t_start: object = "NA"
        t2t_end: object = "NA"
        t2t_span: object = "NA"
        note = ""
        span_start_i = 0
        span_end_i = 0
        if bl and br and bl["sseqid"] == br["sseqid"]:
            both_plus = (bl["sstart"] <= bl["send"] and br["sstart"] <= br["send"])
            both_minus = (bl["sstart"] > bl["send"] and br["sstart"] > br["send"])
            t2t_chrom = bl["sseqid"]
            if both_plus:
                s0 = inner_edge(bl, "L") + 1
                e0 = inner_edge(br, "R") - 1
            elif both_minus:
                s0 = inner_edge(br, "R") + 1
                e0 = inner_edge(bl, "L") - 1
            else:
                note = "mixed-orientation"
                s0 = e0 = 0
            if note != "mixed-orientation":
                t2t_start = s0
                t2t_end = e0
                if s0 < e0:
                    span_start_i = s0
                    span_end_i = e0
                    t2t_span = e0 - s0 + 1
                    if abs(t2t_span - span10) > 0.5 * span10:
                        note = f"span-mismatch({t2t_span} vs {span10})"
                else:
                    note = "flanks-overlap-or-inverted"
        elif bl and br:
            note = "flanks-on-different-t2t-contigs"
        n_hk_count = 0
        if lifted is not None and t2t_span != "NA":
            for c, s, e, name in lifted.get(t2t_chrom, []):
                if e >= span_start_i and s <= span_end_i and name in fam_set:
                    n_hk_count += 1
        n_hk: object = "NA" if lifted is None else n_hk_count
        rows.append([lid, L["kind"], f"chr{L['chrom_mmul10']}", L["span_start"],
                     L["span_end"], str(span10), t2t_chrom,
                     str(t2t_start), str(t2t_end), str(t2t_span),
                     str(n_hk), status + (f";{note}" if note else "")])
    return rows


def write_tsv(path: str, rows: List[List[str]]) -> None:
    """Write the T2T-resolved loci TSV."""
    with open(path, "w") as fh:
        fh.write("locus_id\tkind\tchrom_mmul10\tmm10_start\tmm10_end\tmm10_span_bp\t"
                 "t2t_chrom\tt2t_start\tt2t_end\tt2t_span_bp\t"
                 "lifted_hk_elements_in_span\tflank_hit_status\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def build_parser() -> argparse.ArgumentParser:
    """Build the command-line parser."""
    parser = argparse.ArgumentParser(
        description="Resolve T2T coordinates for provirus loci via flank megablast.")
    parser.add_argument("--flanks-bed", required=True,
                        help="Flank BED written by load_loci.")
    parser.add_argument("--mm10-fasta", required=True,
                        help="mm10 reference fasta (with .fai index).")
    parser.add_argument("--t2t-fasta", required=True,
                        help="T2T reference fasta for the blast db.")
    parser.add_argument("--loci-tsv", required=True,
                        help="Loci TSV written by load_loci.")
    parser.add_argument("--out-tsv", required=True,
                        help="Output T2T-resolved loci TSV.")
    parser.add_argument("--tmpdir", required=True,
                        help="Scratch directory for flanks fasta, blast db and hits.")
    parser.add_argument("--blast-sif", default="",
                        help="Apptainer SIF providing makeblastdb/blastn.")
    parser.add_argument("--lifted-bed", default=None,
                        help="Optional lifted rmsk BED for element cross-check.")
    parser.add_argument("--blast-threads", type=int, default=16,
                        help="blastn threads.")
    parser.add_argument("--int-family", default="HERVK-int",
                        help="Internal family name for the lifted cross-check.")
    parser.add_argument("--ltr-family", default="",
                        help="LTR family name(s) for the lifted cross-check; "
                             "comma-joined for a family set.")
    return parser


def main(argv: Optional[List[str]] = None) -> None:
    """Command-line entry point."""
    logger = setup_logging()
    args = build_parser().parse_args(argv)
    args.tmpdir = os.path.abspath(args.tmpdir)
    os.makedirs(args.tmpdir, exist_ok=True)
    flank_fa = os.path.join(args.tmpdir, "flanks.fa")
    blast_out = os.path.join(args.tmpdir, "flanks_vs_t2t.tsv")
    db = os.path.join(args.tmpdir, "blastdb", "t2t")
    os.makedirs(os.path.dirname(db), exist_ok=True)
    n, n_skip = extract_flanks(args.flanks_bed, args.mm10_fasta, flank_fa)
    if n_skip:
        logger.warning(
            f"skipped {n_skip} flank(s) on contigs absent from the "
            f"annotation fasta index (cannot be bridged)")
    logger.info(f"{n} flank sequences -> {flank_fa}")
    run_makeblastdb(args.t2t_fasta, db, args.blast_sif)
    run_megablast(flank_fa, db, args.blast_sif, args.blast_threads, blast_out)
    hits = load_hits(blast_out)
    qlens = load_qlens(flank_fa)
    loci = load_loci(args.loci_tsv)
    lifted = load_lifted(args.lifted_bed) if args.lifted_bed else None
    rows = resolve_spans(loci, hits, qlens, lifted,
                         args.int_family, args.ltr_family.split(","))
    write_tsv(args.out_tsv, rows)
    logger.info(f"wrote {args.out_tsv}")


if __name__ == "__main__":
    main()
