#!/usr/bin/env python
"""Reading-frame and structure consequences of truncating somatic SNVs.

Subcommands
-----------
analyze   per-variant transcript/protein table for the truncating events
          (stop_gained + canonical splice donor/acceptor) of the stability
          gene-set variant table:
            * exon index / exon count, protein length, retained fraction,
              distance of the premature stop to the last exon-exon junction,
              NMD call (50-55 nt rule)
            * for splice donor/acceptor: exon length, exon-skip frame effect
              and the translated exon-skipped peptide (genome sequence)
figures   codon-level reading-frame figure for the splice events and, when a
          structure model directory is given, AlphaFold models coloured by
          retained / lost region for the truncating genes

The engine is self-contained; inputs are the variantmap program-variant table,
the VEP-annotated VCF map, a GENCODE-style GTF and the genome FASTA (+ .fai).
"""

import argparse
import csv
import glob
import os
import re
import sys
from collections import OrderedDict, defaultdict

STOP = {"TAA", "TAG", "TGA"}
_b = "TCAG"
_a = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {}
_i = 0
for _x in _b:
    for _y in _b:
        for _z in _b:
            CODON[_x + _y + _z] = _a[_i]
            _i += 1
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

SPLICE_CANONICAL = {"splice_acceptor_variant", "splice_donor_variant"}

DETAIL_COLUMNS = [
    "sample", "gene", "variant", "consequence", "display_class", "transcript",
    "protein_aa", "exon_total", "affected_exon", "protein_pos", "retained_frac",
    "jul_dist_bp", "nmd", "affected_exon_len", "frame", "skip_peptide_aa",
    "skip_stop_aa", "skip_shared_aa", "skip_alt_peptide", "cds_hgvsc",
    "exon_codon_start", "exon_codon_end", "hgvsp", "hu_protein",
]


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, columns, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                           lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def write_fasta(path, records):
    """Write FASTA records; records = [(header_without_gt, sequence), ...]."""
    with open(path, "w") as fh:
        for header, seq in records:
            fh.write(">%s\n" % header)
            for k in range(0, len(seq), 60):
                fh.write(seq[k:k + 60] + "\n")


class Fasta:
    """Region reader on a FASTA with a .fai index."""

    def __init__(self, path):
        self.path = path
        self.index = {}
        with open(path + ".fai") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                self.index[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
        self.fh = open(path, "rb")

    def fetch(self, chrom, start, end):
        """0-based half-open slice, upper-case."""
        size, offset, linebases, linewidth = self.index[chrom]
        out = []
        pos = start
        while pos < end:
            off = offset + (pos // linebases) * linewidth + (pos % linebases)
            n = min(linebases - pos % linebases, end - pos)
            self.fh.seek(off)
            out.append(self.fh.read(n).decode().upper())
            pos += n
        return "".join(out)


# ------------------------------------------------------------------ annotation
def load_transcripts(gtf, genes, tx_ids):
    """Exon/CDS layout of every transcript of the given genes (+ base ids)."""
    tx = {}
    tx_pat = re.compile(r'transcript_id "([^"]+)"')
    gene_pat = re.compile(r'gene_name "([^"]+)"')
    genes = set(genes)
    tx_ids = set(tx_ids)
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("exon", "CDS"):
                continue
            m = gene_pat.search(f[8])
            if not m or m.group(1) not in genes:
                continue
            tid = tx_pat.search(f[8]).group(1)
            d = tx.setdefault(tid, {"gene": m.group(1), "strand": f[6],
                                    "chrom": f[0], "exon": [], "CDS": [],
                                    "canonical": "Ensembl_canonical" in f[8]})
            if f[2] == "exon":
                d["exon"].append((int(f[3]), int(f[4])))
            else:
                d["CDS"].append((int(f[3]), int(f[4])))
    for d in tx.values():
        d["exon"] = sorted(d["exon"])
        d["CDS"] = sorted(d["CDS"])
    return tx


def pick_transcript(tx, gene, feature):
    """VEP transcript (base id) if GENCODE has it, else the gene's
    Ensembl canonical transcript, else the longest-CDS transcript."""
    base = (feature or "").split(".")[0]
    for tid, d in tx.items():
        if d["gene"] == gene and tid.split(".")[0] == base:
            return tid
    canon = [t for t, d in tx.items() if d["gene"] == gene and d["canonical"]]
    if canon:
        return canon[0]
    cands = [(sum(b - a + 1 for a, b in d["CDS"]), t)
             for t, d in tx.items() if d["gene"] == gene]
    if not cands:
        raise ValueError(f"No GENCODE transcript for {gene}")
    return max(cands)[1]


def read_csq_fields(vcf_path):
    with open(vcf_path) as fh:
        for line in fh:
            if line.startswith("##INFO=<ID=CSQ"):
                return line.split("Format: ")[1].split('"')[0].split("|")
    raise ValueError(f"No CSQ header in {vcf_path}")


def csq_lookup(vcf_map, wanted):
    """wanted: {(sample, chrom, pos, ref, alt): key}; returns key -> CSQ dict."""
    by_sample = defaultdict(dict)
    for k in wanted:
        by_sample[k[0]][("%s\t%s" % (k[1], k[2]))] = k
    out = {}
    for sample, keys in by_sample.items():
        path = vcf_map[sample]
        fields = read_csq_fields(path)
        with open(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                key = (sample, f[0], f[1], f[3], f[4].split(",")[0])
                if key not in wanted:
                    continue
                info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                for cs in info.get("CSQ", "").split(","):
                    dd = dict(zip(fields, cs.split("|")))
                    if dd.get("CANONICAL") == "YES" or dd.get("MANE") == "YES":
                        out[key] = dd
                        break
    return out


def transcript_sequence(fasta, d, skip_rank=None):
    """Spliced transcript (5'->3'), optionally dropping a 1-based exon."""
    ex = d["exon"]
    order = list(range(len(ex))) if d["strand"] == "+" else list(range(len(ex) - 1, -1, -1))
    segs = []
    for rank, idx in enumerate(order, start=1):
        if skip_rank is not None and rank == skip_rank:
            continue
        a, b = ex[idx]
        s = fasta.fetch(d["chrom"], a - 1, b)
        if d["strand"] == "-":
            s = s.translate(COMP)[::-1]
        segs.append(s)
    return "".join(segs)


def cds_offset(d):
    ex = d["exon"]
    order = list(range(len(ex))) if d["strand"] == "+" else list(range(len(ex) - 1, -1, -1))
    cds = d["CDS"]
    first = cds[0] if d["strand"] == "+" else cds[-1]
    off = 0
    for idx in order:
        a, b = ex[idx]
        if d["strand"] == "+":
            if a <= first[0] <= b:
                return off + (first[0] - a)
        else:
            if a <= first[1] <= b:
                return off + (b - first[1])
        off += b - a + 1
    raise ValueError("CDS start not found in exons")


def translate(seq):
    pep = []
    for k in range(0, len(seq) - 2, 3):
        aa = CODON.get(seq[k:k + 3], "X")
        if aa == "*":
            return "".join(pep), k // 3
        pep.append(aa)
    return "".join(pep), None


def exon_cds_codon_range(d, idx):
    """1-based codon range (first, last) of the CDS covered by exon idx."""
    ex = d["exon"]
    order = list(range(len(ex))) if d["strand"] == "+" else list(range(len(ex) - 1, -1, -1))
    cds_len = sum(b - a + 1 for a, b in d["CDS"])
    off = cds_offset(d)
    pos = 0
    for k in order:
        length = ex[k][1] - ex[k][0] + 1
        if k == idx:
            lo = max(pos, off)
            hi = min(pos + length - 1, off + cds_len - 1)
            if hi < lo:
                return None, None
            return (lo - off) // 3 + 1, (hi - off) // 3 + 1
        pos += length
    return None, None


def analyze(args):
    rows = read_tsv(args.program_variant)
    events = [r for r in rows
              if r["display_class"] == "nonsense"
              or any(t in SPLICE_CANONICAL for t in r["consequence"].split("&"))]
    if not events:
        raise ValueError("No truncating event (nonsense / canonical splice) in "
                         + args.program_variant)
    vcf_map = dict((r["experiment_sample_id"], r["vcf"])
                   for r in read_tsv(args.vcf_map))

    wanted = {}
    for r in events:
        loc, sub = r["variant"].split()
        chrom, pos = loc.split(":")
        ref, alt = sub.split(">")
        chrom = chrom if chrom.startswith("chr") else "chr" + chrom
        wanted[(r["sample_id"], chrom, pos, ref, alt)] = r
    csq = csq_lookup(vcf_map, wanted)

    fasta = Fasta(args.fasta)
    tx = load_transcripts(args.gtf, {r["gene"] for r in events},
                          {v.get("Feature", "") for v in csq.values()})

    out = []
    wt_records, mut_records = [], []
    for r in events:
        loc, sub = r["variant"].split()
        chrom, pos = loc.split(":")
        ref, alt = sub.split(">")
        chrom = chrom if chrom.startswith("chr") else "chr" + chrom
        cs = csq[(r["sample_id"], chrom, pos, ref, alt)]
        tid = pick_transcript(tx, r["gene"], cs.get("Feature"))
        d = tx[tid]
        ex = d["exon"]
        n = len(ex)
        order = list(range(n)) if d["strand"] == "+" else list(range(n - 1, -1, -1))
        ranks = {idx: rank for rank, idx in enumerate(order, start=1)}
        cds_len = sum(b - a + 1 for a, b in d["CDS"])
        prot_aa = cds_len // 3

        term = next((t for t in r["consequence"].split("&") if t in SPLICE_CANONICAL),
                    r["consequence"].split("&")[0])
        row = {"sample": r["sample_id"], "gene": r["gene"], "variant": r["variant"],
               "consequence": term, "display_class": r["display_class"],
               "transcript": tid, "protein_aa": prot_aa, "exon_total": n,
               "hgvsp": cs.get("HGVSp", ""),
               "hu_protein": (cs.get("SWISSPROT") or cs.get("TREMBL") or "").split(".")[0]}

        p = int(pos)
        token = f"{r['gene']}_{r['sample_id']}_{pos}_{ref}{alt}"
        if term == "stop_gained":
            idx = [k for k, (a, b) in enumerate(ex) if a <= p <= b][0]
            rank = ranks[idx]
            pp = int(cs["Protein_position"].split("-")[0])
            last = ex[order[-1]]
            dist = ((last[0] - 1) - p) if d["strand"] == "+" else (p - (last[1] + 1))
            wt_pep, _ = translate(transcript_sequence(fasta, d)[cds_offset(d):])
            mut_pep = wt_pep[:pp - 1]
            wt_records.append((f"{token}_WT {r['gene']} {r['variant']} {term} "
                               f"transcript={tid} aa={prot_aa}",
                               wt_pep))
            mut_records.append((f"{token}_MUT {r['gene']} {r['variant']} {term} "
                                f"transcript={tid} stop_at_codon={pp} "
                                f"aa={len(mut_pep)}",
                                mut_pep))
            row.update(affected_exon=rank, protein_pos=pp,
                       retained_frac=round(pp / prot_aa, 3), jul_dist_bp=dist,
                       nmd="escape" if (rank == n or dist <= 55) else "prone")
        else:
            if term == "splice_acceptor_variant":
                cand = [k for k, (a, b) in enumerate(ex)
                        if (d["strand"] == "+" and abs(a - 1 - p) <= 3)
                        or (d["strand"] == "-" and abs(b + 1 - p) <= 3)]
            else:
                cand = [k for k, (a, b) in enumerate(ex)
                        if (d["strand"] == "+" and abs(b + 1 - p) <= 3)
                        or (d["strand"] == "-" and abs(a - 1 - p) <= 3)]
            idx = cand[0]
            rank = ranks[idx]
            elen = ex[idx][1] - ex[idx][0] + 1
            seq = transcript_sequence(fasta, d, skip_rank=rank)
            off = cds_offset(d)
            pep, stop_i = translate(seq[off:])
            wt_pep, _ = translate(transcript_sequence(fasta, d)[off:])
            shared = 0
            for x, y in zip(wt_pep, pep):
                if x != y:
                    break
                shared += 1
            junc, junc_end = exon_cds_codon_range(d, idx)
            wt_records.append((f"{token}_WT {r['gene']} {r['variant']} {term} "
                               f"transcript={tid} aa={prot_aa}",
                               wt_pep))
            mut_records.append((f"{token}_MUT {r['gene']} {r['variant']} {term} "
                                f"transcript={tid} exon{rank}_skipped "
                                f"frame={'in-frame' if elen % 3 == 0 else 'frameshift'} "
                                f"aa={len(pep)}",
                                pep))
            row.update(affected_exon=rank, affected_exon_len=elen,
                       frame="in-frame" if elen % 3 == 0 else "frameshift",
                       skip_peptide_aa=len(pep), skip_stop_aa=stop_i,
                       skip_shared_aa=shared,
                       skip_alt_peptide=(pep[shared:] if elen % 3 else ""),
                       cds_hgvsc=cs.get("HGVSc", ""),
                       exon_codon_start=junc, exon_codon_end=junc_end)
        out.append(row)

    out.sort(key=lambda r: (r["gene"], r["sample"], r["variant"]))
    os.makedirs(args.outdir, exist_ok=True)
    write_tsv(os.path.join(args.outdir, "variant_consequence_detail.tsv"),
              DETAIL_COLUMNS, out)
    write_fasta(os.path.join(args.outdir, "protein_sequences_wildtype.fasta"),
                wt_records)
    write_fasta(os.path.join(args.outdir, "protein_sequences_mutant.fasta"),
                mut_records)
    print(f"analyze: {len(out)} truncating events -> "
          f"{os.path.join(args.outdir, 'variant_consequence_detail.tsv')}")


# ---------------------------------------------------------------------- figures
STYLE = {
    "same": dict(bg="#F2F2F2", nt="#595959", aa="#3A3A3A", edge="#C8C8C8"),
    "exon": dict(bg="#FDE3C8", nt="#8C510A", aa="#8C510A", edge="#E08214"),
    "alt": dict(bg="#F7D4CB", nt="#A50F15", aa="#A50F15", edge="#D6604D"),
    "stop": dict(bg="#B2182B", nt="#FFFFFF", aa="#FFFFFF", edge="#7F0000"),
}
GREY = "#BDBDBD"
LOST = "#D6604D"


def _probe(fig, tag):
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    boxes = []
    for ax in fig.axes:
        items = list(ax.texts)
        for axis in (ax.xaxis, ax.yaxis):
            for tick in axis.get_major_ticks():
                items += [tick.label1, tick.label2]
        items += [ax.xaxis.label, ax.yaxis.label]
        for t in items:
            if not t.get_text().strip() or not t.get_visible():
                continue
            bb = t.get_window_extent(rend)
            if bb.x0 == bb.x1:
                continue
            boxes.append((t.get_text(), bb))
    for t in fig.texts:
        if not t.get_visible():
            continue
        boxes.append((t.get_text(), t.get_window_extent(rend)))
    bad = 0
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            if boxes[i][1].overlaps(boxes[j][1]):
                print(f"[probe:{tag}] overlap {boxes[i][0]!r} vs {boxes[j][0]!r}")
                bad += 1
    fb = fig.bbox
    for txt, bb in boxes:
        if bb.x0 < 3 or bb.y0 < 3 or bb.x1 > fb.x1 - 3 or bb.y1 > fb.y1 - 3:
            print(f"[probe:{tag}] off-canvas {txt!r}")
            bad += 1
    print(f"[probe:{tag}] issues: {bad}")


def _codon_items(seq, lo, hi, style, numbers=None):
    numbers = numbers or {}
    out = []
    for i in range(lo, hi + 1):
        cs = seq[3 * (i - 1):3 * i]
        out.append(dict(kind="codon", seq=cs, aa=CODON.get(cs, "X"),
                        style=style, num=numbers.get(i)))
    return out


def _draw_row(ax, y0, items, height=0.8):
    x = 0.0
    for it in items:
        if it["kind"] == "codon":
            st = STYLE[it["style"]]
            ax.add_patch(plt_rect((x, y0), 1.0, height, facecolor=st["bg"],
                                  edgecolor=st["edge"], lw=0.6, zorder=3))
            for k, nt in enumerate(it["seq"]):
                ax.text(x + 0.1667 + k * 0.3333, y0 + height * 0.52, nt,
                        ha="center", va="center", fontsize=6.4, color=st["nt"], zorder=5)
            ax.text(x + 0.5, y0 - 0.32, it["aa"], ha="center", va="center",
                    fontsize=7.2, color=st["aa"], zorder=5)
            if it.get("num") is not None:
                ax.text(x + 0.5, y0 + height + 0.10, str(it["num"]), ha="center",
                        va="bottom", fontsize=6.2, color="#4D4D4D", zorder=5)
            x += 1.0
        elif it["kind"] == "note":
            ax.text(x + 0.15, y0 + height * 0.5, it["text"], ha="left", va="center",
                    fontsize=6.8, color="#333333", zorder=6)
            x += it["width"]
        else:
            w = it["width"]
            ax.add_patch(plt_rect((x + 0.08, y0), w - 0.16, height,
                                  facecolor=it.get("facecolor", "white"),
                                  edgecolor=it.get("edgecolor", "#9E9E9E"),
                                  lw=0.6, hatch=it.get("hatch"), zorder=2))
            if it.get("text"):
                ax.text(x + w / 2, y0 + height / 2, it["text"], ha="center",
                        va="center", fontsize=6.2, color="#333333", zorder=6,
                        linespacing=1.1)
            x += w
    return x


def plt_rect(xy, w, h, **kw):
    from matplotlib.patches import Rectangle
    return Rectangle(xy, w, h, **kw)


def variant_codon(d, fasta, variant, p):
    """Return (codon_no, wt_codon, mut_codon) for a genomic SNV on transcript d."""
    loc, sub = variant.split()
    _, pos = loc.split(":")
    pos = int(pos)
    _, alt = sub.split(">")
    ex = d["exon"]
    order = list(range(len(ex))) if d["strand"] == "+" else list(range(len(ex) - 1, -1, -1))
    tpos = 0
    found = None
    for idx in order:
        a, b = ex[idx]
        if a <= pos <= b:
            off_in = (pos - a) if d["strand"] == "+" else (b - pos)
            found = tpos + off_in
            break
        tpos += b - a + 1
    off = cds_offset(d)
    cds_i = found - off
    codon_no = cds_i // 3 + 1
    seq = transcript_sequence(fasta, d)[off:]
    wt = seq[(codon_no - 1) * 3:codon_no * 3]
    comp = str.maketrans("ACGT", "TGCA")
    cbase = alt if d["strand"] == "+" else alt.translate(comp)
    mut = list(wt)
    mut[cds_i % 3] = cbase
    return codon_no, wt, "".join(mut)


def readingframe_figures(detail, gtf, fasta_path, outdir, dpi):
    """One codon-level reading-frame PNG per gene + readingframe_figures.tsv."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    events = list(detail)
    if not events:
        raise ValueError("No truncating event to draw in reading-frame figure")
    fasta = Fasta(fasta_path)
    tx = load_transcripts(gtf, {r["gene"] for r in events},
                          {r["transcript"] for r in events})
    per_gene = OrderedDict()
    for row in events:
        per_gene.setdefault(row["gene"], []).append(row)
    manifest = []
    for gene, rows in per_gene.items():
        n_ev = len(rows)
        per_in = 2.45
        fig_h = per_in * n_ev + 0.35
        fig = plt.figure(figsize=(6.1, fig_h))
        for k, row in enumerate(rows):
            tid = row["transcript"]
            d = tx[tid]
            prot = int(row["protein_aa"])
            top = 0.08 + k * per_in
            y_head = 1.0 - top / fig_h
            axis_h = 1.55 / fig_h
            y_ax = 1.0 - (top + 0.32 + 1.55) / fig_h
            ax = fig.add_axes([0.135, y_ax, 0.85, axis_h])

            if row["consequence"] == "stop_gained":
                pp = int(row["protein_pos"])
                wt = transcript_sequence(fasta, d)[cds_offset(d):]
                codon_no, wt_codon, mut_codon = variant_codon(d, fasta,
                                                              row["variant"], pp)
                cp = codon_no
                row["_codon_no"] = cp
                lo = max(1, cp - 2)
                hi = min(prot, cp + 2)
                wt_items = (_codon_items(wt, lo, cp - 1, "same", {lo: lo, cp - 1: cp - 1})
                            + _codon_items(wt, cp, cp, "exon", {cp: cp})
                            + _codon_items(wt, cp + 1, hi, "same", {cp + 1: cp + 1, hi: hi})
                            + [dict(kind="block", width=0.9, text="\u2026",
                                    facecolor="white", edgecolor="#C8C8C8")]
                            + [dict(kind="note", width=1.5,
                                    text=f"\u2192 {prot} aa")])
                mut_items = (_codon_items(wt, lo, cp - 1, "same", {lo: lo, cp - 1: cp - 1})
                             + [dict(kind="codon", seq=mut_codon, aa="*",
                                     style="stop", num=cp)]
                             + _codon_items(wt, cp + 1, hi, "same", {cp + 1: cp + 1, hi: hi})
                             + [dict(kind="block", width=0.9, text="\u2026",
                                     facecolor="white", edgecolor="#C8C8C8")]
                             + [dict(kind="note", width=1.5,
                                     text=f"\u2192 ends: {cp - 1} aa")])
                ncod = (hi - lo + 1) + 0.9 + 1 + 1.5 + 0.4
                shift = "" if cp == pp else f" (transcript codon {cp}; VEP codon {pp})"
                desc = (f"codon {cp}: {wt_codon} \u2192 {mut_codon} (point substitution): "
                        f"premature stop, reading frame unchanged{shift}\n"
                        f"product {cp - 1} aa (wild type {prot} aa)")
                junc_wt = junc_mut = ""
            else:
                rank = int(row["affected_exon"])
                elen = int(row["affected_exon_len"])
                junc = int(row["exon_codon_start"])
                elen_end = int(row["exon_codon_end"])
                wt = transcript_sequence(fasta, d)[cds_offset(d):]
                sk = transcript_sequence(fasta, d, skip_rank=rank)[cds_offset(d):]
                lo = max(1, junc - 4)
                hi = junc + 6
                if row["frame"] == "in-frame":
                    del_aa = elen // 3
                    after = junc + del_aa
                    wt_items = (_codon_items(wt, lo, junc - 1, "same",
                                             {lo: lo, junc - 1: junc - 1})
                                + [dict(kind="block", width=3.0,
                                        text=f"exon {rank}\naa {junc}\u2013{junc + del_aa - 1}",
                                        facecolor=STYLE["exon"]["bg"],
                                        edgecolor=STYLE["exon"]["edge"])]
                                + _codon_items(wt, after, after + 6, "same",
                                               {after: after, after + 6: after + 6})
                                + [dict(kind="note", width=1.5,
                                        text=f"\u2192 {prot} aa")])
                    mut_items = (_codon_items(sk, lo, junc - 1, "same",
                                              {lo: lo, junc - 1: junc - 1})
                                 + [dict(kind="block", width=3.0,
                                         text=f"deleted\n{del_aa} aa",
                                         facecolor="white", edgecolor="#9E9E9E",
                                         hatch="////")]
                                 + _codon_items(sk, junc, junc + 6, "same",
                                                {junc: after, junc + 6: after + 6})
                                 + [dict(kind="note", width=1.5,
                                         text=f"\u2192 {prot - del_aa} aa")])
                    jx = junc - lo
                    ncod = 4 + 3.0 + 7 + 1.5 + 0.4
                    desc = (f"{elen} bp skipped = {del_aa} complete codons: the frame is preserved, "
                            f"residues {junc}\u2013{junc + del_aa - 1} are deleted\n"
                            f"and codon {after} directly follows codon {junc - 1} "
                            f"({prot} \u2192 {prot - del_aa} aa)")
                    junc_wt = f"exon {rank - 1} | exon {rank}"
                    junc_mut = f"exon {rank - 1} | exon {rank + 1}"
                else:
                    stop_i = int(row["skip_stop_aa"]) + 1
                    shared = int(row["skip_shared_aa"])
                    end_hi = min(hi, stop_i - 1)
                    wt_items = (_codon_items(wt, lo, junc - 1, "same", {lo: lo, junc - 1: junc - 1})
                                + _codon_items(wt, junc, hi, "exon", {junc: junc, hi: hi})
                                + [dict(kind="block", width=0.9, text="\u2026",
                                        facecolor="white", edgecolor="#C8C8C8")]
                                + _codon_items(wt, stop_i, stop_i, "exon", {stop_i: stop_i})
                                + [dict(kind="note", width=1.5,
                                        text=f"\u2192 {prot} aa")])
                    mut_items = (_codon_items(sk, lo, junc - 1, "same", {lo: lo, junc - 1: junc - 1})
                                 + _codon_items(sk, junc, end_hi, "alt",
                                                {junc: junc, end_hi: end_hi})
                                 + [dict(kind="block", width=0.9, text="\u2026",
                                         facecolor="white", edgecolor="#C8C8C8")]
                                 + [dict(kind="codon", seq=sk[3 * (stop_i - 1):3 * stop_i],
                                         aa="*", style="stop", num=stop_i)]
                                 + [dict(kind="note", width=1.5,
                                         text=f"\u2192 ends: {row['skip_peptide_aa']} aa")])
                    jx = junc - lo
                    ncod = (hi - lo + 1) + 0.9 + 1 + 1.5 + 0.4
                    desc = (f"{elen} bp skipped = {elen // 3} codons + {elen % 3} nt: the frame shifts by "
                            f"{elen % 3} nt after codon {shared}, so mutant codons {junc}\u2013{end_hi}\n"
                            f"differ from wild type at the same position; the new frame ends at a stop "
                            f"codon ({row['skip_peptide_aa']} aa peptide, not {prot} aa)")
                    junc_wt = f"exon {rank - 1} | exon {rank}  ({junc}\u2013{elen_end})"
                    junc_mut = f"exon {rank - 1} | exon {rank + 1}"

            _draw_row(ax, 2.55, wt_items)
            _draw_row(ax, 0.75, mut_items)
            if junc_wt or junc_mut:
                ax.plot([jx] * 2, [2.50, 3.55], color="#333333", lw=0.8, ls=(0, (3, 2)), zorder=6)
                ax.plot([jx] * 2, [0.70, 1.75], color="#333333", lw=0.8, ls=(0, (3, 2)), zorder=6)
                ax.text(jx - 0.08, 3.80, junc_wt, ha="right", va="bottom", fontsize=6.8)
                ax.text(jx + 0.08, -0.10, junc_mut, ha="left", va="top", fontsize=6.8)
            ax.set_yticks([2.95, 1.15])
            ax.set_yticklabels(["wild type",
                                "mutant" if row["consequence"] == "stop_gained" else "exon skipped"],
                               fontsize=7.4)
            ax.tick_params(axis="y", length=0, pad=5)
            ax.set_xticks([])
            ax.set_xlim(-0.2, ncod + 0.2)
            ax.set_ylim(-0.75, 4.15)
            for sp in ax.spines.values():
                sp.set_visible(False)
            label = short_hgvsp((row.get("hgvsp") or "").split(":")[-1]) or \
                row.get("cds_hgvsc", "").split(":")[-1]
            title = (f"{row['gene']}   {row['consequence'].replace('_', ' ')} "
                     f"{label}   (wild type {prot} aa)")
            fig.text(0.012, y_head, "ABCDEFGHIJKLMNOP"[k % 16], fontsize=11,
                     fontweight="bold", va="top")
            fig.text(0.055, y_head - 0.003, title, fontsize=8.4, va="top")
            fig.text(0.075, 1.0 - (top + 0.32 + 1.55 + 0.08) / fig_h, desc, fontsize=7.4,
                     va="top", linespacing=1.3)

        _probe(fig, f"readingframe:{gene}")
        name = f"readingframe_{gene}.png"
        path = os.path.join(outdir, name)
        fig.savefig(path, dpi=dpi)
        plt.close(fig)
        for row in rows:
            manifest.append({"gene": gene, "file": name,
                             "sample": row["sample"], "variant": row["variant"],
                             "consequence": row["consequence"],
                             "transcript": row["transcript"],
                             "wildtype_aa": row["protein_aa"],
                             "product_aa": (str(int(row.get("_codon_no", row["protein_pos"])) - 1)
                                            if row["consequence"] == "stop_gained"
                                            else row["skip_peptide_aa"]),
                             "frame": ("nonsense" if row["consequence"] == "stop_gained"
                                       else row["frame"])})
    mpath = os.path.join(outdir, "readingframe_figures.tsv")
    with open(mpath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["gene", "file", "sample", "variant",
                                           "consequence", "transcript",
                                           "wildtype_aa", "product_aa", "frame"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(manifest)
    return mpath


AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
       "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
       "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V", "Ter": "*"}


def short_hgvsp(h):
    """p.Glu978Ter -> p.E978*; anything unexpected is returned unchanged."""
    m = re.fullmatch(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", h or "")
    if not m:
        return h
    return f"p.{AA3.get(m.group(1), '?')}{m.group(2)}{AA3.get(m.group(3), '?')}"


def _render_structure(pdb, cutoff, out, mode="wt", size=900):
    """AlphaFold cartoon: mode 'wt' grey retained / translucent red lost;
    mode 'product' keeps only residues 1..cutoff (the changed product)."""
    from pymol import cmd
    cmd.reinitialize()
    cmd.load(pdb, "m")
    cmd.hide("everything")
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 0)
    cmd.set("antialias", 2)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.show("cartoon", "m")
    if mode == "product":
        cmd.remove(f"m and resi {cutoff + 1}-9999")
        cmd.color("teal", "m")
    else:
        cmd.color("gray70", "m")
        cmd.color("firebrick", f"m and resi {cutoff + 1}-9999")
        cmd.set("cartoon_transparency", 0.35, f"m and resi {cutoff + 1}-9999")
    cmd.orient("m")
    cmd.zoom("m", 3)
    cmd.ray(size, size)
    cmd.png(out)
    cmd.reinitialize()


def structure_figures(detail, structures_dir, outdir, dpi, tmpdir):
    """One two-panel PNG per protein + structure_figures.tsv manifest.

    Left: wild-type model (grey retained / translucent red lost or altered).
    Right: model of the changed product (retained residues only; teal)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from PIL import Image

    per_gene = OrderedDict()
    for row in detail:
        gene = row["gene"]
        if row["consequence"] == "stop_gained":
            plot_cut = int(row["protein_pos"]) - 1
            hgvsp = short_hgvsp((row.get("hgvsp") or "").split(":")[-1]) or f"p.{plot_cut}*"
            e = per_gene.setdefault(gene, {"stop": [], "hgvsp": [], "aa": int(row["protein_aa"]),
                                           "variants": []})
            e["stop"].append(plot_cut)
            if hgvsp not in e["hgvsp"]:
                e["hgvsp"].append(hgvsp)
            e["variants"].append(f"{row['sample']}:{row['variant']}")
        elif row["frame"] == "frameshift":
            e = per_gene.setdefault(gene, {"stop": [], "hgvsp": [], "aa": int(row["protein_aa"]),
                                           "variants": []})
            if "frameshift" not in e:
                e["frameshift"] = (int(row["skip_shared_aa"]), int(row["skip_peptide_aa"]),
                                   row.get("skip_alt_peptide", ""))
            e["variants"].append(f"{row['sample']}:{row['variant']}")

    manifest = []
    for gene, e in per_gene.items():
        if e.get("frameshift"):
            shared, pep_aa, alt = e["frameshift"]
            cutoff = shared
            label = f"frameshift at aa {shared + 1}   \u00b7   {pep_aa} aa peptide"
            change = (f"product: 1\u2013{shared} + {len(alt)} new residues, {pep_aa} aa total; "
                      f"structure panel shows residues 1\u2013{shared} only\n"
                      f"new C-terminal sequence ({len(alt)} aa): {alt}")
            seq_change = alt
        else:
            cutoff = min(e["stop"])
            pct = 100.0 * cutoff / e["aa"]
            label = f"{' / '.join(e['hgvsp'])}   \u00b7   {pct:.0f}% retained"
            change = (f"product: residues 1\u2013{cutoff} ({pct:.0f}% of wild type), "
                      f"{e['aa'] - cutoff} residues lost")
            seq_change = f"{e['aa']} -> {cutoff} aa"
        cands = sorted(glob.glob(os.path.join(structures_dir, f"{gene}*.pdb")))
        if not cands:
            print(f"[structure] no model for {gene} in {structures_dir}")
            continue
        full_png = os.path.join(tmpdir, f"{gene}_wt.png")
        prod_png = os.path.join(tmpdir, f"{gene}_product.png")
        _render_structure(cands[0], cutoff, full_png, mode="wt")
        _render_structure(cands[0], cutoff, prod_png, mode="product")

        fig = plt.figure(figsize=(5.8, 3.0))
        axA = fig.add_axes([0.03, 0.22, 0.45, 0.63])
        axB = fig.add_axes([0.52, 0.22, 0.45, 0.63])
        for ax, png, letter in ((axA, full_png, "A"), (axB, prod_png, "B")):
            ax.imshow(Image.open(png), interpolation="lanczos")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.axis("off")
            ax.text(0.0, 1.015, letter, transform=ax.transAxes, fontsize=10.5,
                    fontweight="bold", va="bottom", ha="left")
        axA.text(0.5, -0.02, "wild-type model", transform=axA.transAxes, fontsize=7.4,
                 va="top", ha="center")
        axB.text(0.5, -0.02, "product after the change", transform=axB.transAxes,
                 fontsize=7.4, va="top", ha="center")
        fig.text(0.03, 0.975, f"{gene}   {label}", fontsize=8.8, va="top")
        fig.text(0.03, 0.135, change, fontsize=7.0, va="top")
        handles = [Patch(facecolor=GREY, edgecolor="none", label="retained"),
                   Patch(facecolor=LOST, alpha=0.5, edgecolor="none",
                         label="lost after the stop (or altered by the frameshift)"),
                   Patch(facecolor="teal", edgecolor="none", label="product model")]
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.01),
                   ncol=3, frameon=False, fontsize=6.6, handlelength=1.1,
                   columnspacing=1.2, handletextpad=0.35)
        _probe(fig, f"structure:{gene}")
        name = f"structure_{gene}.png"
        out_png = os.path.join(outdir, name)
        fig.savefig(out_png, dpi=dpi)
        plt.close(fig)
        manifest.append({"gene": gene, "file": name, "label": label,
                         "cutoff_aa": cutoff, "protein_aa": e["aa"],
                         "sequence_change": seq_change,
                         "variants": ";".join(sorted(set(e["variants"])))})

    if not manifest:
        raise ValueError(f"No structure model matched the truncating genes in {structures_dir}")
    mpath = os.path.join(outdir, "structure_figures.tsv")
    with open(mpath, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["gene", "file", "label", "cutoff_aa",
                                           "protein_aa", "sequence_change", "variants"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(manifest)
    return mpath


def figures(args):
    detail = read_tsv(args.detail)
    os.makedirs(args.outdir, exist_ok=True)
    readingframe_figures(detail, args.gtf, args.fasta, args.outdir, args.dpi)
    if args.structures_dir:
        import shutil
        import tempfile
        tmpdir = tempfile.mkdtemp(prefix="proteinconsequence_")
        try:
            structure_figures(detail, args.structures_dir, args.outdir, args.dpi,
                              tmpdir)
        finally:
            shutil.rmtree(tmpdir, ignore_errors=True)
    print("figures written to", args.outdir)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)

    pa = sub.add_parser("analyze")
    pa.add_argument("--program-variant", required=True)
    pa.add_argument("--vcf-map", required=True)
    pa.add_argument("--gtf", required=True)
    pa.add_argument("--fasta", required=True)
    pa.add_argument("--outdir", required=True)

    pf = sub.add_parser("figures")
    pf.add_argument("--detail", required=True)
    pf.add_argument("--gtf", required=True)
    pf.add_argument("--fasta", required=True)
    pf.add_argument("--structures-dir", default="")
    pf.add_argument("--dpi", type=int, default=300)
    pf.add_argument("--outdir", required=True)

    args = ap.parse_args()
    if args.cmd == "analyze":
        analyze(args)
    else:
        figures(args)


if __name__ == "__main__":
    main()
