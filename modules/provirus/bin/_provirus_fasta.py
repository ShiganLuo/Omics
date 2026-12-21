#!/usr/bin/env python3
"""FASTA helpers shared by the provirus module bin scripts.

read_fasta loads a whole FASTA into memory and is meant for the small files
the module writes (allele windows, contigs, provirus references). load_fai
and fetch_region read one region out of an indexed reference FASTA, so a
locus query never loads the whole assembly into memory.
"""
from typing import Dict, List, Optional, Tuple

FaiEntry = Tuple[int, int, int, int]


def read_fasta(path: str) -> Dict[str, str]:
    """Return record name -> uppercased sequence of a FASTA file."""
    recs: Dict[str, str] = {}
    name: Optional[str] = None
    buf: List[str] = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    recs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        recs[name] = "".join(buf).upper()
    return recs


def write_fasta(path: str, recs: Dict[str, str], width: int = 80) -> None:
    """Write name -> sequence records to a FASTA file."""
    with open(path, "w") as fh:
        for name, seq in recs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def load_fai(fasta: str) -> Dict[str, FaiEntry]:
    """Read the .fai index as name -> (length, offset, linebases, linewidth)."""
    index: Dict[str, FaiEntry] = {}
    with open(fasta + ".fai") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            index[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
    return index


def fetch_region(index: Dict[str, FaiEntry], fasta: str, chrom: str,
                 start0: int, end0: int) -> str:
    """Fetch the 0-based half-open [start0, end0) sequence, uppercased."""
    if chrom not in index:
        raise KeyError(f"{chrom} is not in {fasta}.fai")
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
