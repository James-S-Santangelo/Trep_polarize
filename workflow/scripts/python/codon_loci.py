#!/usr/bin/env python3
"""
Choose the loci for codon alignments and write their CDS, one FASTA per locus
(records named by genome, as in the protein alignments).

A genome's copy of a locus passes when its CDS (Degenotate's extraction from
compleasm's gene coordinates; a terminal stop codon removed) is a whole
number of codons, has no internal stop, and translates to exactly the
genome's ungapped sequence in the untrimmed protein alignment. In-frame stop
codons, miniprot frameshifts, partial codons and ambiguous bases fail this,
and trimAl's back-translation would otherwise misalign the codons.

A failing genome is masked in that locus: its CDS is written as N codons (one
per residue), so trimAl can back-translate the alignment, and codon_sites.py
then leaves the genome out of the locus's codon alignment and makes it
missing data in the supermatrices. A locus with more than --max-masked
failing genomes is dropped. Only loci whose trimmed protein alignment exists
(--keep-dir) are considered.

Writes --table: locus, status (kept/dropped), masked genomes with reasons
("genome: reason" separated by "; ").
"""

import argparse
import os
import sys
from collections import Counter

from Bio import SeqIO
from Bio.Seq import Seq

STOPS = {"TAA", "TAG", "TGA"}


def check(cds, prot):
    cds = cds.upper()
    if len(cds) >= 3 and cds[-3:] in STOPS:
        cds = cds[:-3]
    if len(cds) % 3:
        return None, "CDS length not a multiple of 3"
    aa = str(Seq(cds).translate())
    if "*" in aa:
        return None, "internal stop codon"
    if aa != prot.upper():
        return None, "translation differs from the aligned protein"
    return cds, None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aln-dir", required=True, help="untrimmed protein alignments")
    ap.add_argument("--keep-dir", required=True, help="trimmed protein alignments")
    ap.add_argument("--cds", action="append", required=True, help="GENOME=cds.fa")
    ap.add_argument("--max-masked", type=int, default=2)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--table", required=True)
    ap.add_argument("--min-loci", type=int, default=20)
    a = ap.parse_args()

    cds = {}
    for item in a.cds:
        g, _, path = item.partition("=")
        cds[g] = {r.id: str(r.seq) for r in SeqIO.parse(path, "fasta")}

    loci = sorted(f[:-3] for f in os.listdir(a.keep_dir) if f.endswith(".fa"))
    os.makedirs(a.outdir, exist_ok=True)
    rows, kept, n_masked, by_genome = [], 0, 0, Counter()
    for b in loci:
        prots = {r.id: str(r.seq).replace("-", "")
                 for r in SeqIO.parse(os.path.join(a.aln_dir, f"{b}.fa"), "fasta")}
        if set(prots) != set(cds):
            sys.exit(f"ERROR: {b}: alignment genomes {sorted(prots)} differ from CDS genomes")
        out, masked = {}, []
        for g in sorted(prots):
            if b not in cds[g]:
                seq, why = None, "no CDS"
            else:
                seq, why = check(cds[g][b], prots[g])
            if seq is None:
                masked.append((g, why))
                out[g] = "NNN" * len(prots[g])
            else:
                out[g] = seq
        reasons = "; ".join(f"{g}: {why}" for g, why in masked)
        if len(masked) > a.max_masked:
            rows.append((b, "dropped", reasons))
            continue
        kept += 1
        n_masked += len(masked)
        by_genome.update(g for g, _ in masked)
        with open(os.path.join(a.outdir, f"{b}.fa"), "w") as fh:
            for g in sorted(out):
                fh.write(f">{g}\n{out[g]}\n")
        rows.append((b, "kept", reasons))

    with open(a.table, "w") as fh:
        fh.write("locus\tstatus\tmasked\n")
        for row in rows:
            fh.write("\t".join(row) + "\n")
    print(f"Loci kept for codon alignments: {kept} of {len(loci)} "
          f"(more than {a.max_masked} failing genomes: {len(loci) - kept}); "
          f"masked genome copies in kept loci: {n_masked}", file=sys.stderr)
    for g, n in by_genome.most_common():
        print(f"  masked in {n} loci: {g}", file=sys.stderr)
    if kept < a.min_loci:
        sys.exit(f"ERROR: only {kept} loci kept (minimum {a.min_loci})")


if __name__ == "__main__":
    main()
