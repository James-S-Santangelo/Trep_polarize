#!/usr/bin/env python3
"""
One protein FASTA per BUSCO that compleasm found complete and single-copy in
every genome (records named by genome), from each genome's gene_marker.fasta.
compleasm protein names carry a suffix after the BUSCO id ("<id>_<n>"); a
BUSCO with more than one record in a genome is not single-copy and dropped.
Writes a stats TSV (per genome: single-copy BUSCOs; shared total).
"""

import argparse
import os
import sys
from collections import defaultdict

from Bio import SeqIO


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--marker", action="append", required=True, help="GENOME=gene_marker.fasta")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--min-scos", type=int, default=50)
    a = ap.parse_args()

    seqs = {}
    for item in a.marker:
        g, _, path = item.partition("=")
        d = defaultdict(list)
        for rec in SeqIO.parse(path, "fasta"):
            d[rec.id.split("_")[0]].append(str(rec.seq).rstrip("*"))
        seqs[g] = {k: v[0] for k, v in d.items() if len(v) == 1}
    shared = sorted(set.intersection(*(set(v) for v in seqs.values())))
    if len(shared) < a.min_scos:
        sys.exit(f"ERROR: only {len(shared)} BUSCOs single-copy in all genomes")
    os.makedirs(a.outdir, exist_ok=True)
    for b in shared:
        with open(os.path.join(a.outdir, f"{b}.fa"), "w") as fh:
            for g in sorted(seqs):
                fh.write(f">{g}\n{seqs[g][b]}\n")
    with open(a.stats, "w") as fh:
        fh.write("genome\tsingle_copy_buscos\n")
        for g in sorted(seqs):
            fh.write(f"{g}\t{len(seqs[g])}\n")
        fh.write(f"shared_by_all\t{len(shared)}\n")


if __name__ == "__main__":
    main()
