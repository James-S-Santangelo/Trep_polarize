#!/usr/bin/env python3
"""
compleasm detected_genes.gff -> GFF for Degenotate's CDS extraction.

- Adds a gene feature per mRNA (ID=gene-<BUSCO>; the mRNA gets
  Parent=gene-<BUSCO>) and sets CDS phase 0 (compleasm writes "."; miniprot
  CDS start on a codon boundary, and Degenotate reads only the first CDS's
  phase). Degenotate needs both.
- Restores the last codon of genes whose miniprot alignment does not end at
  a stop codon. In that case miniprot's translated sequence (##STA, which
  compleasm writes as the marker protein) has one residue more than its CDS
  lines: the translation of the next codon in the genome. When a single-copy
  BUSCO's marker protein (terminal * removed) is exactly one residue longer
  than its CDS lines, the CDS line at the 3' end is extended by 3 bp in the
  direction of transcription (and its mRNA with it), so the CDS translates to
  the whole protein. Other mismatches are left for the codon step to judge.
"""

import argparse
import re
import sys
from collections import defaultdict


def read_markers(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0].split("_")[0]
                seqs[name] = seqs.get(name, []) + [[]]
            elif name:
                seqs[name][-1].append(line)
    # BUSCOs with one marker only (single-copy), length without terminal stop
    return {k: len("".join(v[0]).rstrip("*")) for k, v in seqs.items() if len(v) == 1}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--markers", required=True, help="compleasm gene_marker.fasta")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    plen = read_markers(a.markers)
    lines = [line.rstrip("\n").split("\t") for line in open(a.gff)]
    ids = defaultdict(int)
    mrna = {}  # mRNA ID -> line index
    cds = defaultdict(list)  # mRNA ID -> line indices of its CDS
    for i, f in enumerate(lines):
        if len(f) > 8 and f[2] == "mRNA":
            mid = re.search(r"ID=([^;]+)", f[8]).group(1)
            ids[mid] += 1
            mrna[mid] = i
        elif len(f) > 8 and f[2] == "CDS":
            cds[re.search(r"Parent=([^;]+)", f[8]).group(1)].append(i)

    extended = 0
    for mid, idx in cds.items():
        if ids[mid] != 1 or mid not in plen:
            continue
        total = sum(int(lines[i][4]) - int(lines[i][3]) + 1 for i in idx)
        if total != 3 * (plen[mid] - 1):
            continue
        strand = lines[idx[0]][6]
        if strand == "+":
            last = max(idx, key=lambda i: int(lines[i][4]))
            lines[last][4] = str(int(lines[last][4]) + 3)
        else:
            last = min(idx, key=lambda i: int(lines[i][3]))
            if int(lines[last][3]) <= 3:
                continue
            lines[last][3] = str(int(lines[last][3]) - 3)
        f = lines[mrna[mid]]  # the mRNA spans its CDS
        f[3] = str(min(int(f[3]), int(lines[last][3])))
        f[4] = str(max(int(f[4]), int(lines[last][4])))
        extended += 1

    with open(a.out, "w") as out:
        for f in lines:
            if len(f) < 9:
                out.write("\t".join(f) + "\n")
                continue
            if f[2] == "mRNA":
                mid = re.search(r"ID=([^;]+)", f[8]).group(1)
                out.write("\t".join(f[:2] + ["gene"] + f[3:8] + [f"ID=gene-{mid}"]) + "\n")
                f[8] = f[8].rstrip(";") + f";Parent=gene-{mid}"
            elif f[2] == "CDS":
                f[7] = "0"
            out.write("\t".join(f) + "\n")
    print(f"single-copy BUSCOs: {len(plen)}; CDS extended by the codon after miniprot's "
          f"last CDS line: {extended}", file=sys.stderr)


if __name__ == "__main__":
    main()
