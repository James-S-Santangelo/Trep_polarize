#!/usr/bin/env python3
"""
From the codon alignments: the concatenated codon supermatrix with codon-
position charsets, and the 4-fold degenerate site supermatrix.

Inputs per locus (same file name in each directory):
  --codon-dir  trimmed codon alignments (trimAl -backtrans -automated1)
  --full-dir   untrimmed codon alignments (trimAl -backtrans, no trimming)
  --cols-dir   protein alignment columns kept by trimAl -automated1
               (its -colnumbering list, 0-based)
and per genome Degenotate's degeneracy-all-sites.bed for its CDS (name =
locus, 0-based CDS position, degeneracy code, base).

Genomes masked in a locus (--loci-table, from codon_loci.py; their codons
are N) are removed from that locus's codon alignment file, so gene trees
never see them, and are gaps in both supermatrices.

A site enters the 4-fold supermatrix when it is the third position of a kept
codon column and, in every unmasked genome, that codon has no gap and
Degenotate calls the base 4-fold degenerate. Checks, each fatal: the trimmed
codon alignment equals the kept codons of the untrimmed one (trimAl's
back-translation and column list agree), and every base used matches
Degenotate's base at that CDS position (the alignment-to-CDS coordinate
mapping is right).
"""

import argparse
import os
import sys
from collections import defaultdict


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name:
                seqs[name].append(line)
    return {k: "".join(v).upper() for k, v in seqs.items()}


def read_degeneracy(path, loci):
    """{locus: {cds_pos: (code, base)}} for the wanted loci."""
    out = defaultdict(dict)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] in loci:
                out[f[0]][int(f[1])] = (f[4], f[5].upper())
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--codon-dir", required=True)
    ap.add_argument("--full-dir", required=True)
    ap.add_argument("--cols-dir", required=True)
    ap.add_argument("--loci-table", required=True, help="codon_loci.py table")
    ap.add_argument("--degeneracy", action="append", required=True, help="GENOME=bed")
    ap.add_argument("--concat", required=True)
    ap.add_argument("--partitions", required=True)
    ap.add_argument("--fourfold", required=True)
    ap.add_argument("--fourfold-stats", required=True)
    ap.add_argument("--min-sites", type=int, default=1000)
    a = ap.parse_args()

    loci = sorted(f[:-3] for f in os.listdir(a.codon_dir) if f.endswith(".fa"))
    want = set(loci)
    masked = {}
    with open(a.loci_table) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[1] == "kept":
                masked[f[0]] = {m.split(": ")[0] for m in f[2].split("; ") if m}
    deg = {}
    for item in a.degeneracy:
        g, _, path = item.partition("=")
        deg[g] = read_degeneracy(path, want)
    genomes = sorted(deg)

    concat = {g: [] for g in genomes}
    ff = {g: [] for g in genomes}
    stats = []
    for b in loci:
        trimmed = read_fasta(os.path.join(a.codon_dir, f"{b}.fa"))
        full = read_fasta(os.path.join(a.full_dir, f"{b}.fa"))
        txt = open(os.path.join(a.cols_dir, f"{b}.txt")).read().strip()
        cols = [int(x) for x in txt.split(",") if x.strip()]
        if sorted(trimmed) != genomes or sorted(full) != genomes:
            sys.exit(f"ERROR: {b}: genomes differ from the degeneracy files")
        mk = masked[b]
        present = [g for g in genomes if g not in mk]
        for g in present:
            kept = "".join(full[g][3 * c:3 * c + 3] for c in cols)
            if kept != trimmed[g]:
                sys.exit(f"ERROR: {b} {g}: trimmed codon alignment is not the kept "
                         "codons of the untrimmed one")
        width = len(trimmed[genomes[0]])
        for g in genomes:
            concat[g].append("-" * width if g in mk else trimmed[g])
        if mk:  # the locus alignment keeps only the unmasked genomes
            with open(os.path.join(a.codon_dir, f"{b}.fa"), "w") as fh:
                for g in present:
                    fh.write(f">{g}\n{trimmed[g]}\n")
        # alignment column -> CDS position, per genome
        pos = {}
        for g in present:
            p, m = -1, []
            for ch in full[g]:
                if ch != "-":
                    p += 1
                    m.append(p)
                else:
                    m.append(None)
            pos[g] = m
        n4 = 0
        for c in cols:
            j = 3 * c + 2
            site = []
            for g in present:
                codon = full[g][3 * c:3 * c + 3]
                if "-" in codon:
                    break
                d = deg[g].get(b, {}).get(pos[g][j])
                if d is None:
                    sys.exit(f"ERROR: {b} {g}: no Degenotate call at CDS position {pos[g][j]}")
                code, base = d
                if base != full[g][j]:
                    sys.exit(f"ERROR: {b} {g}: alignment base {full[g][j]} != Degenotate "
                             f"base {base} at CDS position {pos[g][j]}")
                if code != "4":
                    break
                site.append(full[g][j])
            else:
                for g, ch in zip(present, site):
                    ff[g].append(ch)
                for g in mk:
                    ff[g].append("-")
                n4 += 1
        stats.append((b, len(cols), n4, ",".join(sorted(mk))))

    length = sum(len(x) for x in concat[genomes[0]])
    with open(a.concat, "w") as fh:
        for g in genomes:
            fh.write(f">{g}\n{''.join(concat[g])}\n")
    with open(a.partitions, "w") as fh:
        fh.write("#nexus\nbegin sets;\n")
        for i in (1, 2, 3):
            fh.write(f"  charset pos{i} = {i}-{length}\\3;\n")
        fh.write("end;\n")
    n_sites = len(ff[genomes[0]])
    with open(a.fourfold, "w") as fh:
        for g in genomes:
            fh.write(f">{g}\n{''.join(ff[g])}\n")
    with open(a.fourfold_stats, "w") as fh:
        fh.write("locus\tcodon_columns\tfourfold_sites\tmasked\n")
        for row in stats:
            fh.write("\t".join(map(str, row)) + "\n")
    print(f"Codon supermatrix: {len(loci)} loci, {length} columns; "
          f"4-fold sites: {n_sites}", file=sys.stderr)
    if n_sites < a.min_sites:
        sys.exit(f"ERROR: only {n_sites} 4-fold sites (minimum {a.min_sites})")


if __name__ == "__main__":
    main()
