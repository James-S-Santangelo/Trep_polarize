#!/usr/bin/env python3
"""
Why did codon loci fail? Read-only diagnostic for nt/codon_loci.tsv.

For every failed (genome, locus) it compares the genome's CDS (Degenotate's
extraction, terminal stop removed) with its compleasm marker protein, and
reports: compleasm's frameshift count (full_table.tsv), the number of CDS
segments, CDS length mod 3, the number of ambiguous (non-ACGT) bases in the
CDS, the protein and translation lengths, and where they first differ
(protein position; whether within 2 residues of an exon junction). Then
summaries per genome and per failure type.

Usage (from results_prefix/species_tree; plain python3, no packages):
  python3 diagnose_codon_loci.py --lineage embryophyta_odb12 > codon_failures.tsv
"""

import argparse
import os
import sys
from collections import Counter, defaultdict

CODE = {a + b + c: aa for (a, b, c), aa in zip(
    [(x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG")}


def translate(s):
    return "".join(CODE.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def read_fasta(path):
    out, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = []
            elif name:
                out[name].append(line)
    return {k: "".join(v) for k, v in out.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dir", default=".", help="species_tree directory")
    ap.add_argument("--lineage", default="embryophyta_odb12")
    a = ap.parse_args()
    d = a.dir

    failed = []
    n_loci = n_dropped = 0
    with open(f"{d}/nt/codon_loci.tsv") as fh:
        hdr = next(fh).rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            n_loci += 1
            if len(hdr) == 2:  # older table: locus, status ("kept" or "genome: reason")
                if f[1] != "kept":
                    g, _, why = f[1].partition(": ")
                    failed.append((f[0], g, why))
                    n_dropped += 1
                continue
            n_dropped += f[1] == "dropped"
            for m in (f[2].split("; ") if len(f) > 2 and f[2] else []):
                g, _, why = m.partition(": ")
                failed.append((f[0], g, why))

    cache = {}

    def genome_data(g):
        if g not in cache:
            base = f"{d}/compleasm/{g}/{a.lineage}"
            prot = {k.split("_")[0]: v.upper().rstrip("*")
                    for k, v in read_fasta(f"{base}/gene_marker.fasta").items()}
            cds = read_fasta(f"{d}/cds/{g}/cds.fa")
            segs = defaultdict(list)
            with open(f"{base}/detected_genes.gff") as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) > 8 and f[2] == "CDS":
                        segs[f[8].split("Parent=")[1].split(";")[0]].append(
                            int(f[4]) - int(f[3]) + 1)
            fs = {}
            ft = f"{base}/full_table.tsv"
            if os.path.exists(ft):
                with open(ft) as fh:
                    hdr = next(fh).rstrip("\n").split("\t")
                    i_fs = hdr.index("Frameshift events") if "Frameshift events" in hdr else None
                    for line in fh:
                        f = line.rstrip("\n").split("\t")
                        if i_fs is not None and len(f) > i_fs and f[1] == "Single":
                            fs[f[0]] = f[i_fs]
            cache[g] = (prot, cds, segs, fs)
        return cache[g]

    print("locus\tgenome\treason\tframeshifts\tcds_segments\tgff_cds_len\tdegenotate_cds_len"
          "\tcds_len_mod3\tambiguous_bases"
          "\tprotein_len\ttranslation_len\tinternal_stops\tfirst_diff_aa\tat_exon_junction"
          "\tprotein_context\ttranslation_context")
    rows = []
    for locus, g, why in failed:
        prot, cds, segs, fs = genome_data(g)
        p = prot.get(locus, "")
        c = cds.get(locus, "").upper()
        if len(c) >= 3 and c[-3:] in ("TAA", "TAG", "TGA"):
            c = c[:-3]
        t = translate(c)
        amb = sum(1 for ch in c if ch not in "ACGT")
        first = next((i for i, (x, y) in enumerate(zip(p, t)) if x != y),
                     min(len(p), len(t)) if len(p) != len(t) else -1)
        # exon junctions in protein coordinates
        cum, junc = 0, []
        for L in segs.get(locus, [])[:-1]:
            cum += L
            junc.append(cum // 3)
        near = any(abs(first - j) <= 2 for j in junc) if first >= 0 else False
        ctx = lambda s: s[max(0, first - 5):first + 6] if first >= 0 else ""
        gff_len = sum(segs.get(locus, []))
        raw_len = len(cds.get(locus, ""))
        row = (locus, g, why, fs.get(locus, "NA"), len(segs.get(locus, [])), gff_len, raw_len,
               len(c) % 3, amb,
               len(p), len(t), t.count("*"), first, near, ctx(p), ctx(t))
        rows.append(row)
        print("\t".join(map(str, row)))

    out = sys.stderr
    print(f"\n{len(failed)} failing genome copies; {n_dropped} of {n_loci} loci dropped",
          file=out)
    print("\nfailures by genome:", file=out)
    for g, n in Counter(r[1] for r in rows).most_common():
        print(f"  {g}\t{n}", file=out)
    print("\nfailures by reason:", file=out)
    for why, n in Counter(r[2] for r in rows).most_common():
        print(f"  {why}\t{n}", file=out)
    diff = [r for r in rows if r[2].startswith("translation differs")]
    if diff:
        print(f"\n'translation differs' ({len(diff)}):", file=out)
        print(f"  with ambiguous bases in the CDS: {sum(r[8] > 0 for r in diff)}", file=out)
        print(f"  with compleasm frameshifts > 0: {sum(r[3] not in ('0', 'NA') for r in diff)}", file=out)
        print(f"  translation longer than protein: {sum(r[10] > r[9] for r in diff)}; "
              f"shorter: {sum(r[10] < r[9] for r in diff)}; same length: "
              f"{sum(r[10] == r[9] for r in diff)}", file=out)
        print(f"  first difference within 2 aa of an exon junction: {sum(r[13] for r in diff)}",
              file=out)
        print(f"  first difference at position 0: {sum(r[12] == 0 for r in diff)}", file=out)
        print("\nwhere the CDS is lost (translation shorter):", file=out)
        short = [r for r in diff if r[10] < r[9]]
        full_gff = [r for r in short if r[5] >= 3 * r[9]]
        print(f"  GFF CDS lines cover the whole protein: {len(full_gff)} "
              f"(of these, Degenotate's CDS shorter than the GFF total: "
              f"{sum(r[6] < r[5] for r in full_gff)})", file=out)
        print(f"  GFF CDS lines themselves too short: {len(short) - len(full_gff)}", file=out)


if __name__ == "__main__":
    main()
