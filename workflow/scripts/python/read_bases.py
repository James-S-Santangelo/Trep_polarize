#!/usr/bin/env python3
"""
Outgroup base per position of one chromosome from read pileups of one or
more outgroup samples (e.g. T. pallescens resequencing reads aligned to the
T. repens reference).

Reads stdin from
  bcftools mpileup -a FORMAT/AD -I ... | bcftools query -f '%POS\\t%REF\\t%ALT[\\t%AD]\\n'
For each sample: depth = summed AD over single-base alleles; called when
min_depth <= depth <= max_depth and the most common base has at least
--min-major-frac of the depth (heterozygous positions are therefore not
called). Across samples, called bases must agree; the outgroup base is then
that base, else missing.

'poly' marks positions where a sample looked heterozygous (second base at
>= 1 - min_major_frac, depth in range) or samples disagreed: candidate
polymorphism shared with the outgroup (relevant to incomplete lineage
sorting with a progenitor outgroup).

Writes an .npz with 'base' (uint8 codes, length = chromosome) and 'poly'
(packed bool), plus a stats TSV.
"""

import argparse
import sys

import numpy as np
import pandas as pd

from polarize_utils import base_code, log


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--length", type=int, required=True)
    ap.add_argument("--n-samples", type=int, required=True)
    ap.add_argument("--min-depth", type=int, required=True)
    ap.add_argument("--max-depth", type=int, required=True)
    ap.add_argument("--min-major-frac", type=float, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", required=True)
    a = ap.parse_args()

    L, ns = a.length, a.n_samples
    base = np.zeros(L, dtype=np.uint8)
    poly = np.zeros(L, dtype=bool)
    n_lines = n_called = n_poly = n_disagree = 0
    per_sample_called = [0] * ns
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        if len(f) != 3 + ns:
            sys.exit(f"ERROR: expected {3 + ns} columns, got {len(f)}: {line[:200]}")
        n_lines += 1
        pos = int(f[0])
        alleles = [f[1]] + (f[2].split(",") if f[2] != "." else [])
        codes = [base_code(x) for x in alleles]
        calls = []
        is_poly = False
        for s in range(ns):
            ad = f[3 + s]
            if ad == ".":
                continue
            counts = [0, 0, 0, 0, 0]
            for c, d in zip(codes, ad.split(",")):
                if c and d != ".":
                    counts[c] += int(d)
            dp = sum(counts)
            if dp < a.min_depth or dp > a.max_depth:
                continue
            order = sorted(range(1, 5), key=counts.__getitem__, reverse=True)
            top, second = counts[order[0]], counts[order[1]]
            if top >= a.min_major_frac * dp:
                calls.append(order[0])
                per_sample_called[s] += 1
            if second >= (1 - a.min_major_frac) * dp and second > 0:
                is_poly = True
        if calls:
            if all(c == calls[0] for c in calls):
                base[pos - 1] = calls[0]
                n_called += 1
            else:
                is_poly = True
                n_disagree += 1
        if is_poly:
            poly[pos - 1] = True
            n_poly += 1

    np.savez_compressed(a.out, base=base, poly=np.packbits(poly), length=np.int64(L))
    pd.DataFrame([{
        "chrom": a.chrom, "pileup_positions": n_lines, "called": n_called,
        "called_frac": n_called / L, "poly_flagged": n_poly, "samples_disagree": n_disagree,
        **{f"called_sample{i + 1}": c for i, c in enumerate(per_sample_called)},
    }]).to_csv(a.stats, sep="\t", index=False)
    log(f"{a.chrom}: called {n_called:,} positions ({n_called / L:.1%}); flagged {n_poly:,}")


if __name__ == "__main__":
    main()
