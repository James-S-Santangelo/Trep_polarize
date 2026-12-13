#!/usr/bin/env python3
"""
Outgroup base per position of one chromosome from read pileups of one or
more outgroup samples (e.g. T. occidentale or T. pallescens resequencing
reads aligned to the T. repens reference).

Reads stdin from
  bcftools mpileup -a FORMAT/AD -I ... | bcftools query -f '%POS\\t%REF\\t%ALT[\\t%AD]\\n'
For each sample: depth = summed AD over single-base alleles; called when
min_depth <= depth <= max depth and the most common base has at least
--min-major-frac of the depth (heterozygous positions are therefore not
called). The max depth is per sample: --max-depth-mult x that sample's
median depth over covered positions of this chromosome (so samples of any
coverage are treated alike), capped by --max-depth if given. Across samples,
called bases must agree; the outgroup base is then that base, else missing.

'poly' marks positions where a sample looked heterozygous (second base at
>= 1 - min_major_frac of an in-range depth) or samples disagreed: candidate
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
    ap.add_argument("--max-depth-mult", type=float, required=True)
    ap.add_argument("--max-depth", type=int, default=None)
    ap.add_argument("--min-major-frac", type=float, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", required=True)
    a = ap.parse_args()

    L, ns = a.length, a.n_samples
    # First pass: per sample, depth, top base, top and second counts.
    depth = np.zeros((ns, L), dtype=np.uint16)
    top = np.zeros((ns, L), dtype=np.uint8)
    top_n = np.zeros((ns, L), dtype=np.uint16)
    sec_n = np.zeros((ns, L), dtype=np.uint16)
    n_lines = 0
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        if len(f) != 3 + ns:
            sys.exit(f"ERROR: expected {3 + ns} columns, got {len(f)}: {line[:200]}")
        n_lines += 1
        i = int(f[0]) - 1
        alleles = [f[1]] + (f[2].split(",") if f[2] != "." else [])
        codes = [base_code(x) for x in alleles]
        for s in range(ns):
            ad = f[3 + s]
            if ad == ".":
                continue
            counts = [0, 0, 0, 0, 0]
            for c, d in zip(codes, ad.split(",")):
                if c and d != ".":
                    counts[c] += int(d)
            dp = counts[1] + counts[2] + counts[3] + counts[4]
            if dp == 0:
                continue
            order = sorted(range(1, 5), key=counts.__getitem__, reverse=True)
            depth[s, i] = min(dp, 65535)
            top[s, i] = order[0]
            top_n[s, i] = min(counts[order[0]], 65535)
            sec_n[s, i] = min(counts[order[1]], 65535)

    # Per-sample depth limits from that sample's own coverage.
    max_dp = []
    medians = []
    for s in range(ns):
        cov = depth[s][depth[s] > 0]
        med = float(np.median(cov)) if len(cov) else 0.0
        medians.append(med)
        m = int(np.floor(a.max_depth_mult * med))
        if a.max_depth is not None:
            m = min(m, a.max_depth)
        max_dp.append(max(m, a.min_depth))

    base = np.zeros(L, dtype=np.uint8)
    poly = np.zeros(L, dtype=bool)
    agree_base = np.zeros(L, dtype=np.uint8)
    n_called_samples = np.zeros(L, dtype=np.uint8)
    disagree = np.zeros(L, dtype=bool)
    per_sample_called = []
    for s in range(ns):
        d = depth[s].astype(np.int32)
        ok = (d >= a.min_depth) & (d <= max_dp[s])
        called = ok & (top_n[s] >= a.min_major_frac * d)
        het = ok & (sec_n[s] > 0) & (sec_n[s] >= (1 - a.min_major_frac) * d)
        poly |= het
        per_sample_called.append(int(called.sum()))
        first = called & (n_called_samples == 0)
        later = called & (n_called_samples > 0)
        agree_base[first] = top[s][first]
        disagree |= later & (agree_base != top[s])
        n_called_samples[called] += 1
    good = (n_called_samples > 0) & ~disagree
    base[good] = agree_base[good]
    poly |= disagree

    np.savez_compressed(a.out, base=base, poly=np.packbits(poly), length=np.int64(L))
    st = {
        "chrom": a.chrom, "pileup_positions": n_lines, "called": int(good.sum()),
        "called_frac": good.sum() / L, "poly_flagged": int(poly.sum()),
        "samples_disagree": int(disagree.sum()),
    }
    for s in range(ns):
        st[f"sample{s + 1}_median_depth"] = medians[s]
        st[f"sample{s + 1}_max_depth"] = max_dp[s]
        st[f"sample{s + 1}_called"] = per_sample_called[s]
    pd.DataFrame([st]).to_csv(a.stats, sep="\t", index=False)
    log(f"{a.chrom}: called {good.sum():,} positions ({good.sum() / L:.1%}); "
        f"flagged {poly.sum():,}; median depths {medians}; max depths {max_dp}")


if __name__ == "__main__":
    main()
