#!/usr/bin/env python3
"""
Ancestral allele of each SNP in one chunk from est-sfs's p-value file.

est-sfs p-value file: header lines start with "0 "; then one line per input
site: site number, code, P(major allele ancestral), P-trees (joint states of
the internal nodes: none useful for 1 outgroup, 4 values = node between the
focal species and outgroup 1 for 2 outgroups, 16 values ordered
4 x outer + inner for 3 outgroups, so the focal-side node is the sum over
the outer index). Layout verified on est-sfs 2.04.

P(REF ancestral) per SNP:
  - subsample polymorphic (n odd, so no ties): major = more frequent allele
    in the subsample; P(REF anc) = P(major anc) if REF is major, else 1 - it.
    (method p_major)
  - SNP monomorphic in the subsample (lost to subsampling; est-sfs then gives
    P(fixed allele ancestral) vs any other base): with >= 2 outgroups use the
    focal-side node, conditioned on the two observed alleles:
    P(REF) / (P(REF) + P(ALT)) (method node1); with 1 outgroup,
    P(fixed allele ancestral) (method p_fixed).
AA = REF if P(REF anc) >= cutoff, ALT if <= 1 - cutoff, else "." (unresolved).

Writes the per-SNP TSV (with header) and a one-row TSV of est-sfs's
log-likelihood and rate estimates for the chunk.
"""

import argparse
import sys

import numpy as np
import pandas as pd

from polarize_utils import base_code


def parse_pvals(path, wanted_lines, n_out, n_lines_expected):
    """Return header dict and arrays (p_major, node1[4]) for wanted lines."""
    header = {}
    want = iter(wanted_lines)
    nxt = next(want, None)
    pm = np.full(len(wanted_lines), np.nan)
    node = np.full((len(wanted_lines), 4), np.nan)
    i = 0
    last = 0
    n_vals = {1: 1, 2: 4, 3: 16}[n_out]
    with open(path) as fh:
        for line in fh:
            if line.startswith("0 "):
                f = line.split()
                if f[1] == "ML":
                    header["log_likelihood"] = float(f[2])
                elif f[1] == "Rates:":
                    for k, v in zip(f[2::2], f[3::2]):
                        header[f"rate_{k}"] = float(v)
                elif f[1] == "kappa":
                    header["kappa"] = float(f[2])
                continue
            f = line.split()
            site = int(f[0])
            if site != last + 1:
                sys.exit(f"ERROR: p-value file not consecutive at site {site}")
            last = site
            if len(f) != 3 + n_vals:
                sys.exit(f"ERROR: {len(f)} columns at site {site}, expected {3 + n_vals}")
            if site == nxt:
                pm[i] = float(f[2])
                v = np.array(f[3:], dtype=float)
                if n_out == 2:
                    node[i] = v
                elif n_out == 3:
                    node[i] = v.reshape(4, 4).sum(axis=0)
                i += 1
                nxt = next(want, None)
    if last != n_lines_expected:
        sys.exit(f"ERROR: p-value file has {last} sites, data file had {n_lines_expected}")
    if nxt is not None:
        sys.exit("ERROR: SNP lines missing from the p-value file")
    return header, pm, node


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--index", required=True)
    ap.add_argument("--pvals", required=True)
    ap.add_argument("--input-stats", required=True)
    ap.add_argument("--n-outgroups", type=int, required=True)
    ap.add_argument("--cutoff", type=float, required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--out", required=True)
    ap.add_argument("--rates", required=True)
    a = ap.parse_args()

    idx = pd.read_csv(a.index, sep="\t", dtype={"outgroup_bases": str})
    n_lines = int(pd.read_csv(a.input_stats, sep="\t")["lines"].iloc[0])
    header, pm, node = parse_pvals(
        a.pvals, idx["line"].tolist(), a.n_outgroups, n_lines
    ) if n_lines else ({}, np.array([]), np.zeros((0, 4)))

    ref_c = np.array([base_code(x) for x in idx["ref"]], dtype=int) - 1
    alt_c = np.array([base_code(x) for x in idx["alt"]], dtype=int) - 1
    sr, sa = idx["sub_ref"].to_numpy(), idx["sub_alt"].to_numpy()
    poly_sub = (sr > 0) & (sa > 0)
    ref_major = sr > sa

    p_ref = np.where(ref_major, pm, 1 - pm)
    method = np.where(poly_sub, "p_major", "")
    mono = ~poly_sub
    if a.n_outgroups >= 2:
        rows = np.arange(len(idx))
        pr, pa = node[rows, ref_c], node[rows, alt_c]
        tot = pr + pa
        with np.errstate(invalid="ignore", divide="ignore"):
            p_node = np.where(tot > 0, pr / tot, np.nan)
        p_ref = np.where(mono, p_node, p_ref)
        method = np.where(mono, "node1", method)
    else:
        fixed_ref = sa == 0
        p_ref = np.where(mono, np.where(fixed_ref, pm, 1 - pm), p_ref)
        method = np.where(mono, "p_fixed", method)
    # Even n can tie; est-sfs's choice of major is then unknown, so no call.
    tie = poly_sub & (sr == sa)
    p_ref = np.where(tie, np.nan, p_ref)
    method = np.where(tie, "tie", method)

    aa = np.where(p_ref >= a.cutoff, idx["ref"], np.where(p_ref <= 1 - a.cutoff, idx["alt"], "."))
    out = pd.DataFrame({
        "#chrom": a.chrom, "pos": idx["pos"], "ref": idx["ref"], "alt": idx["alt"],
        "ac": idx["ac"], "an": idx["an"], "sub_alt": sa, "n_sub": sr + sa,
        "p_major_ancestral": np.round(pm, 6), "p_ref_ancestral": np.round(p_ref, 6),
        "method": method, "aa": aa, "outgroup_bases": idx["outgroup_bases"],
        "read_outgroup_poly": idx["read_outgroup_poly"],
    })
    out.to_csv(a.out, sep="\t", index=False, na_rep="NA")
    pd.DataFrame([{"label": a.label, "n_lines": n_lines, "n_snps": len(idx),
                   "resolved": int((aa != ".").sum()), **header}]).to_csv(
        a.rates, sep="\t", index=False)


if __name__ == "__main__":
    main()
