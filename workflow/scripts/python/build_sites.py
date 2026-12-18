#!/usr/bin/env python3
"""
Sites given to est-sfs for one chromosome: the panel SNPs (all, or with
--snps-outside-mask drop only those inside the callable mask) plus the
callable monomorphic positions.

Monomorphic = callable (callable_mask.py) AND reference base is A/C/G/T (any
case) AND not inside the REF span (+/- --pad bp) of any raw, unfiltered
variant record AND not a panel SNP. Excluding raw records means sites the
panel filtered out are neither SNPs nor monomorphic.

Panel SNP REF alleles are checked against the reference (any mismatch is an
error: wrong FASTA or coordinates).

Output .npz (sorted by position, 1-based):
  pos int64, ref uint8 code, alt uint8 code (0 = monomorphic),
  ac int32, an int32 (-1 for monomorphic: all copies carry REF)
--bed: the callable sites as merged BED intervals: every callable
monomorphic position (before --mono-fraction subsampling) and the panel SNPs
inside the callable mask, whatever --snps-outside-mask says (the
denominator for diversity statistics and SFS counts).
"""

import argparse
import sys

import numpy as np
import pandas as pd

from polarize_utils import base_code, log, read_chrom


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--length", type=int, required=True)
    ap.add_argument("--snps", required=True, help="TSV(.gz): pos ref alt ac an, no header")
    ap.add_argument("--spans", required=True, help="BED(.gz) of raw variant REF spans")
    ap.add_argument("--callable", required=True, help="npz from callable_mask.py")
    ap.add_argument("--pad", type=int, default=0)
    ap.add_argument("--snps-outside-mask", choices=["keep", "drop"], default="keep")
    ap.add_argument("--mono-fraction", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--bed", required=True)
    a = ap.parse_args()

    L = a.length
    seq = read_chrom(a.ref, a.chrom, L)

    snps = pd.read_csv(
        a.snps, sep="\t", header=None, names=["pos", "ref", "alt", "ac", "an"],
        dtype={"pos": np.int64, "ref": str, "alt": str, "ac": np.int64, "an": np.int64},
    )
    if snps["pos"].duplicated().any():
        sys.exit(f"ERROR: duplicated SNP positions in {a.snps}")
    if ((snps["pos"] < 1) | (snps["pos"] > L)).any():
        sys.exit("ERROR: SNP positions outside the chromosome")
    s_ref = np.array([base_code(x) for x in snps["ref"]], dtype=np.uint8)
    s_alt = np.array([base_code(x) for x in snps["alt"]], dtype=np.uint8)
    if (s_ref == 0).any() or (s_alt == 0).any():
        sys.exit("ERROR: non-ACGT single-base alleles in the SNP table")
    s_pos = snps["pos"].to_numpy()
    mism = seq[s_pos - 1] != s_ref
    if mism.any():
        ex = snps.loc[mism, ["pos", "ref"]].head(5).to_dict("records")
        sys.exit(
            f"ERROR: {mism.sum()} panel SNP REF alleles differ from {a.ref} "
            f"(first: {ex}). Wrong reference or coordinates."
        )
    s_ac = snps["ac"].to_numpy()
    s_an = snps["an"].to_numpy()
    bad = (s_an <= 0) | (s_ac < 0) | (s_ac > s_an)
    if bad.any():
        sys.exit(f"ERROR: {bad.sum()} SNPs with invalid AC/AN")

    excl = np.zeros(L + 1, dtype=np.int32)
    spans = pd.read_csv(a.spans, sep="\t", header=None, usecols=[0, 1], names=["s", "e"])
    if len(spans):
        st = np.clip(spans["s"].to_numpy() - a.pad, 0, L)
        en = np.clip(spans["e"].to_numpy() + a.pad, 0, L)
        np.add.at(excl, st, 1)
        np.add.at(excl, en, -1)
    excluded = np.cumsum(excl[:L]) > 0

    cz = np.load(a.callable)
    if int(cz["length"]) != L:
        sys.exit("ERROR: callable mask length differs from the chromosome length")
    callable_ = np.unpackbits(cz["callable"], count=L).astype(bool)

    is_snp = np.zeros(L, dtype=bool)
    is_snp[s_pos - 1] = True
    snp_callable = callable_[s_pos - 1]
    n_snps_all = len(s_pos)
    if a.snps_outside_mask == "drop":
        s_pos, s_ref, s_alt = s_pos[snp_callable], s_ref[snp_callable], s_alt[snp_callable]
        s_ac, s_an = s_ac[snp_callable], s_an[snp_callable]
    mono = callable_ & (seq > 0) & ~excluded & ~is_snp
    m_pos = np.flatnonzero(mono) + 1
    n_mono_all = len(m_pos)

    # callable sites (all monomorphic + SNPs inside the mask) as merged BED intervals
    site = mono | (is_snp & callable_)
    edges = np.diff(np.concatenate([[0], site.view(np.int8), [0]]))
    starts, ends = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)
    pd.DataFrame({"chrom": a.chrom, "start": starts, "end": ends}).to_csv(
        a.bed, sep="\t", header=False, index=False
    )

    if a.mono_fraction < 1:
        rng = np.random.default_rng(a.seed)
        keep = rng.random(len(m_pos)) < a.mono_fraction
        m_pos = m_pos[keep]

    pos = np.concatenate([s_pos, m_pos])
    order = np.argsort(pos, kind="stable")
    np.savez_compressed(
        a.out,
        pos=pos[order].astype(np.int64),
        ref=np.concatenate([s_ref, seq[m_pos - 1]])[order],
        alt=np.concatenate([s_alt, np.zeros(len(m_pos), np.uint8)])[order],
        ac=np.concatenate([s_ac, np.zeros(len(m_pos), np.int64)])[order].astype(np.int32),
        an=np.concatenate([s_an, np.full(len(m_pos), -1)])[order].astype(np.int32),
    )
    pd.DataFrame(
        [{
            "chrom": a.chrom, "length": L, "ref_acgt": int((seq > 0).sum()),
            "callable": int(callable_.sum()), "in_raw_variant_spans": int(excluded.sum()),
            "panel_snps": n_snps_all, "panel_snps_not_callable": int((~snp_callable).sum()),
            "snps_kept": len(s_pos), "callable_sites": int(site.sum()),
            "monomorphic_callable": n_mono_all, "monomorphic_kept": len(m_pos),
            "mono_per_snp": len(m_pos) / max(len(s_pos), 1),
        }]
    ).to_csv(a.stats, sep="\t", index=False)
    log(f"{a.chrom}: {len(s_pos):,} SNPs, {len(m_pos):,} monomorphic sites")


if __name__ == "__main__":
    main()
