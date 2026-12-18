#!/usr/bin/env python3
"""
Sites given to est-sfs for one chromosome: the panel SNPs (all, or with
--snps-outside-mask drop only those inside the callable sites) plus every
callable invariant position.

Callable sites come from clover_ref_panel's callable_sites.bed.gz (tabix
indexed): positions that pass the panel's own filters by read depth with
no variant record of any kind, plus the final SNPs inside that mask.
Monomorphic = in the BED AND reference base A/C/G/T AND not a panel SNP.

Panel SNP REF alleles are checked against the reference (any mismatch is an
error: wrong FASTA or coordinates).

Output .npz (sorted by position, 1-based):
  pos int64, ref uint8 code, alt uint8 code (0 = monomorphic),
  ac int32, an int32 (-1 for monomorphic: all copies carry REF)
"""

import argparse
import io
import subprocess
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
    ap.add_argument("--callable-bed", required=True, help="callable_sites.bed.gz (tabix-indexed)")
    ap.add_argument("--snps-outside-mask", choices=["keep", "drop"], default="keep")
    ap.add_argument("--mono-fraction", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", required=True)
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

    raw = subprocess.run(
        ["tabix", a.callable_bed, a.chrom], check=True, capture_output=True
    ).stdout
    bed = pd.read_csv(io.BytesIO(raw), sep="\t", header=None, usecols=[1, 2],
                      names=["s", "e"]) if raw else pd.DataFrame({"s": [], "e": []})
    if bed.empty:
        sys.exit(f"ERROR: no callable sites for {a.chrom} in {a.callable_bed}")
    if (bed["e"] > L).any():
        sys.exit(f"ERROR: callable-sites BED runs past the end of {a.chrom}")
    cov = np.zeros(L + 1, dtype=np.int32)
    np.add.at(cov, bed["s"].to_numpy(), 1)
    np.add.at(cov, bed["e"].to_numpy(), -1)
    callable_ = np.cumsum(cov[:L]) > 0

    is_snp = np.zeros(L, dtype=bool)
    is_snp[s_pos - 1] = True
    snp_callable = callable_[s_pos - 1]
    n_snps_all = len(s_pos)
    if a.snps_outside_mask == "drop":
        s_pos, s_ref, s_alt = s_pos[snp_callable], s_ref[snp_callable], s_alt[snp_callable]
        s_ac, s_an = s_ac[snp_callable], s_an[snp_callable]
    mono = callable_ & (seq > 0) & ~is_snp
    m_pos = np.flatnonzero(mono) + 1
    n_mono_all = len(m_pos)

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
            "callable_sites": int(callable_.sum()),
            "panel_snps": n_snps_all, "panel_snps_not_callable": int((~snp_callable).sum()),
            "snps_kept": len(s_pos),
            "monomorphic_callable": n_mono_all, "monomorphic_kept": len(m_pos),
            "mono_per_snp": len(m_pos) / max(len(s_pos), 1),
        }]
    ).to_csv(a.stats, sep="\t", index=False)
    log(f"{a.chrom}: {len(s_pos):,} SNPs, {len(m_pos):,} monomorphic sites")


if __name__ == "__main__":
    main()
