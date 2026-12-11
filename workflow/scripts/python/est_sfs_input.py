#!/usr/bin/env python3
"""
est-sfs data file for one chunk of one chromosome and one outgroup set.

Focal counts (A,C,G,T): every site gets exactly --n gene copies, as est-sfs
requires. SNPs: alternate-allele count drawn hypergeometrically (sampling
without replacement) from the site's AC of AN called copies; SNPs with
AN < n are dropped (counted in the stats). Monomorphic sites: n copies of
REF. Using AN rather than 2 x samples handles missing genotypes.

Outgroups: one copy of the outgroup base or all zeros when missing, in the
ORDER given by --outgroups (closest first, as est-sfs requires); each name
is looked up by name in the Cactus array file or a read-outgroup file, never
by column position.

Also writes an index of the SNP lines (line number, alleles, counts,
outgroup bases) for call_ancestral.py, and a one-row stats TSV.
"""

import argparse
import sys

import numpy as np
import pandas as pd

from polarize_utils import BASES, log

OUT_STR = np.array(["0,0,0,0", "1,0,0,0", "0,1,0,0", "0,0,1,0", "0,0,0,1"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--cactus", required=True, help="npz from maf_to_bases.py")
    ap.add_argument("--read-outgroup", action="append", default=[],
                    help="NAME=npz from read_bases.py (repeatable)")
    ap.add_argument("--outgroups", nargs="+", required=True, help="closest first")
    ap.add_argument("--start", type=int, required=True, help="1-based, inclusive")
    ap.add_argument("--end", type=int, required=True, help="1-based, inclusive")
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--data", required=True)
    ap.add_argument("--index", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--label", default="")
    a = ap.parse_args()

    s = np.load(a.sites)
    pos = s["pos"]
    sel = (pos >= a.start) & (pos <= a.end)
    pos, ref, alt = pos[sel], s["ref"][sel], s["alt"][sel]
    ac, an = s["ac"][sel].astype(np.int64), s["an"][sel].astype(np.int64)
    is_snp = alt > 0

    keep = ~is_snp | (an >= a.n)
    n_dropped = int((is_snp & ~keep).sum())
    pos, ref, alt, ac, an, is_snp = (x[keep] for x in (pos, ref, alt, ac, an, is_snp))
    N = len(pos)

    rng = np.random.default_rng(a.seed)
    k_alt = np.zeros(N, dtype=np.int64)
    if is_snp.any():
        k_alt[is_snp] = rng.hypergeometric(ac[is_snp], an[is_snp] - ac[is_snp], a.n)
    k_ref = a.n - k_alt

    counts = np.zeros((N, 5), dtype=np.int64)  # column = base code (0 unused)
    counts[np.arange(N), ref] = k_ref
    counts[np.arange(N), alt] += np.where(is_snp, k_alt, 0)
    counts[:, 0] = 0
    if not (counts.sum(1) == a.n).all():
        sys.exit("ERROR: focal counts do not sum to n")

    cz = np.load(a.cactus)
    rz = {}
    for item in a.read_outgroup:
        name, _, path = item.partition("=")
        rz[name] = np.load(path)
    og_codes, og_poly = [], []
    for og in a.outgroups:
        if og in rz:
            og_codes.append(rz[og]["base"][pos - 1])
            L = int(rz[og]["length"])
            og_poly.append(np.unpackbits(rz[og]["poly"], count=L).astype(bool)[pos - 1])
        elif og in cz.files:
            og_codes.append(cz[og][pos - 1])
            og_poly.append(None)
        else:
            sys.exit(f"ERROR: outgroup {og} not in {a.cactus} ({cz.files}) or read outgroups")

    focal = np.char.add(
        np.char.add(np.char.add(counts[:, 1].astype(str), ","), np.char.add(counts[:, 2].astype(str), ",")),
        np.char.add(np.char.add(counts[:, 3].astype(str), ","), counts[:, 4].astype(str)),
    )
    lines = focal
    for c in og_codes:
        lines = np.char.add(np.char.add(lines, "\t"), OUT_STR[c])
    with open(a.data, "w") as fh:
        if N:
            fh.write("\n".join(lines.tolist()))
            fh.write("\n")

    bases = np.array(list(BASES))
    snp_idx = np.flatnonzero(is_snp)
    og_str = (
        np.array([",".join(t) for t in zip(*[bases[c[snp_idx]] for c in og_codes])])
        if len(snp_idx) else np.array([], dtype=str)
    )
    poly_cols = [p[snp_idx] for p in og_poly if p is not None]
    poly_any = np.any(poly_cols, axis=0) if poly_cols else np.zeros(len(snp_idx), bool)
    pd.DataFrame({
        "line": snp_idx + 1, "pos": pos[snp_idx], "ref": bases[ref[snp_idx]],
        "alt": bases[alt[snp_idx]], "ac": ac[snp_idx], "an": an[snp_idx],
        "sub_ref": k_ref[snp_idx], "sub_alt": k_alt[snp_idx],
        "outgroup_bases": og_str, "read_outgroup_poly": poly_any.astype(int),
    }).to_csv(a.index, sep="\t", index=False)

    st = {
        "label": a.label, "start": a.start, "end": a.end, "lines": N,
        "snps": int(is_snp.sum()), "monomorphic": int((~is_snp).sum()),
        "snps_dropped_low_an": n_dropped, "snps_monomorphic_after_subsampling":
        int((is_snp & ((k_alt == 0) | (k_alt == a.n))).sum()),
    }
    for og, c in zip(a.outgroups, og_codes):
        st[f"missing_{og}"] = float((c == 0).mean()) if N else np.nan
    pd.DataFrame([st]).to_csv(a.stats, sep="\t", index=False)
    log(f"{a.label}: {N:,} sites ({st['snps']:,} SNPs), dropped {n_dropped:,} SNPs with AN < {a.n}")
    if N == 0:
        log("WARNING: empty chunk; est-sfs will be skipped")


if __name__ == "__main__":
    main()
