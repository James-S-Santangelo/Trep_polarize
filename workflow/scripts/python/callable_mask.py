#!/usr/bin/env python3
"""
Callable-position mask for one chromosome from per-sample mosdepth
--quantize BED files (bgzipped, .csi-indexed).

A position is callable when at least --min-sample-frac of the samples have
depth >= --min-depth and, if --max-total-depth is set, the summed LOWER bin
bounds across samples do not exceed it (a conservative upper-depth filter:
only positions certain to exceed it are removed).

mosdepth quantize labels are "<lo>:<hi>" (e.g. "5:10", "50:inf"); --min-depth
must equal one of the lower bounds or the threshold would fall inside a bin.

Writes an .npz with a packed boolean array 'callable' (np.packbits, length
in 'length') and a one-row stats TSV.
"""

import argparse
import io
import subprocess
import sys

import numpy as np
import pandas as pd

from polarize_utils import log


def bin_lower(label):
    try:
        return int(label.split(":")[0])
    except (ValueError, IndexError):
        sys.exit(
            f"ERROR: unexpected mosdepth quantize label '{label}' "
            "(expected '<lo>:<hi>'; were MOSDEPTH_Q* labels customised?)"
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--beds", nargs="+", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--length", type=int, required=True)
    ap.add_argument("--min-depth", type=int, required=True)
    ap.add_argument("--min-sample-frac", type=float, required=True)
    ap.add_argument("--max-total-depth", type=float, default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", required=True)
    a = ap.parse_args()

    L = a.length
    n_ok = np.zeros(L + 1, dtype=np.int32)  # difference arrays
    lb_depth = np.zeros(L + 1, dtype=np.int64)
    lowers_seen = set()
    for i, bed in enumerate(a.beds, 1):
        raw = subprocess.run(
            ["tabix", bed, a.chrom], check=True, capture_output=True
        ).stdout
        if not raw:
            sys.exit(f"ERROR: no intervals for {a.chrom} in {bed}")
        df = pd.read_csv(
            io.BytesIO(raw), sep="\t", header=None, usecols=[1, 2, 3],
            names=["start", "end", "label"], dtype={"start": np.int64, "end": np.int64, "label": str},
        )
        lo_map = {lab: bin_lower(lab) for lab in df["label"].unique()}
        lowers_seen.update(lo_map.values())
        lo = df["label"].map(lo_map).to_numpy()
        s = df["start"].to_numpy()
        e = np.minimum(df["end"].to_numpy(), L)
        ok = lo >= a.min_depth
        np.add.at(n_ok, s[ok], 1)
        np.add.at(n_ok, e[ok], -1)
        nz = lo > 0
        np.add.at(lb_depth, s[nz], lo[nz])
        np.add.at(lb_depth, e[nz], -lo[nz])
        if i % 50 == 0:
            log(f"{a.chrom}: {i}/{len(a.beds)} samples")
    if a.min_depth not in lowers_seen:
        sys.exit(
            f"ERROR: min_depth {a.min_depth} is not a quantize bin boundary "
            f"(boundaries seen: {sorted(lowers_seen)})"
        )

    n_ok = np.cumsum(n_ok[:L])
    need = int(np.ceil(a.min_sample_frac * len(a.beds)))
    callable_ = n_ok >= need
    n_depth_ok = int(callable_.sum())
    n_too_deep = 0
    if a.max_total_depth is not None:
        lb = np.cumsum(lb_depth[:L])
        too_deep = callable_ & (lb > a.max_total_depth)
        n_too_deep = int(too_deep.sum())
        callable_ &= ~too_deep

    np.savez_compressed(a.out, callable=np.packbits(callable_), length=np.int64(L))
    pd.DataFrame(
        [{
            "chrom": a.chrom, "length": L, "n_samples": len(a.beds),
            "min_samples_required": need, "pass_min_depth": n_depth_ok,
            "removed_max_depth": n_too_deep, "callable": int(callable_.sum()),
            "callable_frac": callable_.mean(),
        }]
    ).to_csv(a.stats, sep="\t", index=False)
    log(f"{a.chrom}: callable {callable_.sum():,} of {L:,} bp")


if __name__ == "__main__":
    main()
