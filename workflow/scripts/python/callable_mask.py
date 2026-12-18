#!/usr/bin/env python3
"""
Callable-position mask for one chromosome, mirroring the reference panel's
site filters, from per-sample mosdepth --quantize BEDs (bgzipped, .csi
indexed; depth of reads with MAPQ >= the panel's freebayes minimum).

A position is callable when
  1. at least ceil((1 - --max-missing) x samples) samples have depth
     >= --min-depth (a sample below it stands in for a genotype the panel
     masked for GQ < 20; the panel allows <= 20% masked or missing), and
  2. if --max-depth-x-median is set, the summed depth across samples is at
     most that multiple of its median at the panel SNPs (the panel drops
     SNPs deeper than 2 x the chromosome's median summed FORMAT/DP).
     Summed depth is estimated from bin midpoints ((lo + hi - 1) / 2; the
     open top bin counts as its lower bound). Taking the median from the
     same estimate makes the bound relative, so the binning bias largely
     cancels.

mosdepth quantize labels are "<lo>:<hi>" (e.g. "5:10", "50:inf");
--min-depth must be one of the lower bounds or the threshold would fall
inside a bin.

Outputs
  --out        .npz: packed boolean 'callable' (np.packbits), 'length'
  --stats      one-row TSV
  --windows    per-window fractions (passing missingness, removed by depth,
               callable) for the QC report
  --snp-check  at the panel_gq_sites SNPs: the panel's own fraction of
               samples with GQ >= min_gq against the predicted fraction of
               samples at depth >= --min-depth
"""

import argparse
import io
import math
import subprocess
import sys

import numpy as np
import pandas as pd

from polarize_utils import log


def bin_bounds(label):
    try:
        lo, hi = label.split(":")
        return int(lo), (None if hi == "inf" else int(hi))
    except ValueError:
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
    ap.add_argument("--max-missing", type=float, required=True)
    ap.add_argument("--max-depth-x-median", type=float, default=None)
    ap.add_argument("--snps", required=True, help="panel_snps TSV(.gz): pos ref alt ac an")
    ap.add_argument("--gq-sites", required=True, help="panel_gq_sites sites TSV(.gz)")
    ap.add_argument("--panel-depth", default=None, help="panel site_depth TSV (optional)")
    ap.add_argument("--window", type=int, default=1_000_000)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--snp-check", required=True)
    a = ap.parse_args()

    L = a.length
    N = len(a.beds)
    # difference arrays: samples at depth >= min_depth; 2 x summed midpoint depth
    n_ok = np.zeros(L + 1, dtype=np.int32)
    depth2 = np.zeros(L + 1, dtype=np.int64)
    lowers_seen = set()
    for i, bed in enumerate(a.beds, 1):
        raw = subprocess.run(
            ["tabix", bed, a.chrom], check=True, capture_output=True
        ).stdout
        if not raw:
            sys.exit(f"ERROR: no intervals for {a.chrom} in {bed}")
        df = pd.read_csv(
            io.BytesIO(raw), sep="\t", header=None, usecols=[1, 2, 3],
            names=["start", "end", "label"],
            dtype={"start": np.int64, "end": np.int64, "label": str},
        )
        bounds = {lab: bin_bounds(lab) for lab in df["label"].unique()}
        lowers_seen.update(lo for lo, _ in bounds.values())
        lo = df["label"].map({k: v[0] for k, v in bounds.items()}).to_numpy()
        mid2 = df["label"].map(
            {k: (2 * lo_ if hi is None else lo_ + hi - 1) for k, (lo_, hi) in bounds.items()}
        ).to_numpy()
        s = df["start"].to_numpy()
        e = np.minimum(df["end"].to_numpy(), L)
        ok = lo >= a.min_depth
        np.add.at(n_ok, s[ok], 1)
        np.add.at(n_ok, e[ok], -1)
        nz = mid2 > 0
        np.add.at(depth2, s[nz], mid2[nz])
        np.add.at(depth2, e[nz], -mid2[nz])
        if i % 50 == 0:
            log(f"{a.chrom}: {i}/{N} samples")
    if a.min_depth not in lowers_seen:
        sys.exit(
            f"ERROR: min_depth {a.min_depth} is not a quantize bin boundary "
            f"(boundaries seen: {sorted(lowers_seen)})"
        )
    n_ok = np.cumsum(n_ok[:L]).astype(np.int32)
    depth = np.cumsum(depth2[:L]) / 2.0
    del depth2

    # 1. missingness: at most floor(max_missing x N) samples below min_depth
    max_miss_n = math.floor(a.max_missing * N + 1e-9)
    need = N - max_miss_n
    pass_miss = n_ok >= need

    # 2. upper depth bound relative to the median at panel SNPs
    snps = pd.read_csv(a.snps, sep="\t", header=None, usecols=[0], names=["pos"])
    s_pos = snps["pos"].to_numpy()
    med = float(np.median(depth[s_pos - 1])) if len(s_pos) else float("nan")
    max_depth = a.max_depth_x_median * med if a.max_depth_x_median else float("inf")
    too_deep = depth > max_depth
    callable_ = pass_miss & ~too_deep

    np.savez_compressed(a.out, callable=np.packbits(callable_), length=np.int64(L))

    # panel's own missingness at the thinned raw SNPs vs the prediction
    gq = pd.read_csv(a.gq_sites, sep="\t")
    gq = gq[(gq["pos"] >= 1) & (gq["pos"] <= L)]
    g_pos = gq["pos"].to_numpy()
    chk = pd.DataFrame({
        "pos": g_pos,
        "observed_called": gq["n_gq_pass"].to_numpy() / gq["n_samples"].to_numpy(),
        "predicted_called": n_ok[g_pos - 1] / N,
        "est_depth": depth[g_pos - 1],
    })
    obs_pass = (gq["n_samples"] - gq["n_gq_pass"]).to_numpy() <= np.floor(
        a.max_missing * gq["n_samples"].to_numpy() + 1e-9
    )
    pred_pass = pass_miss[g_pos - 1]
    chk["observed_pass"] = obs_pass
    chk["predicted_pass"] = pred_pass
    chk.to_csv(a.snp_check, sep="\t", index=False, float_format="%.4f")
    if len(chk) and (gq["n_samples"] != N).any():
        log(
            f"WARNING: panel_gq_sites has {sorted(gq['n_samples'].unique())[:5]} "
            f"samples per site, depth BEDs {N}"
        )

    panel_med = panel_max = np.nan
    if a.panel_depth:
        pdp = pd.read_csv(a.panel_depth, sep="\t")
        pdp = pdp[pdp["chrom"] == a.chrom] if "chrom" in pdp else pdp
        if len(pdp):
            panel_med = pd.to_numeric(pdp["median"].iloc[0], errors="coerce")
            panel_max = pd.to_numeric(pdp["max_depth"].iloc[0], errors="coerce")

    def frac(x):
        return float(np.mean(x)) if len(x) else np.nan

    stats = {
        "chrom": a.chrom, "length": L, "n_samples": N,
        "min_depth": a.min_depth, "min_samples_required": need,
        "pass_missingness": int(pass_miss.sum()),
        "est_depth_median_at_snps": med, "max_depth": max_depth,
        "panel_median_depth": panel_med, "panel_max_depth": panel_max,
        "removed_max_depth": int((pass_miss & too_deep).sum()),
        "callable": int(callable_.sum()), "callable_frac": callable_.mean(),
        "panel_snps": len(s_pos),
        "panel_snps_callable_frac": frac(callable_[s_pos - 1]),
        "gq_sites": len(chk),
        "gq_sites_observed_pass": frac(obs_pass),
        "gq_sites_predicted_pass": frac(pred_pass),
        "gq_sites_agreement": frac(obs_pass == pred_pass),
        "gq_sites_mean_pred_minus_obs": frac(
            chk["predicted_called"] - chk["observed_called"]
        ),
    }
    pd.DataFrame([stats]).to_csv(a.stats, sep="\t", index=False)

    w = a.window
    idx = np.arange(L) // w
    nw = int(idx[-1]) + 1
    cnt = np.bincount(idx, minlength=nw)
    pd.DataFrame({
        "chrom": a.chrom,
        "start": np.arange(nw) * w,
        "end": np.minimum((np.arange(nw) + 1) * w, L),
        "pass_missingness": np.bincount(idx, weights=pass_miss, minlength=nw) / cnt,
        "removed_max_depth": np.bincount(idx, weights=pass_miss & too_deep, minlength=nw) / cnt,
        "callable": np.bincount(idx, weights=callable_, minlength=nw) / cnt,
        "mean_frac_samples_called": np.bincount(idx, weights=n_ok, minlength=nw) / cnt / N,
    }).to_csv(a.windows, sep="\t", index=False, float_format="%.4f")
    log(
        f"{a.chrom}: callable {callable_.sum():,} of {L:,} bp; median summed depth at "
        f"SNPs {med:.1f}, max {max_depth:.1f}; panel missingness agreement "
        f"{stats['gq_sites_agreement']:.3f} at {len(chk):,} SNPs"
    )


if __name__ == "__main__":
    main()
