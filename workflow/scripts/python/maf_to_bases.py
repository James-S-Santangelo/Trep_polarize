#!/usr/bin/env python3
"""
Outgroup bases at every position of one T. repens chromosome, from a
cactus-hal2maf MAF whose reference genome is that chromosome's subgenome.

For each block, columns where the reference row has a base are mapped to
1-based reference positions (MAF starts are 0-based; minus-strand reference
rows are converted and every row complemented). Then, per outgroup genome:
  - exactly one row: its base (soft-masked lower case kept; gap/N = missing)
  - several rows (duplicated in that genome): missing for this block
Blocks in which the reference genome itself appears more than once
(duplicated in T. repens) give no outgroup bases at all. A position written
by two blocks with different bases becomes missing.

Every aligned T. repens base is compared with the reference FASTA; more than
--max-ref-mismatch-frac disagreements is an error (a coordinate shift would
show up here first).

Writes an .npz with one uint8 code array (length = chromosome) per genome
and a stats TSV (one row per genome plus the reference check).
"""

import argparse
import gzip
import sys

import numpy as np
import pandas as pd

from polarize_utils import CODE_LUT, COMPLEMENT, log, read_chrom


def blocks(fh):
    """Yield lists of split 's' lines, one list per MAF alignment block."""
    cur = []
    for line in fh:
        if line.startswith("a"):
            if cur:
                yield cur
            cur = []
        elif line.startswith("s"):
            cur.append(line.split())
    if cur:
        yield cur


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--maf", required=True)
    ap.add_argument("--ref", required=True, help="reference FASTA (indexed)")
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--length", type=int, required=True)
    ap.add_argument("--ref-genome", required=True)
    ap.add_argument("--genomes", nargs="+", required=True)
    ap.add_argument("--max-ref-mismatch-frac", type=float, default=0.001)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", required=True)
    ap.add_argument("--windows", required=True, help="per-window QC TSV")
    ap.add_argument("--window-size", type=int, default=1000000)
    a = ap.parse_args()

    L = a.length
    seq = read_chrom(a.ref, a.chrom, L)
    arr = {g: np.zeros(L, dtype=np.uint8) for g in a.genomes}
    written = {g: np.zeros(L, dtype=bool) for g in a.genomes}
    conflict = {g: 0 for g in a.genomes}
    dup_blocks = {g: 0 for g in a.genomes}
    refdup = np.zeros(L, dtype=bool)
    ref_seen = np.zeros(L, dtype=bool)
    n_blocks = n_refdup_blocks = n_cmp = n_mis = 0
    unknown = set()

    opener = gzip.open if a.maf.endswith(".gz") else open
    with opener(a.maf, "rt") as fh:
        for blk in blocks(fh):
            n_blocks += 1
            by_genome = {}
            for row in blk:
                g, _, c = row[1].partition(".")
                by_genome.setdefault(g, []).append((c, row))
            refs = by_genome.get(a.ref_genome, [])
            if not refs:
                continue
            c, r = refs[0]
            if c != a.chrom:
                sys.exit(f"ERROR: reference row on {c}, expected {a.chrom}")
            start, size, strand, src_size = int(r[2]), int(r[3]), r[4], int(r[5])
            if src_size != L:
                sys.exit(f"ERROR: MAF says {a.chrom} is {src_size} bp, FASTA says {L}")
            if start < 0 or start + size > src_size:
                sys.exit(f"ERROR: reference row outside {a.chrom}: start {start} size {size}")
            rtext = np.frombuffer(r[6].encode(), dtype=np.uint8)
            cols = np.flatnonzero(rtext != ord("-"))
            if len(cols) != size:
                sys.exit(f"ERROR: block size {size} != non-gap reference columns {len(cols)}")
            offs = np.arange(size, dtype=np.int64)
            if strand == "+":
                pos0 = start + offs
                flip = False
            else:
                pos0 = src_size - 1 - (start + offs)
                flip = True
            rcodes = CODE_LUT[rtext[cols]]
            if flip:
                rcodes = COMPLEMENT[rcodes]
            if len(refs) > 1:
                n_refdup_blocks += 1
                refdup[pos0] = True
                continue
            ref_seen[pos0] = True
            both = (rcodes > 0) & (seq[pos0] > 0)
            n_cmp += int(both.sum())
            n_mis += int((rcodes[both] != seq[pos0][both]).sum())
            for g, rows in by_genome.items():
                if g == a.ref_genome:
                    continue
                if g not in arr:
                    unknown.add(g)
                    continue
                if len(rows) > 1:
                    dup_blocks[g] += 1
                    continue
                t = np.frombuffer(rows[0][1][6].encode(), dtype=np.uint8)
                codes = CODE_LUT[t[cols]]
                if flip:
                    codes = COMPLEMENT[codes]
                prev_w = written[g][pos0]
                prev = arr[g][pos0]
                clash = prev_w & (prev != codes)
                if clash.any():
                    conflict[g] += int(clash.sum())
                new = np.where(prev_w, np.where(clash, 0, prev), codes)
                arr[g][pos0] = new
                written[g][pos0] = True

    if n_blocks == 0:
        sys.exit(f"ERROR: no alignment blocks in {a.maf}")
    for g in a.genomes:
        arr[g][refdup] = 0
    mis_frac = n_mis / n_cmp if n_cmp else 0.0
    rows = [{
        "chrom": a.chrom, "genome": a.ref_genome, "metric": "ref_check",
        "aligned_bases": int(ref_seen.sum()), "frac_of_ref_acgt": ref_seen.sum() / max((seq > 0).sum(), 1),
        "compared": n_cmp, "mismatches": n_mis, "mismatch_frac": mis_frac,
        "dup_blocks": n_refdup_blocks, "dup_masked_bases": int(refdup.sum()), "conflicts": 0,
    }]
    for g in a.genomes:
        rows.append({
            "chrom": a.chrom, "genome": g, "metric": "outgroup",
            "aligned_bases": int((arr[g] > 0).sum()),
            "frac_of_ref_acgt": (arr[g] > 0).sum() / max((seq > 0).sum(), 1),
            # outgroup vs T. repens reference base at aligned positions:
            # raw divergence (no multiple-hit correction), for QC only
            "compared": int(((arr[g] > 0) & (seq > 0)).sum()),
            "mismatches": int(((arr[g] > 0) & (seq > 0) & (arr[g] != seq)).sum()),
            "mismatch_frac": (((arr[g] > 0) & (seq > 0) & (arr[g] != seq)).sum()
                              / max(((arr[g] > 0) & (seq > 0)).sum(), 1)),
            "dup_blocks": dup_blocks[g], "dup_masked_bases": np.nan, "conflicts": conflict[g],
        })
    pd.DataFrame(rows).to_csv(a.stats, sep="\t", index=False)

    # Per-window QC: fraction of reference A/C/G/T positions with a base from
    # each genome, and raw divergence from the reference at those positions.
    starts = np.arange(0, L, a.window_size)
    acgt = seq > 0
    def wsum(x):
        return np.add.reduceat(x.astype(np.int64), starts)
    n_acgt = wsum(acgt)
    win = []
    tracks = {a.ref_genome: (ref_seen & acgt & ~refdup, None)}
    for g in a.genomes:
        al = (arr[g] > 0) & acgt
        tracks[g] = (al, al & (arr[g] != seq))
    for g, (al, diff) in tracks.items():
        n_al = wsum(al)
        n_diff = wsum(diff) if diff is not None else np.full(len(starts), np.nan)
        for i, st in enumerate(starts):
            win.append({
                "chrom": a.chrom, "start": int(st), "end": int(min(st + a.window_size, L)),
                "genome": g, "role": "reference" if g == a.ref_genome else "outgroup",
                "ref_acgt": int(n_acgt[i]), "aligned": int(n_al[i]),
                "aligned_frac": n_al[i] / n_acgt[i] if n_acgt[i] else np.nan,
                "mismatches": n_diff[i],
                "mismatch_frac": n_diff[i] / n_al[i] if n_al[i] else np.nan,
            })
    pd.DataFrame(win).to_csv(a.windows, sep="\t", index=False)
    if unknown:
        log(f"Ignored genomes not requested: {sorted(unknown)}")
    if mis_frac > a.max_ref_mismatch_frac:
        sys.exit(
            f"ERROR: {n_mis:,} of {n_cmp:,} aligned {a.ref_genome} bases ({mis_frac:.4%}) "
            f"differ from the reference FASTA (limit {a.max_ref_mismatch_frac:.4%}). "
            "Coordinates or reference are off."
        )
    np.savez_compressed(a.out, **arr)
    log(f"{a.chrom}: {n_blocks:,} blocks; ref mismatch {mis_frac:.5%}; "
        + ", ".join(f"{g} {(arr[g] > 0).mean():.1%}" for g in a.genomes))


if __name__ == "__main__":
    main()
