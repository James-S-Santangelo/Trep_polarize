#!/usr/bin/env python3
"""
Check each outgroup set against the species tree. est-sfs assumes the
topology ((focal, o1), o2), o3: with the tree rooted on the outermost
outgroup, the smallest clade holding the focal subgenome and o1..oi must not
contain any later outgroup. Read-based outgroups are not in the tree and are
listed as unchecked (they are expected first: the progenitor). Patristic
distances are reported too (informative only; topology decides).

Writes a TSV with one row per set x subgenome; exits non-zero on a
violation when --mode error.
"""

import argparse
import copy
import sys

from Bio import Phylo


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--set", action="append", required=True,
                    help="OSET:SUBGENOME:FOCAL:og1,og2,... (repeatable)")
    ap.add_argument("--read-outgroups", nargs="*", default=[])
    ap.add_argument("--mode", choices=["error", "warn"], default="error")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    base = Phylo.read(a.tree, "newick")
    tips = {t.name for t in base.get_terminals()}
    rows, bad = [], []
    for item in a.set:
        oset, sg, focal, ogs = item.split(":")
        ogs = ogs.split(",")
        in_tree = [o for o in ogs if o in tips]
        unchecked = [o for o in ogs if o not in tips]
        unknown = [o for o in unchecked if o not in a.read_outgroups]
        msgs = []
        ok = True
        if focal not in tips:
            sys.exit(f"ERROR: focal genome {focal} not in the tree")
        if unknown:
            ok = False
            msgs.append(f"not in tree and not read-based: {unknown}")
        if unchecked and ogs[0] not in unchecked:
            msgs.append(f"read-based {unchecked} not listed first (expected closest)")
        if len(in_tree) >= 2:
            t = copy.deepcopy(base)
            t.root_with_outgroup(in_tree[-1])
            for i in range(1, len(in_tree)):
                clade = t.common_ancestor([focal] + in_tree[:i])
                inside = {x.name for x in clade.get_terminals()}
                later = [o for o in in_tree[i:] if o in inside]
                if later:
                    ok = False
                    msgs.append(f"{later} fall inside the clade of {[focal] + in_tree[:i]}")
        dists = [f"{o}={base.distance(focal, o):.4f}" for o in in_tree]
        rows.append([oset, sg, focal, ",".join(ogs), "ok" if ok else "VIOLATION",
                     ",".join(unchecked) or "-", ";".join(dists), "; ".join(msgs) or "-"])
        if not ok:
            bad.append(f"{oset}/{sg}: {'; '.join(msgs)}")

    with open(a.out, "w") as fh:
        fh.write("oset\tsubgenome\tfocal\toutgroups\tcheck\tunchecked\tdistances\tnotes\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    if bad:
        msg = "Outgroup order disagrees with the species tree:\n  " + "\n  ".join(bad)
        if a.mode == "error":
            sys.exit("ERROR: " + msg + "\n(set outgroup_order_check: warn to continue)")
        print("WARNING: " + msg, file=sys.stderr)


if __name__ == "__main__":
    main()
