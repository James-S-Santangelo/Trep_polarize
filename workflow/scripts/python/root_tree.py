#!/usr/bin/env python3
"""
Root the IQ-TREE species tree for Cactus (which no longer accepts
polytomies): on the given outgroup tip(s), or at the midpoint when none are
given. Writes a bifurcating Newick tree with branch lengths only (no support
values or internal labels: Cactus would read internal labels as ancestor
names) and a TSV of patristic distances between tips. Support values are
added to the rooted tree separately (branch_support.py).
"""

import argparse
import itertools
import sys

from Bio import Phylo


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--root", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    ap.add_argument("--distances", required=True)
    a = ap.parse_args()

    tree = Phylo.read(a.tree, "newick")
    tips = [t.name for t in tree.get_terminals()]
    missing = [r for r in a.root if r not in tips]
    if missing:
        sys.exit(f"ERROR: tree.root tips {missing} not in the tree ({tips})")
    if a.root:
        tree.root_with_outgroup(*a.root)
        # Bio.Phylo leaves the root at the outgroup's end of the root edge (all
        # of its length on the ingroup stem); put it at the ingroup's end
        # instead, so the outgroup carries the edge. Topology and distances
        # are unchanged.
        targets = {tree.find_any(name=r) for r in a.root}
        kids = tree.root.clades
        if len(kids) == 2:
            og = [c for c in kids if set(c.get_terminals()) <= targets]
            if len(og) == 1:
                ing = kids[1] if kids[0] is og[0] else kids[0]
                og[0].branch_length = (og[0].branch_length or 0.0) + (
                    ing.branch_length or 0.0
                )
                ing.branch_length = 0.0
    else:
        tree.root_at_midpoint()
    for c in tree.find_clades():
        c.confidence = None
        if not c.is_terminal():
            c.name = None
        if c.branch_length is None:
            c.branch_length = 0.0
    poly = [c for c in tree.get_nonterminals() if len(c.clades) != 2]
    if poly:
        sys.exit(f"ERROR: {len(poly)} non-bifurcating node(s) after rooting")
    with open(a.out, "w") as fh:
        fh.write(tree.format("newick").strip() + "\n")
    with open(a.distances, "w") as fh:
        fh.write("tip1\ttip2\tdistance\n")
        for x, y in itertools.combinations(sorted(tips), 2):
            fh.write(f"{x}\t{y}\t{tree.distance(x, y):.6f}\n")


if __name__ == "__main__":
    main()
