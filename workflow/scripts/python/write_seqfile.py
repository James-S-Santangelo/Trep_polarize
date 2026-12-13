#!/usr/bin/env python3
"""
Cactus seqFile: the rooted species tree pruned to the genomes being aligned
(line 1), then "name path" per genome (absolute paths, no spaces).

Pruning removes the other tips and collapses the nodes left with one child,
summing their branch lengths, so the tree stays rooted and bifurcating
(Cactus does not accept polytomies). Also writes the pruned tree on its own.
"""

import argparse
import os
import re
import sys

from Bio import Phylo


def collapse_unary(tree):
    """Merge every internal node that has a single child into that child."""
    changed = True
    while changed:
        changed = False
        for parent in tree.find_clades(order="preorder"):
            for i, child in enumerate(parent.clades):
                if not child.is_terminal() and len(child.clades) == 1:
                    gc = child.clades[0]
                    gc.branch_length = (gc.branch_length or 0) + (child.branch_length or 0)
                    parent.clades[i] = gc
                    changed = True
    while len(tree.root.clades) == 1:
        tree.root = tree.root.clades[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--genome", action="append", required=True, help="NAME=FASTA")
    ap.add_argument("--out", required=True)
    ap.add_argument("--pruned-tree", required=True)
    a = ap.parse_args()

    genomes = dict(g.partition("=")[::2] for g in a.genome)
    tree = Phylo.read(a.tree, "newick")
    tips = {t.name for t in tree.get_terminals()}
    missing = set(genomes) - tips
    if missing:
        sys.exit(f"ERROR: genomes {sorted(missing)} not in the species tree")
    for t in list(tree.get_terminals()):
        if t.name not in genomes:
            parent = tree.get_path(t)[-2] if len(tree.get_path(t)) > 1 else tree.root
            parent.clades.remove(t)
    # removing tips can leave internal nodes with no children at all
    changed = True
    while changed:
        changed = False
        for c in list(tree.find_clades()):
            for ch in list(c.clades):
                if not ch.is_terminal() or ch.name:
                    continue
                c.clades.remove(ch)
                changed = True
    collapse_unary(tree)
    tree.root.branch_length = None
    left = {t.name for t in tree.get_terminals()}
    if left != set(genomes):
        sys.exit(f"ERROR: pruned tree tips {sorted(left)} != genomes {sorted(genomes)}")
    poly = [c for c in tree.get_nonterminals() if len(c.clades) != 2]
    if poly:
        sys.exit(f"ERROR: {len(poly)} non-bifurcating node(s) after pruning")
    nwk = re.sub(r"\):[0-9.eE+-]+;$", ");", tree.format("newick").strip())
    with open(a.pruned_tree, "w") as fh:
        fh.write(nwk + "\n")
    with open(a.out, "w") as fh:
        fh.write(nwk + "\n")
        for name in sorted(genomes):
            path = os.path.abspath(genomes[name])
            if " " in path:
                sys.exit(f"ERROR: Cactus does not accept spaces in paths: {path}")
            fh.write(f"{name} {path}\n")


if __name__ == "__main__":
    main()
