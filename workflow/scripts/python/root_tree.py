#!/usr/bin/env python3
"""
Root the IQ-TREE species tree for Cactus (which no longer accepts
polytomies): on the given outgroup tip(s), or at the midpoint when none are
given. Writes
  --out          bifurcating Newick with branch lengths only (no support
                 values or internal labels: Cactus would read internal
                 labels as ancestor names),
  --support-tree the same rooted tree with branch support (e.g. UFBoot) as
                 internal node labels, for plotting,
  --distances    patristic distances between tips.

Support values belong to branches (bipartitions), so they are not carried
through re-rooting (which reverses parent/child along the path to the new
root and can attach a label to the wrong branch). Instead each branch of the
rooted tree gets the support of the branch of the IQ-TREE tree that splits
the tips the same way. Both branches below the root are the same
bipartition and get the same value.
"""

import argparse
import copy
import itertools
import sys

from Bio import Phylo


def label_of(clade):
    """IQ-TREE support label: numeric -> parsed as confidence; 'a/b' -> name."""
    if clade.confidence is not None:
        v = clade.confidence
        return str(int(v)) if float(v).is_integer() else str(v)
    return clade.name


def split_key(tipset, all_tips, ref):
    """Canonical bipartition: the side not containing the reference tip."""
    side = tipset if ref not in tipset else all_tips - tipset
    return frozenset(side)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--root", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    ap.add_argument("--support-tree", required=True)
    ap.add_argument("--distances", required=True)
    a = ap.parse_args()

    tree = Phylo.read(a.tree, "newick")
    tips = [t.name for t in tree.get_terminals()]
    all_tips = frozenset(tips)
    ref = sorted(tips)[0]
    missing = [r for r in a.root if r not in tips]
    if missing:
        sys.exit(f"ERROR: tree.root tips {missing} not in the tree ({tips})")

    # supports by bipartition, from the tree as IQ-TREE wrote it
    support = {}
    for c in tree.find_clades():
        if c is tree.root or c.is_terminal():
            continue
        lab = label_of(c)
        if lab is not None:
            support[split_key({t.name for t in c.get_terminals()}, all_tips, ref)] = lab

    if a.root:
        tree.root_with_outgroup(*a.root)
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

    sup_tree = copy.deepcopy(tree)
    n_lab = 0
    for c in sup_tree.get_nonterminals():
        if c is sup_tree.root:
            continue
        key = split_key({t.name for t in c.get_terminals()}, all_tips, ref)
        if key in support:
            c.name = support[key]
            n_lab += 1
    with open(a.support_tree, "w") as fh:
        fh.write(sup_tree.format("newick").strip() + "\n")
    print(f"Branch supports in the input: {len(support)}; "
          f"internal nodes labelled in the rooted tree: {n_lab}", file=sys.stderr)

    with open(a.distances, "w") as fh:
        fh.write("tip1\ttip2\tdistance\n")
        for x, y in itertools.combinations(sorted(tips), 2):
            fh.write(f"{x}\t{y}\t{tree.distance(x, y):.6f}\n")


if __name__ == "__main__":
    main()
