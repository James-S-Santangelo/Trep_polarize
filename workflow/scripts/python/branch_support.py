#!/usr/bin/env python3
"""
Collect one data type's support measures for the branches of the rooted
reference species tree:
  UFBoot   ultrafast bootstrap of the data type's own concatenated tree
           (IQ-TREE -B); missing where that tree lacks the branch
  gCF      gene concordance factor: % of locus trees with the branch
           (gDF1/gDF2: % with each of the two NNI alternatives, gDFP: other)
  sCF      site concordance factor (likelihood-based, --scfl)
  q1-q3    wASTRAL quartet frequencies for the branch and its two
           alternatives; localPP; length in coalescent units
           (from scoring the concatenated topology with the locus trees)
and whether the branch is also in the data type's concatenated tree and in
its wASTRAL species tree (own search).

--must-agree: tips (the Cactus genomes) among which the concatenated tree
must have the reference topology; the run stops otherwise.

Values are attached by bipartition (the set of tips a branch separates),
never through re-rooting, which can move a label to the wrong branch.

Writes:
  --out-tree    rooted tree, internal labels "UFBoot/gCF/sCF/localPP"
  --table       one row per internal branch (clade = tips below the node in
                the rooted tree)
  --astral-tree the wASTRAL search tree rooted like the species tree where
                possible, labels "localPP/q1", lengths in coalescent units
                (0 where undefined: all loci agree)
"""

import argparse
import io
import re
import sys

import pandas as pd
from Bio import Phylo


def read_tree(path):
    # wASTRAL writes ':nan' lengths, which Bio.Phylo cannot parse
    txt = re.sub(r":nan\b", ":0", open(path).read())
    return Phylo.read(io.StringIO(txt), "newick")


class Splits:
    def __init__(self, tips):
        self.tips = frozenset(tips)
        self.ref = sorted(tips)[0]

    def key(self, clade):
        s = frozenset(t.name for t in clade.get_terminals())
        return s if self.ref not in s else self.tips - s


def label(c):
    if c.confidence is not None:
        return c.confidence
    return c.name


def cf_by_split(branch_tree, stat_file, sp, cols):
    """IQ-TREE .cf.branch (branch IDs as labels) joined to .cf.stat by ID."""
    stat = pd.read_csv(stat_file, sep="\t", comment="#")
    stat["ID"] = stat["ID"].astype(int)
    out = {}
    for c in read_tree(branch_tree).get_nonterminals():
        lab = label(c)
        if lab is None:
            continue
        row = stat.loc[stat["ID"] == int(float(lab))]
        if len(row):
            out[sp.key(c)] = row.iloc[0][cols].to_dict()
    return out


def astral_by_split(path, sp):
    out = {}
    for c in read_tree(path).get_nonterminals():
        if c.name and "q1=" in c.name:
            d = dict(re.findall(r"(\w+)=([^;\]]+)", c.name))
            out[sp.key(c)] = {k: float(d[k]) for k in ("q1", "q2", "q3", "localPP", "CULength") if k in d}
    return out


def fmt(v, digits=0):
    if v is None or pd.isna(v):
        return "-"
    return f"{v:.{digits}f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tree", required=True, help="rooted plain species tree")
    ap.add_argument("--ufboot", required=True, help="IQ-TREE .treefile with UFBoot labels")
    ap.add_argument("--gcf-branch", required=True)
    ap.add_argument("--gcf-stat", required=True)
    ap.add_argument("--scf-branch", required=True)
    ap.add_argument("--scf-stat", required=True)
    ap.add_argument("--astral-scored", required=True)
    ap.add_argument("--astral-search", required=True)
    ap.add_argument("--out-tree", required=True)
    ap.add_argument("--table", required=True)
    ap.add_argument("--astral-tree", required=True)
    ap.add_argument("--must-agree", default="", help="comma-separated tips")
    a = ap.parse_args()

    tree = Phylo.read(a.tree, "newick")
    sp = Splits([t.name for t in tree.get_terminals()])

    concat = read_tree(a.ufboot)
    if frozenset(t.name for t in concat.get_terminals()) != sp.tips:
        sys.exit("ERROR: concatenated tree tips differ from the species tree")
    concat_splits = {sp.key(c) for c in concat.get_nonterminals()} - {frozenset(), sp.tips}
    agree = [t for t in a.must_agree.split(",") if t]
    if len(agree) >= 4:
        sub = Splits(agree)

        def restricted(splits):
            out = set()
            for s in splits:
                k = frozenset(s & sub.tips)
                k = k if sub.ref not in k else sub.tips - k
                if 2 <= len(k) <= len(sub.tips) - 2:
                    out.add(k)
            return out

        ref_splits = {sp.key(c) for c in tree.get_nonterminals()} - {frozenset(), sp.tips}
        r, q = restricted(ref_splits), restricted(concat_splits)
        if r != q:
            fmt_s = lambda ss: "; ".join(",".join(sorted(x)) for x in sorted(ss, key=sorted))
            sys.exit("ERROR: the concatenated tree disagrees with the reference topology "
                     f"among {', '.join(agree)}.\n  reference splits: {fmt_s(r)}\n"
                     f"  this tree's splits: {fmt_s(q)}")
    ufb = {}
    for c in concat.get_nonterminals():
        lab = label(c)
        if lab is not None:
            try:
                ufb[sp.key(c)] = float(str(lab).split("/")[0])
            except ValueError:
                pass
    gcf = cf_by_split(a.gcf_branch, a.gcf_stat, sp,
                      ["gCF", "gDF1", "gDF2", "gDFP", "gN"])
    scf = cf_by_split(a.scf_branch, a.scf_stat, sp, ["sCF", "sDF1", "sDF2", "sN"])
    ast = astral_by_split(a.astral_scored, sp)
    search = read_tree(a.astral_search)
    if frozenset(t.name for t in search.get_terminals()) != sp.tips:
        sys.exit("ERROR: wASTRAL tree tips differ from the species tree")
    search_splits = {sp.key(c) for c in search.get_nonterminals()} - {frozenset(), sp.tips}

    rows = []
    root_children = tree.root.clades
    for c in tree.get_nonterminals():
        if c is tree.root:
            continue
        k = sp.key(c)
        if len(k) < 2 or len(sp.tips - k) < 2:
            continue  # the other side of the root edge is a single tip
        # both children of the root carry the same bipartition: label once
        if c in root_children and c is not max(root_children, key=lambda x: x.count_terminals()):
            continue
        g, s, q = gcf.get(k, {}), scf.get(k, {}), ast.get(k, {})
        u = ufb.get(k)
        c.name = "/".join([fmt(u), fmt(g.get("gCF")), fmt(s.get("sCF")), fmt(q.get("localPP"), 2)])
        rows.append({
            "clade": ",".join(sorted(t.name for t in c.get_terminals())),
            "n_tips": c.count_terminals(), "ufboot": u,
            **{k2: g.get(k2) for k2 in ["gCF", "gDF1", "gDF2", "gDFP", "gN"]},
            **{k2: s.get(k2) for k2 in ["sCF", "sDF1", "sDF2", "sN"]},
            "q1": q.get("q1"), "q2": q.get("q2"), "q3": q.get("q3"),
            "localPP": q.get("localPP"), "coalescent_units": q.get("CULength"),
            "in_concat_tree": k in concat_splits,
            "in_astral_tree": k in search_splits,
        })
    for c in tree.find_clades():
        c.confidence = None
    with open(a.out_tree, "w") as fh:
        fh.write(tree.format("newick").strip() + "\n")
    pd.DataFrame(rows).to_csv(a.table, sep="\t", index=False, na_rep="NA")

    # wASTRAL tree, rooted like the species tree when the root split exists.
    # Its annotations are collected by bipartition first and re-attached
    # after rooting (re-rooting would move node labels to the wrong branch).
    search_ann = {}
    for c in search.get_nonterminals():
        d = dict(re.findall(r"(\w+)=([^;\]]+)", c.name)) if c.name else {}
        if "localPP" in d and "q1" in d:
            cu = float(d["CULength"]) if "CULength" in d else float("nan")
            search_ann[sp.key(c)] = (f"{float(d['localPP']):.2f}/{float(d['q1']):.2f}",
                                     cu if cu == cu else 0.0)
    root_side = sorted((frozenset(t.name for t in ch.get_terminals()) for ch in root_children),
                       key=len)[0]
    if sp.key(next(iter(root_children))) in search_splits or len(root_side) == 1:
        other = sorted(sp.tips - root_side)[0]
        search.root_with_outgroup(other)
        search.root_with_outgroup(*sorted(root_side))
        rooted_like = True
    else:
        rooted_like = False
    for c in search.get_nonterminals():
        lab, cu = search_ann.get(sp.key(c), (None, 0.0))
        c.name, c.branch_length, c.confidence = lab, cu, None
    for t in search.get_terminals():
        t.branch_length = 0.0
    with open(a.astral_tree, "w") as fh:
        fh.write(search.format("newick").strip() + "\n")
    n_shared = sum(r["in_astral_tree"] for r in rows)
    n_concat = sum(r["in_concat_tree"] for r in rows)
    print(f"Branches: {len(rows)}; also in this data type's concatenated tree: "
          f"{n_concat}; in its wASTRAL tree: {n_shared}; "
          f"wASTRAL tree rooted like the species tree: {rooted_like}", file=sys.stderr)


if __name__ == "__main__":
    main()
