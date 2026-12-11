#!/usr/bin/env python3
"""
Cactus seqFile: the rooted guide tree on line 1, then "name path" per genome
(absolute paths, no spaces). Fails if tree tips and genomes differ.
"""

import argparse
import os
import re
import sys


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--genome", action="append", required=True, help="NAME=FASTA")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    tree = open(a.tree).read().strip()
    tips = set(re.findall(r"[(,]\s*([A-Za-z][A-Za-z0-9_]*)\s*:", tree))
    genomes = dict(g.partition("=")[::2] for g in a.genome)
    if tips != set(genomes):
        sys.exit(f"ERROR: tree tips {sorted(tips)} != genomes {sorted(genomes)}")
    with open(a.out, "w") as fh:
        fh.write(tree + "\n")
        for name in sorted(genomes):
            path = os.path.abspath(genomes[name])
            if " " in path:
                sys.exit(f"ERROR: Cactus does not accept spaces in paths: {path}")
            fh.write(f"{name} {path}\n")


if __name__ == "__main__":
    main()
