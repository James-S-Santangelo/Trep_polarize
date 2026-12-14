#!/usr/bin/env python3
"""
Write a Cactus config: the image's own default (cactus_progressive_config.xml
from the installed cactus package), optionally with the divergence classes
switched off (<divergences useDefault="1">), so every subproblem uses the most
sensitive alignment parameters whatever the guide-tree branch lengths.
Runs inside the Cactus container. Comments in the XML are not kept.
"""

import argparse
import os
import sys
import xml.etree.ElementTree as ET


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sensitive", action="store_true")
    a = ap.parse_args()

    import cactus

    src = os.path.join(os.path.dirname(cactus.__file__), "cactus_progressive_config.xml")
    tree = ET.parse(src)
    if a.sensitive:
        divs = tree.getroot().findall(".//divergences")
        if len(divs) != 1 or "useDefault" not in divs[0].attrib:
            sys.exit(f"ERROR: expected one <divergences useDefault=...> in {src}, "
                     f"found {len(divs)}")
        divs[0].set("useDefault", "1")
    tree.write(a.out)
    print(f"Config from {src}; divergence classes "
          f"{'off (most sensitive everywhere)' if a.sensitive else 'as default'}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
