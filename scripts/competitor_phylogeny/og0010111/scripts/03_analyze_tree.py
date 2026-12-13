#!/usr/bin/env python3
"""Split-based analysis of OG0010111 trees (unrooted: candidate set may appear
as a clade or as the complement of a clade). Reports exact candidate split
support, brown-only split, smallest split side containing all candidates,
sister taxa, and patristic distances to nearest non-candidate / REF."""
import sys
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
sys.path.insert(0, str(BASE / 'audit_response/stage2_phylogeny/scripts'))
from plot_tree import parse, leaves

def analyze(treefile, prefix='CAND_OG0010111'):
    root = parse(open(treefile).read())
    all_leaves = [x.name for x in leaves(root)]
    cand = [x for x in all_leaves if x.startswith(prefix)]
    brown = [x for x in cand if 'Schizocladia' not in x]
    splits = []  # (support, side_set)
    def rec(n):
        lv = [x.name for x in leaves(n)]
        if n.children:
            splits.append((n.support, set(lv)))
            splits.append((n.support, set(all_leaves) - set(lv)))
        for c in n.children:
            rec(c)
    rec(root)
    print(treefile)
    print('taxa', len(all_leaves), 'candidates', cand)
    for name, target in [('candidate (brown+Schizocladia)', set(cand)),
                         ('brown only', set(brown))]:
        exact = [s for s, side in splits if side == target]
        print(f'exact {name} split support:', exact if exact else 'NONE')
        containing = [(len(side), s, side) for s, side in splits
                      if target <= side and len(side) < len(all_leaves)]
        if containing:
            k, s, side = min(containing)
            extra = sorted(side - target)
            print(f' smallest split side containing {name}: size {k} support {s} extra {extra}')
    # patristic distances
    parent = {}
    def rec2(n):
        for c in n.children:
            parent[id(c)] = n; rec2(c)
    rec2(root)
    def dist(a, b):
        anc, d, n = {}, 0.0, a
        while True:
            anc[id(n)] = d
            if id(n) not in parent: break
            d += n.length; n = parent[id(n)]
        d, n = 0.0, b
        while id(n) not in anc:
            d += n.length; n = parent[id(n)]
        return d + anc[id(n)]
    lv = leaves(root)
    for c in [x for x in lv if x.name.startswith(prefix)]:
        others = sorted((dist(c, x), x.name) for x in lv if not x.name.startswith(prefix))[:3]
        refs = sorted((dist(c, x), x.name) for x in lv if x.name.startswith('REF'))[:2]
        print(c.name, 'nearest non-cand', [(round(d, 3), n) for d, n in others],
              'nearest REF', [(round(d, 3), n) for d, n in refs])

if __name__ == '__main__':
    for tf in sys.argv[1:]:
        analyze(tf)
        print()
