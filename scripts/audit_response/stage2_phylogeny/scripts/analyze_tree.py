#!/usr/bin/env python3
import sys, re, json, os
sys.path.insert(0,os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/audit_response/stage2_phylogeny/scripts'))
from plot_tree import parse, leaves
def analyze(treefile,prefix):
    root=parse(open(treefile).read())
    # parent map + clades
    clades=[]
    def rec(n,path):
        lv=[x.name for x in leaves(n)]
        clades.append((n,lv))
        for c in n.children: rec(c,path+[n])
    rec(root,[])
    cand=[x.name for x in leaves(root) if x.name.startswith(prefix)]
    # smallest clade containing all candidates
    containing=[(n,lv) for n,lv in clades if all(c in lv for c in cand)]
    smallest=min(containing,key=lambda x:len(x[1]))
    # clades that are exactly candidates or candidate subsets with support
    exact=[(n.support,lv) for n,lv in clades if set(lv)==set(cand)]
    print(treefile)
    print('taxa',len(leaves(root)),'candidates',cand)
    print('smallest clade containing all candidates: size',len(smallest[1]),'support',smallest[0].support)
    print(' members',smallest[1])
    print('exact candidate clade',exact)
    # sister: children of smallest clade node
    for c in smallest[0].children:
        print(' child clade support',c.support,'size',len(leaves(c)),[x.name for x in leaves(c)][:12])
    # patristic distance candidate to nearest non-candidate / ref
    parent={}
    def rec2(n):
        for c in n.children: parent[id(c)]=n; rec2(c)
    rec2(root)
    def dist(a,b):
        # ancestors of a with distance
        anc={}; d=0; n=a
        while True:
            anc[id(n)]=d
            if id(n) not in parent: break
            d+=n.length; n=parent[id(n)]
        d=0; n=b
        while id(n) not in anc:
            d+=n.length; n=parent[id(n)]
        return d+anc[id(n)]
    lv=leaves(root)
    for c in [x for x in lv if x.name.startswith(prefix)]:
        others=sorted(((dist(c,x),x.name) for x in lv if not x.name.startswith(prefix)))[:3]
        refs=sorted(((dist(c,x),x.name) for x in lv if x.name.startswith('REF')))[:2]
        print(c.name,'nearest non-cand',[(round(d,3),n) for d,n in others],'nearest REF',[(round(d,3),n) for d,n in refs])
if __name__=='__main__':
    analyze(sys.argv[1],sys.argv[2])
