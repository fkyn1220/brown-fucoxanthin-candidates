#!/usr/bin/env python3
import csv, re
from pathlib import Path
BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"; OUT=BASE/"ranking"
BROWN={"Ectocarpus_siliculosus","Ectocarpus_sp","Saccharina_japonica","Saccharina_sculpera","Sargassum_hemiphyllum","Undaria_pinnatifida"}

class Node:
    def __init__(self,name=None): self.name=name; self.children=[]; self.length=0
def parse(s):
    s=s.strip().rstrip(';'); i=0
    def rec():
        nonlocal i
        node=Node()
        if s[i]=='(':
            i+=1
            while True:
                node.children.append(rec())
                if s[i]==',': i+=1; continue
                if s[i]==')': i+=1; break
            m=re.match(r'[^:,()]*',s[i:]); i+=m.end()
        else:
            m=re.match(r'[^:,()]+',s[i:]); node.name=m.group(); i+=m.end()
        if i<len(s) and s[i]==':':
            i+=1; m=re.match(r'[^,()]+',s[i:]); node.length=float(m.group()); i+=m.end()
        return node
    return rec()
def leaves(n):
    if not n.children: return [n.name]
    out=[]
    for c in n.children: out+=leaves(c)
    return out
def clades(n):
    yield n
    for c in n.children: yield from clades(c)

cand=list(csv.DictReader(open(OUT/"results/candidate_set.csv")))
rows=[]
for r in cand:
    og=r['orthogroup']; tf=OUT/f"trees/{og}.treefile"
    if not tf.exists(): continue
    tree=parse(open(tf).read()); lv=leaves(tree)
    brown_in=[x for x in lv if x in BROWN]
    # smallest clade containing all brown
    best=None
    for n in clades(tree):
        ls=set(leaves(n))
        if set(brown_in)<=ls and (best is None or len(ls)<len(best)): best=ls
    rows.append(dict(orthogroup=og,n_tips=len(lv),n_brown_tips=len(brown_in),
        brown_clade_size=len(best),brown_monophyletic=(best==set(brown_in)),
        nonbrown_in_brown_clade=';'.join(sorted(best-set(brown_in)))))
with open(OUT/"results/tree_summary.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys()));w.writeheader();w.writerows(rows)
for r in rows: print(r)

# family trees: for candidate OGs, composition of smallest clade containing >=80% of its tips
for fam in ['PF04116','PF00355','PF03171']:
    tree=parse(open(OUT/f"trees/family_{fam}.treefile").read())
    print('FAMILY',fam,'tips',len(leaves(tree)))
    ogs=sorted(set(x.split('|')[0] for x in leaves(tree)))
    for og in ogs:
        tips=[x for x in leaves(tree) if x.startswith(og+'|')]
        brown=[x for x in tips if x.split('|')[1] in BROWN]
        if not brown: continue
        # clade containing all brown tips of this OG
        best=None
        for n in clades(tree):
            ls=set(leaves(n))
            if set(brown)<=ls and (best is None or len(ls)<len(best)): best=ls
        others=sorted(best-set(tips))
        print(f" {og} tips={len(tips)} brown={len(brown)} brown_clade={len(best)} others_in_clade={len(others)} {others[:4]}")
