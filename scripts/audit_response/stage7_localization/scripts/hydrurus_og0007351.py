#!/usr/bin/env python3
"""Stage7 item5: re-check Hydrurus OG0007351 paralog judgement from existing
PF04116 tree (locus_reprediction/trees) + alignment identities. No new tree."""
import csv, re
from pathlib import Path
BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"
OUT=BASE/"audit_response/stage7_localization"

# minimal newick parser
class Node:
    def __init__(s,name=None,length=0.0):
        s.name=name; s.length=length; s.children=[]; s.parent=None
def parse_newick(txt):
    txt=txt.strip().rstrip(';'); i=[0]
    def parse():
        node=Node()
        if txt[i[0]]=='(':
            i[0]+=1
            while True:
                c=parse(); c.parent=node; node.children.append(c)
                if txt[i[0]]==',': i[0]+=1; continue
                if txt[i[0]]==')': i[0]+=1; break
        m=re.match(r'[^:,()]*',txt[i[0]:]); name=m.group(0); i[0]+=len(name)
        if name: node.name=name
        if i[0]<len(txt) and txt[i[0]]==':':
            m=re.match(r':([0-9.eE+-]+)',txt[i[0]:]); node.length=float(m.group(1)); i[0]+=len(m.group(0))
        return node
    return parse()
def leaves(n):
    return [n] if not n.children else [l for c in n.children for l in leaves(c)]
def ancestors(n):
    a=[]
    while n: a.append(n); n=n.parent
    return a
def mrca(a,b):
    aa=set(map(id,ancestors(a)))
    for n in ancestors(b):
        if id(n) in aa: return n
def dist(a,b):
    m=mrca(a,b); d=0
    for x in (a,b):
        while x is not m: d+=x.length; x=x.parent
    return d

tree=parse_newick(open(BASE/"locus_reprediction/trees/PF04116_plus_known.treefile").read())
L={l.name:l for l in leaves(tree)}
print('tree leaves',len(L))
brown=[f'OG0007351|{s}' for s in ['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica',
       'Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']]
hyd='OG0007351|Hydrurus_foetidus'; phaeo='OG0007351|Phaeodactylum_tricornutum'
# MRCA of brown clade and its leaf set
m=mrca(L[brown[0]],L[brown[-1]])
# expand: smallest node containing all brown
for n in ancestors(L[brown[0]]):
    names=[l.name for l in leaves(n)]
    if all(b in names for b in brown): m=n; break
brown_clade=[l.name for l in leaves(m)]
print('brown7351 MRCA clade leaves:',brown_clade)
sister=[l.name for l in leaves(m.parent)] if m.parent else []
print('parent clade leaves:',sister)
mh=mrca(L[hyd],L[phaeo])
print('Hyd+Phaeo7351 MRCA clade:',[l.name for l in leaves(mh)])
rows=[]
def add(comp,a,b): rows.append(dict(comparison=comp,a=a,b=b,patristic_dist=round(dist(L[a],L[b]),3)))
for b in brown: add('Hyd7351_vs_brown7351',hyd,b)
add('Hyd7351_vs_Phaeo7351',hyd,phaeo)
for k in L:
    if k.startswith('OG0006854|'): add('Hyd7351_vs_OG0006854',hyd,k)
    if k.startswith('OG0007785|'): add('brown7351Ect_vs_OG0007785',brown[0],k)
for b in brown[1:]: add('brown7351_within',brown[0],b)

# alignment identities
def read_faa(p):
    d={};n=None
    for line in open(p):
        line=line.strip()
        if line.startswith('>'): n=line[1:].split()[0]; d[n]=''
        elif n: d[n]+=line
    return d
aln=read_faa(BASE/"locus_reprediction/trees/PF04116_plus_known.aln.faa")
def ident(a,b):
    pairs=[(x,y) for x,y in zip(aln[a],aln[b]) if x!='-' and y!='-']
    return round(sum(x==y for x,y in pairs)/max(len(pairs),1),3),len(pairs)
for r in rows:
    if r['a'] in aln and r['b'] in aln:
        r['aln_identity'],r['aln_paired_cols']=ident(r['a'],r['b'])
    print(r)
with open(OUT/"results/hydrurus_og0007351_recheck.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
with open(OUT/"results/hydrurus_og0007351_clades.csv",'w',newline='') as f:
    w=csv.writer(f); w.writerow(['clade','leaves'])
    w.writerow(['brown_OG0007351_MRCA',';'.join(brown_clade)])
    w.writerow(['brown_OG0007351_parent',';'.join(sister)])
    w.writerow(['Hyd_Phaeo_OG0007351_MRCA',';'.join(l.name for l in leaves(mh))])
