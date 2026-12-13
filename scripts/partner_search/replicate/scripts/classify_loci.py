#!/usr/bin/env python3
"""Classify NEW loci by patristic nearest neighbours among census-assigned leaves."""
import csv, os, re, collections
BASE=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/partner_search/replicate')
CENSUS=os.path.expanduser('~/workspace/carotenoid-fucoxanthin-census/phase2_sequence')
assign={r['locus_id']:r['assigned_type'] for r in csv.DictReader(open(f'{CENSUS}/locus_assignments.csv'))}
REF_TYPE={'REF_VDE_XP_002178643.1':'VDE','REF_VDL1_XP_002180635.1':'VDL1','REF_VDL2_XP_002180051.1':'VDL2',
'REF_VDR_XP_002177513.1':'VDR','REF_ZEP1_B7FYW4':'ZEP1','REF_ZEP2_B7FQV6':'ZEP2','REF_ZEP3_B7FUR7':'ZEP3',
'REF_CRTISO5_B7FQF7':'CRTISO5','REF_CRTISO1_XP_002179831.1':'CRTISO1','REF_CRTISO2_XP_002182438.1':'CRTISO2',
'REF_CRTISO3_XP_002182606.1':'CRTISO3','REF_CRTISO4_XP_002179244.1':'CRTISO4'}
class Node:
    __slots__=('name','length','children','parent','support')
    def __init__(self): self.name=None;self.length=0.0;self.children=[];self.parent=None;self.support=None
    def leaves(self):
        if not self.children: return [self]
        out=[]
        for c in self.children: out+=c.leaves()
        return out
def parse_newick(s):
    s=s.strip().rstrip(';'); i=[0]
    def parse():
        node=Node()
        if s[i[0]]=='(':
            i[0]+=1
            while True:
                ch=parse(); ch.parent=node; node.children.append(ch)
                if s[i[0]]==',': i[0]+=1; continue
                if s[i[0]]==')': i[0]+=1; break
            m=re.match(r'[^:,()]*',s[i[0]:]); node.support=m.group(0); i[0]+=len(node.support)
        else:
            m=re.match(r'[^:,()]+',s[i[0]:]); node.name=m.group(0); i[0]+=len(node.name)
        if i[0]<len(s) and s[i[0]]==':':
            i[0]+=1; m=re.match(r'[^,()]+',s[i[0]:]); node.length=float(m.group(0)); i[0]+=len(m.group(0))
        return node
    return parse()
def dist_to_root(n):
    d=0
    while n.parent: d+=n.length; n=n.parent
    return d
def mrca(a,b):
    pa=set(); x=a
    while x: pa.add(id(x)); x=x.parent
    y=b
    while id(y) not in pa: y=y.parent
    return y
def patristic(a,b):
    m=mrca(a,b); return dist_to_root(a)+dist_to_root(b)-2*dist_to_root(m)
rows=[]
for fam in ['VDE_family','ZEP_family','CRTISO-like']:
    tree=parse_newick(open(f'{BASE}/phylogeny/{fam}.treefile').read())
    leaves={l.name:l for l in tree.leaves()}
    def typ(name):
        if name in REF_TYPE: return REF_TYPE[name]
        if name in assign: return assign[name]
        if 'outgroup' in name: return 'outgroup'
        if name.startswith('REF_PDS'): return 'PDS'
        if name.startswith('REF_ZDS'): return 'ZDS'
        if name.startswith('REF_VDE-like'): return 'VDL1-like_ref'
        if name.startswith('REF_VDR-like'): return 'VDR-like_ref'
        return 'unassigned'
    for name,leaf in sorted(leaves.items()):
        if not name.startswith('NEW_'): continue
        neigh=sorted(((patristic(leaf,o),on,typ(on)) for on,o in leaves.items() if on!=name and not on.startswith('NEW_')))[:10]
        cnt=collections.Counter(t for _,_,t in neigh)
        print(fam,name,'nearest10 types',dict(cnt))
        for d,on,t in neigh[:5]: print(f'   {d:.3f} {t} {on}')
        rows.append(dict(family=fam,locus=name,nearest10_type_counts=';'.join(f'{k}:{v}' for k,v in cnt.most_common()),
            nearest1_type=neigh[0][2],nearest1_leaf=neigh[0][1],nearest1_dist=round(neigh[0][0],4),
            nearest5=' | '.join(f'{t}:{on}({d:.3f})' for d,on,t in neigh[:5])))
with open(f'{BASE}/results/family_locus_classification.csv','w',newline='') as fh:
    w=csv.DictWriter(fh,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
