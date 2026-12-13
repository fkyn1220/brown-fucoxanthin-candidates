#!/usr/bin/env python3
"""Nearest neighbours by pairwise identity in MAFFT alignment (gap-excluded)."""
import csv, os, collections, sys
BASE=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/partner_search/replicate')
CENSUS=os.path.expanduser('~/workspace/carotenoid-fucoxanthin-census/phase2_sequence')
assign={r['locus_id']:r['assigned_type'] for r in csv.DictReader(open(f'{CENSUS}/locus_assignments.csv'))}
REF={'REF_VDE_XP_002178643.1':'VDE','REF_VDL1_XP_002180635.1':'VDL1','REF_VDL2_XP_002180051.1':'VDL2','REF_VDR_XP_002177513.1':'VDR',
'REF_ZEP1_B7FYW4':'ZEP1','REF_ZEP2_B7FQV6':'ZEP2','REF_ZEP3_B7FUR7':'ZEP3','REF_CRTISO5_B7FQF7':'CRTISO5',
'REF_CRTISO1_XP_002179831.1':'CRTISO1','REF_CRTISO2_XP_002182438.1':'CRTISO2','REF_CRTISO3_XP_002182606.1':'CRTISO3','REF_CRTISO4_XP_002179244.1':'CRTISO4'}
def typ(n):
    if n in REF: return REF[n]
    if n in assign: return assign[n]
    if 'outgroup' in n: return 'outgroup'
    if n.startswith('REF_PDS'): return 'PDS'
    if n.startswith('REF_ZDS'): return 'ZDS'
    return 'unassigned'
def read_faa(p):
    seqs={}; h=None
    for line in open(p):
        line=line.strip()
        if line.startswith('>'): h=line[1:].split()[0]; seqs[h]=''
        elif h: seqs[h]+=line
    return seqs
rows=[]
for fam in ['VDE_family','ZEP_family','CRTISO-like']:
    aln=f'{BASE}/phylogeny/{fam}_aln.faa'
    if not os.path.exists(aln): print('no aln yet',fam); continue
    seqs=read_faa(aln)
    for name,s in sorted(seqs.items()):
        if not name.startswith('NEW_'): continue
        scores=[]
        for on,os_ in seqs.items():
            if on==name or on.startswith('NEW_'): continue
            pairs=[(a,b) for a,b in zip(s,os_) if a!='-' and b!='-']
            if len(pairs)<50: continue
            ident=sum(a==b for a,b in pairs)/len(pairs)
            scores.append((ident,len(pairs),on,typ(on)))
        scores.sort(reverse=True)
        top=scores[:10]; cnt=collections.Counter(t for _,_,_,t in top)
        # best identity per type
        best={}
        for ident,n,on,t in scores:
            if t not in best: best[t]=(ident,on)
        print(fam,name,'top10',dict(cnt),'best_by_type',{k:round(v[0],3) for k,v in sorted(best.items(),key=lambda x:-x[1][0])[:6]})
        for ident,n,on,t in top[:3]: print(f'   {ident:.3f} n={n} {t} {on}')
        rows.append(dict(family=fam,locus=name,top10_type_counts=';'.join(f'{k}:{v}' for k,v in cnt.most_common()),
            best_by_type=';'.join(f'{k}:{v[0]:.3f}' for k,v in sorted(best.items(),key=lambda x:-x[1][0])),
            nearest=' | '.join(f'{t}:{on}({i:.3f})' for i,n,on,t in top[:5])))
if rows:
    with open(f'{BASE}/results/family_locus_identity_classification.csv','w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
