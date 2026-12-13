import sys, numpy as np, csv
sys.path.insert(0,'scripts')
from structlib import *
from superpose_foldseek import foldseek_hit, pairs_from_hit, refine
from scipy.spatial import cKDTree

def get_super(og,qp,prefix,rp,chain):
    h=foldseek_hit(og,prefix); q=parse_pdb(qp); r=parse_pdb(rp,chain=chain)
    pairs=pairs_from_hit(h); cq,cr=ca(q),ca(r); best=None
    for off in range(-30,41):
        pp=[(a,b+off) for a,b in pairs]
        ident=sum(1 for a,b in pp if b in cr and cq[a][0]==cr[b][0])
        if best is None or ident>best[0]: best=(ident,off)
    pairs=[(a,b+best[1]) for a,b in pairs]
    return q,r,refine(q,r,pairs),h

def contacts(q_atoms, pts, cutoff=4.5):
    prot=[a for a in q_atoms if a['rec']=='ATOM']
    X=np.array([[a['x'],a['y'],a['z']] for a in prot]); tree=cKDTree(X)
    d,idx=tree.query(pts); cnt=np.array([len(x) for x in tree.query_ball_point(pts,r=cutoff)])
    return d,idx,cnt,prot

# ---------- OG0010211 FAD moiety analysis ----------
q,r,s,h=get_super('OG0010211','structures/AF-D8LE88-F1-model_v6.pdb','3rp7','structures/reference/3RP7.pdb','A')
fad=[a for a in r if a['rec']=='HETATM' and a['res']=='FAD']
L=np.array([[a['x'],a['y'],a['z']] for a in fad]); Lq=apply(L,s['Rinv'],s['tinv'])
d_q,idx_q,cnt_q,prot_q=contacts(q,Lq)
d_r,idx_r,cnt_r,prot_r=contacts(r,L)
def moiety(name):
    if name.endswith('A') or name in ('N6A','N7A','N9A'): return 'adenine+riboseA'
    if name in ('PA','PB','O1A','O2A','O1B','O2B','O3P','O5B') or name.startswith('O') and name[-1] in 'AB' and len(name)<=3 and 'P' in name: return 'pyrophosphate'
    return 'isoalloxazine+riboseB'
rows=[]
print("FAD atom | moiety | nearestDist OG10211 | contacts<4.5 OG | nearestDist HpxO native | contacts HpxO")
for a,dd,cc,dr,cr_ in zip(fad,d_q,cnt_q,d_r,cnt_r):
    m=moiety(a['name']); rows.append((a['name'],m,round(float(dd),2),int(cc),round(float(dr),2),int(cr_)))
    print(a['name'],m,f"{dd:.2f}",cc,f"{dr:.2f}",cr_)
import collections
for m in sorted(set(x[1] for x in rows)):
    sub=[x for x in rows if x[1]==m]
    print(m, f"n={len(sub)} OG medianNearest={np.median([x[2] for x in sub]):.2f} medianContacts={np.median([x[3] for x in sub]):.0f} | HpxO medianNearest={np.median([x[4] for x in sub]):.2f} medianContacts={np.median([x[5] for x in sub]):.0f}")
with open('results/fad_transfer_contacts.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['atom','moiety','nearest_dist_OG0010211_A','contacts_4p5_OG0010211','nearest_dist_HpxO_native_A','contacts_4p5_HpxO']); w.writerows(rows)
# isoalloxazine centroid (N5,C4A approx reactive center)
iso=[i for i,a in enumerate(fad) if a['name'] in ('N5','C4A','C10','N1','C2')]
print("isoalloxazine centroid (query frame)",Lq[iso].mean(0))
np.save('results/OG0010211_isoalloxazine_centroid.npy',Lq[iso].mean(0))
# uric acid centroid
urc=[a for a in r if a['rec']=='HETATM' and a['res']=='URC']
U=apply(np.array([[a['x'],a['y'],a['z']] for a in urc]),s['Rinv'],s['tinv'])
print("uric acid centroid",U.mean(0),"dist to iso centroid",np.linalg.norm(U.mean(0)-Lq[iso].mean(0)))
np.save('results/OG0010211_substrate_site_centroid.npy',U.mean(0))

# ---------- OG0012280 Fe site ----------
for prefix,rp,chain,fe_res in [('6xjj','structures/reference/6XJJ.pdb','A','FE'),
                               ('1gp6','structures/reference/1GP6.pdb','A','FE2'),
                               ('5c3p','structures/reference/5C3P.pdb','B','NI')]:
    q2,r2,s2,h2=get_super('OG0012280','structures/AF-D7FSN7-F1-model_v6.pdb',prefix,rp,chain)
    fe=[a for a in r2 if a['rec']=='HETATM' and a['res']==fe_res][0]
    feq=apply(np.array([[fe['x'],fe['y'],fe['z']]]),s2['Rinv'],s2['tinv'])[0]
    print(f"\n{prefix} transferred metal at {np.round(feq,2)}")
    prot=[a for a in q2 if a['rec']=='ATOM']
    cand=[a for a in prot if a['res'] in ('HIS','ASP','GLU') and a['name'] in ('ND1','NE2','OD1','OD2','OE1','OE2')]
    cand=sorted(cand,key=lambda a: np.linalg.norm(np.array([a['x'],a['y'],a['z']])-feq))[:12]
    for a in cand:
        print(f"  {a['res']}{a['seq']} {a['name']} dist {np.linalg.norm(np.array([a['x'],a['y'],a['z']])-feq):.2f} A pLDDT {a['b']:.0f}")
    if prefix=='6xjj': np.save('results/OG0012280_Fe_position.npy',feq)
