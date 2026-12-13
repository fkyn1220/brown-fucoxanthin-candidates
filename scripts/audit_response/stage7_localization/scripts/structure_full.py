#!/usr/bin/env python3
"""Stage7: full-length (extended 408aa, model 9-408) OG0010211 structure re-evaluation.
Reuses validation/structure structlib/pockets3 methods (same grid void definition).
Ligand coordinates are transferred by superposition only; no docking."""
import sys, csv, json
from pathlib import Path
import numpy as np
BASE = Path.home()/"workspace/carotenoid-brown-fucoxanthin"
OUT = BASE/"audit_response/stage7_localization"
sys.path.insert(0, str(BASE/"validation/structure/scripts"))
from structlib import parse_pdb, ca, superpose, apply, HYDRO, AA3, kabsch, rmsd, tm_score
from pockets3 import surf_grid
from scipy.spatial import cKDTree

full = parse_pdb(str(OUT/"structures/esmfold_OG0010211ext_ect9-408.pdb"))
old = parse_pdb(str(BASE/"validation/structure/structures/AF-D8LE88-F1-model_v6.pdb"))
hpxo = parse_pdb(str(BASE/"validation/structure/structures/reference/3RP7.pdb"), chain='A')
tetx = parse_pdb(str(BASE/"validation/structure/structures/reference/2Y6Q.pdb"), chain='D')

def plddt(atoms, scale=1.0):
    d = {}
    for a in atoms:
        if a['rec']=='ATOM' and a['name']=='CA': d[a['seq']] = a['b']*scale
    return d
pf = plddt(full, 100.0)  # ESMFold B-factor is 0-1
po = plddt(old, 1.0)
regions = [(9,408),(9,51),(52,136),(56,61),(137,408),(365,408)]
plddt_rows = [dict(model='ESM_full_9-408', region=f'{lo}-{hi}', n=sum(1 for k in pf if lo<=k<=hi),
                   mean_pLDDT=round(float(np.mean([v for k,v in pf.items() if lo<=k<=hi])),1),
                   frac_gt70=round(float(np.mean([v>70 for k,v in pf.items() if lo<=k<=hi])),3))
              for lo,hi in regions]
plddt_rows.append(dict(model='AF_old_272', region='1-272', n=len(po),
                       mean_pLDDT=round(float(np.mean(list(po.values()))),1),
                       frac_gt70=round(float(np.mean([v>70 for v in po.values()])),3)))
with open(OUT/"results/plddt_regions.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(plddt_rows[0])); w.writeheader(); w.writerows(plddt_rows)
print(plddt_rows)

def sup_summary(name, q, r):
    s = superpose(q, r)
    pairs=[(s['kq'][i], s['kr'][j]) for (i,j),k in zip(s['pairs'], s['keep']) if k]
    row = dict(comparison=name, n_core_Ca=s['n_aligned'], rmsd_core_A=round(s['rmsd_core'],2),
               identity_core=round(s['identity_core'],3), tm_approx=round(s['tm_approx'],3),
               query_core_range=f"{min(p[0] for p in pairs)}-{max(p[0] for p in pairs)}",
               ref_core_range=f"{min(p[1] for p in pairs)}-{max(p[1] for p in pairs)}",
               n_query_Ca=len(ca(q)), n_ref_Ca=len(ca(r)))
    print(row)
    return s, row

def refine_expand(q, r, seed_pairs, cutoff=4.0, iters=12):
    """Seeded superposition (Foldseek pairs from stage6, query shifted +136 for full
    model), then iteratively expand to mutual nearest CA pairs < cutoff so the new
    N-terminal region can enter the core if it truly matches the reference."""
    from scipy.spatial import cKDTree as _T
    cq, cr = ca(q), ca(r)
    pairs=[p for p in seed_pairs if p[0] in cq and p[1] in cr]
    for _ in range(iters):
        P=np.array([cq[a][1] for a,b in pairs]); Q=np.array([cr[b][1] for a,b in pairs])
        R,t=kabsch(P,Q)
        qk=sorted(cq); rk=sorted(cr)
        Qall=np.array([cr[b][1] for b in rk])
        Pall=apply(np.array([cq[a][1] for a in qk]),R,t)
        tree=_T(Qall); d,idx=tree.query(Pall)
        tree2=_T(Pall); d2,idx2=tree2.query(Qall)
        new=[]
        for i,a in enumerate(qk):
            j=idx[i]
            if d[i]<cutoff and idx2[j]==i:
                new.append((a,rk[j]))
        if sorted(new)==sorted(pairs):
            pairs=new; break
        pairs=new
    P=np.array([cq[a][1] for a,b in pairs]); Q=np.array([cr[b][1] for a,b in pairs])
    R,t=kabsch(P,Q); dd=np.sqrt(((apply(P,R,t)-Q)**2).sum(1))
    ident=sum(1 for a,b in pairs if cq[a][0]==cr[b][0])
    tm,_=tm_score(dd,min(len(cq),len(cr)))
    return dict(R=R,t=t,pairs=pairs,keep=np.ones(len(pairs),bool),d=dd,
                n_aligned=len(pairs),rmsd_core=rmsd(apply(P,R,t),Q),
                identity_core=ident/max(len(pairs),1),tm_approx=tm)

def sup_row(name,q,r,s):
    pairs=s['pairs']
    row=dict(comparison=name,n_core_Ca=s['n_aligned'],rmsd_core_A=round(s['rmsd_core'],2),
             identity_core=round(s['identity_core'],3),tm_approx=round(s['tm_approx'],3),
             query_core_range=f"{min(a for a,b in pairs)}-{max(a for a,b in pairs)}",
             ref_core_range=f"{min(b for a,b in pairs)}-{max(b for a,b in pairs)}",
             n_query_Ca=len(ca(q)),n_ref_Ca=len(ca(r)),
             n_core_query_le136=sum(1 for a,b in pairs if a<=136))
    print(row); return row

rows=[]
s_old, r = sup_summary('ESM_full_vs_AF_old272', full, old); rows.append(r)
for nm, ref, npz in [('HpxO_3RP7',hpxo,'superpose_OG0010211_3rp7.npz'),
                     ('TetX_2Y6Q',tetx,'superpose_OG0010211_2y6q.npz')]:
    z=np.load(BASE/f"validation/structure/results/{npz}")
    seed_old=[tuple(p) for p in z['pairs']]
    s=refine_expand(old,ref,seed_old); rows.append(sup_row(f'AF_old272_vs_{nm}(seeded recheck)',old,ref,s))
    if nm=='HpxO_3RP7': s_old_hpxo=s
    seed_full=[(a+136,b) for a,b in seed_old]
    s=refine_expand(full,ref,seed_full); rows.append(sup_row(f'ESM_full_vs_{nm}',full,ref,s))
    if nm=='HpxO_3RP7': s_hpxo=s
    else: s_tetx=s

# Schizocladia ESMFold fragment (66-436, stage1) vs Ectocarpus full model
sch=parse_pdb(str(BASE/"audit_response/stage1_schizocladia/results/esmfold_CAN0418357_66_436.pdb"))
for a in sch: a['seq']+=65
s_sch=superpose(sch,full)
pr=[(s_sch['kq'][i],s_sch['kr'][j]) for (i,j),k in zip(s_sch['pairs'],s_sch['keep']) if k]
row=dict(comparison='Schizocladia_ESM66-436_vs_ESM_full',n_core_Ca=s_sch['n_aligned'],
         rmsd_core_A=round(s_sch['rmsd_core'],2),identity_core=round(s_sch['identity_core'],3),
         tm_approx=round(s_sch['tm_approx'],3),
         query_core_range=f"{min(a for a,b in pr)}-{max(a for a,b in pr)}",
         ref_core_range=f"{min(b for a,b in pr)}-{max(b for a,b in pr)}",
         n_query_Ca=len(ca(sch)),n_ref_Ca=len(ca(full)),n_core_query_le136='')
print(row); rows.append(row)

with open(OUT/"results/superpose_summary.csv",'w',newline='') as f:
    fn=list(rows[0])+[k for k in rows[1] if k not in rows[0]]
    w=csv.DictWriter(f,fieldnames=fn); w.writeheader(); w.writerows(rows)

# Transfer FAD + URC from HpxO into full-model frame: superpose() maps query->ref,
# so inverse-map ref ligand coords: x_q = R^T (x_r - t)
def transfer(s, atoms_ref, resnames):
    lig=[a for a in atoms_ref if a['res'] in resnames]
    X=np.array([[a['x'],a['y'],a['z']] for a in lig])
    Xq=(s['R'].T@(X-s['t']).T).T
    return lig, Xq

def contact_analysis(label, prot_atoms, lig, Xq, split_res=None):
    prot=[a for a in prot_atoms if a['rec']=='ATOM']
    X=np.array([[a['x'],a['y'],a['z']] for a in prot]); tree=cKDTree(X)
    out=[]; tot=0; tot_new=0; clash2=0; clash25=0
    for a,x in zip(lig,Xq):
        idx=tree.query_ball_point(x,r=4.5)
        d,_=tree.query(x,k=1)
        n_new=sum(1 for i in idx if split_res and prot[i]['seq']<=split_res)
        tot+=len(idx); tot_new+=n_new
        clash2+= int(d<2.0); clash25+= int(d<2.5)
        out.append(dict(model=label, ligand=a['res'], atom=a['name'],
                        nearest_dist_A=round(float(d),2), contacts_4p5=len(idx),
                        contacts_from_newN_le136=n_new if split_res else ''))
    print(label,'total contacts',tot,'from newN(<=136)',tot_new,
          f'({tot_new/max(tot,1)*100:.0f}%)','clash<2A atoms',clash2,'<2.5A',clash25)
    return out, dict(model=label,total_contacts_4p5=tot,contacts_newN=tot_new,
                     frac_newN=round(tot_new/max(tot,1),3),clash_atoms_lt2A=clash2,clash_atoms_lt2p5A=clash25)

fad=[a for a in hpxo if a['res']=='FAD']
print('HpxO FAD atoms',len(fad), 'URC', sum(1 for a in hpxo if a['res']=='URC'))
lig_f, X_f = transfer(s_hpxo, hpxo, {'FAD'})
lig_u, X_u = transfer(s_hpxo, hpxo, {'URC'})
c_full, sum_full = contact_analysis('ESM_full_9-408', full, lig_f, X_f, split_res=136)
# old model: transfer with its own superposition
lig_f_old, X_f_old = transfer(s_old_hpxo, hpxo, {'FAD'})
c_old, sum_old = contact_analysis('AF_old_272', old, lig_f_old, X_f_old)
# native HpxO
c_nat, sum_nat = contact_analysis('HpxO_native', hpxo, fad,
                                  np.array([[a['x'],a['y'],a['z']] for a in fad]))
# native HpxO contacts from its N-terminal 1-100 (the region missing in old model)
prot_h=[a for a in hpxo if a['rec']=='ATOM']
Xh=np.array([[a['x'],a['y'],a['z']] for a in prot_h]); th=cKDTree(Xh)
nterm_contacts=sum(sum(1 for i in th.query_ball_point(np.array([a['x'],a['y'],a['z']]),r=4.5)
                       if prot_h[i]['seq']<=100) for a in fad)
sum_nat['contacts_newN']=nterm_contacts; sum_nat['frac_newN']=round(nterm_contacts/max(sum_nat['total_contacts_4p5'],1),3)
print('HpxO native contacts from res<=100:',nterm_contacts)
with open(OUT/"results/fad_transfer_contacts_full.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(c_full[0])); w.writeheader(); w.writerows(c_full+c_old+c_nat)
with open(OUT/"results/fad_contact_summary.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(sum_full)); w.writeheader(); w.writerows([sum_full,sum_old,sum_nat])

# GxGxxG geometry vs transferred FAD pyrophosphate
ca_f=ca(full)
p_atoms={a['name']:x for a,x in zip(lig_f,X_f) if a['name'] in ('P','O1P','O2P','O3P','PA','O1A','O2A')}
gx_rows=[]
for res in range(52,66):
    if res in ca_f:
        dmin=min(float(np.linalg.norm(ca_f[res][1]-x)) for x in p_atoms.values())
        gx_rows.append(dict(residue=res, aa=ca_f[res][0], ca_to_nearest_FAD_phosphate_A=round(dmin,2),
                            pLDDT=round(pf[res],1)))
print(gx_rows)
with open(OUT/"results/gxgxxg_geometry.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(gx_rows[0])); w.writeheader(); w.writerows(gx_rows)

# local void (same definition as validation local_void.py: spacing 0.8, surf>1.4)
def local_metrics(name, atoms, center):
    res=surf_grid(atoms,center,half=22,spacing=0.8)
    axes=[res['lo'][i]+np.arange(res['shape'][i])*res['spacing'] for i in range(3)]
    G=np.array(np.meshgrid(*axes,indexing='ij')).reshape(3,-1).T
    surf=res['surf'].ravel(); dist=np.sqrt(((G-center)**2).sum(1))
    row={'structure':name}
    for R in [8,10,12,15]:
        sel=(dist<=R)&(surf>1.4)
        row[f'void_vol_R{R}_A3']=round(sel.sum()*0.8**3)
    n=642; i=np.arange(n); phi=np.arccos(1-2*(i+0.5)/n); theta=np.pi*(1+5**0.5)*i
    dirs=np.array([np.cos(theta)*np.sin(phi),np.sin(theta)*np.sin(phi),np.cos(phi)]).T
    prot=[a for a in atoms if a['rec']=='ATOM']
    X=np.array([[a['x'],a['y'],a['z']] for a in prot]); tree=cKDTree(X)
    for R in [10,15]:
        steps=np.arange(2,R+0.1,1.0); hit=np.zeros(n,bool)
        for s_ in steps:
            d,_=tree.query(center+dirs*s_,k=1,workers=-1); hit|=d<1.9
        row[f'ray_blocked_frac_{R}A']=round(float(hit.mean()),3)
    for R in [10]:
        lin=sorted(set((a['seq'],a['res']) for a in prot
                       if np.linalg.norm(np.array([a['x'],a['y'],a['z']])-center)<=R))
        hydro=sum(1 for _,r_ in lin if AA3.get(r_) in HYDRO)
        row[f'lining_R{R}']=len(lin); row[f'hydro_frac_R{R}']=round(hydro/max(len(lin),1),2)
        row[f'lining_R{R}_residues']=';'.join(f'{r_}{s_}' for s_,r_ in lin)
        row[f'lining_R{R}_newN_le136']=';'.join(f'{r_}{s_}' for s_,r_ in lin if s_<=136)
    print(name,row)
    return row

urc_c=X_u.mean(0)
iso_names={'N1','C2','O2','N3','C4','O4','C4X','N5','C5X','C6','C7','C7M','C8','C8M','C9','C9A','N10'}
iso_c=np.array([x for a,x in zip(lig_f,X_f) if a['name'] in iso_names]).mean(0)
print('URC centroid to isoalloxazine centroid A:',round(float(np.linalg.norm(urc_c-iso_c)),2))
void_rows=[local_metrics('ESM_full_substrateSite(URCtransfer)',full,urc_c),
           local_metrics('ESM_full_isoalloxazine',full,iso_c)]
# old model recheck with same code/centers from validation results
void_rows.append(local_metrics('AF_old272_substrateSite(recheck)',old,
    np.load(BASE/"validation/structure/results/OG0010211_substrate_site_centroid.npy")))
void_rows.append(local_metrics('AF_old272_isoalloxazine(recheck)',old,
    np.load(BASE/"validation/structure/results/OG0010211_isoalloxazine_centroid.npy")))
urc_h=np.array([[a['x'],a['y'],a['z']] for a in hpxo if a['res']=='URC']).mean(0)
void_rows.append(local_metrics('HpxO_uricAcidSite(recheck)',hpxo,urc_h))
keys=[]
for r_ in void_rows:
    for k in r_:
        if k not in keys: keys.append(k)
with open(OUT/"results/local_void_full.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(void_rows)

# write transferred ligand PDB (hypothesis coordinates only)
with open(OUT/"structures/transferred_FAD_URC_full_from_3RP7.pdb",'w') as f:
    f.write("REMARK transferred by superposition onto ESMFold full model; NOT docking\n")
    for i,(a,x) in enumerate(list(zip(lig_f,X_f))+list(zip(lig_u,X_u)),1):
        f.write(f"HETATM{i:5d} {a['name']:<4s} {a['res']:>3s} B   1    {x[0]:8.3f}{x[1]:8.3f}{x[2]:8.3f}  1.00  0.00          {a['elem']:>2s}\n")
    f.write("END\n")
np.save(OUT/"results/full_substrate_centroid.npy",urc_c)
np.save(OUT/"results/full_isoalloxazine_centroid.npy",iso_c)
# save superposition for figure script
np.savez(OUT/"results/superpose_full_hpxo.npz",R=s_hpxo['R'],t=s_hpxo['t'])
np.savez(OUT/"results/superpose_full_old.npz",R=s_old['R'],t=s_old['t'])
print('done')
