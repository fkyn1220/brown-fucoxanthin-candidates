import sys, numpy as np, csv, itertools
sys.path.insert(0,'scripts')
from structlib import *
from pockets3 import surf_grid
from scipy.spatial import cKDTree

def local_metrics(name,atoms,center):
    res=surf_grid(atoms,center,half=22,spacing=0.8)
    # grid points
    axes=[res['lo'][i]+np.arange(res['shape'][i])*res['spacing'] for i in range(3)]
    G=np.array(np.meshgrid(*axes,indexing='ij')).reshape(3,-1).T
    surf=res['surf'].ravel(); dist=np.sqrt(((G-center)**2).sum(1))
    row={'structure':name}
    for R in [8,10,12,15]:
        sel=(dist<=R)&(surf>1.4)
        row[f'void_vol_R{R}']=round(sel.sum()*0.8**3)
        row[f'void_frac_R{R}']=round(float(sel.sum()/max((dist<=R).sum(),1)),3)
    # ray enclosure from center: 642 directions approx via fibonacci sphere
    n=642; i=np.arange(n); phi=np.arccos(1-2*(i+0.5)/n); theta=np.pi*(1+5**0.5)*i
    dirs=np.array([np.cos(theta)*np.sin(phi),np.sin(theta)*np.sin(phi),np.cos(phi)]).T
    prot=[a for a in atoms if a['rec']=='ATOM']
    X=np.array([[a['x'],a['y'],a['z']] for a in prot]); tree=cKDTree(X)
    for R in [10,15,20]:
        steps=np.arange(2,R+0.1,1.0); hit=np.zeros(n,bool); first=np.full(n,np.nan)
        for s in steps:
            d,_=tree.query(center+dirs*s,k=1,workers=-1)
            new=(d<1.9)&~hit; first[new]=s; hit|=d<1.9
        row[f'ray_blocked_frac_{R}A']=round(float(hit.mean()),3)
        row[f'median_first_hit_A']=round(float(np.nanmedian(first)),1) if hit.any() else None
    # lining shells
    for R in [6,8,10,12]:
        lin=sorted(set((a['seq'],a['res']) for a in prot if np.linalg.norm(np.array([a['x'],a['y'],a['z']])-center)<=R))
        hydro=sum(1 for _,r in lin if AA3.get(r) in HYDRO)
        row[f'lining_R{R}']=len(lin); row[f'hydro_frac_R{R}']=round(hydro/max(len(lin),1),2)
        if R==10: row['lining_R10_residues']=';'.join(f'{r}{s}' for s,r in lin)
    print(name,row)
    return row

rows=[]
q1=parse_pdb('structures/AF-D8LE88-F1-model_v6.pdb')
rows.append(local_metrics('OG0010211_substrateSite',q1,np.load('results/OG0010211_substrate_site_centroid.npy')))
rows.append(local_metrics('OG0010211_isoalloxazine',q1,np.load('results/OG0010211_isoalloxazine_centroid.npy')))
r=parse_pdb('structures/reference/3RP7.pdb',chain='A')
urc=np.array([[a['x'],a['y'],a['z']] for a in r if a['res']=='URC']).mean(0)
rows.append(local_metrics('HpxO_uricAcidSite',r,urc))
q2=parse_pdb('structures/AF-D7FSN7-F1-model_v6.pdb')
rows.append(local_metrics('OG0012280_Fe',q2,np.load('results/OG0012280_Fe_position.npy')))
r2=parse_pdb('structures/reference/1GP6.pdb',chain='A')
fe=np.array([[a['x'],a['y'],a['z']] for a in r2 if a['res']=='FE2']).mean(0)
rows.append(local_metrics('ANS_Fe',r2,fe))
# neoxanthin dimensions
coords=[]; elems=[]
for line in open('results/neoxanthin_3d.sdf'):
    p=line.split()
    if len(p)>=4 and p[3] in ('C','O','H'):
        try: coords.append([float(p[0]),float(p[1]),float(p[2])]); elems.append(p[3])
        except: pass
coords=np.array(coords); heavy=coords[[e!='H' for e in elems]]
cen=heavy.mean(0); ev=np.linalg.eigvalsh((heavy-cen).T@(heavy-cen)/len(heavy))[::-1]
pair=np.sqrt(((heavy[:,None,:]-heavy[None,:,:])**2).sum(-1))
print(f"neoxanthin heavy atoms {len(heavy)} max pairwise {pair.max():.1f} A, PCA extents(4sd) {np.round(4*np.sqrt(ev),1)}, bbox {np.round(heavy.max(0)-heavy.min(0),1)}")
# molecular volume approx: grid union of vdW spheres
from pockets3 import surf_grid as sg
fake=[dict(rec='ATOM',name='C',res='LIG',chain='A',seq=1,x=c[0],y=c[1],z=c[2],b=0,elem=e) for c,e in zip(coords,elems)]
res=surf_grid(fake,cen,half=20,spacing=0.5)
vol=(res['surf']<=0).sum()*0.125
print(f"neoxanthin vdW union volume approx {vol:.0f} A3 (incl H)")
rows.append({'structure':'neoxanthin','void_vol_R8':round(float(vol))})
keys=sorted(set().union(*[r.keys() for r in rows]))
with open('results/local_void.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['structure']+[k for k in keys if k!='structure']); w.writeheader(); w.writerows(rows)
