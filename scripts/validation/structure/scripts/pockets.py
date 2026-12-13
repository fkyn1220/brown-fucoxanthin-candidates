import sys, numpy as np, csv
sys.path.insert(0,'scripts')
from structlib import *
from scipy.spatial import cKDTree

def analyze(name, atoms, center, label):
    G,blocked=pocket_grid(atoms,spacing=1.0,probe_offset=0.9,center=center,radius=28)
    print(f"\n{name}: void grid pts {len(G)}")
    for thr in [26,22,18,14,10]:
        sel=blocked>=thr
        print(f" blocked>={thr}/26: {sel.sum()} pts")
    rows=[]
    for thr,tag in [(18,'enclosed'),(14,'semi-enclosed'),(10,'groove')]:
        sel=np.where(blocked>=thr)[0]
        if len(sel)==0: continue
        clusters=cluster_points(G[sel])
        print(f" [{tag} >={thr}] {len(clusters)} clusters, sizes {[len(c) for c in clusters[:8]]}")
        for rank,c in enumerate(clusters[:6]):
            pts=G[sel][c]; cen=pts.mean(0)
            dcen=np.linalg.norm(cen-center)
            # PCA extent
            X=pts-cen; cov=X.T@X/len(X); ev=np.linalg.eigvalsh(cov)[::-1]
            ext=4*np.sqrt(np.maximum(ev,0))  # approx full extent
            lin=lining_residues(atoms,pts)
            hydro=sum(1 for _,r in lin if AA3.get(r) in HYDRO)
            print(f"  #{rank} vol~{len(c)} A3 centroidDistTo{label}={dcen:.1f} A PCAext~{np.round(ext,1)} lining={len(lin)} hydrophobic={hydro} ({hydro/max(len(lin),1)*100:.0f}%)")
            print(f"      lining: {[f'{r}{s}' for s,r in lin]}")
            rows.append([name,tag,thr,rank,len(c),round(float(dcen),1),';'.join(f'{x:.1f}' for x in ext),len(lin),hydro,
                         ';'.join(f'{r}{s}' for s,r in lin)])
            if rank==0 and thr==14:
                np.save(f"results/pocket_{name}_semi.npy",pts)
    return rows

allrows=[]
# OG0010211, center = substrate site centroid
q1=parse_pdb('structures/AF-D8LE88-F1-model_v6.pdb')
c1=np.load('results/OG0010211_substrate_site_centroid.npy')
allrows+=analyze('OG0010211',q1,c1,'SubstrateSite')
# HpxO calibration (protein only, FAD/URC removed by rec filter in pocket_grid)
r=parse_pdb('structures/reference/3RP7.pdb',chain='A')
urc=np.array([[a['x'],a['y'],a['z']] for a in r if a['res']=='URC']).mean(0)
allrows+=analyze('HpxO_3RP7',r,urc,'UricAcid')
# OG0012280, center Fe
q2=parse_pdb('structures/AF-D7FSN7-F1-model_v6.pdb')
c2=np.load('results/OG0012280_Fe_position.npy')
allrows+=analyze('OG0012280',q2,c2,'Fe')
# OG0012280 core only (res 1-382, drop disordered tail) sensitivity
q2c=[a for a in q2 if a['seq']<=382]
allrows+=analyze('OG0012280_core382',q2c,c2,'Fe')
# ANS calibration
r2=parse_pdb('structures/reference/1GP6.pdb',chain='A')
fe=np.array([[a['x'],a['y'],a['z']] for a in r2 if a['res']=='FE2']).mean(0)
allrows+=analyze('ANS_1GP6',r2,fe,'Fe')

with open('results/pockets.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['structure','class','blocked_threshold_of26','rank','volume_A3_approx','centroid_dist_to_center_A','PCA_extent_A','n_lining','n_hydrophobic_lining','lining_residues']); w.writerows(allrows)
