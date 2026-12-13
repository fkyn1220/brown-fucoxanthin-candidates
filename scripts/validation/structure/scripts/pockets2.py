import sys, numpy as np, csv
sys.path.insert(0,'scripts')
from structlib import *
from scipy.spatial import cKDTree
from scipy import ndimage

def pocket_probe(atoms, probe, spacing=0.8):
    prot=[a for a in atoms if a['rec']=='ATOM']
    X=np.array([[a['x'],a['y'],a['z']] for a in prot])
    rad=np.array([VDW.get(a['elem'],1.7) for a in prot])
    lo,hi=X.min(0)-6,X.max(0)+6
    axes=[np.arange(lo[i],hi[i],spacing) for i in range(3)]
    shape=tuple(len(a) for a in axes)
    G=np.array(np.meshgrid(*axes,indexing='ij')).reshape(3,-1).T
    tree=cKDTree(X)
    # distance to surface approx: min(dist - rad) via k=8 neighbours
    d,idx=tree.query(G,k=8,workers=-1)
    surf=(d-rad[idx]).min(1)
    free=(surf>probe).reshape(shape)
    lab,n=ndimage.label(free)
    border=set(np.unique(np.concatenate([lab[0].ravel(),lab[-1].ravel(),lab[:,0].ravel(),lab[:,-1].ravel(),lab[:,:,0].ravel(),lab[:,:,-1].ravel()])))
    solvent=np.isin(lab,list(border-{0}))
    pocket_void=free & ~solvent  # accessible to probe but not connected to bulk: enclosed cavity
    # For open pockets: points where small probe fits but large probe centre cannot reach:
    return dict(axes=axes,shape=shape,spacing=spacing,surf=surf.reshape(shape),free=free,lab=lab,solvent=solvent,cavity=pocket_void,lo=lo)

def clusters_from_mask(res, mask, center, atoms, min_pts=20):
    lab,n=ndimage.label(mask)
    out=[]
    for i in range(1,n+1):
        idx=np.argwhere(lab==i)
        if len(idx)<min_pts: continue
        pts=res['lo']+idx*res['spacing']
        cen=pts.mean(0); vol=len(idx)*res['spacing']**3
        X=pts-cen; ev=np.linalg.eigvalsh(X.T@X/len(X))[::-1]
        ext=4*np.sqrt(np.maximum(ev,0))
        lin=lining_residues(atoms,pts[::max(1,len(pts)//800)])
        hydro=sum(1 for _,r in lin if AA3.get(r) in HYDRO)
        # min distance from center to any pocket point
        dmin=np.sqrt(((pts-center)**2).sum(1)).min()
        out.append(dict(vol=vol,centroid=cen,dcen=np.linalg.norm(cen-center),dmin=dmin,ext=ext,
                        lining=lin,hydro=hydro,pts=pts))
    return sorted(out,key=lambda x:-x['vol'])

def analyze(name,atoms,center,label):
    rows=[]
    print(f"\n{name} (center={label})")
    for probe in [1.4,2.5,3.5]:
        res=pocket_probe(atoms,probe)
        cls=clusters_from_mask(res,res['cavity'],center,atoms)
        print(f" probe {probe} A enclosed cavities: {len(cls)}")
        for rank,c in enumerate(cls[:5]):
            print(f"  #{rank} vol={c['vol']:.0f} A3 dminToCenter={c['dmin']:.1f} centroidDist={c['dcen']:.1f} ext~{np.round(c['ext'],1)} lining={len(c['lining'])} hydro={c['hydro']} ({c['hydro']/max(len(c['lining']),1)*100:.0f}%)")
            if c['dmin']<12: print(f"      lining: {[f'{r}{s}' for s,r in c['lining']]}")
            rows.append([name,f'enclosed_probe{probe}',rank,round(c['vol']),round(float(c['dmin']),1),round(float(c['dcen']),1),
                         ';'.join(f'{x:.1f}' for x in c['ext']),len(c['lining']),c['hydro'],
                         ';'.join(f'{r}{s}' for s,r in c['lining'])])
            if probe==2.5 and c['dmin']<6:
                np.save(f"results/pocket_{name}_probe2p5.npy",c['pts'])
    # open-pocket/groove: small-probe free space not reachable by 3.5A probe centre, near center
    res_small=pocket_probe(atoms,1.4); res_big=pocket_probe(atoms,3.5)
    # big-probe solvent region dilated back: groove = free_small & not solvent_big(dilated by ~2A)
    dil=ndimage.binary_dilation(res_big['solvent'],iterations=3)
    groove=res_small['free'] & ~dil
    cls=clusters_from_mask(res_small,groove,center,atoms)
    near=[c for c in cls if c['dmin']<8]
    print(f" groove (1.4 free, 3.5-probe-inaccessible) clusters near center: {len(near)} of {len(cls)}")
    for rank,c in enumerate(near[:5]):
        print(f"  G#{rank} vol={c['vol']:.0f} A3 dmin={c['dmin']:.1f} centroidDist={c['dcen']:.1f} ext~{np.round(c['ext'],1)} lining={len(c['lining'])} hydro={c['hydro']} ({c['hydro']/max(len(c['lining']),1)*100:.0f}%)")
        print(f"      lining: {[f'{r}{s}' for s,r in c['lining']]}")
        rows.append([name,'groove',rank,round(c['vol']),round(float(c['dmin']),1),round(float(c['dcen']),1),
                     ';'.join(f'{x:.1f}' for x in c['ext']),len(c['lining']),c['hydro'],
                     ';'.join(f'{r}{s}' for s,r in c['lining'])])
        if rank==0: np.save(f"results/groove_{name}.npy",c['pts'])
    return rows

if __name__=='__main__':
    allrows=[]
    q1=parse_pdb('structures/AF-D8LE88-F1-model_v6.pdb')
    allrows+=analyze('OG0010211',q1,np.load('results/OG0010211_substrate_site_centroid.npy'),'substrateSite')
    r=parse_pdb('structures/reference/3RP7.pdb',chain='A')
    urc=np.array([[a['x'],a['y'],a['z']] for a in r if a['res']=='URC']).mean(0)
    allrows+=analyze('HpxO_3RP7',r,urc,'uricAcid')
    q2=parse_pdb('structures/AF-D7FSN7-F1-model_v6.pdb')
    allrows+=analyze('OG0012280',q2,np.load('results/OG0012280_Fe_position.npy'),'Fe')
    q2c=[a for a in q2 if a['seq']<=382]
    allrows+=analyze('OG0012280_core382',q2c,np.load('results/OG0012280_Fe_position.npy'),'Fe')
    r2=parse_pdb('structures/reference/1GP6.pdb',chain='A')
    fe=np.array([[a['x'],a['y'],a['z']] for a in r2 if a['res']=='FE2']).mean(0)
    allrows+=analyze('ANS_1GP6',r2,fe,'Fe')
    with open('results/pockets.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['structure','class','rank','volume_A3','dmin_to_center_A','centroid_dist_A','PCA_extent_A','n_lining','n_hydrophobic','lining_residues']); w.writerows(allrows)
