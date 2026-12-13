import sys, numpy as np, csv
sys.path.insert(0,'scripts')
from structlib import *
from scipy.spatial import cKDTree
from scipy import ndimage

def surf_grid(atoms, center, half=30, spacing=1.0):
    prot=[a for a in atoms if a['rec']=='ATOM']
    X=np.array([[a['x'],a['y'],a['z']] for a in prot])
    rad=np.array([VDW.get(a['elem'],1.7) for a in prot])
    lo=center-half; hi=center+half
    axes=[np.arange(lo[i],hi[i],spacing) for i in range(3)]
    shape=tuple(len(a) for a in axes)
    G=np.array(np.meshgrid(*axes,indexing='ij')).reshape(3,-1).T
    tree=cKDTree(X)
    d,idx=tree.query(G,k=6,workers=-1)
    surf=(d-rad[idx]).min(1).reshape(shape)
    return dict(lo=lo,spacing=spacing,surf=surf,shape=shape)

def solvent_mask(free):
    lab,n=ndimage.label(free)
    border=set(np.unique(np.concatenate([lab[0].ravel(),lab[-1].ravel(),lab[:,0].ravel(),lab[:,-1].ravel(),lab[:,:,0].ravel(),lab[:,:,-1].ravel()])))
    return np.isin(lab,list(border-{0}))

def clusters(res,mask,center,atoms,min_pts=15):
    lab,n=ndimage.label(mask); out=[]
    objs=ndimage.find_objects(lab)
    for i,sl in enumerate(objs,1):
        idx=np.argwhere(lab[sl]==i)+np.array([s.start for s in sl])
        if len(idx)<min_pts: continue
        pts=res['lo']+idx*res['spacing']; cen=pts.mean(0)
        vol=len(idx)*res['spacing']**3
        X=pts-cen; ev=np.linalg.eigvalsh(X.T@X/len(X))[::-1]
        ext=4*np.sqrt(np.maximum(ev,0))
        dmin=np.sqrt(((pts-center)**2).sum(1)).min()
        lin=lining_residues(atoms,pts[::max(1,len(pts)//600)]) if dmin<15 else []
        hydro=sum(1 for _,r in lin if AA3.get(r) in HYDRO)
        out.append(dict(vol=vol,dcen=float(np.linalg.norm(cen-center)),dmin=float(dmin),ext=ext,lining=lin,hydro=hydro,pts=pts))
    return sorted(out,key=lambda x:-x['vol'])

def analyze(name,atoms,center,label):
    print(f"\n{name} center={label}",flush=True)
    res=surf_grid(atoms,center); rows=[]
    frees={}
    for probe in [1.4,2.5,3.5]:
        free=res['surf']>probe; frees[probe]=free
        cavity=free & ~solvent_mask(free)
        cls=clusters(res,cavity,center,atoms)
        print(f" probe{probe} enclosed cavities {len(cls)}",flush=True)
        for rank,c in enumerate(cls[:5]):
            print(f"  #{rank} vol={c['vol']:.0f} dmin={c['dmin']:.1f} cenDist={c['dcen']:.1f} ext~{np.round(c['ext'],1)} lining={len(c['lining'])} hydro={c['hydro']}")
            if c['dmin']<12: print(f"      {[f'{r}{s}' for s,r in c['lining']]}")
            rows.append([name,f'enclosed_probe{probe}',rank,round(c['vol']),round(c['dmin'],1),round(c['dcen'],1),
                         ';'.join(f'{x:.1f}' for x in c['ext']),len(c['lining']),c['hydro'],';'.join(f'{r}{s}' for s,r in c['lining'])])
            if probe==2.5 and c['dmin']<6: np.save(f"results/pocket_{name}_probe2p5.npy",c['pts'])
    dil=ndimage.binary_dilation(solvent_mask(frees[3.5]),iterations=2)
    groove=frees[1.4] & ~dil
    cls=[c for c in clusters(res,groove,center,atoms) if c['dmin']<8]
    print(f" groove clusters near center {len(cls)}",flush=True)
    for rank,c in enumerate(cls[:5]):
        print(f"  G#{rank} vol={c['vol']:.0f} dmin={c['dmin']:.1f} cenDist={c['dcen']:.1f} ext~{np.round(c['ext'],1)} lining={len(c['lining'])} hydro={c['hydro']} ({c['hydro']/max(len(c['lining']),1)*100:.0f}%)")
        print(f"      {[f'{r}{s}' for s,r in c['lining']]}")
        rows.append([name,'groove',rank,round(c['vol']),round(c['dmin'],1),round(c['dcen'],1),
                     ';'.join(f'{x:.1f}' for x in c['ext']),len(c['lining']),c['hydro'],';'.join(f'{r}{s}' for s,r in c['lining'])])
        if rank==0: np.save(f"results/groove_{name}.npy",c['pts'])
    return rows

if __name__=='__main__':
    import sys as s
    which=s.argv[1] if len(s.argv)>1 else 'all'
    allrows=[]
    if which in ('all','1'):
        q1=parse_pdb('structures/AF-D8LE88-F1-model_v6.pdb')
        allrows+=analyze('OG0010211',q1,np.load('results/OG0010211_substrate_site_centroid.npy'),'substrateSite')
        r=parse_pdb('structures/reference/3RP7.pdb',chain='A')
        urc=np.array([[a['x'],a['y'],a['z']] for a in r if a['res']=='URC']).mean(0)
        allrows+=analyze('HpxO_3RP7',r,urc,'uricAcid')
    if which in ('all','2'):
        q2=parse_pdb('structures/AF-D7FSN7-F1-model_v6.pdb')
        allrows+=analyze('OG0012280',q2,np.load('results/OG0012280_Fe_position.npy'),'Fe')
        q2c=[a for a in q2 if a['seq']<=382]
        allrows+=analyze('OG0012280_core382',q2c,np.load('results/OG0012280_Fe_position.npy'),'Fe')
        r2=parse_pdb('structures/reference/1GP6.pdb',chain='A')
        fe=np.array([[a['x'],a['y'],a['z']] for a in r2 if a['res']=='FE2']).mean(0)
        allrows+=analyze('ANS_1GP6',r2,fe,'Fe')
    fn=f'results/pockets_{which}.csv'
    with open(fn,'w',newline='') as f:
        w=csv.writer(f); w.writerow(['structure','class','rank','volume_A3','dmin_to_center_A','centroid_dist_A','PCA_extent_A','n_lining','n_hydrophobic','lining_residues']); w.writerows(allrows)
    print('wrote',fn)
