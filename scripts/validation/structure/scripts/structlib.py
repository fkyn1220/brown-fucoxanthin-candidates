import numpy as np, itertools, re
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M'}
VDW={'C':1.70,'N':1.55,'O':1.52,'S':1.80,'P':1.80,'FE':1.55,'MN':1.55}
def parse_pdb(path, chain=None):
    atoms=[]  # dict
    for line in open(path):
        if line.startswith(('ATOM  ','HETATM')):
            ch=line[21]
            if chain and ch!=chain: continue
            try:
                atoms.append(dict(rec=line[:6].strip(),name=line[12:16].strip(),res=line[17:20].strip(),
                    chain=ch,seq=int(line[22:26]),x=float(line[30:38]),y=float(line[38:46]),z=float(line[46:54]),
                    b=float(line[60:66]) if line[60:66].strip() else 0.0,
                    elem=(line[76:78].strip() or line[12:16].strip()[0]).upper()))
            except ValueError: pass
    return atoms
def ca(atoms):
    d={}
    for a in atoms:
        if a['rec']=='ATOM' and a['name']=='CA': d[a['seq']]=(AA3.get(a['res'],'X'),np.array([a['x'],a['y'],a['z']]),a['b'])
    return d
def seq_of(atoms):
    d=ca(atoms); ks=sorted(d); return ks,''.join(d[k][0] for k in ks)
def kabsch(P,Q):
    Pc,Qc=P.mean(0),Q.mean(0); H=(P-Pc).T@(Q-Qc)
    U,S,Vt=np.linalg.svd(H); d=np.sign(np.linalg.det(Vt.T@U.T))
    R=Vt.T@np.diag([1,1,d])@U.T
    return R,Qc-R@Pc
def apply(X,R,t): return (R@X.T).T+t
def rmsd(P,Q): return float(np.sqrt(((P-Q)**2).sum(1).mean()))
def tm_score(d,L):
    d0=max(0.5,1.24*(L-15)**(1/3)-1.8) if L>21 else 0.5
    return float((1/(1+(d/d0)**2)).sum()/L),d0
# Needleman-Wunsch global alignment (simple scoring)
def nw(s,t,match=2,mism=-1,gap=-3):
    n,m=len(s),len(t)
    F=np.zeros((n+1,m+1),dtype=int); F[:,0]=gap*np.arange(n+1); F[0,:]=gap*np.arange(m+1)
    for i in range(1,n+1):
        si=s[i-1]
        for j in range(1,m+1):
            F[i,j]=max(F[i-1,j-1]+(match if si==t[j-1] else mism),F[i-1,j]+gap,F[i,j-1]+gap)
    i,j=n,m; pairs=[]
    while i>0 and j>0:
        if F[i,j]==F[i-1,j-1]+(match if s[i-1]==t[j-1] else mism): pairs.append((i-1,j-1));i-=1;j-=1
        elif F[i,j]==F[i-1,j]+gap: i-=1
        else: j-=1
    return pairs[::-1]
def superpose(atoms_q, atoms_r, iters=8, cutoff=4.0):
    """sequence-alignment seed + iterative C-alpha refinement. Returns dict."""
    kq,sq=seq_of(atoms_q); kr,sr=seq_of(atoms_r)
    cq,cr=ca(atoms_q),ca(atoms_r)
    pairs=nw(sq,sr)
    P=np.array([cq[kq[i]][1] for i,j in pairs]); Q=np.array([cr[kr[j]][1] for i,j in pairs])
    keep=np.ones(len(pairs),bool)
    for it in range(iters):
        R,t=kabsch(P[keep],Q[keep])
        d=np.sqrt(((apply(P,R,t)-Q)**2).sum(1))
        new=d<cutoff
        if new.sum()<20: break
        if (new==keep).all(): keep=new; break
        keep=new
    R,t=kabsch(P[keep],Q[keep]); d=np.sqrt(((apply(P,R,t)-Q)**2).sum(1))
    ident=sum(1 for (i,j),k in zip(pairs,keep) if k and sq[i]==sr[j])
    tm,_=tm_score(d[keep],min(len(sq),len(sr)))
    return dict(R=R,t=t,pairs=pairs,keep=keep,d=d,kq=kq,kr=kr,sq=sq,sr=sr,
                n_aligned=int(keep.sum()),rmsd_core=rmsd(apply(P[keep],R,t),Q[keep]),
                identity_core=ident/max(keep.sum(),1),tm_approx=tm)
def pocket_grid(atoms, spacing=1.0, probe_offset=0.9, blocked_min=10, center=None, radius=None):
    """Void points: farther than vdw+probe_offset from all heavy atoms, and
    buried by ray casting (14 dirs, hit within 14 A). Returns points, blocked counts."""
    prot=[a for a in atoms if a['rec']=='ATOM']
    X=np.array([[a['x'],a['y'],a['z']] for a in prot])
    rad=np.array([VDW.get(a['elem'],1.7) for a in prot])
    lo,hi=X.min(0)-2,X.max(0)+2
    if center is not None:
        lo=np.maximum(lo,center-radius); hi=np.minimum(hi,center+radius)
    axes=[np.arange(lo[i],hi[i]+spacing,spacing) for i in range(3)]
    G=np.array(np.meshgrid(*axes,indexing='ij')).reshape(3,-1).T
    from scipy.spatial import cKDTree
    tree=cKDTree(X)
    dist,idx=tree.query(G,k=1,workers=-1)
    void=dist>rad[idx]+probe_offset
    G=G[void]
    if len(G)==0: return G,np.array([])
    dirs=[]
    for v in itertools.product([-1,0,1],repeat=3):
        if v==(0,0,0): continue
        v=np.array(v,float); dirs.append(v/np.linalg.norm(v))
    dirs=np.array(dirs)  # 26
    blocked=np.zeros(len(G),int)
    # sample along rays
    steps=np.arange(2.0,14.1,2.0)
    for dvec in dirs:
        hit=np.zeros(len(G),bool)
        for s in steps:
            dd,_=tree.query(G+dvec*s,k=1,workers=-1)
            hit|=dd<1.9
        blocked+=hit
    return G,blocked
def cluster_points(G, spacing=1.0):
    from scipy.spatial import cKDTree
    if len(G)==0: return []
    tree=cKDTree(G); pairs=tree.query_pairs(spacing*1.75)
    parent=list(range(len(G)))
    def find(a):
        while parent[a]!=a: parent[a]=parent[parent[a]];a=parent[a]
        return a
    for a,b in pairs:
        ra,rb=find(a),find(b)
        if ra!=rb: parent[ra]=rb
    groups={}
    for i in range(len(G)): groups.setdefault(find(i),[]).append(i)
    return sorted(groups.values(),key=len,reverse=True)
def lining_residues(atoms, pts, cutoff=4.5):
    from scipy.spatial import cKDTree
    prot=[a for a in atoms if a['rec']=='ATOM']
    X=np.array([[a['x'],a['y'],a['z']] for a in prot])
    tree=cKDTree(X); idxs=tree.query_ball_point(pts,r=cutoff)
    res={}
    for lst in idxs:
        for i in lst: res[(prot[i]['seq'],prot[i]['res'])]=True
    return sorted(res)
HYDRO=set('AILMFVWY')
