import sys, json, numpy as np
sys.path.insert(0,'scripts')
from structlib import *
from scipy.spatial import cKDTree

def foldseek_hit(og, prefix):
    d=json.load(open(f'results/foldseek/{og}.json'))
    for h in d['results'][0]['alignments'][0]:
        if h['target'].lower().startswith(prefix.lower()): return h
    return None

def pairs_from_hit(h):
    # qStartPos/dbStartPos are 1-based starts of alignment in respective sequences
    qi,di=h['qStartPos'],h['dbStartPos']; pairs=[]
    for qc,dc in zip(h['qAln'],h['dbAln']):
        if qc!='-' and dc!='-': pairs.append((qi,di))
        if qc!='-': qi+=1
        if dc!='-': di+=1
    return pairs

def refine(q_atoms, r_atoms, pairs, cutoff=4.0, iters=10):
    cq,cr=ca(q_atoms),ca(r_atoms)
    pairs=[p for p in pairs if p[0] in cq and p[1] in cr]
    P=np.array([cq[p[0]][1] for p in pairs]); Q=np.array([cr[p[1]][1] for p in pairs])
    keep=np.ones(len(pairs),bool)
    for _ in range(iters):
        R,t=kabsch(P[keep],Q[keep])
        d=np.sqrt(((apply(P,R,t)-Q)**2).sum(1))
        new=d<cutoff
        if new.sum()<25 or (new==keep).all(): break
        keep=new
    R,t=kabsch(P[keep],Q[keep]); d=np.sqrt(((apply(P,R,t)-Q)**2).sum(1))
    # transform query -> reference frame; inverse for ligand transfer ref->query
    Rinv=R.T; tinv=-R.T@t
    tm,_=tm_score(d[keep],len(cq))
    return dict(R=R,t=t,Rinv=Rinv,tinv=tinv,pairs=pairs,keep=keep,d=d,
                n_core=int(keep.sum()),rmsd=rmsd(apply(P[keep],R,t),Q[keep]),tm=tm)

def ligand_report(q_atoms, r_atoms, s, resnames):
    prot=[a for a in q_atoms if a['rec']=='ATOM']
    X=np.array([[a['x'],a['y'],a['z']] for a in prot]); tree=cKDTree(X)
    out={}
    for rn in resnames:
        lig=[a for a in r_atoms if a['rec']=='HETATM' and a['res']==rn]
        if not lig: continue
        # group by chain+seq
        groups={}
        for a in lig: groups.setdefault((a['chain'],a['seq']),[]).append(a)
        for g,la in groups.items():
            L=np.array([[a['x'],a['y'],a['z']] for a in la])
            Lq=apply(L,s['Rinv'],s['tinv'])  # into query frame
            dist,idx=tree.query(Lq)
            near={}
            for dd,ii,a in zip(dist,idx,la):
                key=(prot[ii]['seq'],prot[ii]['res'])
                if key not in near or dd<near[key][0]: near[key]=(float(dd),a['name'])
            out[f"{rn}{g}"]=dict(n_atoms=len(la),clash_lt2=int((dist<2.0).sum()),
                clash_lt2p5=int((dist<2.5).sum()),min_dist=float(dist.min()),
                median_nearest=float(np.median(dist)),
                nearest_residues=sorted([(k[0],k[1],round(v[0],2),v[1]) for k,v in near.items() if v[0]<4.5]),
                centroid_query=Lq.mean(0), coords_query=Lq, names=[a['name'] for a in la])
    return out

if __name__=='__main__':
    jobs=[
      ('OG0010211','structures/AF-D8LE88-F1-model_v6.pdb','3rp7','structures/reference/3RP7.pdb','A',['FAD','URC']),
      ('OG0010211','structures/AF-D8LE88-F1-model_v6.pdb','2y6q','structures/reference/2Y6Q.pdb','D',['FAD','I7T']),
      ('OG0010211','structures/AF-D8LE88-F1-model_v6.pdb','4j36',None,'A',['FAD','1HR']),  # KMO not necessarily foldseek hit; skip if absent
      ('OG0012280','structures/AF-D7FSN7-F1-model_v6.pdb','5c3p','structures/reference/5C3P.pdb','B',['NI','AKG']),
      ('OG0012280','structures/AF-D7FSN7-F1-model_v6.pdb','6xjj','structures/reference/6XJJ.pdb','A',['FE']),
      ('OG0012280','structures/AF-D7FSN7-F1-model_v6.pdb','1gp6','structures/reference/1GP6.pdb','A',['FE2','SIN','DH2','QUE']),
    ]
    for og,qp,prefix,rp,chain,ligs in jobs:
        h=foldseek_hit(og,prefix)
        print(f"\n=== {og} vs {prefix} chain{chain} ===")
        if h is None: print(" no foldseek hit"); continue
        print(f" hit: {h['target'][:110]} eval={h['eval']} seqId={h['seqId']} alnLen={h['alnLength']} q{h['qStartPos']}-{h['qEndPos']}/{h['qLen']} db{h['dbStartPos']}-{h['dbEndPos']}/{h['dbLen']}")
        if rp is None: continue
        q=parse_pdb(qp); r=parse_pdb(rp,chain=chain)
        # reference seq numbering may offset vs foldseek dbSeq: check by comparing sequences
        kr,sr=seq_of(r)
        print(f" ref PDB chain residues {kr[0]}-{kr[-1]} n={len(kr)}; foldseek tSeq len={len(h['tSeq'])}")
        # map db position (1-based in tSeq) to PDB seq number via exact substring search of tSeq in sr or vice versa
        pairs=pairs_from_hit(h)
        # try offsets -5..5 choose max identity
        cq=ca(q); best=None
        for off in range(-30,41):
            pp=[(a,b+off) for a,b in pairs]
            cr=ca(r); ident=sum(1 for a,b in pp if b in cr and cq[a][0]==cr[b][0]); tot=sum(1 for a,b in pp if b in cr)
            if best is None or ident>best[0]: best=(ident,tot,off)
        print(f" numbering offset best {best}")
        off=best[2]; pairs=[(a,b+off) for a,b in pairs]
        s=refine(q,r,pairs)
        print(f" superposition core {s['n_core']} Ca RMSD {s['rmsd']:.2f} A TM~{s['tm']:.2f} (query-length norm)")
        core_pairs=[p for p,k in zip(s['pairs'],s['keep']) if k]
        print(f" core query span {min(p[0] for p in core_pairs)}-{max(p[0] for p in core_pairs)}, ref span {min(p[1] for p in core_pairs)}-{max(p[1] for p in core_pairs)}")
        lr=ligand_report(q,r,s,ligs)
        for name,v in lr.items():
            print(f" ligand {name}: atoms={v['n_atoms']} clash<2A={v['clash_lt2']} <2.5A={v['clash_lt2p5']} min={v['min_dist']:.2f} medianNearest={v['median_nearest']:.2f}")
            print(f"   nearest query residues (<4.5A): {v['nearest_residues']}")
        np.savez(f"results/superpose_{og}_{prefix}.npz",R=s['R'],t=s['t'],pairs=np.array(s['pairs']),keep=s['keep'],d=s['d'])
