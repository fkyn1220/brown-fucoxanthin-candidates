#!/usr/bin/env python3
"""Step2: hmmscan domain coords for candidates, catalytic motif checks, control N-term."""
import csv, re, subprocess, sys
from pathlib import Path
BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"
OUT=BASE/"ranking"; HMM=BASE/"tools/env-predict/bin/hmmscan"
sys.path.insert(0,str(OUT/"scripts"))
from step1_candidates import nterm_features, seqs  # noqa - reuses loaded seqs (reruns step1 prints)

cand=list(csv.DictReader(open(OUT/"results/candidate_set.csv")))
# concat candidate member seqs (unique)
ids=[]
for r in cand: ids += r['members'].split(';')
ids=sorted(set(ids))
with open(OUT/"seqs/candidate_members.faa",'w') as f:
    for i in ids: f.write(f">{i}\n{seqs[i]}\n")
subprocess.run([str(HMM),"--cut_ga","--domtblout",str(OUT/"results/candidate_hmm.domtbl"),
                "-o",str(OUT/"results/candidate_hmm.out"),
                str(OUT/"results/oxidoreductase7.hmm"),
                str(OUT/"seqs/candidate_members.faa")],check=True)

hits={}
for line in open(OUT/"results/candidate_hmm.domtbl"):
    if line.startswith('#') or not line.strip(): continue
    p=line.split()
    hits.setdefault(p[3],[]).append(dict(fam=p[1].split('.')[0],name=p[0],evalue=float(p[6]),
        score=float(p[7]),hmm_from=int(p[15]),hmm_to=int(p[16]),hmm_len=int(p[2]),
        ali_from=int(p[17]),ali_to=int(p[18])))

MOTIFS={
 'PF00067':[('heme_Cys_FxxGxxxCxG',r'F..G...C.G'),('K_helix_ExxR',r'E..R'),('PERF',r'P..F')],
 'PF04116':[('His_box1_HxxxxH',r'H....H'),('His_box2_HxxxxH',r'H....H')],
 'PF00355':[('Rieske_CxH..CxxH',r'C.H.{10,20}C..H')],
 'PF03171':[('2OG_HxD/E..H',r'H.[DE].{20,60}H'),('2OG_RxS',r'R.S')],
 'PF00743':[('FMO_GxGxxG',r'G.G..G'),('FMO_FxGxxxHxxxY',r'F.G...H...Y')],
 'PF01494':[('FAD_GxGxxG',r'G.G..G')],
}
rows=[]
for r in cand:
    members=r['members'].split(';')
    brown=[m for m in members if not m.startswith(('Hydrurus','Phaeodactylum','Thalassiosira','Fistulifera','Skeletonema','Pseudo','Isochrysis','Prymnesium','Pelagomonas','Microchloropsis','Nannochloropsis'))]
    fam_hits={}
    for m in brown:
        for h in hits.get(m,[]):
            fam_hits.setdefault(h['fam'],[]).append((m,h))
    desc=[]
    for fam,hs in sorted(fam_hits.items()):
        cov=[(h['hmm_to']-h['hmm_from']+1)/h['hmm_len'] for _,h in hs]
        desc.append(f"{fam}:n={len(hs)},hmmcov_med={sorted(cov)[len(cov)//2]:.2f},ali={min(h['ali_from'] for _,h in hs)}-{max(h['ali_to'] for _,h in hs)}")
    # motifs in brown members (fraction containing)
    motif_desc=[]
    for fam in fam_hits:
        for name,pat in MOTIFS.get(fam,[]):
            frac=sum(1 for m in brown if re.search(pat,seqs[m]))/len(brown)
            motif_desc.append(f"{name}:{frac:.2f}")
    rows.append(dict(orthogroup=r['orthogroup'],domain_hits='; '.join(desc),motifs='; '.join(motif_desc)))
with open(OUT/"results/domain_motifs.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys()));w.writeheader();w.writerows(rows)
for r in rows:
    if r['domain_hits']: print(r['orthogroup'],r['domain_hits'],'|',r['motifs'])

# positive controls N-term
def read_faa(p):
    d={};n=None
    for line in open(p):
        line=line.strip()
        if line.startswith('>'): n=line[1:].split()[0]; d[n]=[]
        elif n: d[n].append(line)
    return {k:''.join(v) for k,v in d.items()}
controls={}
zf=read_faa(Path.home()/"workspace/carotenoid-fucoxanthin-census/phase2_sequence/inputs/ZEP_family_input.faa")
vf=read_faa(Path.home()/"workspace/carotenoid-fucoxanthin-census/phase2_sequence/inputs/VDE_family_input.faa")
xf=read_faa(BASE/"xact_screen/locus_proteins.faa")
controls['ZEP2_Ectocarpus']=zf.get('Ectocarpus_siliculosus__FN649746.1_965185','')
controls['VDL1_Ectocarpus']=vf.get('Ectocarpus_siliculosus__FN649734.1_2584656','')
controls['VDE_Ectocarpus']=vf.get('Ectocarpus_siliculosus__FN649750.1_1078387','')
for k,v in xf.items():
    if k.startswith('L003_'): controls['XACT_Ectocarpus']=v
with open(OUT/"results/control_nterm.csv",'w',newline='') as f:
    w=csv.writer(f); w.writerow(['control','len','sp_kd','sp_start','tp_st_frac','tp_pos_frac','tp_arom','nterm60'])
    for k,v in controls.items():
        if not v: continue
        ft=nterm_features(v)
        w.writerow([k,len(v),ft['sp_kd'],ft['sp_start'],ft['tp_st_frac'],ft['tp_pos_frac'],ft['tp_arom'],ft['nterm60']])
        print('CONTROL',k,len(v),ft)
