#!/usr/bin/env python3
"""Step1: define candidate set, extract sequences, Ectocarpus annotation, N-term features."""
import csv, json, re
from pathlib import Path
from collections import Counter

BASE = Path.home()/"workspace/carotenoid-brown-fucoxanthin"
OG = BASE/"orthogroups"; OUT = BASE/"ranking"
BROWN = ["Ectocarpus_siliculosus","Ectocarpus_sp","Saccharina_japonica","Saccharina_sculpera","Sargassum_hemiphyllum","Undaria_pinnatifida"]
SPECIES = BROWN+["Hydrurus_foetidus","Phaeodactylum_tricornutum","Thalassiosira_pseudonana","Fistulifera_solaris","Skeletonema_marinoi","Pseudo-nitzschia_pungens","Isochrysis_galbana","Prymnesium_parvum","Pelagomonas_calceolata","Microchloropsis_gaditana","Nannochloropsis_oceanica"]

def load(p):
    with open(p) as f: return list(csv.DictReader(f))
strict=load(OG/"results/candidates_strict.csv"); relaxed=load(OG/"results/candidates_relaxed.csv")
par=load(OG/"results/paralog_track_domain_ogs.csv")
absv={r['orthogroup']:r for r in load(OG/"results/absence_verification.csv")}
profiles={r['orthogroup']:r for r in load(OG/"results/orthogroup_profiles.csv")}

# sequences
seqs={}
name=None
for line in open(OG/"results/all_proteins.faa"):
    line=line.strip()
    if line.startswith('>'): name=line[1:].split()[0]; seqs[name]=[]
    else: seqs[name].append(line)
seqs={k:''.join(v) for k,v in seqs.items()}

# Ectocarpus annotation mapping
ecto_ann={}
for r in csv.DictReader(open(OG/"input/Ectocarpus_siliculosus_mapping.tsv"),delimiter='\t'):
    ecto_ann[r['new_id']]=r['original_header']

# candidate definition
cand={}  # og -> set of tracks
def add(og,track): cand.setdefault(og,set()).add(track)
for r in strict:
    if r['brown_oxidoreductase_fams']: add(r['orthogroup'],'strict_domain')
for r in relaxed:
    if r['brown_oxidoreductase_fams']: add(r['orthogroup'],'relaxed_domain')
for r in strict:
    if r['hydrurus']=='1' and absv[r['orthogroup']]['n_neg_species_bits80']=='0':
        add(r['orthogroup'],'hyd_clean')
# paralog promising: mechanistically plausible families not/rarely in strict set
# PF04116 (nonheme diiron, BCH/ZEP-like), PF00355 Rieske, PF03171 2OG; brown>=5
# include all such paralog OGs (15) for family-tree context; flag distribution
for r in par:
    fams=r['brown_oxidoreductase_fams']
    if any(x in fams for x in ['PF04116','PF00355','PF03171']):
        add(r['orthogroup'],'paralog_family')

KD={'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
def nterm_features(seq):
    """Transparent bipartite-targeting heuristic (NOT TargetP/SignalP).
    SP: max mean KD over 12-aa window within first 35 aa, and window position.
    TP-like: after putative SP end, Ser/Thr fraction + positive charge in next 40 aa,
    aromatic (F/Y/W) near cleavage site."""
    n=seq[:90]
    best=(-9,0)
    for i in range(0,max(1,min(35,len(n)-11))):
        w=n[i:i+12]; m=sum(KD.get(a,0) for a in w)/len(w)
        if m>best[0]: best=(m,i)
    sp_score,sp_start=best; sp_end=sp_start+12
    tp=n[sp_end:sp_end+40]
    st=sum(tp.count(a) for a in 'ST')/max(1,len(tp))
    pos=sum(tp.count(a) for a in 'KR')/max(1,len(tp))
    arom=any(a in 'FYW' for a in n[sp_end:sp_end+6])
    return dict(sp_kd=round(sp_score,2),sp_start=sp_start+1,sp_end=sp_end,
                tp_st_frac=round(st,3),tp_pos_frac=round(pos,3),tp_arom=bool(arom),
                nterm60=seq[:60])

rows=[]
for og,tracks in sorted(cand.items()):
    r=profiles[og]; members=r['members'].split(';')
    brown_mem=[m for m in members if m.rsplit('__',1)[0] in BROWN]
    lens=[len(seqs[m]) for m in members]
    brown_lens=[len(seqs[m]) for m in brown_mem]
    # representative: longest brown member
    rep=max(brown_mem,key=lambda m:len(seqs[m]))
    # N-term: score each brown member with len>=80% of max brown len (avoid fragments), take median-ish best
    elig=[m for m in brown_mem if len(seqs[m])>=0.8*max(brown_lens)]
    feats=[nterm_features(seqs[m]) for m in elig]
    feats_sorted=sorted(feats,key=lambda f:f['sp_kd'])
    med=feats_sorted[len(feats_sorted)//2]
    ecto=[ecto_ann[m] for m in members if m in ecto_ann]
    a=absv.get(og,{})
    rows.append(dict(orthogroup=og,tracks=';'.join(sorted(tracks)),
        n_brown=r['n_brown'],n_Aonly=r['n_Aonly'],n_outside=r['n_outside'],hydrurus=r['hydrurus'],
        n_proteins=r['n_proteins'],max_len=r['max_len'],median_len=r['median_len'],
        brown_len_min=min(brown_lens),brown_len_max=max(brown_lens),
        fams=r['oxidoreductase_fams'],brown_fams=r['brown_oxidoreductase_fams'],
        absence_bits80=a.get('n_neg_species_bits80',''),absence_max_bits=a.get('max_bits_neg',''),
        rep=rep,rep_len=len(seqs[rep]),
        sp_kd_med=med['sp_kd'],tp_st_med=med['tp_st_frac'],tp_pos_med=med['tp_pos_frac'],
        tp_arom_frac=round(sum(f['tp_arom'] for f in feats)/len(feats),2),
        n_elig=len(elig),ecto_annotation=' | '.join(ecto),
        counts=';'.join(f"{s}:{r['cnt_'+s]}" for s in SPECIES),
        members=r['members']))
    with open(OUT/"seqs"/f"{og}.faa",'w') as f:
        for m in members:
            f.write(f">{m}\n{seqs[m]}\n")

with open(OUT/"results/candidate_set.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print('candidates',len(rows),Counter(t for r in rows for t in r['tracks'].split(';')))
for r in rows:
    if 'domain' in r['tracks'] or 'paralog' in r['tracks']:
        print(r['orthogroup'],r['tracks'],r['brown_fams'],'brown',r['n_brown'],'A',r['n_Aonly'],'out',r['n_outside'],
              'len',r['brown_len_min'],'-',r['brown_len_max'],'SPkd',r['sp_kd_med'],'TPst',r['tp_st_med'],'arom',r['tp_arom_frac'],
              'abs80',r['absence_bits80'],r['ecto_annotation'][:90])
