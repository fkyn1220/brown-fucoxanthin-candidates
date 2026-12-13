#!/usr/bin/env python3
"""Stage7 localization: TargetP/SignalP/DeepLoc are DTU-license distributed and not
installable in this environment (checked 2026-12-12: no binaries, not on PyPI);
updated transparent heuristic v2 = stage4 (ranking) metrics + cleavage/F+1/TM features.
NOT a TargetP/SignalP/DeepLoc prediction. Brown-algal (secondary plastid) targeting
is bipartite SP+TP; models trained on primary plastids are unvalidated here."""
import csv
from pathlib import Path
BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"
OUT=BASE/"audit_response/stage7_localization"
KD={'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,
    'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}

def read_faa(p):
    d={};n=None
    for line in open(p):
        line=line.strip()
        if line.startswith('>'): n=line[1:].split()[0]; d[n]=''
        elif n: d[n]+=line
    return d

def features(seq):
    # stage4-identical core
    n=seq[:90]; best=(-9,0)
    for i in range(0,max(1,min(35,len(n)-11))):
        w=n[i:i+12]; m=sum(KD.get(a,0) for a in w)/len(w)
        if m>best[0]: best=(m,i)
    sp_kd,sp_i=best; sp_end=sp_i+12
    tp=n[sp_end:sp_end+40]
    # v2 additions
    tm_best=max((sum(KD.get(a,0) for a in seq[i:i+19])/19,i) for i in range(0,max(1,min(60,len(seq)-18))))
    # cleavage scan: -3/-1 small (A/G/S/C), +1 aromatic F/Y/W (heterokont plastid hallmark),
    # search cleavage after residue 12..45 (1-based cleavage position = last SP residue)
    cleav=[]
    for c in range(12,min(46,len(seq)-1)):
        if seq[c-3] in 'AGSC' and seq[c-1] in 'AGSC' and seq[c] in 'FYW':
            cleav.append(c)
    return dict(len=len(seq),starts_M=seq.startswith('M'),
        sp_kd12=round(sp_kd,2),sp_window=f"{sp_i+1}-{sp_end}",
        tp_st_frac=round(sum(tp.count(a) for a in 'ST')/max(1,len(tp)),3),
        tp_pos_frac=round(sum(tp.count(a) for a in 'KR')/max(1,len(tp)),3),
        tp_arom_6aa=any(a in 'FYW' for a in n[sp_end:sp_end+6]),
        tm_kd19_max_first60=round(tm_best[0],2),tm_window=f"{tm_best[1]+1}-{tm_best[1]+19}",
        charge_first10=sum(seq[:10].count(a) for a in 'KR')-sum(seq[:10].count(a) for a in 'DE'),
        st_frac_first60=round(sum(seq[:60].count(a) for a in 'ST')/min(60,len(seq)),3),
        arg_first60=seq[:60].count('R'),
        cleavage_Fplus1_candidates=';'.join(map(str,cleav)) or 'none',
        nterm60=seq[:60])

seqs={}
ext=read_faa(BASE/"audit_response/stage1_schizocladia/seqs/brown_extended.faa")
for k,v in ext.items():
    sp=k.split('|')[1]
    seqs[f"OG0010211ext_{sp}"]=('candidate_main_extended',v)
sch=read_faa(BASE/"audit_response/stage1_schizocladia/seqs/schizocladia_CAN0418357.1.faa")
for k,v in sch.items(): seqs['OG0010211_Schizocladia_CAN0418357.1']=('candidate_main_sister',v)
rec=read_faa(BASE/"locus_reprediction/seqs/reconstructed.faa")
for k,v in rec.items():
    if k.startswith('OG0012280|'):
        seqs['OG0012280_'+k.split('|')[1].split('__')[0]]=('candidate_second_recon',v)
zf=read_faa(Path.home()/"workspace/carotenoid-fucoxanthin-census/phase2_sequence/inputs/ZEP_family_input.faa")
vf=read_faa(Path.home()/"workspace/carotenoid-fucoxanthin-census/phase2_sequence/inputs/VDE_family_input.faa")
xf=read_faa(BASE/"xact_screen/locus_proteins.faa")
seqs['ZEP2_Ectocarpus_CB J27312.1'.replace(' ','')]=('pathway_control',zf['Ectocarpus_siliculosus__FN649746.1_965185'])
seqs['VDL1_Ectocarpus_CBJ31191.1']=('pathway_control',vf['Ectocarpus_siliculosus__FN649734.1_2584656'])
seqs['VDE_Ectocarpus_CBJ26509.1']=('pathway_control',vf['Ectocarpus_siliculosus__FN649750.1_1078387'])
for k,v in xf.items():
    if k.startswith('L003_'): seqs['XACT_Ectocarpus_CBJ25755.1']=('pathway_control',v)

rows=[]
with open(OUT/"seqs/localization_input.faa",'w') as f:
    for name,(role,s) in seqs.items():
        f.write(f">{name} role={role}\n{s}\n")
        r=dict(name=name,role=role); r.update(features(s)); rows.append(r)
        print(name,role,r['len'],'M' if r['starts_M'] else 'noM','spKD',r['sp_kd12'],r['sp_window'],
              'tpST',r['tp_st_frac'],'tpPos',r['tp_pos_frac'],'arom',r['tp_arom_6aa'],
              'tm19',r['tm_kd19_max_first60'],'cleavF+1',r['cleavage_Fplus1_candidates'])
with open(OUT/"results/localization_heuristic_v2.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print('n=',len(rows))
