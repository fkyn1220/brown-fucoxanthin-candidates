#!/usr/bin/env python3
"""Step6: transparent scoring, ranking table, figures."""
import csv, re
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"; OUT=BASE/"ranking"
cand={r['orthogroup']:r for r in csv.DictReader(open(OUT/"results/candidate_set.csv"))}
dom={r['orthogroup']:r for r in csv.DictReader(open(OUT/"results/domain_motifs.csv"))}
# add OG0007351 discovered in family tree
cand['OG0007351']=dict(orthogroup='OG0007351',tracks='family_tree_discovery',n_brown='6',n_Aonly='1',
    n_outside='0',hydrurus='1',n_proteins='8',max_len='338',median_len='204',brown_len_min='126',
    brown_len_max='204',fams='PF04116',brown_fams='',absence_bits80='',absence_max_bits='',
    rep='Hydrurus_foetidus__1984',rep_len='265',sp_kd_med='',tp_st_med='',tp_pos_med='',tp_arom_frac='',
    n_elig='',ecto_annotation='Ectocarpus|CBJ33839.1 conserved unknown protein [Ectocarpus siliculosus]',
    counts='Ectocarpus_siliculosus:1;Ectocarpus_sp:1;Saccharina_japonica:1;Saccharina_sculpera:1;Sargassum_hemiphyllum:1;Undaria_pinnatifida:1;Hydrurus_foetidus:1;Phaeodactylum_tricornutum:1;Thalassiosira_pseudonana:0;Fistulifera_solaris:0;Skeletonema_marinoi:0;Pseudo-nitzschia_pungens:0;Isochrysis_galbana:0;Prymnesium_parvum:0;Pelagomonas_calceolata:0;Microchloropsis_gaditana:0;Nannochloropsis_oceanica:0',
    members='')
dom['OG0007351']=dict(orthogroup='OG0007351',
    domain_hits='PF04116: brown members below GA cutoff (126-204aa fragments); Hydrurus/Phaeodactylum hits e~1e-21',
    motifs='His-box not detected in brown fragments')

KNOWN_OTHER=['Pheophorbide','Cytochrome b6','nitrite reductase','Sterol','Gibberellin','ferredoxin',
             'Ubiquinol','Kynurenine','Glutaredoxin','Ubiquitin','creatininase','Glycosyltransferase',
             'nucleotidyltransferase','protease','SqdX','smc4','DEK','Xel-1','nodulin']
def score(r):
    s=0; reasons=[]
    nb,na,no,hyd=int(r['n_brown']),int(r['n_Aonly']),int(r['n_outside']),int(r['hydrurus'])
    s+= {6:3,5:2}.get(nb,0); reasons.append(f"brown{nb}/6")
    s+= 3 if na==0 else (1 if na==1 else -min(3,na-1)); reasons.append(f"A{na}/8")
    s+= 2 if no==0 else -2; reasons.append(f"out{no}/2")
    if hyd: s+=2; reasons.append("Hyd+")
    if r['absence_bits80']=='0': s+=2; reasons.append("absence_clean")
    elif r['absence_bits80'] not in ('',None): s-=1; reasons.append("absence_weak")
    if r['brown_fams'] or r['fams']: s+=3; reasons.append("oxido_domain:"+(r['brown_fams'] or r['fams']))
    d=dom.get(r['orthogroup'],{})
    m=re.search(r'hmmcov_med=([0-9.]+)',d.get('domain_hits',''))
    if m:
        cov=float(m.group(1)); s+= 2 if cov>=0.6 else (0 if cov>=0.3 else -2)
        reasons.append(f"hmmcov{cov}")
    maxlen=int(r['brown_len_max'])
    if 250<=maxlen<=800: s+=1; reasons.append("len_plausible")
    elif maxlen<150: s-=2; reasons.append("too_short")
    elif maxlen>1000: s-=1; reasons.append("very_long")
    if r['sp_kd_med']!='':
        sp=float(r['sp_kd_med'])
        if sp>=1.2: s+=1; reasons.append(f"SPkd{sp}")
        elif sp<0.5: s-=1; reasons.append(f"SPkd_low{sp}")
    ann=r['ecto_annotation']
    if any(k.lower() in ann.lower() for k in KNOWN_OTHER):
        s-=3; reasons.append("known_other_function")
    return s,'; '.join(reasons)

rows=[]
for og,r in cand.items():
    s,why=score(r)
    rows.append(dict(orthogroup=og,tracks=r['tracks'],score=s,
        distribution=f"brown{r['n_brown']}/6 A{r['n_Aonly']}/8 out{r['n_outside']}/2 Hyd{r['hydrurus']}",
        fams=r['brown_fams'] or r['fams'],brown_len=f"{r['brown_len_min']}-{r['brown_len_max']}",
        domain_hits=dom.get(og,{}).get('domain_hits',''),motifs=dom.get(og,{}).get('motifs',''),
        sp_kd_med=r['sp_kd_med'],tp_st_med=r['tp_st_med'],tp_arom_frac=r['tp_arom_frac'],
        absence_bits80=r['absence_bits80'],ecto_annotation=r['ecto_annotation'][:120],
        score_reasons=why,counts=r['counts']))
rows.sort(key=lambda x:-x['score'])
for i,r in enumerate(rows,1): r['rank']=i
with open(OUT/"results/ranking.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['rank']+[k for k in rows[0] if k!='rank']);w.writeheader();w.writerows(rows)
for r in rows[:25]: print(r['rank'],r['orthogroup'],r['score'],r['tracks'],r['distribution'],r['fams'],r['brown_len'],r['score_reasons'])

# figures: top20 distribution matrix + score
SPECIES=["Ectocarpus_siliculosus","Ectocarpus_sp","Saccharina_japonica","Saccharina_sculpera","Sargassum_hemiphyllum","Undaria_pinnatifida","Hydrurus_foetidus","Phaeodactylum_tricornutum","Thalassiosira_pseudonana","Fistulifera_solaris","Skeletonema_marinoi","Pseudo-nitzschia_pungens","Isochrysis_galbana","Prymnesium_parvum","Pelagomonas_calceolata","Microchloropsis_gaditana","Nannochloropsis_oceanica"]
SHORT=["E.sil","E.sp","S.jap","S.scu","S.hem","U.pin","Hyd","P.tri","T.pse","F.sol","S.mar","P.pun","I.gal","P.par","P.cal","M.gad","N.oce"]
top=rows[:20]
mat=np.zeros((len(top),17))
for i,r in enumerate(top):
    d=dict(kv.split(':') for kv in r['counts'].split(';'))
    for j,sp in enumerate(SPECIES): mat[i,j]=min(3,int(d.get(sp,0)))
fig,ax=plt.subplots(figsize=(10,7))
ax.imshow(mat,cmap='YlGnBu',vmin=0,vmax=3,aspect='auto')
ax.set_xticks(range(17)); ax.set_xticklabels(SHORT,rotation=45,ha='left',fontsize=8)
ax.set_yticks(range(len(top)))
ax.set_yticklabels([f"{r['rank']}. {r['orthogroup']} ({r['score']}) {r['fams']}" for r in top],fontsize=8)
for x in [5.5,6.5,14.5]: ax.axvline(x,color='red',lw=1)
ax.set_title('Top 20 candidates: copy number by species (brown | Hydrurus | A-only | outside)')
fig.tight_layout()
fig.savefig(OUT/"figures/fig1_top20_matrix.png",dpi=200); fig.savefig(OUT/"figures/fig1_top20_matrix.pdf")
plt.close(fig)

fig,ax=plt.subplots(figsize=(10,5))
cols=['#c0392b' if 'domain' in r['tracks'] or 'family_tree' in r['tracks'] else
      '#2980b9' if 'hyd' in r['tracks'] else '#7f8c8d' for r in top]
ax.barh([r['orthogroup'] for r in top][::-1],[r['score'] for r in top][::-1],color=cols[::-1])
ax.set_xlabel('score (transparent heuristic, see report)')
ax.set_title('Candidate ranking score (red=domain/family, blue=Hydrurus-clean, grey=paralog)')
fig.tight_layout()
fig.savefig(OUT/"figures/fig2_ranking_score.png",dpi=200); fig.savefig(OUT/"figures/fig2_ranking_score.pdf")
print('figures done')
