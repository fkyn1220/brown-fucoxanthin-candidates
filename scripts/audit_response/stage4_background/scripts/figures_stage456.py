import sys, collections
sys.path.insert(0,'audit_response/stage4_background/scripts')
from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['font.family']='DejaVu Sans'
# corrected funnel data (manual, documented in report; absence from relaxed blastx)
funnel_uniform=[('brown>=5, A0, outside0\n(2948 OG)',2948),('oxidoreductase domain GA\n(7fam+partner16+expansion)',16),
 ('low copy',13),('length 250-900 / med>=200',9),('domain completeness\n(HMMcov>=0.6, hit>=brown-1 sp)',3),
 ('motif >=50%',2),('absence clean\n(neg genome bits>=80: 0 sp)',0)]
funnel_corr=[('brown>=5, A0, outside0',2948),('oxidoreductase domain GA',16),('low copy',13),('length',9),
 ('domain completeness\n(candidates corrected)',5),('motif >=50%',4),('absence clean (bits80=0 sp)',1)]
write_csv('audit_response/stage4_background/results/rarity_funnel_corrected.csv',
 [dict(basis='uniform_OG_member',step=s,n=n) for s,n in funnel_uniform]+
 [dict(basis='candidate_corrected',step=s,n=n) for s,n in funnel_corr])
# Fig stage4: funnel + oxidoreductase OG matrix
ox=list(csv.DictReader(open('audit_response/stage4_background/results/background_oxidoreductase_2948_subset.csv')))
absence={r['orthogroup']:r for r in csv.DictReader(open('audit_response/stage6_family_expansion/results/relaxed_oxido_absence_summary.csv'))}
fig,axes=plt.subplots(1,2,figsize=(13,6),gridspec_kw={'width_ratios':[1,1.4]})
ax=axes[0]
for i,(label,data,color) in enumerate([('uniform OG-member',funnel_uniform,'#7f7f7f'),('candidate-corrected',funnel_corr,'#1f77b4')]):
    ax.plot([max(n,0.7) for _,n in data],range(len(data)),marker='o',label=label,color=color)
    for j,(_,n) in enumerate(data): ax.annotate(str(n),(max(n,0.7),j),textcoords='offset points',xytext=(6,3),fontsize=8)
ax.set_yticks(range(len(funnel_uniform))); ax.set_yticklabels([s for s,_ in funnel_uniform],fontsize=8)
ax.invert_yaxis(); ax.set_xscale('log'); ax.set_xlabel('OG count (log scale)'); ax.set_title('Rarity funnel: brown>=5, negative-side 0',fontsize=11)
ax.legend(fontsize=8); ax.grid(alpha=.3)
ax=axes[1]
# matrix: rows ox OGs, cols criteria
def crit(r):
    og=r['orthogroup']
    # corrected overrides
    if og=='OG0010211': return [1,1,1,1,1,1]
    if og=='OG0012280': return [0.5,1,1,1,0,1]
    ab=absence.get(og,{})
    return [1 if int(r['n_brown'])==6 else 0.5,
            1 if float(r['brown_copy_mean'])<=1.5 else 0,
            1 if 250<=int(r['brown_len_max'])<=900 and int(r['brown_len_med'])>=200 else 0,
            1 if int(r['primary_hit_brown_species'])>=int(r['n_brown'])-1 and r['primary_hmm_cov_med'] and float(r['primary_hmm_cov_med'])>=0.6 else 0,
            1 if ab and int(ab['n_neg_bits80'])==0 else 0,
            1 if r['schizo_tier']=='strong' else 0]
labels=['brown\n6/6','low\ncopy','length','domain\ncomplete','absence\nclean','Schizo\nstrong']
mat=[crit(r) for r in ox]
ax.imshow(mat,cmap='RdYlGn',vmin=0,vmax=1,aspect='auto')
ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels,fontsize=8)
ax.set_yticks(range(len(ox))); ax.set_yticklabels([f"{r['orthogroup']} {r['primary_family']}" for r in ox],fontsize=8)
for i,row in enumerate(mat):
    for j,v in enumerate(row): ax.text(j,i,'●' if v==1 else ('◐' if v==0.5 else '·'),ha='center',va='center',fontsize=10)
ax.set_title('16 oxidoreductase OGs (brown>=5, neg 0): criteria\n(candidates shown corrected)',fontsize=11)
plt.tight_layout()
for ext in ['png','pdf']: plt.savefig(f'audit_response/stage4_background/figures/fig_stage4_background_funnel_matrix.{ext}',dpi=200)
plt.close()
# Fig stage5: simulation + LOO
summ=list(csv.DictReader(open('audit_response/stage5_sensitivity/results/divergence_simulation_summary.csv')))
summ2=list(csv.DictReader(open('audit_response/stage5_sensitivity/results/divergence_simulation_site_weighted_summary.csv')))
fig,axes=plt.subplots(1,2,figsize=(13,5.5))
ax=axes[0]
for og,color in [('OG0010211','#1f77b4'),('OG0012280','#d62728')]:
    for model,ls in [('uniform',':'),('conservative','--')]:
        sub=[r for r in summ if r['orthogroup']==og and r['model']==model and float(r['target_identity'])<1]
        ax.plot([float(r['target_identity']) for r in sub],[int(r['n_present_id30'])/int(r['n']) for r in sub],marker='o',ls=ls,color=color,label=f'{og} {model}')
    sub=[r for r in summ2 if r['orthogroup']==og]
    ax.plot([float(r['target_identity']) for r in sub],[int(r['n_present_id30'])/int(r['n']) for r in sub],marker='s',color=color,label=f'{og} site-weighted')
ax.axvline(0.35,color='gray',lw=1); ax.axvline(0.30,color='gray',lw=1,ls='--')
ax.set_xlabel('target identity of mutated query to true locus'); ax.set_ylabel('detected present (id>=0.30, cov>=0.50) / 20')
ax.set_title('miniprot divergence simulation (own locus, 20 reps/level)',fontsize=11); ax.legend(fontsize=7); ax.grid(alpha=.3); ax.invert_xaxis()
ax=axes[1]
sc=list(csv.DictReader(open('audit_response/stage5_sensitivity/results/exclusion_sensitivity.csv')))
loo=[r for r in sc if r['scenario'].startswith('LOO_')]
loo_sorted=sorted(loo,key=lambda r:int(r['strict_n']))
ax.barh([r['scenario'][4:] for r in loo_sorted],[int(r['strict_n']) for r in loo_sorted],color='#4C9F70')
ax.axvline(1724,color='red',ls='--',label='baseline 1724')
ax.set_xlabel('strict OG count after leaving one species out'); ax.set_title('Leave-one-out sensitivity of strict count',fontsize=11)
ax.legend(fontsize=8); ax.tick_params(labelsize=7)
plt.tight_layout()
for ext in ['png','pdf']: plt.savefig(f'audit_response/stage5_sensitivity/figures/fig_stage5_simulation_loo.{ext}',dpi=200)
plt.close()
# Fig stage6: family OGs + hyd45
fam=list(csv.DictReader(open('audit_response/stage6_family_expansion/results/expansion_family_verdicts.csv')))
hyd=list(csv.DictReader(open('audit_response/stage6_family_expansion/results/hydrurus45_characterization.csv')))
fig,axes=plt.subplots(1,2,figsize=(13,5.5))
ax=axes[0]
names=[r['family'] for r in fam]
strict_n=[len([x for x in r['strict1724_OGs'].split(';') if x]) for r in fam]
b5_n=[len([x for x in r['brown_ge5_neg0_OGs'].split(';') if x]) for r in fam]
rel_n=[len([x for x in r['relaxed3418_OGs'].split(';') if x]) for r in fam]
y=range(len(names))
ax.barh(y,rel_n,color='#c7e9c0',label='relaxed 3418')
ax.barh(y,b5_n,color='#41ab5d',label='brown>=5 neg0 (2948)')
ax.barh(y,strict_n,color='#005a32',label='strict 1724')
ax.set_yticks(list(y)); ax.set_yticklabels(names,fontsize=8); ax.invert_yaxis()
ax.set_xlabel('OG count with GA domain hit'); ax.set_title('Family expansion: OGs by distribution tier',fontsize=11); ax.legend(fontsize=8)
for i,(a,b,c) in enumerate(zip(strict_n,b5_n,rel_n)): ax.text(c+0.1,i,f'{a}/{b}/{c}',va='center',fontsize=8)
ax=axes[1]
ax.scatter([float(r['brown_len_med']) for r in hyd],[float(r['sp_kd_med']) for r in hyd],
           c=[1 if r['schizo_tier']=='strong' else 0 for r in hyd],cmap='RdYlGn',edgecolors='k',s=55)
ax.axhline(1.2,color='gray',ls='--'); ax.set_xscale('log')
ax.set_xlabel('brown median length (aa, log)'); ax.set_ylabel('N-term SP hydrophobicity (KD, median)')
ax.set_title('Hydrurus45: length vs N-term signal\n(green = Schizocladia strong)',fontsize=11); ax.grid(alpha=.3)
plt.tight_layout()
for ext in ['png','pdf']: plt.savefig(f'audit_response/stage6_family_expansion/figures/fig_stage6_expansion_hyd45.{ext}',dpi=200)
plt.close()
print('figures done')
