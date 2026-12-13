#!/usr/bin/env python3
import csv, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
BASE=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/partner_search/replicate')
M=[]
with open(os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/validation/distribution/results/distribution_25species.csv')) as fh:
    for r in csv.DictReader(fh): M.append([r['species'],r['layer'],r['set'],r['OG0010211'],r['OG0012280'],r['evidence']])
# insert replicate species after brown algae (index 6), before Hydrurus
new=[
 ['Schizocladia ischiensis','Schizocladiophyceae (sister to brown, alt. route)','replicate','present','present','miniprot genome-direct (stage 7)'],
 ['Ochromonas danica','Chrysophyceae (alternative route)','replicate','absent','absent','miniprot genome-direct (stage 7)'],
 ['Heterosigma akashiwo','Raphidophyceae (alternative route)','replicate','absent','absent','miniprot genome-direct (stage 7)'],
 ['Pinguiococcus pyrenoidosus','Pinguiophyceae (alternative route)','replicate','absent','absent','miniprot genome-direct (stage 7)'],
 ['Phaeothamnion confervicola','Phaeothamniophyceae (alternative route)','replicate','absent','absent','miniprot genome-direct (stage 7, fragmented assembly)'],
]
M=M[:6]+new+M[6:]
assert len(M)==30, len(M)
with open(f'{BASE}/results/distribution_30species.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(['species','layer','set','OG0010211','OG0012280','evidence']); w.writerows(M)
layer_colors={'Brown algae (alternative route)':'#8c5a2b','Schizocladiophyceae (sister to brown, alt. route)':'#b07a3f',
 'Chrysophyceae (alternative route)':'#d4a017','Raphidophyceae (alternative route)':'#c46a1b',
 'Pinguiophyceae (alternative route)':'#e0b84f','Phaeothamniophyceae (alternative route)':'#a88a2a',
 'Golden alga (alternative route?)':'#d4a017','Phaeosacciophyceae (pigment unknown)':'#7f7f7f',
 'Diatoms (diatom-type route)':'#2e7fb8','Haptophytes (diatom-type route)':'#9467bd',
 'Pelagophytes (diatom-type route)':'#2ca02c','Eustigmatophytes (non-producer control)':'#c0392b'}
verdict_style={'present':('#1a7a2e','present'),'absent':('#e8e8e8','absent'),'weak_undetectable':('#f5c542','weak hit only')}
fig,ax=plt.subplots(figsize=(7.6,11.5)); n=len(M)
for i,(sp,layer,s,v1,v2,ev) in enumerate(M):
    y=n-1-i
    ax.add_patch(plt.Rectangle((-2.9,y-0.5),0.35,1,facecolor=layer_colors[layer],edgecolor='white'))
    label=sp+(' **' if s=='replicate' else ' *' if s=='D_add' else '')
    ax.text(-2.45,y,label,va='center',ha='left',fontsize=9,style='italic',
            fontweight='bold' if s=='replicate' else 'normal')
    for j,v in enumerate([v1,v2]):
        c,txt=verdict_style[v]
        ax.add_patch(plt.Rectangle((j,y-0.42),0.92,0.84,facecolor=c,edgecolor='white'))
        ax.text(j+0.46,y,txt,va='center',ha='center',fontsize=7.5,color='white' if v=='present' else '#333333')
ax.text(0.46,n+0.15,'OG0010211\n(PF01494-like, main)',ha='center',fontsize=10,fontweight='bold')
ax.text(1.46,n+0.15,'OG0012280\n(2OG, second)',ha='center',fontsize=10,fontweight='bold')
ax.set_xlim(-2.9,2.0); ax.set_ylim(-7.5,n+1.1); ax.axis('off')
ax.set_title('Candidate distribution in 30 species (25 + 5 independent-replicate genomes)\n** = added in stage 7 (miniprot genome-direct); * = D-plan addition (stage 6)',fontsize=11,loc='left')
handles=[Patch(facecolor=c,label=l) for l,c in layer_colors.items()]
ax.legend(handles=handles,loc='lower left',bbox_to_anchor=(-0.02,-0.02),fontsize=7.5,frameon=False)
plt.tight_layout()
os.makedirs(f'{BASE}/figures',exist_ok=True)
for ext in ['png','pdf']: fig.savefig(f'{BASE}/figures/fig_distribution_30species.{ext}',dpi=300,bbox_inches='tight')
print('done 30')
