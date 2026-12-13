#!/usr/bin/env python3
import csv, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
BASE = os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/validation/distribution')

# (species, layer, set, OG0010211, OG0012280, evidence)
# B17 verdicts from OrthoFinder unified prediction (candidate_set.csv counts);
# D8 + Sargassum recheck from this miniprot genome-direct search.
M = [
 ('Ectocarpus siliculosus','Brown algae (alternative route)','B17','present','present','B17 OrthoFinder'),
 ('Ectocarpus sp.','Brown algae (alternative route)','B17','present','present','B17 OrthoFinder'),
 ('Saccharina japonica','Brown algae (alternative route)','B17','present','present','B17 OrthoFinder'),
 ('Saccharina sculpera','Brown algae (alternative route)','B17','present','present','B17 OrthoFinder'),
 ('Undaria pinnatifida','Brown algae (alternative route)','B17','present','present','B17 OrthoFinder'),
 ('Sargassum hemiphyllum','Brown algae (alternative route)','B17+recheck','present','absent','B17 + miniprot genome-direct (this study)'),
 ('Hydrurus foetidus','Golden alga (alternative route?)','B17','absent','absent','B17 OrthoFinder'),
 ('Phaeosaccion multiseriatum','Phaeosacciophyceae (pigment unknown)','D_add','absent','absent','miniprot genome-direct (this study)'),
 ('Phaeodactylum tricornutum','Diatoms (diatom-type route)','B17','absent','absent','B17 OrthoFinder'),
 ('Fistulifera solaris','Diatoms (diatom-type route)','B17','absent','absent','B17 OrthoFinder'),
 ('Pseudo-nitzschia pungens','Diatoms (diatom-type route)','B17','absent','absent','B17 OrthoFinder'),
 ('Pseudo-nitzschia delicatissima','Diatoms (diatom-type route)','D_add','absent','absent','miniprot genome-direct (this study)'),
 ('Thalassiosira pseudonana','Diatoms (diatom-type route)','B17','absent','absent','B17 OrthoFinder'),
 ('Skeletonema marinoi','Diatoms (diatom-type route)','B17','absent','absent','B17 OrthoFinder'),
 ('Skeletonema costatum','Diatoms (diatom-type route)','D_add','weak_undetectable','absent','miniprot genome-direct (this study)'),
 ('Chaetoceros socialis','Diatoms (diatom-type route)','D_add','absent','absent','miniprot genome-direct (this study)'),
 ('Isochrysis galbana','Haptophytes (diatom-type route)','B17','absent','absent','B17 OrthoFinder'),
 ('Prymnesium parvum','Haptophytes (diatom-type route)','B17','absent','absent','B17 OrthoFinder'),
 ('Rebecca billardiae','Haptophytes (diatom-type route)','D_add','absent','absent','miniprot genome-direct (this study)'),
 ('Pelagomonas calceolata','Pelagophytes (diatom-type route)','B17','absent','absent','B17 OrthoFinder'),
 ('Pelagomonas sp.','Pelagophytes (diatom-type route)','D_add','absent','absent','miniprot genome-direct (this study)'),
 ('Aureoumbra sp.','Pelagophytes (diatom-type route)','D_add','absent','absent','miniprot genome-direct (this study)'),
 ('Veerella sp.','Pelagophytes (diatom-type route)','D_add','absent','absent','miniprot genome-direct (this study)'),
 ('Microchloropsis gaditana','Eustigmatophytes (non-producer control)','B17','absent','absent','B17 OrthoFinder'),
 ('Nannochloropsis oceanica','Eustigmatophytes (non-producer control)','B17','absent','absent','B17 OrthoFinder'),
]
assert len(M) == 25
with open(f'{BASE}/results/distribution_25species.csv','w',newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['species','layer','set','OG0010211','OG0012280','evidence'])
    w.writerows(M)

layer_colors = {
 'Brown algae (alternative route)':'#8c5a2b',
 'Golden alga (alternative route?)':'#d4a017',
 'Phaeosacciophyceae (pigment unknown)':'#7f7f7f',
 'Diatoms (diatom-type route)':'#2e7fb8',
 'Haptophytes (diatom-type route)':'#9467bd',
 'Pelagophytes (diatom-type route)':'#2ca02c',
 'Eustigmatophytes (non-producer control)':'#c0392b',
}
verdict_style = {'present':('#1a7a2e','present'), 'absent':('#e8e8e8','absent'),
                 'weak_undetectable':('#f5c542','weak hit only')}

fig, ax = plt.subplots(figsize=(7.2, 9.5))
n = len(M)
for i, (sp, layer, s, v1, v2, ev) in enumerate(M):
    y = n - 1 - i
    ax.add_patch(plt.Rectangle((-2.6, y-0.5), 0.35, 1, facecolor=layer_colors[layer], edgecolor='white'))
    label = sp + (' *' if s == 'D_add' else '')
    ax.text(-2.15, y, label, va='center', ha='left', fontsize=9, style='italic')
    for j, v in enumerate([v1, v2]):
        c, txt = verdict_style[v]
        ax.add_patch(plt.Rectangle((j, y-0.42), 0.92, 0.84, facecolor=c, edgecolor='white'))
        ax.text(j+0.46, y, txt, va='center', ha='center', fontsize=7.5,
                color='white' if v=='present' else '#333333')
ax.text(0.46, n+0.15, 'OG0010211\n(PF01494-like, main)', ha='center', fontsize=10, fontweight='bold')
ax.text(1.46, n+0.15, 'OG0012280\n(2OG, second)', ha='center', fontsize=10, fontweight='bold')
ax.set_xlim(-2.6, 2.0); ax.set_ylim(-4.2, n+1.1); ax.axis('off')
ax.set_title('Candidate distribution in 25 species (B17 + D-plan 8)\n* = added in this study (miniprot genome-direct search)',
             fontsize=11, loc='left')
handles = [Patch(facecolor=c, label=l) for l, c in layer_colors.items()]
ax.legend(handles=handles, loc='lower left', bbox_to_anchor=(-0.02, -0.02), fontsize=8, frameon=False)
plt.tight_layout()
for ext in ['png','pdf']:
    fig.savefig(f'{BASE}/figures/fig_distribution_25species.{ext}', dpi=300, bbox_inches='tight')
print('done')
