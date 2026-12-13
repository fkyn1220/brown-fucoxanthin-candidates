#!/usr/bin/env python3
"""Figures: (1) Venn + candidate counts, (2) candidate distribution matrix, (3) funnel."""
import csv, json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch
import matplotlib.font_manager as fm

for f in fm.findSystemFonts():
    if 'NotoSansCJK' in f or 'NotoSerifCJK' in f:
        fm.fontManager.addfont(f)
plt.rcParams['font.family'] = 'Noto Sans CJK JP'
plt.rcParams['axes.unicode_minus'] = False

BASE = Path.home()/"workspace/carotenoid-brown-fucoxanthin/orthogroups"
FIG = BASE/'figures'; FIG.mkdir(exist_ok=True)
summary = json.load(open(BASE/'results/profile_summary.json'))
rows = list(csv.DictReader(open(BASE/'results/orthogroup_profiles.csv')))
for r in rows:
    for k in ['n_brown','n_Aonly','n_outside','hydrurus','n_species','n_proteins','max_len']:
        r[k] = int(r[k])

BROWN = ['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']
A_ONLY = ['Phaeodactylum_tricornutum','Thalassiosira_pseudonana','Fistulifera_solaris','Skeletonema_marinoi','Pseudo-nitzschia_pungens','Isochrysis_galbana','Prymnesium_parvum','Pelagomonas_calceolata']
OUTSIDE = ['Microchloropsis_gaditana','Nannochloropsis_oceanica']
SHORT = {'Ectocarpus_siliculosus':'E. siliculosus*','Ectocarpus_sp':'Ectocarpus sp.','Saccharina_japonica':'S. japonica',
 'Saccharina_sculpera':'S. sculpera','Sargassum_hemiphyllum':'S. hemiphyllum','Undaria_pinnatifida':'U. pinnatifida',
 'Hydrurus_foetidus':'Hydrurus','Phaeodactylum_tricornutum':'Phaeodactylum','Thalassiosira_pseudonana':'Thalassiosira',
 'Fistulifera_solaris':'Fistulifera','Skeletonema_marinoi':'Skeletonema','Pseudo-nitzschia_pungens':'P-nitzschia',
 'Isochrysis_galbana':'Isochrysis','Prymnesium_parvum':'Prymnesium','Pelagomonas_calceolata':'Pelagomonas',
 'Microchloropsis_gaditana':'Microchloropsis','Nannochloropsis_oceanica':'Nannochloropsis'}

strict = summary['strict_6of6_A0_out0_anyhyd']
strict_hyd = summary['strict_6of6_A0_out0_hyd1']
relaxed = summary['brown5plus_Ale1_outle1']
strict_dom = summary['strict_with_oxidoreductase_domain']

# ---- Fig1 Venn ----
fig, ax = plt.subplots(figsize=(9,6.2))
ax.set_xlim(0,10); ax.set_ylim(0,6.5); ax.axis('off')
ax.add_patch(Circle((3.6,3.4),2.3,color='#4C9F70',alpha=0.35))
ax.add_patch(Circle((6.4,3.4),2.3,color='#C96F2E',alpha=0.35))
ax.text(2.2,5.9,'円A: フコキサンチン生産（誘導体含む）14種',fontsize=11,ha='center',color='#2E6B45',weight='bold')
ax.text(7.8,5.9,'円B: 珪藻型下流なし\n(VDL2・ZEP1・CRTISO5なし) 7種',fontsize=11,ha='center',color='#8A4B1C',weight='bold')
ax.text(2.55,3.9,'Aのみ 8種\n珪藻5+ハプト藻2\n+ペラゴ藻1\n（陰性側）',ha='center',fontsize=10)
ax.text(5.0,4.15,'交わり 6種\n褐藻\n（候補を持つはず）',ha='center',fontsize=11,weight='bold')
ax.text(5.0,2.55,f'厳密候補\n{strict} OG',ha='center',fontsize=13,weight='bold',color='#B03030',
        bbox=dict(boxstyle='round,pad=0.35',fc='white',alpha=0.85,ec='#B03030'))
ax.text(7.55,3.9,'Bのみ 1種\nHydrurus\n（生産は綱レベル推定）',ha='center',fontsize=10)
ax.text(7.55,2.45,f'うちHydrurus\nにもある: {strict_hyd} OG',ha='center',fontsize=10,color='#B03030')
ax.text(0.6,0.75,'円外 2種: ユースティグマ藻（非生産・陰性対照）',fontsize=10.5,
        bbox=dict(boxstyle='round,pad=0.4',fc='#EEEEEE',ec='#888888'))
ax.text(9.6,0.75,f'緩和条件（褐藻≥5/6, A≤1, 円外≤1）: {relaxed} OG\n厳密+酸化還元酵素ドメイン: {strict_dom} OG',
        fontsize=10.5,ha='right',bbox=dict(boxstyle='round,pad=0.4',fc='#FFF4E5',ec='#C96F2E'))
ax.set_title('層別設計（B案17種）と候補オルソグループ数',fontsize=14,weight='bold',pad=12)
fig.tight_layout()
fig.savefig(FIG/'fig1_venn_candidates.png',dpi=300); fig.savefig(FIG/'fig1_venn_candidates.pdf')
plt.close(fig)

# ---- Fig2 matrix: strict candidates with domain first, then strict others (cap 60 rows) ----
cand = [r for r in rows if r['n_brown']==6 and r['n_Aonly']==0 and r['n_outside']==0]
cand.sort(key=lambda r: (0 if r['brown_oxidoreductase_fams'] else 1, -r['hydrurus'], -r['max_len']))
show = cand[:60]
species_order = BROWN + ['Hydrurus_foetidus'] + A_ONLY + OUTSIDE
layer_colors = ['#C96F2E']*6 + ['#E0A458'] + ['#4C9F70']*8 + ['#888888']*2
fig, ax = plt.subplots(figsize=(10, max(4, 0.32*len(show)+1.8)))
for yi, r in enumerate(show):
    for xi, sp in enumerate(species_order):
        cnt = int(r[f'cnt_{sp}'])
        if cnt > 0:
            ax.add_patch(plt.Rectangle((xi, yi), 0.92, 0.82, color=layer_colors[xi], alpha=0.85))
            if cnt > 1:
                ax.text(xi+0.46, yi+0.41, str(cnt), ha='center', va='center', fontsize=8, color='white', weight='bold')
        else:
            ax.add_patch(plt.Rectangle((xi, yi), 0.92, 0.82, color='#F0F0F0', ec='#DDDDDD'))
ax.set_xlim(0,17); ax.set_ylim(len(show), -2.0)
ax.set_xticks([i+0.46 for i in range(17)])
ax.set_xticklabels([SHORT[s] for s in species_order], rotation=40, ha='left', fontsize=9)
ax.set_yticks([i+0.41 for i in range(len(show))])
ax.set_yticklabels([f"{r['orthogroup']} {r['brown_oxidoreductase_fams'] or ''}" for r in show], fontsize=8)
ax.tick_params(length=0)
for spine in ax.spines.values(): spine.set_visible(False)
# layer separators + labels
for x in [6,7,15]:
    ax.axvline(x-0.04, color='#333333', lw=1.2)
ax.text(3,-1.05,'褐藻6（交わり）',ha='center',fontsize=10,weight='bold',color='#8A4B1C')
ax.text(6.5,-1.05,'Bのみ',ha='center',fontsize=9)
ax.text(11,-1.05,'Aのみ8（陰性側）',ha='center',fontsize=10,weight='bold',color='#2E6B45')
ax.text(16,-1.05,'円外2',ha='center',fontsize=9)
ax.set_title(f'厳密候補オルソグループの分布マトリクス（上位{len(show)}件／全{len(cand)}件、数字=コピー数）',fontsize=12,weight='bold')
fig.tight_layout()
fig.savefig(FIG/'fig2_candidate_matrix.png',dpi=300); fig.savefig(FIG/'fig2_candidate_matrix.pdf')
plt.close(fig)

# ---- Fig3 funnel ----
stages = [
    ('入力タンパク質', summary.get('input_proteins', 218737)),
    ('オルソグループ総数', summary['total_orthogroups']),
    ('褐藻6/6に存在', summary['brown6_any']),
    ('厳密: 褐藻6/6, Aのみ0/8, 円外0/2', strict),
    ('うちHydrurusにも存在', strict_hyd),
    ('厳密+酸化還元酵素ドメイン', strict_dom),
]
# note: hyd and domain are parallel branches, annotate
fig, ax = plt.subplots(figsize=(9,5.2))
vals = [v for _,v in stages]
labels = [l for l,_ in stages]
colors = ['#B0B0B0','#7A9BB5','#C96F2E','#B03030','#E0A458','#6B3FA0']
y = range(len(stages))
ax.barh(list(y), vals, color=colors, height=0.62)
ax.set_yticks(list(y)); ax.set_yticklabels(labels, fontsize=11)
ax.invert_yaxis(); ax.set_xscale('log')
ax.set_xlabel('数（対数スケール）', fontsize=11)
for yi, v in zip(y, vals):
    ax.text(v*1.15, yi, f'{v:,}', va='center', fontsize=12, weight='bold')
ax.set_xlim(1, max(vals)*4)
ax.spines[['top','right']].set_visible(False)
ax.set_title('候補探索の漏斗（層別プロファイリングまで）', fontsize=14, weight='bold')
fig.tight_layout()
fig.savefig(FIG/'fig3_funnel.png',dpi=300); fig.savefig(FIG/'fig3_funnel.pdf')
plt.close(fig)
print('figures done', strict, strict_hyd, relaxed, strict_dom, 'matrix rows', len(show))
