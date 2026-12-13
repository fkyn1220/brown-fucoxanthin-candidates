#!/usr/bin/env python3
import sys, csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"
OUT=BASE/"audit_response/stage7_localization"
sys.path.insert(0,str(BASE/"validation/structure/scripts"))
from structlib import parse_pdb, ca, apply
plt.rcParams.update({'font.size':9,'axes.titlesize':10})

def ca_xyz(atoms, lo=None, hi=None):
    d=ca(atoms); ks=[k for k in sorted(d) if (lo is None or k>=lo) and (hi is None or k<=hi)]
    return ks, np.array([d[k][1] for k in ks])
def draw_trace(ax, atoms, segments, lw=1.6):
    for lo,hi,color,label in segments:
        ks,X=ca_xyz(atoms,lo,hi)
        ax.plot(X[:,0],X[:,1],X[:,2],color=color,lw=lw,label=label)
def draw_lig(ax, path, res, color, label):
    lig=[a for a in parse_pdb(str(path)) if a['res']==res]
    X=np.array([[a['x'],a['y'],a['z']] for a in lig])
    ax.scatter(X[:,0],X[:,1],X[:,2],s=14,color=color,label=label,depthshade=False)
    # bonds by distance
    for i in range(len(X)):
        for j in range(i+1,len(X)):
            if np.linalg.norm(X[i]-X[j])<1.9:
                ax.plot([X[i,0],X[j,0]],[X[i,1],X[j,1]],[X[i,2],X[j,2]],color=color,lw=1.0)
def style3d(ax,title):
    ax.set_title(title); ax.set_axis_off()
    try: ax.set_box_aspect((1,1,1))
    except Exception: pass

full=parse_pdb(str(OUT/"structures/esmfold_OG0010211ext_ect9-408.pdb"))
old=parse_pdb(str(BASE/"validation/structure/structures/AF-D8LE88-F1-model_v6.pdb"))
ligpath=OUT/"structures/transferred_FAD_URC_full_from_3RP7.pdb"

# Fig1 full structure, two views
fig=plt.figure(figsize=(10,4.6))
for i,(elev,azim) in enumerate([(18,-55),(18,125)]):
    ax=fig.add_subplot(1,2,i+1,projection='3d')
    draw_trace(ax,full,[(9,51,'#9e9e9e','targeting-like 9-51'),
                        (52,136,'#e67e22','new N-region 52-136 (GxGxxG 56-61)'),
                        (137,408,'#2471a3','old core 137-408 (=272aa)')])
    ks,X=ca_xyz(full,56,61); ax.scatter(X[:,0],X[:,1],X[:,2],s=42,color='red',label='GxGxxG',depthshade=False)
    draw_lig(ax,ligpath,'FAD','#27ae60','FAD (transferred from HpxO)')
    draw_lig(ax,ligpath,'URC','#8e44ad','uric acid site (transferred)')
    style3d(ax,f'OG0010211 extended Ectocarpus, ESMFold 9-408 (view {i+1})')
    ax.view_init(elev=elev,azim=azim)
    if i==0: ax.legend(fontsize=7,loc='upper left')
fig.tight_layout()
fig.savefig(OUT/"figures/fig1_full_structure.png",dpi=300)
fig.savefig(OUT/"figures/fig1_full_structure.pdf")
plt.close(fig)

# Fig2 old vs full + metrics
fig=plt.figure(figsize=(11,4.4))
ax=fig.add_subplot(1,3,1,projection='3d')
draw_trace(ax,old,[(1,272,'#2471a3','old AF 272aa')])
_oldlig=BASE/"validation/structure/structures/OG0010211_transferred_FAD_URC_from_3RP7.pdb"
draw_lig(ax,_oldlig,'FAD','#27ae60','FAD transferred')
draw_lig(ax,_oldlig,'URC','#8e44ad','URC site')
style3d(ax,'Old model D8LE88 (272aa)\nFAD site open / half-exposed')
ax.view_init(elev=18,azim=-55); ax.legend(fontsize=7)
ax=fig.add_subplot(1,3,2,projection='3d')
draw_trace(ax,full,[(9,51,'#9e9e9e','9-51'),(52,136,'#e67e22','52-136 new'),
                    (137,408,'#2471a3','137-408 core')])
draw_lig(ax,ligpath,'FAD','#27ae60','FAD transferred')
draw_lig(ax,ligpath,'URC','#8e44ad','URC site')
style3d(ax,'Full-length model (9-408)\nFAD site enclosed by new N-region')
ax.view_init(elev=18,azim=-55); ax.legend(fontsize=7)
ax=fig.add_subplot(1,3,3)
labels=['substrate void\nR10 (A$^3$)','isoalloxazine void\nR10 (A$^3$)','FAD contacts\n(4.5 A pairs)']
old_v=[935,1289,217]; full_v=[399,550,455]; hpxo_v=[484,None,318]
x=np.arange(3); w=0.26
ax.bar(x-w,old_v,w,label='old 272aa',color='#2471a3')
ax.bar(x,full_v,w,label='full 9-408',color='#e67e22')
ax.bar(x+w,[v if v else 0 for v in hpxo_v],w,label='HpxO native',color='#27ae60')
for i,v in enumerate(old_v): ax.text(i-w,v+25,str(v),ha='center',fontsize=8)
for i,v in enumerate(full_v): ax.text(i,v+25,str(v),ha='center',fontsize=8)
for i,v in enumerate(hpxo_v):
    if v: ax.text(i+w,v+25,str(v),ha='center',fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(labels,fontsize=8); ax.legend(fontsize=8)
ax.set_title('Old vs full-length (same grid/contact definitions)')
ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
fig.savefig(OUT/"figures/fig2_old_vs_full.png",dpi=300)
fig.savefig(OUT/"figures/fig2_old_vs_full.pdf")
plt.close(fig)

# Fig3 localization heuristic
rows=list(csv.DictReader(open(OUT/"results/localization_heuristic_v2.csv")))
fig,ax=plt.subplots(figsize=(7.5,4.8))
styles={'pathway_control':('o','#27ae60','pathway controls (n=4)'),
        'candidate_main_extended':('s','#e67e22','OG0010211 extended brown (n=6)'),
        'candidate_main_sister':('s','#c0392b','OG0010211 Schizocladia 489aa'),
        'candidate_second_recon':('^','#2471a3','OG0012280 recon (n=5)')}
seen=set()
for r in rows:
    mk,col,lab=styles[r['role']]
    ax.scatter(float(r['sp_kd12']),float(r['tp_st_frac']),marker=mk,color=col,s=70,
               label=lab if lab not in seen else None,edgecolor='k',linewidth=0.4)
    seen.add(lab)
    if r['role']=='pathway_control' or 'Ectocarpus_siliculosus' in r['name'] or 'Schizocladia' in r['name']:
        ax.annotate(r['name'].split('_Ectocarpus')[0].replace('OG0010211ext','OG0010211ext').replace('OG0012280','OG0012280'),
                    (float(r['sp_kd12']),float(r['tp_st_frac'])),fontsize=7,
                    xytext=(4,4),textcoords='offset points')
ax.axvspan(1.25,2.16,color='#27ae60',alpha=0.10)
ax.axhspan(0.125,0.275,color='#27ae60',alpha=0.10)
ax.set_xlabel('SP-like hydrophobicity: max 12-aa KD window in first 35 aa (stage-4 heuristic)')
ax.set_ylabel('TP-like Ser/Thr fraction in 40 aa after SP window')
ax.set_title('Localization heuristic v2 (NOT TargetP/SignalP/DeepLoc)\ngreen bands = pathway-control ranges')
ax.legend(fontsize=8); ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
fig.savefig(OUT/"figures/fig3_localization_heuristic.png",dpi=300)
fig.savefig(OUT/"figures/fig3_localization_heuristic.pdf")
print('figures done')
