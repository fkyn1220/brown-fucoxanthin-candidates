import sys, numpy as np
sys.path.insert(0,'scripts')
from structlib import *
from superpose_foldseek import foldseek_hit, pairs_from_hit, refine
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa
from matplotlib.collections import LineCollection

def get_super(og,qp,prefix,rp,chain):
    h=foldseek_hit(og,prefix); q=parse_pdb(qp); r=parse_pdb(rp,chain=chain)
    pairs=pairs_from_hit(h); cq,cr=ca(q),ca(r); best=None
    for off in range(-30,41):
        pp=[(a,b+off) for a,b in pairs]
        ident=sum(1 for a,b in pp if b in cr and cq[a][0]==cr[b][0])
        if best is None or ident>best[0]: best=(ident,off)
    pairs=[(a,b+best[1]) for a,b in pairs]
    return q,r,refine(q,r,pairs)

def trace(ax, atoms, highlight=(), title='', plddt=True, alpha=0.9):
    d=ca(atoms); ks=sorted(d)
    X=np.array([d[k][1] for k in ks]); B=np.array([d[k][2] for k in ks])
    if plddt:
        cmap=plt.cm.RdYlBu; norm=plt.Normalize(50,100)
        for i in range(len(ks)-1):
            if ks[i+1]-ks[i]==1:
                ax.plot(X[i:i+2,0],X[i:i+2,1],X[i:i+2,2],color=cmap(norm((B[i]+B[i+1])/2)),lw=2.2,alpha=alpha)
    else:
        ax.plot(X[:,0],X[:,1],X[:,2],color='0.55',lw=1.6,alpha=alpha)
    for hpos,col in highlight:
        if hpos in d:
            p=d[hpos][1]; ax.scatter([p[0]],[p[1]],[p[2]],s=90,color=col,edgecolor='k',zorder=5)
            ax.text(p[0],p[1],p[2],f' {d[hpos][0]}{hpos}',fontsize=7)
    ax.set_title(title,fontsize=10); ax.set_axis_off()
    # equal aspect
    mins,maxs=X.min(0),X.max(0); c=(mins+maxs)/2; r=(maxs-mins).max()/2
    ax.set_xlim(c[0]-r,c[0]+r); ax.set_ylim(c[1]-r,c[1]+r); ax.set_zlim(c[2]-r,c[2]+r)
    ax.view_init(elev=18,azim=-55)

# Fig1 OG0010211
q,r,s=get_super('OG0010211','structures/AF-D8LE88-F1-model_v6.pdb','3rp7','structures/reference/3RP7.pdb','A')
fig=plt.figure(figsize=(11,4.2))
ax=fig.add_subplot(131,projection='3d')
trace(ax,q,highlight=[(17,'orange'),(71,'orange'),(203,'orange'),(213,'red'),(216,'red'),(134,'limegreen'),(95,'limegreen')],
      title='OG0010211 (D8LE88) pLDDT')
# transferred FAD + URC
for res,col,lab in [('FAD','magenta','FAD (transferred)'),('URC','darkgreen','uric acid (transferred)')]:
    la=[a for a in r if a['rec']=='HETATM' and a['res']==res]
    L=apply(np.array([[a['x'],a['y'],a['z']] for a in la]),s['Rinv'],s['tinv'])
    ax.scatter(L[:,0],L[:,1],L[:,2],s=14,color=col,label=lab)
ax.legend(fontsize=7,loc='upper left')
# superposition panel: query in ref frame + HpxO
ax2=fig.add_subplot(132,projection='3d')
d=ca(q); ks=sorted(d); X=apply(np.array([d[k][1] for k in ks]),s['R'],s['t'])
ax2.plot(X[:,0],X[:,1],X[:,2],color='tab:blue',lw=2,label='OG0010211')
dr=ca(r); kr=sorted(dr); Xr=np.array([dr[k][1] for k in kr])
ax2.plot(Xr[:,0],Xr[:,1],Xr[:,2],color='0.6',lw=1.4,label='HpxO 3RP7')
# HpxO N-term missing-equivalent in red
Xn=np.array([dr[k][1] for k in kr if k<101])
ax2.plot(Xn[:,0],Xn[:,1],Xn[:,2],color='red',lw=2.4,label='HpxO N-term (no equivalent)')
fad=np.array([[a['x'],a['y'],a['z']] for a in r if a['res']=='FAD'])
ax2.scatter(fad[:,0],fad[:,1],fad[:,2],s=12,color='magenta')
ax2.set_title('Superposition on HpxO\ncore 233 Ca, RMSD 1.63 A',fontsize=10); ax2.set_axis_off(); ax2.legend(fontsize=7)
ax2.view_init(elev=18,azim=-55)
# pLDDT profile
ax3=fig.add_subplot(133)
B=np.array([d[k][2] for k in ks]); ax3.plot(ks,B,color='tab:blue'); ax3.axhline(70,color='gray',ls='--'); ax3.axhline(90,color='gray',ls=':')
ax3.set_xlabel('residue'); ax3.set_ylabel('pLDDT'); ax3.set_ylim(0,105); ax3.set_title('pLDDT (mean 87.4)',fontsize=10)
fig.tight_layout()
fig.savefig('figures/fig1_OG0010211_structure.png',dpi=250); fig.savefig('figures/fig1_OG0010211_structure.pdf')

# Fig2 OG0012280
q2,r2,s2=get_super('OG0012280','structures/AF-D7FSN7-F1-model_v6.pdb','1gp6','structures/reference/1GP6.pdb','A')
fig=plt.figure(figsize=(11,4.2))
ax=fig.add_subplot(131,projection='3d')
trace(ax,q2,highlight=[(291,'red'),(293,'red'),(351,'red'),(363,'orange'),(365,'orange')],
      title='OG0012280 (D7FSN7) pLDDT\nred=H291/D293/H351, orange=R363/S365')
fe=np.load('results/OG0012280_Fe_position.npy')
ax.scatter([fe[0]],[fe[1]],[fe[2]],s=140,color='brown',marker='o',edgecolor='k',label='Fe (transferred)')
ax.legend(fontsize=7)
ax2=fig.add_subplot(132,projection='3d')
d2=ca(q2); ks2=[k for k in sorted(d2) if k<=382]
X=apply(np.array([d2[k][1] for k in ks2]),s2['R'],s2['t'])
ax2.plot(X[:,0],X[:,1],X[:,2],color='tab:blue',lw=2,label='OG0012280 (1-382)')
dr2=ca(r2); kr2=sorted(dr2); Xr=np.array([dr2[k][1] for k in kr2])
ax2.plot(Xr[:,0],Xr[:,1],Xr[:,2],color='0.6',lw=1.4,label='ANS 1GP6')
fe2=np.array([[a['x'],a['y'],a['z']] for a in r2 if a['res']=='FE2'])
ax2.scatter(fe2[:,0],fe2[:,1],fe2[:,2],s=90,color='brown')
ax2.set_title('Superposition on ANS\ncore 200 Ca, RMSD 1.76 A',fontsize=10); ax2.set_axis_off(); ax2.legend(fontsize=7)
ax2.view_init(elev=18,azim=-55)
ax3=fig.add_subplot(133)
ksall=sorted(d2); B=np.array([d2[k][2] for k in ksall])
ax3.plot(ksall,B,color='tab:blue'); ax3.axhline(70,color='gray',ls='--'); ax3.axhline(90,color='gray',ls=':')
for a,b,lab in [(73,143,'low'),(256,282,'linker'),(383,463,'tail')]:
    ax3.axvspan(a,b,color='orange',alpha=0.25)
ax3.set_xlabel('residue'); ax3.set_ylabel('pLDDT'); ax3.set_ylim(0,105)
ax3.set_title('pLDDT (mean 67.1; core 283-382 high)',fontsize=10)
fig.tight_layout()
fig.savefig('figures/fig2_OG0012280_structure.png',dpi=250); fig.savefig('figures/fig2_OG0012280_structure.pdf')

# Fig3 local void comparison
fig,axes=plt.subplots(1,2,figsize=(9,3.6))
labels=['OG0010211\nsubstrate site','HpxO\nuric acid site','OG0012280\nFe site','ANS\nFe site']
void10=[935,484,100,426]; hydro=[72,49,47,49]; ray=[0.746,0.854,0.969,0.919]
axes[0].bar(labels,void10,color=['tab:blue','0.6','tab:orange','0.6'])
axes[0].axhline(941,color='red',ls='--',label='neoxanthin vdW vol ~941 A3')
axes[0].set_ylabel('void volume within 10 A (A3)'); axes[0].legend(fontsize=8); axes[0].tick_params(labelsize=8)
x=np.arange(len(labels))
axes[1].bar(x-0.2,hydro,width=0.4,label='hydrophobic lining % (R10)')
axes[1].bar(x+0.2,[v*100 for v in ray],width=0.4,label='ray-blocked % (10 A)')
axes[1].set_xticks(x); axes[1].set_xticklabels(labels,fontsize=8); axes[1].set_ylabel('%'); axes[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig('figures/fig3_pocket_comparison.png',dpi=250); fig.savefig('figures/fig3_pocket_comparison.pdf')
print("figures done")
