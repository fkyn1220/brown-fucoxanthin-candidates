import csv, re
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
base=Path.home()/"workspace/carotenoid-brown-fucoxanthin/locus_reprediction"
plt.rcParams['font.family']='DejaVu Sans'
# Fig1 matrix
species=['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida','Hydrurus_foetidus','Phaeodactylum_tricornutum','Thalassiosira_pseudonana','Fistulifera_solaris','Skeletonema_marinoi','Pseudo-nitzschia_pungens','Isochrysis_galbana','Prymnesium_parvum','Pelagomonas_calceolata','Microchloropsis_gaditana','Nannochloropsis_oceanica']
short=['E.siliculosus','Ectocarpus sp.','S.japonica','S.sculpera','S.hemiphyllum','U.pinnatifida','Hydrurus','Phaeodactylum','Thalassiosira','Fistulifera','Skeletonema','Pseudo-nitzschia','Isochrysis','Prymnesium','Pelagomonas','Microchloropsis','Nannochloropsis']
ogs=['OG0010211\nPF01494','OG0007351\nPF04116','OG0012280\n2OG','OG0000809\nCYP']
counts=np.array([[1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0],
[1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0],
[1,1,1,1,0,1,0,0,0,0,0,0,0,0,0,0,0],
[2,2,5,2,12,5,0,0,0,0,0,1,0,0,0,0,0]])
fig,ax=plt.subplots(figsize=(11,3.2))
ax.imshow(np.where(counts>0,1,0),cmap=matplotlib.colors.ListedColormap(['#eeeeee','#2e7d6b']),aspect='auto')
for i in range(4):
 for j in range(17):
  if counts[i,j]: ax.text(j,i,str(counts[i,j]),ha='center',va='center',color='white',fontsize=9,weight='bold')
ax.set_xticks(range(17)); ax.set_xticklabels(short,rotation=40,ha='right',fontsize=8)
ax.set_yticks(range(4)); ax.set_yticklabels(ogs,fontsize=9)
for x in [5.5,6.5,14.5]: ax.axvline(x,color='black',lw=1.2)
ax.text(2.5,-1.15,'brown 6',ha='center',fontsize=9); ax.text(6,-1.15,'Hyd',ha='center',fontsize=9)
ax.text(10.5,-1.15,'A-only 8 (diatom-type pathway)',ha='center',fontsize=9); ax.text(15.5,-1.15,'outside 2',ha='center',fontsize=9)
ax.set_title('Top-4 candidate distribution (B17) — copy counts',fontsize=11)
plt.tight_layout(); plt.savefig(base/'figures/fig1_distribution_matrix.png',dpi=300); plt.savefig(base/'figures/fig1_distribution_matrix.pdf'); plt.close()
# Fig2 recon lengths
rows=[r for r in csv.DictReader(open(base/'results/recon_annotation.csv')) if r['og']!='OG0000809']
fig,axes=plt.subplots(1,3,figsize=(11,3.6),sharey=True)
for ax,og in zip(axes,['OG0007351','OG0010211','OG0012280']):
 rr=[r for r in rows if r['og']==og]; x=np.arange(len(rr))
 ax.bar(x-0.2,[int(r['orig_len']) for r in rr],0.4,label='MetaEuk/annotation',color='#b0b0b0')
 ax.bar(x+0.2,[int(r['full_len_est']) for r in rr],0.4,label='reconstructed (incl. upstream ATG ext.)',color='#2e7d6b')
 ax.set_xticks(x); ax.set_xticklabels([r['species'].split('_')[0][:4]+'.'+r['species'].split('_')[1][:4] for r in rr],rotation=40,ha='left',fontsize=7)
 ax.set_title(og); ax.set_ylabel('aa')
axes[0].legend(fontsize=7)
fig.suptitle('Original vs reconstructed protein length')
plt.tight_layout(); plt.savefig(base/'figures/fig2_recon_lengths.png',dpi=300); plt.savefig(base/'figures/fig2_recon_lengths.pdf'); plt.close()
# Tree plotter
def parse_newick(s):
 s=s.strip().rstrip(';'); i=[0]
 def parse():
  if s[i[0]]=='(':
   i[0]+=1; ch=[]
   while True:
    ch.append(parse())
    if s[i[0]]==',': i[0]+=1; continue
    if s[i[0]]==')': i[0]+=1; break
   node={'children':ch,'name':'','len':0.0}
  else:
   m=re.match(r'[A-Za-z0-9_|.\-]+',s[i[0]:]); node={'children':[],'name':m.group(),'len':0.0}; i[0]+=len(m.group())
  m=re.match(r'[0-9.]+',s[i[0]:])
  if m and node['children']: i[0]+=len(m.group())
  if i[0]<len(s) and s[i[0]]==':':
   i[0]+=1; m=re.match(r'[0-9.eE+-]+',s[i[0]:]); node['len']=float(m.group()); i[0]+=len(m.group())
  return node
 return parse()
def plot_tree(path,out,title,highlight):
 root=parse_newick(open(path).read())
 tips=[]
 def collect(n):
  if not n['children']: tips.append(n)
  for c in n['children']: collect(c)
 collect(root)
 y={id(t):i for i,t in enumerate(tips)}
 fig,ax=plt.subplots(figsize=(10,max(4,len(tips)*0.16)))
 def draw(n,x):
  if not n['children']:
   yy=y[id(n)]; col=highlight(n['name'])
   ax.text(x+0.02,yy,n['name'],va='center',fontsize=6.5,color=col,weight='bold' if col!='black' else 'normal')
   return yy
  ys=[draw(c,x+c['len']) for c in n['children']]
  yy=np.mean(ys)
  for c,cy in zip(n['children'],ys):
   ax.plot([x,x+c['len']],[cy,cy],color='#666666',lw=0.7)
   ax.plot([x,x],[cy,yy],color='#666666',lw=0.7)
  return yy
 draw(root,0)
 ax.set_ylim(len(tips)-0.5,-0.5); ax.set_yticks([]); ax.set_xlabel('substitutions/site'); ax.set_title(title,fontsize=11)
 for sp in ['top','right','left']: ax.spines[sp].set_visible(False)
 plt.tight_layout(); plt.savefig(base/f'figures/{out}.png',dpi=300); plt.savefig(base/f'figures/{out}.pdf'); plt.close()
def hl1(name):
 if name.startswith('OG0007351') and 'Hydrurus' not in name and 'Phaeodactylum' not in name: return '#c0392b'
 if name.startswith('OG0007351'): return '#e67e22'
 if name.startswith('OG0007785'): return '#2471a3'
 if name.startswith('OG0006854'): return '#7d3c98'
 if name.startswith('REF_'): return '#229954'
 return 'black'
plot_tree(base/'trees/PF04116_plus_known.treefile','fig3_pf04116_tree','PF04116 family + known VDE/VDL/ZEP refs (red=brown OG0007351, orange=Hyd/Phaeo OG0007351, blue=OG0007785, purple=OG0006854)',hl1)
def hl2(name):
 return '#c0392b' if 'Pseudo' in name else ('#2471a3' if 'Sargassum' in name else 'black')
plot_tree(base/'trees/OG0000809_recon.treefile','fig4_og0000809_tree','OG0000809 CYP5161-like copies (red=Pseudo-nitzschia, blue=Sargassum)',hl2)
print('figures done')
