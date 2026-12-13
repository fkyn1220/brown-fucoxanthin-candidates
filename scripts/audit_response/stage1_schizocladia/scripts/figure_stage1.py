#!/usr/bin/env python3
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrow
import os
OUT=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/audit_response/stage1_schizocladia')
fig,axes=plt.subplots(3,1,figsize=(11,6.2),gridspec_kw=dict(height_ratios=[1,1.2,1.2],hspace=0.55))
# Panel A gene model Schizocladia minus strand, genomic coords kb
ax=axes[0]
exons=[(148195,148412),(147799,147964),(145920,146063),(144176,144278),(142606,142754),(141706,141797),(139222,139315),(137979,138152),(137067,137186),(135680,135889)]
ax.set_xlim(134.5,149.0); ax.set_ylim(0,1); ax.set_yticks([])
ax.set_xlabel('CAXNBR020000107.1 coordinate (kb)'); ax.set_title('A  Schizocladia ischiensis PHAE_SISC_107.1903.1 (CAN0418357.1, 489 aa), minus strand, 10 CDS exons',loc='left',fontsize=10)
ax.plot([134.875,148.496],[0.5,0.5],color='0.4',lw=1)
for a,b in exons: ax.add_patch(Rectangle((a/1000,0.32),(b-a)/1000,0.36,color='#2c7fb8'))
ax.annotate('',xy=(135.0,0.85),xytext=(148.4,0.85),arrowprops=dict(arrowstyle='->',color='0.3'))
ax.text(141.7,0.9,'transcription',ha='center',fontsize=8,color='0.3')
ax.add_patch(Rectangle((137.187,0.05),(137.844-137.187),0.18,color='#fdae61'))
ax.text(137.5,0.08,'1904 (+, intronic)',fontsize=6.5,ha='center')
# Panel B domain architecture
ax=axes[1]; ax.set_xlim(0,510); ax.set_ylim(0,4.2); ax.set_yticks([])
ax.set_xlabel('amino-acid position'); ax.set_title('B  Domain architecture: Schizocladia full-length vs brown extended vs brown annotated core',loc='left',fontsize=10)
def bar(y,start,end,color,label):
    ax.add_patch(Rectangle((start,y-0.28),end-start,0.56,color=color,alpha=0.9))
    ax.text(end+6,y,label,va='center',fontsize=8)
# Schizo
bar(3.4,1,489,'#bdbdbd','')
bar(3.4,66,235,'#2c7fb8','PF01494 ali 66-235 (hmm 2-168)')
bar(3.4,357,413,'#41b6c4','PF01494 ali 357-413 (hmm 287-340)')
ax.plot([72,77],[3.85,3.85],color='red',lw=3); ax.text(72,3.95,'GxGxxG 72-77',fontsize=7,color='red')
ax.text(2,3.4,'Schizo 489',fontsize=8,va='center',weight='bold')
ax.plot([91,426],[3.05,3.05],color='purple',lw=2); ax.text(250,2.82,'CDD UbiH 91-426',fontsize=7,ha='center',color='purple')
# Ect extended offset to align core: extended 408, GxGxxG 56; draw own coords
bar(2.0,1,408,'#bdbdbd','')
bar(2.0,52,364,'#2c7fb8','PF01494 ali 52-364 (hmm 4-317)')
ax.plot([56,61],[2.45,2.45],color='red',lw=3); ax.text(56,2.55,'GxGxxG 56-61',fontsize=7,color='red')
ax.text(2,2.0,'Ectocarpus ext. 408',fontsize=8,va='center',weight='bold')
# annotated core
bar(0.9,1,272,'#bdbdbd','')
bar(0.9,18,229,'#fdae61','PF01494 ali 18-229 (hmm 101-318), no GxGxxG')
ax.text(2,0.9,'Ectocarpus annot. 272',fontsize=8,va='center',weight='bold')
# Panel C brown extended lengths + GxGxxG
ax=axes[2]
sp=['Ectocarpus\nsiliculosus','Ectocarpus\nsp.','Saccharina\njaponica','Saccharina\nsculpera','Undaria\npinnatifida','Sargassum\nhemiphyllum','Schizocladia\nischiensis']
ext=[408,408,384,386,404,364,489]; core=[272,272,272,272,272,276,None]
x=range(len(sp))
ax.bar([i-0.2 for i in x],ext,width=0.4,color='#2c7fb8',label='extended reconstruction')
ax.bar([i+0.2 for i in x],[c or 0 for c in core],width=0.4,color='#fdae61',label='previous core/annotation')
for i,v in enumerate(ext): ax.text(i-0.2,v+8,str(v),ha='center',fontsize=8)
ax.set_xticks(list(x)); ax.set_xticklabels(sp,fontsize=8); ax.set_ylabel('length (aa)')
ax.set_title('C  OG0010211 length: extended locus reconstruction (all with GxGxxG) vs previous core',loc='left',fontsize=10)
ax.legend(fontsize=8,frameon=False); ax.set_ylim(0,560)
for fmt in ['png','pdf']:
    fig.savefig(f'{OUT}/figures/fig_stage1_gene_model_domain.{fmt}',dpi=300,bbox_inches='tight')
print('done')
