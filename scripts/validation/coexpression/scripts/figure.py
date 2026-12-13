import csv, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
rows=list(csv.DictReader(open('expression_target_genes.csv')))
genes=['OG0010211','OG0012280','VDL1','XACT','ZEP2','VDE','PSY','PDS','ZDS','LCYB','VDR']
def get(ds):
    samples=[]; mat=[]
    for g in genes:
        r=[x for x in rows if x['gene']==g and x['dataset']==ds]
        samples=[x['sample'] for x in r]; mat.append([float(x['tpm']) for x in r])
    return samples,np.array(mat)
fig,axes=plt.subplots(1,3,figsize=(13,4.6),gridspec_kw={'width_ratios':[1.5,0.8,1.1]})
for ax,ds,title in [(axes[0],'GSE146359+GSE146366_GA_vs_pSP','GA vs pSP (n=8)'),(axes[1],'GSE160087_Female_vs_Male_GA','Female vs Male GA (n=4)')]:
    samples,mat=get(ds); log=np.log2(mat+1)
    z=(log-log.mean(axis=1,keepdims=True))/(log.std(axis=1,ddof=1,keepdims=True)+1e-9)
    z[~np.isfinite(z)]=0
    im=ax.imshow(z,aspect='auto',cmap='RdBu_r',vmin=-1.6,vmax=1.6)
    ax.set_xticks(range(len(samples))); ax.set_xticklabels(samples,rotation=45,ha='right',fontsize=7)
    ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes,fontsize=8)
    ax.set_title(title,fontsize=10)
    for i in range(len(genes)):
        for j in range(len(samples)):
            ax.text(j,i,f"{mat[i,j]:.0f}",ha='center',va='center',fontsize=5.5,color='black')
fig.colorbar(im,ax=axes[1],shrink=0.8,label='z of log2(TPM+1)')
# rho lollipop n8
corr=list(csv.DictReader(open('correlations.csv')))
ax=axes[2]
labels=[]; vals=[]
for g in genes:
    r=[x for x in corr if x['dataset']=='GA_vs_pSP_n8' and x['gene']==g and x['vs_gene']=='PATHWAY_COMPOSITE_VDL1_XACT_ZEP2'][0]
    labels.append(g); vals.append(float(r['spearman_rho']))
y=np.arange(len(genes))[::-1]
colors=['tab:red' if g.startswith('OG') else 'tab:gray' for g in genes]
ax.hlines(y,0,vals,color=colors); ax.plot(vals,y,'o',color='black',ms=4)
ax.set_yticks(y); ax.set_yticklabels(labels,fontsize=8); ax.axvline(0,color='black',lw=0.8)
ax.set_xlabel('Spearman rho vs pathway composite (n=8)'); ax.set_xlim(-0.4,1.05); ax.grid(axis='x',alpha=0.3)
ax.set_title('Coexpression with pathway composite',fontsize=10)
fig.tight_layout()
fig.savefig('figures/coexpression_figure.png',dpi=300)
fig.savefig('figures/coexpression_figure.pdf')
print('done')
