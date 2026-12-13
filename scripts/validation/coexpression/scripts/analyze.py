import gzip, csv, math, itertools, statistics
import numpy as np
from scipy import stats

GENES=[
 # name, role, V1 protein, locus_tag, Ec id, mapping evidence
 ('OG0010211','candidate_main','CBN74164.1','Esi_0013_0082','Ec-00_001320','internal CDS exon lengths 154,117,145 exact unique; neighbors Ec-00_001310/001340 sequential'),
 ('OG0012280','candidate_second','CBJ31178.1','Esi_0237_0017','Ec-07_002550','CDS exon run 108,136,149,168,105 exact unique; neighbors Ec-07_002540/002560 sequential'),
 ('VDL1','pathway','CBJ31191.1','Esi_0238_0012','Ec-03_002990','CDS exon run 108,114,66,221,157,107,208 exact (7/8; first exon extended in V2)'),
 ('XACT','pathway','CBJ25755.1','Esi_0008_0226','Ec-01_010910','all 5 CDS exon lengths exact 198,776,354,145,207; block inverted in V2'),
 ('ZEP2','pathway','CBJ27312.1','Esi_0065_0092','Ec-22_000820','internal CDS exon run 10 exact; neighbors sequential'),
 ('VDE','pathway_related','CBJ26509.1','Esi_0034_0063','Ec-24_003580','CDS exon run 9 exact (154..33)'),
 ('PSY','upstream','CBJ31337.1','Esi_0244_0045','Ec-04_002810','CDS exon run 10 exact'),
 ('PDS','upstream','CBN77338.1','Esi_0053_0003','Ec-18_001850','CDS exon run 7 exact; neighbors sequential'),
 ('ZDS','upstream','CBN76924.1','Esi_0024_0038','Ec-02_004660','all 12 CDS exon lengths exact; block inverted in V2'),
 ('LCYB','upstream','CBN78004.1','Esi_0082_0007','Ec-02_005510','CDS exon run 6 exact'),
 ('VDR','pathway_related','CBJ31053.1','Esi_0231_0004','Ec-20_004860','CDS exon run 5 exact; neighbors sequential'),
]
def load_fc(path):
    genes=[]; lengths={}; counts={}
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#'): continue
            p=line.rstrip('\n').split('\t')
            if p[0]=='Geneid': samples=p[6:]; continue
            genes.append(p[0]); lengths[p[0]]=int(p[5]); counts[p[0]]=[float(x) for x in p[6:]]
    return genes,lengths,counts,samples
g1,len1,c1,s1=load_fc('data/GSE146359_featureCounts_output_rmdup_batch1.txt.gz')
g2,len2,c2,s2=load_fc('data/GSE146366_featureCounts_output_rmdup_batch2.txt.gz')
g3,len3,c3,s3=load_fc('data/GSE160087_FeatureCount_Male-Female_Gueno-et-al.tab.gz')
print('genes',len(g1),len(g2),len(g3),'samples',s1,s2,s3)
# Dataset A: GA/SP 8 samples
samplesA=['GA_b1_r1','GA_b1_r2','pSP_b1_r1','pSP_b1_r2','GA_b2_r1','GA_b2_r2','pSP_b2_r1','pSP_b2_r2']
genesA=sorted(set(g1)&set(g2))
countsA={g:c1[g]+c2[g] for g in genesA}; lengthsA={g:len1[g] for g in genesA}
# Dataset B: F/M 4
samplesB=['Female_r1','Female_r2','Male_r1','Male_r2']
genesB=sorted(set(g3)&set(g1)); countsB={g:c3[g] for g in genesB}; lengthsB={g:len1[g] for g in genesB}  # exon-union length from batch file
def tpm(counts,lengths,genes,ns):
    rate={g:[counts[g][i]/lengths[g] for i in range(ns)] for g in genes}
    tot=[sum(rate[g][i] for g in genes) for i in range(ns)]
    return {g:[rate[g][i]/tot[i]*1e6 for i in range(ns)] for g in genes}
tpmA=tpm(countsA,lengthsA,genesA,8); tpmB=tpm(countsB,lengthsB,genesB,4)
# write expression table for target genes
with open('expression_target_genes.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['gene','role','v1_protein','locus_tag','ec_id','dataset','sample','count','tpm','exon_union_length'])
    for name,role,pid,loc,ec,ev in GENES:
        for ds,samples,counts,tp in [('GSE146359+GSE146366_GA_vs_pSP',samplesA,countsA,tpmA),('GSE160087_Female_vs_Male_GA',samplesB,countsB,tpmB)]:
            for i,s in enumerate(samples):
                w.writerow([name,role,pid,loc,ec,ds,s,int(counts[ec][i]),round(tp[ec][i],3),len1[ec]])
with open('id_mapping.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['gene','role','v1_protein','locus_tag','ec_id_v2','mapping_evidence'])
    for r in GENES: w.writerow(r)
def spearman_p(x,y):
    x=np.array(x,float); y=np.array(y,float)
    rx=stats.rankdata(x); ry=stats.rankdata(y)
    if np.std(rx)==0 or np.std(ry)==0: return float('nan'),float('nan')
    rho=np.corrcoef(rx,ry)[0,1]
    # exact permutation over indices (ties: duplicate rank vectors counted with multiplicity, standard)
    perms=np.array(list(itertools.permutations(range(len(y)))))
    ry_perm=ry[perms]
    rx_c=rx-rx.mean(); ry_c=ry_perm-ry.mean()
    rhos=ry_c@rx_c/np.sqrt((ry_c**2).sum(axis=1)*(rx_c**2).sum())
    p=float((np.abs(rhos)>=abs(rho)-1e-12).mean())
    return float(rho),p
rows=[]
for ds,samples,tp,genes in [('GA_vs_pSP_n8',samplesA,tpmA,genesA),('Female_vs_Male_n4',samplesB,tpmB,genesB)]:
    log={g:np.log2(np.array(tp[g])+1) for g in genes}
    # pathway composite: mean z of VDL1,XACT,ZEP2 logTPM
    path=[ec for name,role,pid,loc,ec,ev in GENES if name in ('VDL1','XACT','ZEP2')]
    def z(v): 
        v=np.array(v,float); return (v-v.mean())/(v.std(ddof=1) if v.std(ddof=1)>0 else 1)
    comp=np.mean([z(log[ec]) for ec in path],axis=0)
    # genome-wide background rho vs composite (genes mean TPM>=1)
    bg=[]
    for g in genes:
        if np.mean(tp[g])>=1 and np.std(log[g])>0:
            r=stats.spearmanr(log[g],comp).statistic
            if not np.isnan(r): bg.append(r)
    bg=np.array(bg)
    print(ds,'background genes meanTPM>=1',len(bg),'median rho',np.median(bg))
    for name,role,pid,loc,ec,ev in GENES:
        for other_name,other_ec in [(n,e) for n,ro,p,l,e,ev2 in GENES if n!=name]+[('PATHWAY_COMPOSITE_VDL1_XACT_ZEP2',None)]:
            y=comp if other_ec is None else log[other_ec]
            rho,p=spearman_p(log[ec],list(y))
            pear=stats.pearsonr(log[ec],y).statistic if np.std(log[ec])>0 and np.std(y)>0 else float('nan')
            pct=float((bg<rho).mean()*100) if other_ec is None else ''
            rows.append([ds,name,ec,other_name,other_ec or '',len(samples),round(float(rho),4),round(float(p),4),round(float(pear),4),round(pct,1) if pct!='' else '',len(bg) if other_ec is None else ''])
with open('correlations.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['dataset','gene','ec_id','vs_gene','vs_ec_id','n','spearman_rho','exact_perm_p_two_sided','pearson_r_log2tpm1','percentile_vs_genomewide_background','background_n'])
    w.writerows(rows)
# summary per gene: mean TPM by condition, log2FC
with open('expression_summary.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['gene','ec_id','mean_tpm_GA_n4','mean_tpm_pSP_n4','log2FC_pSP_vs_GA','mean_tpm_FemaleGA_n2','mean_tpm_MaleGA_n2','log2FC_Male_vs_Female','mean_count_GA_pSP','mean_count_F_M'])
    for name,role,pid,loc,ec,ev in GENES:
        ga=np.mean(tpmA[ec][:2]+tpmA[ec][4:6]); sp=np.mean(tpmA[ec][2:4]+tpmA[ec][6:8])
        fe=np.mean(tpmB[ec][:2]); ma=np.mean(tpmB[ec][2:])
        w.writerow([name,ec,round(ga,2),round(sp,2),round(math.log2((sp+1)/(ga+1)),3),round(fe,2),round(ma,2),round(math.log2((ma+1)/(fe+1)),3),round(np.mean(countsA[ec]),1),round(np.mean(countsB[ec]),1)])
for r in rows:
    if r[1] in ('OG0010211','OG0012280') and (r[3] in ('VDL1','XACT','ZEP2','PATHWAY_COMPOSITE_VDL1_XACT_ZEP2','PSY','PDS')):
        print(r)
print(open('expression_summary.csv').read())
