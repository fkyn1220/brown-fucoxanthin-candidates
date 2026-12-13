import sys, collections, random, subprocess
sys.path.insert(0,'audit_response/stage4_background/scripts')
from common import *
# Site-weighted model: mutation probability inversely related to conservation
# across brown(+Schizocladia) members, from existing alignments.
# OG0010211: stage1 brown_plus_schizo_aln.faa ; OG0012280: stage2 aln (candidate rows only)
def load_aln(path,prefixes):
    seqs=load_seqs(path)
    return [v for k,v in seqs.items() if any(k.startswith(p) for p in prefixes)]
aln10211=load_aln(f'{BASE}/audit_response/stage5_sensitivity/seqs/OG0010211_extended_plus_schizo_aln.faa',['OG0010211ext','CAN0418357'])
print('aln10211 rows',len(aln10211),[len(x) for x in aln10211])
seqs_ext=load_seqs(f'{BASE}/audit_response/stage1_schizocladia/seqs/brown_extended.faa')
q10211=seqs_ext['OG0010211ext|Ectocarpus_siliculosus']
recon=load_seqs(f'{BASE}/locus_reprediction/seqs/reconstructed.faa')
q12280=recon['OG0012280|Ectocarpus_siliculosus__5679|recon']
aln12280=load_aln(f'{BASE}/audit_response/stage2_phylogeny/seqs/OG0012280_aln.faa',['CAND_OG0012280'])
print('aln12280 rows',len(aln12280),[len(x) for x in aln12280])
def site_weights(aln,query):
    # map query positions to alignment columns (query = first matching row approx: find row with max identity ungapped)
    best=None;bestid=-1
    for row in aln:
        ung=row.replace('-','')
        ident=sum(1 for a,b in zip(ung,query) if a==b)/max(len(query),1)
        if ident>bestid: bestid=ident;best=row
    print('best aln row identity to query',round(bestid,3))
    weights=[]; 
    for col in range(len(best)):
        if best[col]=='-': continue
        residues=[r[col] for r in aln if r[col]!='-']
        cons=max(collections.Counter(residues).values())/len(residues) if residues else 0
        # conserved sites mutate rarely
        weights.append(0.05 if cons>=0.99 else 0.2 if cons>=0.8 else 0.6 if cons>=0.6 else 1.0)
    # pad/truncate to query length
    if len(weights)<len(query): weights+= [1.0]*(len(query)-len(weights))
    return weights[:len(query)]
targets={'OG0010211':(q10211,f'{BASE}/locus_reprediction/genome_regions/OG0010211_Ectocarpus_siliculosus__10082.fa',site_weights(aln10211,q10211)),
         'OG0012280':(q12280,f'{BASE}/locus_reprediction/genome_regions/OG0012280_Ectocarpus_siliculosus__5679.fa',site_weights(aln12280,q12280))}
AA='ACDEFGHIKLMNPQRSTVWY'
GROUPS=['AILMV','FYW','ST','NQ','DE','KRH','GP','C']
group_of={a:g for g in GROUPS for a in g}
rng=random.Random(20261213)
levels=[0.6,0.5,0.45,0.4,0.35,0.3,0.25,0.2]
queries=[]
for og,(seq,target,weights) in targets.items():
    for lev in levels:
        for rep in range(20):
            nmut=round((1-lev)*len(seq))
            # weighted sampling without replacement (Efraimidis-Spirakis)
            keys=[(rng.random()**(1.0/w),i) for i,w in enumerate(weights)]
            pos=[i for _,i in sorted(keys,reverse=True)[:nmut]]
            s=list(seq)
            for p in pos:
                orig=s[p]; g=group_of.get(orig,'')
                choices=[a for a in g if a!=orig] or [a for a in AA if a!=orig]
                s[p]=rng.choice(choices)
            mut=''.join(s)
            actual=sum(1 for a,b in zip(mut,seq) if a==b)/len(seq)
            queries.append((f'{og}|site_weighted_conservative|{lev}|{rep}',mut,og,lev,rep,round(actual,4)))
with open('audit_response/stage5_sensitivity/seqs/mutated_queries_site_weighted.faa','w') as out:
    for name,mut,*_ in queries: out.write(f'>{name}\n{mut}\n')
best={}
for og,(seq,target,weights) in targets.items():
    qpath=f'audit_response/scratch_stage456/mut_block_{og}.faa'
    with open(qpath,'w') as out:
        for name,mut,o,*_ in queries:
            if o==og: out.write(f'>{name}\n{mut}\n')
    paf=f'audit_response/stage5_sensitivity/results/miniprot_mutated_site_weighted_{og}.paf'
    with open(paf,'w') as out:
        subprocess.run([f'{BASE}/tools/env-miniprot/bin/miniprot','-t','2','--outs=0.5','--outc=0.05','-p','0.5','--trans',target,qpath],stdout=out,check=True)
    for line in open(paf):
        f=line.rstrip('\n').split('\t')
        if len(f)<12: continue
        qname,qlen,qstart,qend=f[0],int(f[1]),int(f[2]),int(f[3])
        matches,alnlen=int(f[9]),int(f[10])
        tags=dict(t.split(':',2)[::2] for t in f[12:] if t.count(':')>=2)
        AS=float(tags.get('AS',0))
        rec=dict(coverage=(qend-qstart)/qlen,identity=matches/alnlen if alnlen else 0,AS=AS)
        if qname not in best or AS>best[qname]['AS']: best[qname]=rec
rows=[]
for name,mut,og,lev,rep,actual in queries:
    b=best.get(name)
    if b is None: verdict='absent_no_hit';cov='';ident='';AS=''
    else:
        cov,ident,AS=round(b['coverage'],4),round(b['identity'],4),b['AS']
        if ident>=0.35 and cov>=0.50: verdict='strict_present_id35'
        elif ident>=0.30 and cov>=0.50: verdict='present_id30'
        elif cov>=0.20 and ident>=0.25: verdict='weak_undetectable'
        else: verdict='absent_below_weak'
    rows.append(dict(orthogroup=og,model='site_weighted_conservative',target_identity=lev,rep=rep,
        actual_identity_to_original=actual,best_coverage=cov,best_identity=ident,best_AS=AS,verdict=verdict))
write_csv('audit_response/stage5_sensitivity/results/divergence_simulation_site_weighted_replicates.csv',rows)
summ=[]
for og in targets:
    for lev in levels:
        sub=[r for r in rows if r['orthogroup']==og and r['target_identity']==lev]
        c=collections.Counter(r['verdict'] for r in sub)
        summ.append(dict(orthogroup=og,model='site_weighted_conservative',target_identity=lev,n=len(sub),
            n_strict_id35=c['strict_present_id35'],n_present_id30=c['strict_present_id35']+c['present_id30'],
            n_weak=c['weak_undetectable'],n_absent=c['absent_no_hit']+c['absent_below_weak']))
        print(summ[-1])
write_csv('audit_response/stage5_sensitivity/results/divergence_simulation_site_weighted_summary.csv',summ)
