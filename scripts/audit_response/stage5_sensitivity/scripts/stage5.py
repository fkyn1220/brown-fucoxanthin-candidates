import sys, collections, random, subprocess, re
sys.path.insert(0,'audit_response/stage4_background/scripts')
from common import *
prof=load_profiles()
# ---------- 5a LOO / exclusion sensitivity ----------
def counts(r,exclude):
    b=sum(1 for sp in BROWN if sp not in exclude and int(r[f'cnt_{sp}'])>0)
    a=sum(1 for sp in AONLY if sp not in exclude and int(r[f'cnt_{sp}'])>0)
    o=sum(1 for sp in OUTSIDE if sp not in exclude and int(r[f'cnt_{sp}'])>0)
    nb=len([sp for sp in BROWN if sp not in exclude]); na=len([sp for sp in AONLY if sp not in exclude]); no=len([sp for sp in OUTSIDE if sp not in exclude])
    return b,nb,a,na,o,no
def scenario(name,exclude):
    strict=0; relaxed=0; strict_hyd=0
    for r in prof:
        b,nb,a,na,o,no=counts(r,exclude)
        if b==nb and a==0 and o==0:
            strict+=1
            if r['hydrurus'] and 'Hydrurus_foetidus' not in exclude: strict_hyd+=1
        if b>=nb-1 and a<=1 and o<=1: relaxed+=1
    cand={}
    for og in ['OG0010211','OG0012280','OG0012791','OG0009445']:
        r=[x for x in prof if x['orthogroup']==og][0]
        b,nb,a,na,o,no=counts(r,exclude)
        cand[og]=f'brown{b}/{nb} A{a}/{na} out{o}/{no} Hyd{r["hydrurus"]}'
    return dict(scenario=name,excluded=';'.join(sorted(exclude)),strict_n=strict,strict_hyd_n=strict_hyd,relaxed_n=relaxed,**cand)
scenarios=[scenario('baseline_B17',set())]
for sp in SPECIES:
    scenarios.append(scenario(f'LOO_{sp}',{sp}))
scenarios.append(scenario('exclude_S_sculpera_any83',{'Saccharina_sculpera'}))
scenarios.append(scenario('exclude_Pelagomonas_pred57',{'Pelagomonas_calceolata'}))
scenarios.append(scenario('exclude_both_lowqual',{'Saccharina_sculpera','Pelagomonas_calceolata'}))
# gene50<0.6 from b17_summary (E.siliculosus excluded from set because annotation used as main)
b17={r['key']:r for r in csv.DictReader(open(f'{BASE}/gene_prediction/b17/b17_summary.csv'))}
low50=[sp for sp in SPECIES if float(b17[sp]['recovered_gene50_frac'])<0.6 and sp!='Ectocarpus_siliculosus']
scenarios.append(scenario('exclude_gene50_lt0.6_excl_Esil_annotation',set(low50)))
low50b=[sp for sp in SPECIES if float(b17[sp]['recovered_gene50_frac'])<=0.611 and sp!='Ectocarpus_siliculosus']
scenarios.append(scenario('exclude_gene50_le0.611_excl_Esil',set(low50b)))
# negative-side only low quality (absence weight): Pelagomonas + Microchloropsis + Nannochloropsis
scenarios.append(scenario('exclude_neg_lowqual_Pelag_Micro_Nanno',{'Pelagomonas_calceolata','Microchloropsis_gaditana','Nannochloropsis_oceanica'}))
write_csv('audit_response/stage5_sensitivity/results/exclusion_sensitivity.csv',scenarios)
for s in scenarios: print(s)
# species quality table
qrows=[]
for sp in SPECIES:
    r=b17[sp]
    qrows.append(dict(species=sp,role=r['role'],predicted_proteins=r['predicted_proteins'],annotation_proteins=r['annotation_proteins'],
        known_loci=r['known_loci'],recovered_any=r['recovered_any'],recovered_any_frac=r['recovered_any_frac'],
        recovered_gene50=r['recovered_gene50'],recovered_gene50_frac=r['recovered_gene50_frac']))
write_csv('audit_response/stage5_sensitivity/results/species_quality_b17.csv',qrows)
# ---------- 5c positive controls ----------
pc=[]
for r in csv.DictReader(open(f'{BASE}/validation/distribution/results/positive_controls.csv')):
    pc.append(dict(source='validation_D8_plus_Sargassum',species=r['species'],control=r['control'],
        verdict='present' if r['detected']=='True' else 'absent',best_identity=r['best_identity'],best_coverage=r['best_coverage'],best_query=r['best_query']))
for r in csv.DictReader(open(f'{BASE}/partner_search/replicate/results/screening_summary.csv')):
    if r['group'] in ('XACT','ZEP2','VDE','OG0010211','OG0012280'):
        pc.append(dict(source='replicate_5species',species=r['species'],control=r['group'],verdict=r['verdict'],
            best_identity=r['best_identity'],best_coverage=r['best_coverage'],best_query=r['best_query']))
write_csv('audit_response/stage5_sensitivity/results/positive_controls_by_species.csv',pc)
for src in ['validation_D8_plus_Sargassum','replicate_5species']:
    for ctrl in sorted(set(x['control'] for x in pc if x['source']==src)):
        sub=[x for x in pc if x['source']==src and x['control']==ctrl]
        ids=[float(x['best_identity']) for x in sub if x['best_identity']]
        print(src,ctrl,collections.Counter(x['verdict'] for x in sub),'id_range', (min(ids),max(ids)) if ids else '')
# ---------- 5b divergence simulation ----------
seqs_ext=load_seqs(f'{BASE}/audit_response/stage1_schizocladia/seqs/brown_extended.faa')
q10211=seqs_ext['OG0010211ext|Ectocarpus_siliculosus']
recon=load_seqs(f'{BASE}/locus_reprediction/seqs/reconstructed.faa')
q12280=recon['OG0012280|Ectocarpus_siliculosus__5679|recon']
targets={'OG0010211':(q10211,f'{BASE}/locus_reprediction/genome_regions/OG0010211_Ectocarpus_siliculosus__10082.fa'),
         'OG0012280':(q12280,f'{BASE}/locus_reprediction/genome_regions/OG0012280_Ectocarpus_siliculosus__5679.fa')}
AA='ACDEFGHIKLMNPQRSTVWY'
GROUPS=['AILMV','FYW','ST','NQ','DE','KRH','GP','C']
group_of={}
for g in GROUPS:
    for a in g: group_of[a]=g
rng=random.Random(20261212)
levels=[1.0,0.6,0.5,0.45,0.4,0.35,0.3,0.25,0.2]
REPS=20
queries=[]  # (name,seq,og,model,level,rep)
for og,(seq,_) in targets.items():
    for model in ['uniform','conservative']:
        for lev in levels:
            reps=1 if lev==1.0 else REPS
            for rep in range(reps):
                if lev==1.0:
                    mut=seq
                else:
                    nmut=round((1-lev)*len(seq))
                    pos=rng.sample(range(len(seq)),nmut)
                    s=list(seq)
                    for p in pos:
                        orig=s[p]
                        if model=='uniform':
                            choices=[a for a in AA if a!=orig]
                        else:
                            g=group_of.get(orig,'')
                            choices=[a for a in g if a!=orig] or [a for a in AA if a!=orig]
                        s[p]=rng.choice(choices)
                    mut=''.join(s)
                actual=sum(1 for a,b in zip(mut,seq) if a==b)/len(seq)
                name=f'{og}|{model}|{lev}|{rep}'
                queries.append((name,mut,og,model,lev,rep,round(actual,4)))
with open('audit_response/stage5_sensitivity/seqs/mutated_queries.faa','w') as out:
    for name,mut,*_ in queries: out.write(f'>{name}\n{mut}\n')
print('queries',len(queries))
# miniprot per OG target
best={}
for og,(seq,target) in targets.items():
    qpath=f'audit_response/scratch_stage456/mut_{og}.faa'
    with open(qpath,'w') as out:
        for name,mut,o,*_ in queries:
            if o==og: out.write(f'>{name}\n{mut}\n')
    paf=f'audit_response/stage5_sensitivity/results/miniprot_mutated_{og}.paf'
    with open(paf,'w') as out:
        subprocess.run([f'{BASE}/tools/env-miniprot/bin/miniprot','-t','2','--outs=0.5','--outc=0.05','-p','0.5','--trans',target,qpath],
                       stdout=out,check=True)
    for line in open(paf):
        f=line.rstrip('\n').split('\t')
        if len(f)<12: continue
        qname,qlen,qstart,qend=f[0],int(f[1]),int(f[2]),int(f[3])
        matches,alnlen=int(f[9]),int(f[10])
        tags=dict(t.split(':',2)[::2] for t in f[12:] if t.count(':')>=2)
        AS=float(tags.get('AS',0))
        rec=dict(coverage=(qend-qstart)/qlen,identity=matches/alnlen if alnlen else 0,AS=AS,aln_len=alnlen)
        if qname not in best or AS>best[qname]['AS']: best[qname]=rec
rows=[]
for name,mut,og,model,lev,rep,actual in queries:
    b=best.get(name)
    if b is None:
        verdict='absent_no_hit'; cov='';ident='';AS=''
    else:
        cov,ident,AS=round(b['coverage'],4),round(b['identity'],4),b['AS']
        if ident>=0.35 and cov>=0.50: verdict='strict_present_id35'
        elif ident>=0.30 and cov>=0.50: verdict='present_id30'
        elif cov>=0.20 and ident>=0.25: verdict='weak_undetectable'
        else: verdict='absent_below_weak'
    rows.append(dict(orthogroup=og,model=model,target_identity=lev,rep=rep,actual_identity_to_original=actual,
        best_coverage=cov,best_identity=ident,best_AS=AS,verdict=verdict))
write_csv('audit_response/stage5_sensitivity/results/divergence_simulation_replicates.csv',rows)
summ=[]
for og in targets:
    for model in ['uniform','conservative']:
        for lev in levels:
            sub=[r for r in rows if r['orthogroup']==og and r['model']==model and r['target_identity']==lev]
            c=collections.Counter(r['verdict'] for r in sub)
            summ.append(dict(orthogroup=og,model=model,target_identity=lev,n=len(sub),
                n_strict_id35=c['strict_present_id35'],n_present_id30=c['strict_present_id35']+c['present_id30'],
                n_weak=c['weak_undetectable'],n_absent=c['absent_no_hit']+c['absent_below_weak'],
                median_coverage=median([r['best_coverage'] for r in sub if r['best_coverage']!='']) if any(r['best_coverage']!='' for r in sub) else '',
                median_identity=median([r['best_identity'] for r in sub if r['best_identity']!='']) if any(r['best_identity']!='' for r in sub) else ''))
write_csv('audit_response/stage5_sensitivity/results/divergence_simulation_summary.csv',summ)
for s in summ: print(s)
