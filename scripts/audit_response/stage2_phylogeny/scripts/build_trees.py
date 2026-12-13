#!/usr/bin/env python3
import csv, os, re
BASE=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin')
A=f'{BASE}/audit_response'
def read_fa(p):
    d={};h={};n=None
    for l in open(p):
        if l.startswith('>'): n=l[1:].split()[0]; d[n]=''; h[n]=l[1:].strip()
        elif n: d[n]+=l.strip()
    return d,h
proteome,_=read_fa(f'{A}/scratch/b17_schizo_proteome.faa')
sprot,sprot_h=read_fa(f'{A}/scratch/sprot.faa')
def sprot_seq(acc):
    for k,v in sprot.items():
        if k.split('|')[1]==acc: return v,sprot_h[k]
    raise KeyError(acc)
def best_subjects(tsv):
    best={}
    for r in csv.reader(open(tsv),delimiter='\t'):
        if r[1] not in best or float(r[7])>float(best[r[1]][7]): best[r[1]]=r
    return best

# ---- OG0010211 ----
best=best_subjects(f'{A}/stage2_phylogeny/results/OG0010211_diamond_b17schizo.tsv')
ext,_=read_fa(f'{A}/stage1_schizocladia/seqs/brown_extended.faa')
sch,_=read_fa(f'{A}/stage1_schizocladia/seqs/schizocladia_CAN0418357.1.faa')
cand_ids={'Ectocarpus_siliculosus|Ectocarpus_siliculosus__10082','Ectocarpus_sp|Ectocarpus_sp__7095',
'Saccharina_japonica|Saccharina_japonica__9378','Saccharina_sculpera|Saccharina_sculpera__6283',
'Sargassum_hemiphyllum|Sargassum_hemiphyllum__5321','Undaria_pinnatifida|Undaria_pinnatifida__4609',
'Schizocladia_ischiensis|CAN0418357.1'}
rows=[]; seqs={}
# candidates: extended (Ect sp identical to siliculosus extended -> keep both? identical seqs cause zero branch; keep siliculosus only, note)
for k,v in ext.items():
    sp=k.split('|')[1]
    if sp=='Ectocarpus_sp': continue
    label=f'CAND_OG0010211|{sp}'
    seqs[label]=v; rows.append(dict(label=label,category='candidate_extended',species=sp,length=len(v),best_bits='',best_pident='',source='miniprot Schizocladia-query locus reconstruction (stage1)'))
seqs['CAND_OG0010211|Schizocladia_ischiensis']=sch['CAN0418357.1']
rows.append(dict(label='CAND_OG0010211|Schizocladia_ischiensis',category='candidate',species='Schizocladia_ischiensis',length=489,best_bits=949,best_pident=100,source='CAN0418357.1 annotation'))
for sid,r in sorted(best.items(),key=lambda x:-float(x[1][7])):
    if sid in cand_ids: continue
    s=proteome[sid]
    if len(s)<250 or float(r[7])<55: continue
    label='PARA|'+sid
    seqs[label]=s
    rows.append(dict(label=label,category='paralog_diamond',species=sid.split('|')[0],length=len(s),best_bits=r[7],best_pident=r[2],source=f'DIAMOND very-sensitive e<=1e-5 best vs {r[0]}'))
refs0211=[('Q3S8R0','OXYE_6-methylpretetramide_4-monooxygenase'),('A0A0K2JKU1','AHBM_creL_3-amino-4-hydroxybenzoate_2-monooxygenase'),
('Q88FY2','NicC_6-hydroxynicotinate_3-monooxygenase'),('B6HN76','SorC_FAD-monooxygenase'),('A7KS54','OnpA_2-nitrophenol_2-monooxygenase'),
('Q9Y2Z9','COQ6_human_ubiquinone_monooxygenase'),('P53318','COQ6_yeast'),('P25534','UbiH_Ecoli_2-octaprenyl-6-methoxyphenol_hydroxylase'),
('Q6F6Y2','HpxO_urate_hydroxylase'),('Q01911','TetX_flavin_mooxygenase'),('Q96375','ABA2_zeaxanthin_epoxidase_capsicum')]
for acc,name in refs0211:
    v,h=sprot_seq(acc); label=f'REF|{name}|{acc}'
    seqs[label]=v; rows.append(dict(label=label,category='known_function_ref',species='',length=len(v),best_bits='',best_pident='',source=f'UniProt Swiss-Prot {h}'))
with open(f'{A}/stage2_phylogeny/seqs/OG0010211_tree_input.faa','w') as f:
    for k,v in seqs.items(): f.write(f'>{k}\n{v}\n')
with open(f'{A}/stage2_phylogeny/results/OG0010211_tree_taxa.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print('OG0010211 taxa',len(seqs))

# ---- OG0012280 ----
best=best_subjects(f'{A}/stage2_phylogeny/results/OG0012280_diamond_b17schizo.tsv')
queries,_=read_fa(f'{BASE}/partner_search/replicate/queries/OG0012280_queries.faa')
rows=[];seqs={}
for k,v in queries.items():
    sp=k.split('|')[1].rsplit('__',1)[0]
    if sp=='Ectocarpus_sp': continue
    label=f'CAND_OG0012280|{sp}'
    seqs[label]=v; rows.append(dict(label=label,category='candidate',species=sp,length=len(v),best_bits='',best_pident='',source='locus reconstruction (stage5 queries)'))
sch2,_=read_fa(f'{BASE}/partner_search/replicate/seqs/Schizocladia_ischiensis_candidate_proteins_annotated.faa')
seqs['CAND_OG0012280|Schizocladia_ischiensis']=sch2['CAM9596989.1']
rows.append(dict(label='CAND_OG0012280|Schizocladia_ischiensis',category='candidate',species='Schizocladia_ischiensis',length=369,best_bits=273,best_pident=42.3,source='CAM9596989.1 annotation'))
cand2280={r[1] for r in best.values() if float(r[7])>=200}
for sid,r in sorted(best.items(),key=lambda x:-float(x[1][7])):
    if sid in cand2280: continue
    s=proteome[sid]
    if len(s)<200: continue
    label='PARA|'+sid; seqs[label]=s
    rows.append(dict(label=label,category='paralog_diamond',species=sid.split('|')[0],length=len(s),best_bits=r[7],best_pident=r[2],source=f'DIAMOND very-sensitive e<=1e-5 best vs {r[0]}'))
# Sargassum HMM 2OGs (stage3) - ensure alternative paralogs represented even if below diamond cutoff
sarg,_=read_fa(f'{A}/stage3_sargassum/seqs/sargassum_2og_proteome.faa')
for k,v in sarg.items():
    label=f'SARG2OG|Sargassum_hemiphyllum|{k}'
    if label in seqs: continue
    seqs[label]=v; rows.append(dict(label=label,category='sargassum_2OG_HMM',species='Sargassum_hemiphyllum',length=len(v),best_bits='',best_pident='',source='PF03171/PF14226 HMM GA hit in predicted proteome (stage3)'))
# brown HMM 2OGs other than candidate loci
brown_sp=['Ectocarpus_siliculosus','Saccharina_japonica','Saccharina_sculpera','Undaria_pinnatifida']
hmm_ids=set()
for l in open(f'{A}/stage2_phylogeny/results/hmm_2OG_b17schizo.domtbl'):
    if not l.startswith('#'): hmm_ids.add(l.split()[0])
for sid in sorted(hmm_ids):
    sp=sid.split('|')[0]
    if sp not in brown_sp: continue
    if sid in cand2280: continue
    s=proteome[sid]
    if len(s)<200: continue
    label='BROWN2OG|'+sid
    if label in seqs: continue
    seqs[label]=s; rows.append(dict(label=label,category='brown_2OG_HMM',species=sp,length=len(s),best_bits='',best_pident='',source='PF03171/PF14226 HMM GA hit'))
refs2280=[('Q93VC3','ANS1_leucoanthocyanidin_dioxygenase_rice'),('Q7XM21','F3H1_flavanone_3-dioxygenase_rice'),
('Q96330','FLS1_flavonol_synthase_arabidopsis'),('Q8LEA2','GA2OX1_gibberellin_2beta-dioxygenase_arabidopsis')]
for acc,name in refs2280:
    v,h=sprot_seq(acc); label=f'REF|{name}|{acc}'
    seqs[label]=v; rows.append(dict(label=label,category='known_function_ref',species='',length=len(v),best_bits='',best_pident='',source=f'UniProt Swiss-Prot {h}'))
with open(f'{A}/stage2_phylogeny/seqs/OG0012280_tree_input.faa','w') as f:
    for k,v in seqs.items(): f.write(f'>{k}\n{v}\n')
with open(f'{A}/stage2_phylogeny/results/OG0012280_tree_taxa.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print('OG0012280 taxa',len(seqs))
