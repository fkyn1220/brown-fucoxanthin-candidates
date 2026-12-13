#!/usr/bin/env python3
"""OG0010211 partner search: map Pfam GA hits to OGs, strict candidates, distributions."""
import csv, collections, json, os, statistics
BASE = os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin')
OUT = os.path.join(BASE, 'partner_search/partner/results')
BROWN = ['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']
AONLY = ['Phaeodactylum_tricornutum','Thalassiosira_pseudonana','Fistulifera_solaris','Skeletonema_marinoi','Pseudo-nitzschia_pungens','Isochrysis_galbana','Prymnesium_parvum','Pelagomonas_calceolata']
OUTSIDE = ['Microchloropsis_gaditana','Nannochloropsis_oceanica']
SPECIES = BROWN + ['Hydrurus_foetidus'] + AONLY + OUTSIDE
ACC = {'FAD_binding_1':'PF00667','FAD_binding_5':'PF00941','BBE':'PF08031','FAD_binding_3':'PF01494',
 'FMO-like':'PF00743','NAD_binding_1':'PF00175','Pyr_redox_2':'PF07992','Pyr_redox_dim':'PF02852',
 'Pyr_redox':'PF00070','Flavin_Reduct':'PF01613','Flavodoxin_1':'PF00258','Acyl-CoA_dh_1':'PF00441',
 'Acyl-CoA_dh_M':'PF02770','FAD_binding_2':'PF00890','DAO':'PF01266','FAD_binding_6':'PF00970'}
# reductase-partner plausibility tiers (see report for rationale)
TIER = {'PF00258':'A_reductase_core','PF01613':'A_reductase_core',
 'PF00175':'B_reductase_architecture','PF00970':'B_reductase_architecture','PF00667':'B_reductase_architecture',
 'PF07992':'B_reductase_architecture','PF00070':'B_reductase_architecture','PF02852':'B_reductase_architecture',
 'PF01494':'C_oxygenase_itself','PF00743':'C_oxygenase_itself','PF08031':'C_oxygenase_itself',
 'PF01266':'C_oxygenase_itself','PF00941':'D_other_FAD_enzyme','PF00441':'D_other_FAD_enzyme',
 'PF02770':'D_other_FAD_enzyme','PF00890':'D_other_FAD_enzyme'}

def read_csv(p):
    with open(os.path.join(BASE,p)) as f: return list(csv.DictReader(f))
prof = read_csv('orthogroups/results/orthogroup_profiles.csv')
strict = read_csv('orthogroups/results/candidates_strict.csv')
strict_og = {r['orthogroup']: r['tier'] for r in strict}
prot2og = {}
for r in prof:
    for m in r['members'].split(';'):
        if m: prot2og[m] = r['orthogroup']
prof_by_og = {r['orthogroup']: r for r in prof}

# sequence lengths
lens = {}; name = None; n = 0
with open(os.path.join(BASE,'orthogroups/results/all_proteins.faa')) as f:
    for line in f:
        if line.startswith('>'):
            if name: lens[name] = n
            name = line[1:].strip().split()[0]; n = 0
        else: n += len(line.strip())
    if name: lens[name] = n

# parse domtbl (GA)
hits = []
with open(os.path.join(OUT,'all_proteins_cutga.domtbl')) as f:
    for line in f:
        if line.startswith('#') or not line.strip(): continue
        p = line.split()
        # target, acc, tlen, query, qacc, qlen, seqE, seqscore, seqbias, dom#, domof, cE, iE, domscore, dombias, hmmfrom, hmmto, alifrom, alito, envfrom, envto, acc
        hits.append(dict(protein=p[0], species=p[0].rsplit('__',1)[0], pfam_name=p[3],
            pfam_acc=ACC.get(p[3],p[4]), tier=TIER.get(ACC.get(p[3],''),'?'),
            seq_evalue=float(p[6]), seq_score=float(p[7]), dom_ievalue=float(p[12]),
            dom_score=float(p[13]), hmm_from=int(p[15]), hmm_to=int(p[16]),
            ali_from=int(p[17]), ali_to=int(p[18]), prot_len=lens.get(p[0],int(p[2])),
            orthogroup=prot2og.get(p[0],''), in_strict=strict_og.get(prot2og.get(p[0],''),'')))
with open(os.path.join(OUT,'hits_cutga_annotated.csv'),'w',newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(hits[0].keys())); w.writeheader(); w.writerows(hits)

hit_proteins = collections.defaultdict(list)
for h in hits: hit_proteins[h['protein']].append(h)
hit_ogs = collections.defaultdict(list)
for h in hits:
    if h['orthogroup']: hit_ogs[h['orthogroup']].append(h)

summary = {}
summary['n_proteins_searched'] = len(lens)
summary['n_domain_hits_GA'] = len(hits)
summary['n_proteins_with_hit'] = len(hit_proteins)
summary['n_OGs_with_hit'] = len(hit_ogs)
summary['hits_by_pfam'] = dict(collections.Counter(h['pfam_acc']+' '+h['pfam_name'] for h in hits))
summary['proteins_by_pfam'] = {k: len({h['protein'] for h in hits if h['pfam_acc']==k}) for k in sorted(set(h['pfam_acc'] for h in hits))}
summary['hits_not_in_any_OG'] = sum(1 for h in hits if not h['orthogroup'])
summary['proteins_not_in_any_OG_with_hit'] = len({h['protein'] for h in hits if not h['orthogroup']})

# strict candidates
strict_hit_ogs = sorted({h['orthogroup'] for h in hits if h['in_strict']})
summary['strict_OGs_total'] = len(strict)
summary['strict_hyd_OGs_total'] = sum(1 for r in strict if r['tier']=='strict_hyd')
summary['strict_OGs_with_any_hit'] = len(strict_hit_ogs)
summary['strict_hyd_OGs_with_any_hit'] = sum(1 for og in strict_hit_ogs if strict_og[og]=='strict_hyd')
summary['strict_hit_OG_list'] = strict_hit_ogs

def og_row(og):
    r = prof_by_og[og]; hs = hit_ogs[og]
    brown_hits = [h for h in hs if h['species'] in BROWN]
    return dict(orthogroup=og, in_strict=strict_og.get(og,''),
        n_brown=int(r['n_brown']), n_Aonly=int(r['n_Aonly']), n_outside=int(r['n_outside']),
        hydrurus=int(r['hydrurus']), n_species=int(r['n_species']), n_proteins=int(r['n_proteins']),
        median_len=int(r['median_len']), max_len=int(r['max_len']),
        pfams=';'.join(sorted({h['pfam_acc'] for h in hs})),
        pfam_tiers=';'.join(sorted({h['tier'] for h in hs})),
        n_hit_proteins=len({h['protein'] for h in hs}),
        n_brown_hit_proteins=len({h['protein'] for h in brown_hits}),
        brown_hit_species=len({h['species'] for h in brown_hits}),
        best_dom_score=max(h['dom_score'] for h in hs),
        **{f'cnt_{s}': int(r[f'cnt_{s}']) for s in SPECIES})

# all hit OGs table
rows = [og_row(og) for og in hit_ogs]
rows.sort(key=lambda x: (-x['n_brown'], x['n_Aonly']+x['n_outside'], x['orthogroup']))
with open(os.path.join(OUT,'hit_orthogroups_all.csv'),'w',newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

# distribution-matched subsets (all OGs, not only strict)
def subset(name, pred):
    sel = [r for r in rows if pred(r)]
    summary[name] = len(sel)
    summary[name+'_list'] = [r['orthogroup'] for r in sel]
    return sel
subset('hitOG_brown6_neg0', lambda r: r['n_brown']==6 and r['n_Aonly']+r['n_outside']==0)
subset('hitOG_brown5plus_neg0', lambda r: r['n_brown']>=5 and r['n_Aonly']+r['n_outside']==0)
subset('hitOG_brown5plus_neg_le2', lambda r: r['n_brown']>=5 and r['n_Aonly']+r['n_outside']<=2)
subset('hitOG_brown5plus_neg_le4', lambda r: r['n_brown']>=5 and r['n_Aonly']+r['n_outside']<=4)
# reductase-tier only
for t in ['A_reductase_core','B_reductase_architecture']:
    subset(f'hitOG_{t}_brown5plus_neg_le2', lambda r,t=t: t in r['pfam_tiers'] and r['n_brown']>=5 and r['n_Aonly']+r['n_outside']<=2)
    subset(f'hitOG_{t}_brown5plus_anyneg', lambda r,t=t: t in r['pfam_tiers'] and r['n_brown']>=5)

# candidate table: brown>=5 & neg<=4, plus all strict hits (dedup)
cand = {r['orthogroup']: r for r in rows if (r['n_brown']>=5 and r['n_Aonly']+r['n_outside']<=4) or r['in_strict']}
cand_rows = sorted(cand.values(), key=lambda x: (x['n_Aonly']+x['n_outside'], -x['n_brown'], x['orthogroup']))
with open(os.path.join(OUT,'partner_candidates_distribution_matched.csv'),'w',newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(cand_rows[0].keys())); w.writeheader(); w.writerows(cand_rows)
summary['candidate_table_n'] = len(cand_rows)

# positive controls: OG0010211 members; known pathway-ish FAD proteins (PDS/ZEP are PF00493/PF04116 not in panel)
og21 = [h for h in hits if h['orthogroup']=='OG0010211']
summary['OG0010211_hits'] = [{k:h[k] for k in ('protein','pfam_acc','dom_score','dom_ievalue','ali_from','ali_to','prot_len')} for h in og21]
# per-species hit protein counts (sensitivity: every species should yield many FAD hits)
summary['hit_proteins_by_species'] = dict(collections.Counter(h['species'] for h in
    [hit_proteins[p][0] for p in hit_proteins]))
summary['proteins_by_species'] = dict(collections.Counter(p.rsplit('__',1)[0] for p in lens))
# A-tier OG distributions overall (shared reductases?)
for acc in ['PF00258','PF01613']:
    ogs = sorted({h['orthogroup'] for h in hits if h['pfam_acc']==acc and h['orthogroup']})
    summary[acc+'_OGs'] = [dict(og=og, n_brown=int(prof_by_og[og]['n_brown']),
        n_Aonly=int(prof_by_og[og]['n_Aonly']), n_outside=int(prof_by_og[og]['n_outside']),
        hyd=int(prof_by_og[og]['hydrurus']), median_len=int(prof_by_og[og]['median_len']),
        strict=strict_og.get(og,'')) for og in ogs]

with open(os.path.join(OUT,'summary.json'),'w') as f: json.dump(summary,f,indent=1,ensure_ascii=False)
print(json.dumps({k:v for k,v in summary.items() if not k.endswith('_list') and k not in ('OG0010211_hits','PF00258_OGs','PF01613_OGs')},indent=1,ensure_ascii=False))
print('strict hit OGs:', strict_hit_ogs)
for r in cand_rows: print(r['orthogroup'], r['in_strict'], 'brown',r['n_brown'],'A',r['n_Aonly'],'out',r['n_outside'],'hyd',r['hydrurus'],'medlen',r['median_len'],r['pfams'],r['pfam_tiers'],'brownHitSp',r['brown_hit_species'])
print('OG0010211 hits:', summary['OG0010211_hits'])
