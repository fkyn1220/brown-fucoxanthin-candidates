import sys, collections, re
sys.path.insert(0,'audit_response/stage4_background/scripts')
from common import *
prof=load_profiles(); seqs=load_seqs()
byog={r['orthogroup']:r for r in prof}
member2og={}
for r in prof:
    for m in r['member_list']: member2og[m]=r['orthogroup']
# domain hits union (GA)
hit_sources={
 'oxido7':'audit_response/stage4_background/results/all_proteins_oxido7_cutga.domtbl',
 'partner16':'partner_search/partner/results/all_proteins_cutga.domtbl',
 'expansion12':'audit_response/stage6_family_expansion/results/all_proteins_expansion12_cutga.domtbl'}
hits_by_target=collections.defaultdict(list)
panel_counts={}
for panel,path in hit_sources.items():
    hs=parse_domtbl(path); panel_counts[panel]=len(hs)
    for h in hs:
        h['panel']=panel; hits_by_target[h['target']].append(h)
print(panel_counts)
# absence
absence={r['orthogroup']:r for r in csv.DictReader(open(f'{BASE}/orthogroups/results/absence_verification.csv'))}
# schizocladia diamond best per OG
schizo={}
for line in open('audit_response/stage4_background/results/relaxed3418_vs_schizocladia_diamond.tsv'):
    f=line.rstrip('\n').split('\t')
    og=f[0].split('|')[0]
    rec=dict(schizo_best_subject=f[1],schizo_pident=float(f[2]),schizo_aln_len=int(f[3]),schizo_qlen=int(f[4]),
             schizo_slen=int(f[5]),schizo_evalue=float(f[6]),schizo_bits=float(f[7]),schizo_qcov=float(f[8]))
    if og not in schizo or rec['schizo_bits']>schizo[og]['schizo_bits']: schizo[og]=rec
def og_row(r):
    brown=r['brown_members']
    lens=[len(seqs[m]) for m in brown]
    copies=[int(r[f'cnt_{sp}']) for sp in BROWN]
    # domain hits in brown members, best per pfam
    pfam_hits=collections.defaultdict(list)
    for m in brown:
        for h in hits_by_target.get(m,[]):
            pfam_hits[h['pfam']].append((m,h))
    pfams=sorted(pfam_hits)
    # primary pfam = most brown species covered, then median dom score
    def pfam_stats(p):
        ms=pfam_hits[p]; species=set(species_of(m) for m,_ in ms)
        covs=[h['hmm_cov'] for _,h in ms]; scores=[h['dom_score'] for _,h in ms]
        motif=[motif_present(p,seqs[m]) for m in brown]
        motif=[x for x in motif if x is not None]
        return dict(pfam=p,family=FAMILY.get(p,p),n_hit_proteins=len(set(m for m,_ in ms)),
            n_hit_brown_species=len(species),hmm_cov_med=round(median(covs),3),dom_score_med=round(median(scores),1),
            motif_frac=round(sum(motif)/len(motif),3) if motif else '')
    stats=[pfam_stats(p) for p in pfams]
    stats_sorted=sorted(stats,key=lambda x:(-x['n_hit_brown_species'],-(x['hmm_cov_med'] or 0)))
    prim=stats_sorted[0] if stats_sorted else dict(pfam='',family='',n_hit_proteins=0,n_hit_brown_species=0,hmm_cov_med='',dom_score_med='',motif_frac='')
    ab=absence.get(r['orthogroup'],{})
    sc=schizo.get(r['orthogroup'],{})
    # schizo tier
    if sc and sc['schizo_pident']>=35 and sc['schizo_qcov']>=50: tier='strong'
    elif sc and sc['schizo_pident']>=25 and sc['schizo_qcov']>=30: tier='weak'
    elif sc: tier='fragment_or_distant'
    else: tier='no_hit_e1e-5'
    return dict(orthogroup=r['orthogroup'],n_brown=r['n_brown'],n_Aonly=r['n_Aonly'],n_outside=r['n_outside'],
        hydrurus=r['hydrurus'],n_proteins=r['n_proteins'],brown_copies=';'.join(map(str,copies)),
        brown_copy_mean=round(sum(copies)/max(r['n_brown'],1),3),brown_copy_max=max(copies),
        brown_len_min=min(lens),brown_len_med=int(median(lens)),brown_len_max=max(lens),
        domain_pfams=';'.join(pfams),domain_families=';'.join(sorted(set(FAMILY.get(p,p) for p in pfams))),
        primary_pfam=prim['pfam'],primary_family=prim['family'],primary_hit_brown_species=prim['n_hit_brown_species'],
        primary_hmm_cov_med=prim['hmm_cov_med'],primary_dom_score_med=prim['dom_score_med'],primary_motif_frac=prim['motif_frac'],
        absence_neg_species_bits80=ab.get('n_neg_species_bits80',''),absence_max_bits_neg=ab.get('max_bits_neg',''),
        schizo_tier=tier,**{k:sc.get(k,'') for k in ['schizo_best_subject','schizo_pident','schizo_qcov','schizo_bits','schizo_evalue','schizo_slen']})
# populations
pops={
 'strict1724':[r for r in prof if r['n_brown']==6 and r['n_Aonly']==0 and r['n_outside']==0],
 'brown5neg0_1224':[r for r in prof if r['n_brown']==5 and r['n_Aonly']==0 and r['n_outside']==0],
 'brown_ge5_neg0_2948':[r for r in prof if r['n_brown']>=5 and r['n_Aonly']==0 and r['n_outside']==0],
 'relaxed3418':[r for r in prof if r['n_brown']>=5 and r['n_Aonly']<=1 and r['n_outside']<=1]}
rows={}
for name,subset in pops.items():
    rows[name]=[og_row(r) for r in subset]
    print(name,len(subset),'with_domain',sum(bool(x['domain_pfams']) for x in rows[name]),
          'schizo_strong',sum(x['schizo_tier']=='strong' for x in rows[name]),
          'schizo_weak',sum(x['schizo_tier']=='weak' for x in rows[name]),
          'schizo_nohit',sum(x['schizo_tier']=='no_hit_e1e-5' for x in rows[name]))
write_csv('audit_response/stage4_background/results/background_brown_ge5_neg0_2948.csv',rows['brown_ge5_neg0_2948'])
write_csv('audit_response/stage6_family_expansion/results/relaxed3418_domain_table.csv',rows['relaxed3418'])
# oxidoreductase subset of 2948
ox=[x for x in rows['brown_ge5_neg0_2948'] if x['domain_pfams']]
write_csv('audit_response/stage4_background/results/background_oxidoreductase_2948_subset.csv',ox)
for x in ox: print(x)
# funnel
def funnel(subset_rows,label):
    steps=[]
    cur=subset_rows; steps.append((f'{label}: brown>=5, A0, outside0',len(cur),[x['orthogroup'] for x in cur]))
    cur=[x for x in cur if x['domain_pfams']]; steps.append(('+ oxidoreductase domain GA (oxido7+partner16+expansion)',len(cur),[x['orthogroup'] for x in cur]))
    cur=[x for x in cur if x['brown_copy_mean']<=1.5 and x['brown_copy_max']<=3]; steps.append(('+ low copy (mean<=1.5/brown sp, max<=3)',len(cur),[x['orthogroup'] for x in cur]))
    cur=[x for x in cur if 250<=x['brown_len_max']<=900 and x['brown_len_med']>=200]; steps.append(('+ length (max 250-900, median>=200)',len(cur),[x['orthogroup'] for x in cur]))
    cur=[x for x in cur if x['primary_hit_brown_species']>=max(4,x['n_brown']-1) and isinstance(x['primary_hmm_cov_med'],(int,float)) and x['primary_hmm_cov_med']>=0.6]
    steps.append(('+ domain completeness (hit in >=brown-1 sp, HMMcov med>=0.6)',len(cur),[x['orthogroup'] for x in cur]))
    cur=[x for x in cur if isinstance(x['primary_motif_frac'],(int,float)) and x['primary_motif_frac']>=0.5]
    steps.append(('+ catalytic motif in >=50% brown members',len(cur),[x['orthogroup'] for x in cur]))
    # absence clean where measured; brown5 not measured in absence file -> keep but flag (OG0012280 genome-verified separately)
    cur2=[x for x in cur if x['absence_neg_species_bits80']=='' or int(x['absence_neg_species_bits80'])==0]
    steps.append(('+ absence clean (strict: neg genome bits>=80 in 0 sp; brown5 NA kept)',len(cur2),[x['orthogroup'] for x in cur2]))
    cur3=[x for x in cur2 if x['schizo_tier']=='strong']
    steps.append(('+ Schizocladia strong (pident>=35, qcov>=50)',len(cur3),[x['orthogroup'] for x in cur3]))
    return steps
steps=funnel(rows['brown_ge5_neg0_2948'],'2948')
for s in steps: print(s[0],s[1],s[2] if s[1]<=30 else '')
write_csv('audit_response/stage4_background/results/rarity_funnel.csv',
    [dict(step=s[0],n_ogs=s[1],orthogroups=';'.join(s[2])) for s in steps])
# strict-only funnel variant
steps6=funnel([x for x in rows['brown_ge5_neg0_2948'] if x['n_brown']==6],'strict1724')
write_csv('audit_response/stage4_background/results/rarity_funnel_strict1724.csv',
    [dict(step=s[0],n_ogs=s[1],orthogroups=';'.join(s[2])) for s in steps6])
for s in steps6: print('STRICT',s[0],s[1],s[2] if s[1]<=30 else '')
# family summary in populations + all proteins denominator
fam_rows=[]
all_hits=[]
for panel,path in hit_sources.items():
    for h in parse_domtbl(path): h['panel']=panel; all_hits.append(h)
pfams_all=sorted(set(h['pfam'] for h in all_hits))
for p in pfams_all:
    hs=[h for h in all_hits if h['pfam']==p]
    prots=set(h['target'] for h in hs)
    by_sp=collections.Counter(species_of(t) for t in prots)
    rec=dict(pfam=p,family=FAMILY.get(p,p),panel=';'.join(sorted(set(h['panel'] for h in hs))),
        n_hit_proteins_all17=len(prots),n_brown_proteins=sum(by_sp[s] for s in BROWN),
        n_Aonly_proteins=sum(by_sp[s] for s in AONLY),n_outside_proteins=sum(by_sp[s] for s in OUTSIDE),
        n_hydrurus_proteins=by_sp['Hydrurus_foetidus'])
    for name in ['strict1724','brown_ge5_neg0_2948','relaxed3418']:
        rec[f'n_OG_{name}']=sum(p in x['domain_pfams'].split(';') for x in rows[name])
    fam_rows.append(rec)
write_csv('audit_response/stage4_background/results/family_summary.csv',fam_rows)
for r in fam_rows: print(r)
