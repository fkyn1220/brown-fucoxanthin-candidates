import sys, collections, re, statistics
sys.path.insert(0,'audit_response/stage4_background/scripts')
from common import *
prof={r['orthogroup']:r for r in load_profiles()}; seqs=load_seqs()
relaxed={r['orthogroup']:r for r in csv.DictReader(open('audit_response/stage6_family_expansion/results/relaxed3418_domain_table.csv'))}
absence={r['orthogroup']:r for r in csv.DictReader(open('audit_response/stage6_family_expansion/results/relaxed_oxido_absence_summary.csv'))}
# Ectocarpus annotation exact match
ann={};name=None;buf=[]
for line in open(f'{BASE}/gene_prediction/b17/Ectocarpus_siliculosus/annotation_proteins.faa'):
    if line.startswith('>'):
        if name: ann[''.join(buf)]=name
        name=line[1:].strip();buf=[]
    else: buf.append(line.strip())
if name: ann[''.join(buf)]=name
def ecto_ann(og):
    out=[]
    for m in prof[og]['member_list']:
        if m.startswith('Ectocarpus_siliculosus'):
            out.append(ann.get(seqs[m],'NO_EXACT_MATCH'))
    return ' | '.join(out)
# expansion family verdict table
EXP=[('SDR','PF00106;PF13561','NAD(P)-dependent short-chain dehydrogenase: carbonyl reduction / alcohol oxidation; TGxxxGxG + YxxxK'),
 ('AKR','PF00248','aldo-keto reductase: NADPH-dependent carbonyl reduction (tetrad D/Y/K/H)'),
 ('GMC','PF00732;PF05199','glucose-methanol-choline oxidoreductase: FAD-dependent alcohol oxidation (N+C domains)'),
 ('Multicopper','PF00394;PF07731;PF07732','multicopper oxidase: O2 to water, phenol/metal oxidation; low priority (secretory, Cu ligands HxH)'),
 ('BCO_RPE65','PF03055','carotenoid cleavage oxygenase / RPE65: C=C cleavage, separate frame (would destroy C40 skeleton)'),
 ('nonheme_diiron_PF00487','PF00487','fatty-acid desaturase-like di-iron: His boxes; distinct from PF04116 hydroxylase family'),
 ('nonheme_diiron_PF04116_overlap','PF04116','FA hydroxylase / BCH-VDE-ZEP family: already in original 7, overlap control'),
 ('CYP_PF00067_overlap','PF00067','cytochrome P450: already in original 7, not new')]
fam_summary={r['pfam']:r for r in csv.DictReader(open('audit_response/stage4_background/results/family_summary.csv'))}
rows=[]
for fam,pfams,rationale in EXP:
    ps=pfams.split(';')
    ogs_strict=set();ogs_b5=set();ogs_rel=set()
    for og,r in relaxed.items():
        if set(r['domain_pfams'].split(';'))&set(ps):
            ogs_rel.add(og)
            if int(r['n_brown'])>=5 and int(r['n_Aonly'])==0 and int(r['n_outside'])==0: ogs_b5.add(og)
            if int(r['n_brown'])==6 and int(r['n_Aonly'])==0 and int(r['n_outside'])==0: ogs_strict.add(og)
    rows.append(dict(family=fam,pfams=pfams,rationale=rationale,
        n_hit_proteins_all17=sum(int(fam_summary[p]['n_hit_proteins_all17']) for p in ps),
        n_brown_proteins=sum(int(fam_summary[p]['n_brown_proteins']) for p in ps),
        strict1724_OGs=';'.join(sorted(ogs_strict)),brown_ge5_neg0_OGs=';'.join(sorted(ogs_b5)),
        relaxed3418_OGs=';'.join(sorted(ogs_rel))))
    print(rows[-1])
write_csv('audit_response/stage6_family_expansion/results/expansion_family_verdicts.csv',rows)
# detailed new-candidate table: relaxed OGs with expansion pfams (excluding overlap-only CYP/PF04116? include flagged)
exp_pfams={'PF00106','PF13561','PF00248','PF00732','PF05199','PF00394','PF07731','PF07732','PF03055','PF00487'}
detail=[]
for og,r in sorted(relaxed.items()):
    if set(r['domain_pfams'].split(';'))&exp_pfams:
        ab=absence.get(og,{})
        detail.append(dict(orthogroup=og,n_brown=r['n_brown'],n_Aonly=r['n_Aonly'],n_outside=r['n_outside'],hydrurus=r['hydrurus'],
            domain_pfams=r['domain_pfams'],brown_copies=r['brown_copies'],brown_len_min=r['brown_len_min'],brown_len_med=r['brown_len_med'],
            brown_len_max=r['brown_len_max'],primary_hit_brown_species=r['primary_hit_brown_species'],
            primary_hmm_cov_med=r['primary_hmm_cov_med'],primary_motif_frac=r['primary_motif_frac'],
            absence_neg_bits80=ab.get('n_neg_bits80',''),absence_max_bits=ab.get('max_bits_neg',''),
            schizo_tier=r['schizo_tier'],schizo_pident=r['schizo_pident'],schizo_qcov=r['schizo_qcov'],schizo_bits=r['schizo_bits'],
            ecto_annotation=ecto_ann(og)))
write_csv('audit_response/stage6_family_expansion/results/expansion_new_ogs_detail.csv',detail)
for d in detail: print(d)
# Hydrurus 45
cand=list(csv.DictReader(open(f'{BASE}/ranking/results/candidate_set.csv')))
hyd=[r for r in cand if 'hyd_clean' in r['tracks']]
print('hyd45',len(hyd))
bg={r['orthogroup']:r for r in csv.DictReader(open('audit_response/stage4_background/results/background_brown_ge5_neg0_2948.csv'))}
hrows=[]
for r in hyd:
    og=r['orthogroup']; b=bg.get(og,{})
    lens=[len(seqs[m]) for m in prof[og]['brown_members']]
    hrows.append(dict(orthogroup=og,brown_len_min=min(lens),brown_len_med=int(statistics.median(lens)),brown_len_max=max(lens),
        len_cv=round(statistics.pstdev(lens)/statistics.mean(lens),3) if len(lens)>1 else 0,
        brown_copies=b.get('brown_copies',''),brown_copy_mean=b.get('brown_copy_mean',''),
        sp_kd_med=r['sp_kd_med'],tp_st_med=r['tp_st_med'],tp_arom_frac=r['tp_arom_frac'],
        absence_bits80=r['absence_bits80'],absence_max_bits=r['absence_max_bits'],
        domain_pfams_union=b.get('domain_pfams',''),schizo_tier=b.get('schizo_tier',''),
        schizo_pident=b.get('schizo_pident',''),schizo_qcov=b.get('schizo_qcov',''),
        ecto_annotation=r['ecto_annotation']))
write_csv('audit_response/stage6_family_expansion/results/hydrurus45_characterization.csv',hrows)
def summ(label,vals):
    vals=[float(v) for v in vals if v not in ('',None)]
    print(label,'n',len(vals),'median',round(statistics.median(vals),3),'min',min(vals),'max',max(vals))
summ('hyd45 brown_len_med',[r['brown_len_med'] for r in hrows])
summ('hyd45 len_cv',[r['len_cv'] for r in hrows])
summ('hyd45 sp_kd',[r['sp_kd_med'] for r in hrows])
summ('hyd45 tp_st',[r['tp_st_med'] for r in hrows])
print('hyd45 copy_mean=1',sum(float(r['brown_copy_mean'])==1.0 for r in hrows))
print('hyd45 domain union nonempty',[(r['orthogroup'],r['domain_pfams_union']) for r in hrows if r['domain_pfams_union']])
print('hyd45 schizo tiers',collections.Counter(r['schizo_tier'] for r in hrows))
print('hyd45 unknown annotation',sum('unknown' in r['ecto_annotation'].lower() or 'hypothetical' in r['ecto_annotation'].lower() for r in hrows))
print('hyd45 sp_kd>=1.2',sum(float(r['sp_kd_med'])>=1.2 for r in hrows),'sp_kd>=2',sum(float(r['sp_kd_med'])>=2 for r in hrows))
# strict background comparison
strict=[r for r in bg.values() if int(r['n_brown'])==6]
print('strict schizo tiers',collections.Counter(r['schizo_tier'] for r in strict))
summ('strict brown_len_med',[r['brown_len_med'] for r in strict])
# corrected-candidate funnel
# replace OG0010211/OG0012280 stats with corrected/recon values, absence from relaxed blastx, others unchanged
corr={}
# OG0010211 extended: len 364-408 med 395? compute
ext=load_seqs(f'{BASE}/audit_response/stage1_schizocladia/seqs/brown_extended.faa')
lens=sorted(len(v) for v in ext.values()); print('10211 ext lens',lens)
recon=load_seqs(f'{BASE}/locus_reprediction/seqs/reconstructed.faa')
lens2=sorted(len(v) for k,v in recon.items() if k.startswith('OG0012280|')); print('12280 recon lens',lens2)
# motif fractions corrected
print('10211 GxGxxG',sum(bool(re.search(r'G.G..G',v)) for v in ext.values()),'/',len(ext))
print('12280 HxDE',sum(bool(re.search(r'H.[DE]',v)) for k,v in recon.items() if k.startswith('OG0012280|')))
print('12280 RxS',sum(bool(re.search(r'R.S',v)) for k,v in recon.items() if k.startswith('OG0012280|')))
