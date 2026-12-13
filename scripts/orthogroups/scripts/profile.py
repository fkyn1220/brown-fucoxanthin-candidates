#!/usr/bin/env python3
"""Layer profiling of OrthoFinder orthogroups (B17)."""
import csv, json, glob
from pathlib import Path
from collections import defaultdict

BASE = Path.home()/"workspace/carotenoid-brown-fucoxanthin"
OG = BASE/"orthogroups"
BROWN = ['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']
A_ONLY = ['Phaeodactylum_tricornutum','Thalassiosira_pseudonana','Fistulifera_solaris','Skeletonema_marinoi','Pseudo-nitzschia_pungens','Isochrysis_galbana','Prymnesium_parvum','Pelagomonas_calceolata']
B_ONLY = ['Hydrurus_foetidus']
OUTSIDE = ['Microchloropsis_gaditana','Nannochloropsis_oceanica']
ALL = BROWN + B_ONLY + A_ONLY + OUTSIDE
LAYER = {s:'brown' for s in BROWN}; LAYER.update({s:'A_only' for s in A_ONLY})
LAYER.update({s:'B_only' for s in B_ONLY}); LAYER.update({s:'outside' for s in OUTSIDE})

# find Orthogroups.tsv
hits = glob.glob(str(OG/'orthofinder_out/**/Orthogroups.tsv'), recursive=True)
assert hits, 'Orthogroups.tsv not found'
tsv = sorted(hits)[-1]
print('using', tsv)

# protein lengths
plen = {}
for sp in ALL:
    for row in csv.DictReader(open(OG/'input'/f'{sp}_mapping.tsv'), delimiter='\t'):
        plen[row['new_id']] = int(row['length'])

# HMM domain hits on predicted proteins (7 oxidoreductase fams), map original header -> new id
# domtbl target name is original header first token... but MetaEuk headers contain '|' and spaces?
# headers in proteins.faa: full line; domtbl target = first field (no spaces in MetaEuk headers).
# For Ectocarpus annotation, domtbl was on predicted proteins, not annotation -> handle separately.
header2new = {}
for sp in ALL:
    for row in csv.DictReader(open(OG/'input'/f'{sp}_mapping.tsv'), delimiter='\t'):
        header2new[(sp, row['original_header'].split()[0])] = row['new_id']
        header2new[(sp, row['original_header'])] = row['new_id']

FAM = {'p450':'PF00067','FA_hydroxylase':'PF04116','Rieske':'PF00355','2OG-FeII_Oxy':'PF03171',
       'DIOX_N':'PF14226','FMO-like':'PF00743','FAD_binding_3':'PF01494'}
prot_fams = defaultdict(set)
unmapped = defaultdict(int)
for sp in ALL:
    if sp == 'Ectocarpus_siliculosus':
        continue  # annotation set; HMM run separately -> ecto_annotation_hmm.domtbl if exists
    p = BASE/'gene_prediction/blindspot'/f'{sp}_predicted_hmm.domtbl'
    for line in open(p):
        if line.startswith('#') or not line.strip(): continue
        f = line.split()
        target, qname = f[0], f[3]
        if qname not in FAM: continue
        nid = header2new.get((sp, target))
        if nid: prot_fams[nid].add(FAM[qname])
        else: unmapped[sp] += 1
# Ectocarpus annotation HMM (produced by run_ecto_hmm.sh) - target = first token of annotation header
ecto_dom = OG/'results/ecto_annotation_hmm.domtbl'
if ecto_dom.exists():
    for line in open(ecto_dom):
        if line.startswith('#') or not line.strip(): continue
        f = line.split()
        if f[3] not in FAM: continue
        nid = header2new.get(('Ectocarpus_siliculosus', f[0]), f[0] if f[0].startswith('Ectocarpus_siliculosus__') else None)
        if nid: prot_fams[nid].add(FAM[f[3]])
        else: unmapped['Ectocarpus_siliculosus'] += 1
print('proteins with oxidoreductase domain:', len(prot_fams), 'unmapped domtbl rows:', dict(unmapped))

rows = []
with open(tsv) as f:
    r = csv.DictReader(f, delimiter='\t')
    sp_cols = [c for c in r.fieldnames if c != 'Orthogroup']
    print('species cols:', sp_cols)
    for row in r:
        counts, members = {}, {}
        for sp in ALL:
            cell = (row.get(sp) or '').strip()
            ids = [x.strip() for x in cell.split(',') if x.strip()] if cell else []
            counts[sp] = len(ids); members[sp] = ids
        n_brown = sum(1 for s in BROWN if counts[s] > 0)
        n_a = sum(1 for s in A_ONLY if counts[s] > 0)
        n_out = sum(1 for s in OUTSIDE if counts[s] > 0)
        hyd = 1 if counts['Hydrurus_foetidus'] > 0 else 0
        all_ids = [i for s in ALL for i in members[s]]
        fams = sorted(set().union(*[prot_fams[i] for i in all_ids if i in prot_fams])) if any(i in prot_fams for i in all_ids) else []
        brown_ids = [i for s in BROWN for i in members[s]]
        brown_fams = sorted(set().union(*[prot_fams[i] for i in brown_ids if i in prot_fams])) if any(i in prot_fams for i in brown_ids) else []
        rows.append({
            'orthogroup': row['Orthogroup'], 'n_species': sum(1 for s in ALL if counts[s] > 0),
            'n_proteins': len(all_ids), 'n_brown': n_brown, 'n_Aonly': n_a, 'n_outside': n_out,
            'hydrurus': hyd, 'max_len': max((plen.get(i,0) for i in all_ids), default=0),
            'median_len': sorted(plen.get(i,0) for i in all_ids)[len(all_ids)//2] if all_ids else 0,
            'oxidoreductase_fams': ';'.join(fams), 'brown_oxidoreductase_fams': ';'.join(brown_fams),
            **{f'cnt_{s}': counts[s] for s in ALL},
            'members': ';'.join(all_ids),
        })

out = OG/'results/orthogroup_profiles.csv'
with open(out,'w',newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print('orthogroups:', len(rows))

def cnt(cond): return sum(1 for r in rows if cond(r))
summary = {
 'total_orthogroups': len(rows),
 'total_proteins_in_ogs': sum(r['n_proteins'] for r in rows),
 'strict_6of6_A0_out0_hyd1': cnt(lambda r: r['n_brown']==6 and r['n_Aonly']==0 and r['n_outside']==0 and r['hydrurus']==1),
 'strict_6of6_A0_out0_hyd0': cnt(lambda r: r['n_brown']==6 and r['n_Aonly']==0 and r['n_outside']==0 and r['hydrurus']==0),
 'strict_6of6_A0_out0_anyhyd': cnt(lambda r: r['n_brown']==6 and r['n_Aonly']==0 and r['n_outside']==0),
 'brown6_Ale1_out0': cnt(lambda r: r['n_brown']==6 and r['n_Aonly']<=1 and r['n_outside']==0),
 'brown5_A0_out0': cnt(lambda r: r['n_brown']==5 and r['n_Aonly']==0 and r['n_outside']==0),
 'brown5plus_A0_out0': cnt(lambda r: r['n_brown']>=5 and r['n_Aonly']==0 and r['n_outside']==0),
 'brown5plus_Ale1_outle1': cnt(lambda r: r['n_brown']>=5 and r['n_Aonly']<=1 and r['n_outside']<=1),
 'brown6_any': cnt(lambda r: r['n_brown']==6),
 'brown_only_any_n': cnt(lambda r: r['n_brown']>=1 and r['n_Aonly']==0 and r['n_outside']==0 and r['hydrurus']==0),
 'strict_with_oxidoreductase_domain': cnt(lambda r: r['n_brown']==6 and r['n_Aonly']==0 and r['n_outside']==0 and r['brown_oxidoreductase_fams']),
 'relaxed5plus_with_oxidoreductase_domain': cnt(lambda r: r['n_brown']>=5 and r['n_Aonly']<=1 and r['n_outside']<=1 and r['brown_oxidoreductase_fams']),
 'ogs_with_oxidoreductase_domain_any': cnt(lambda r: r['oxidoreductase_fams']),
}
json.dump(summary, open(OG/'results/profile_summary.json','w'), indent=2)
print(json.dumps(summary, indent=2))
