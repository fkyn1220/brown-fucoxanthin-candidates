#!/usr/bin/env python3
"""Blindspot novel loci: group by seed-sequence cluster, layer pattern."""
import csv, subprocess
from pathlib import Path
from collections import defaultdict

BASE = Path.home()/"workspace/carotenoid-brown-fucoxanthin"
OG = BASE/"orthogroups"
MM = BASE/"tools/env-predict/bin/mmseqs"
BROWN = {'Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida'}
A_ONLY = {'Phaeodactylum_tricornutum','Thalassiosira_pseudonana','Fistulifera_solaris','Skeletonema_marinoi','Pseudo-nitzschia_pungens','Isochrysis_galbana','Prymnesium_parvum','Pelagomonas_calceolata'}
OUTSIDE = {'Microchloropsis_gaditana','Nannochloropsis_oceanica'}

# cluster seeds at 50% id / 50% coverage
clu = OG/'results/seed_clusters'
if not Path(str(clu)+'_cluster.tsv').exists():
    subprocess.run([str(MM),'easy-cluster',str(BASE/'gene_prediction/blindspot/seeds_oxidoreductase.faa'),
                    str(clu),str(OG/'results/seed_clu_tmp'),'--min-seq-id','0.5','-c','0.5','--threads','4'],check=True)
seed2clu = {}
for line in open(str(clu)+'_cluster.tsv'):
    rep, mem = line.strip().split('\t')
    seed2clu[mem] = rep
print('seeds clustered', len(seed2clu), 'clusters', len(set(seed2clu.values())))

# novel loci only, bits>=100 for pattern (weak hits recorded separately)
groups = defaultdict(list)
for row in csv.DictReader(open(BASE/'gene_prediction/blindspot/blindspot_loci.csv')):
    if float(row['overlap_frac']) > 0: continue
    seed = row['best_seed']
    # best_seed format: Species|origheader|PFxxxxx  or tr|...|PF ; seeds file headers: check both
    clu_id = seed2clu.get(seed)
    if clu_id is None:
        # try stripping species prefix variations
        parts = seed.split('|')
        for cand in ['|'.join(parts[1:]), '|'.join(parts[-3:]), seed]:
            if cand in seed2clu: clu_id = seed2clu[cand]; break
    row['seed_cluster'] = clu_id or ('UNMAPPED:'+seed)
    groups[row['seed_cluster']].append(row)

out_rows = []
for clu_id, loci in groups.items():
    strong = [l for l in loci if float(l['best_bits']) >= 100]
    def sp_set(ls, group): return sorted(set(l['species_key'] for l in ls if l['species_key'] in group))
    b, a, o = sp_set(strong,BROWN), sp_set(strong,A_ONLY), sp_set(strong,OUTSIDE)
    hyd = any(l['species_key']=='Hydrurus_foetidus' for l in strong)
    out_rows.append({
        'seed_cluster': clu_id, 'fams': ';'.join(sorted(set(l['fams'] for l in loci))),
        'n_novel_loci': len(loci), 'n_strong_bits100': len(strong),
        'n_brown_species_strong': len(b), 'brown_species': ';'.join(b),
        'n_Aonly_species_strong': len(a), 'Aonly_species': ';'.join(a),
        'n_outside_species_strong': len(o), 'hydrurus_strong': int(hyd),
        'max_bits': max(float(l['best_bits']) for l in loci),
    })
out_rows.sort(key=lambda r: (-r['n_brown_species_strong'], r['n_Aonly_species_strong'], -r['max_bits']))
with open(OG/'results/blindspot_seedcluster_patterns.csv','w',newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys())); w.writeheader(); w.writerows(out_rows)
cand = [r for r in out_rows if r['n_brown_species_strong']>=3 and r['n_Aonly_species_strong']==0 and r['n_outside_species_strong']==0]
print('seed clusters total', len(out_rows))
print('blindspot candidates brown>=3sp strong, A=0, outside=0:', len(cand))
for r in cand[:20]: print(r)
