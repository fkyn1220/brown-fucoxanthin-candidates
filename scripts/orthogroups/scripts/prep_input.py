#!/usr/bin/env python3
"""Prepare cleaned protein sets for orthogroup inference (B17).
- Ectocarpus siliculosus: annotation_proteins.faa (main), others proteins.faa
- Rename IDs to <SpeciesKey>__<n>, keep mapping TSV with original header + length
- Drop sequences <30 aa (recorded), strip stop '*', uppercase
- Deduplicate exact duplicate sequences within species (keep longest header record; recorded)
"""
import csv, hashlib
from pathlib import Path

BASE = Path.home()/"workspace/carotenoid-brown-fucoxanthin"
B17 = BASE/"gene_prediction/b17"
OUT = BASE/"orthogroups/input"
OUT.mkdir(parents=True, exist_ok=True)

SPECIES = [
 'Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera',
 'Sargassum_hemiphyllum','Undaria_pinnatifida','Hydrurus_foetidus',
 'Microchloropsis_gaditana','Nannochloropsis_oceanica',
 'Phaeodactylum_tricornutum','Thalassiosira_pseudonana','Fistulifera_solaris',
 'Skeletonema_marinoi','Pseudo-nitzschia_pungens',
 'Isochrysis_galbana','Prymnesium_parvum','Pelagomonas_calceolata']

def read_fasta(p):
    name, seq = None, []
    for line in open(p):
        line = line.strip()
        if line.startswith('>'):
            if name: yield name, ''.join(seq)
            name, seq = line[1:], []
        else:
            seq.append(line)
    if name: yield name, ''.join(seq)

rows = []
for sp in SPECIES:
    src = B17/sp/('annotation_proteins.faa' if sp=='Ectocarpus_siliculosus' else 'proteins.faa')
    seen = {}
    kept, dropped_short, dropped_dup = [], 0, 0
    for header, seq in read_fasta(src):
        s = seq.upper().replace('*','').replace('-','')
        if len(s) < 30:
            dropped_short += 1; continue
        h = hashlib.md5(s.encode()).hexdigest()
        if h in seen:
            dropped_dup += 1; continue
        seen[h] = header
        kept.append((header, s))
    with open(OUT/f"{sp}.faa",'w') as fo, open(OUT/f"{sp}_mapping.tsv",'w',newline='') as fm:
        w = csv.writer(fm, delimiter='\t')
        w.writerow(['new_id','species_key','length','original_header'])
        for i,(header,s) in enumerate(kept,1):
            nid = f"{sp}__{i}"
            fo.write(f">{nid}\n")
            for j in range(0,len(s),60): fo.write(s[j:j+60]+'\n')
            w.writerow([nid, sp, len(s), header])
    lens = sorted(len(s) for _,s in kept)
    rows.append([sp, src.name, len(kept), dropped_short, dropped_dup,
                 lens[len(lens)//2], sum(1 for l in lens if l<100), sum(1 for l in lens if l<50)])
    print(rows[-1])

with open(OUT/'input_summary.csv','w',newline='') as f:
    w = csv.writer(f)
    w.writerow(['species_key','source_file','kept','dropped_lt30aa','dropped_exact_dup','median_len','n_lt100aa','n_lt50aa'])
    w.writerows(rows)
print('total kept', sum(r[2] for r in rows))
