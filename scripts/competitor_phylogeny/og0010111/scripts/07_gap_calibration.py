#!/usr/bin/env python3
"""Bitscore gap calibration for OG0010111 (cf. OG0010211 ~2.9x, OG0012280 ~2.3x,
OG0012791 ~1.15x in earlier stages).
Candidate-internal: DIAMOND blastp candidate queries vs themselves
(brown recon 6 + Schizocladia; Ectocarpus pair identical, noted).
Next paralog: from results/diamond_best_subjects.csv (01 script), excluding
candidate and candidate_locus_fragment categories."""
import csv, subprocess
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "competitor_phylogeny/og0010111"
diamond = BASE / 'tools/env-predict/bin/diamond'
subprocess.run([str(diamond), 'makedb', '--in', str(OUT / 'seqs/candidate_queries.faa'),
                '-d', str(OUT / 'scratch/cand_self')], check=True, capture_output=True)
subprocess.run([str(diamond), 'blastp', '--very-sensitive', '-e', '1e-5',
                '-q', str(OUT / 'seqs/candidate_queries.faa'),
                '-d', str(OUT / 'scratch/cand_self'), '-k', '20',
                '-o', str(OUT / 'results/diamond_candidate_self.tsv'),
                '-f', '6', 'qseqid', 'sseqid', 'pident', 'length', 'qlen', 'slen',
                'evalue', 'bitscore', 'qcovhsp'], check=True, capture_output=True)
pairs = []
for r in csv.reader(open(OUT / 'results/diamond_candidate_self.tsv'), delimiter='\t'):
    if r[0] == r[1]:
        continue
    pairs.append(dict(query=r[0], subject=r[1], pident=float(r[2]),
                      aln_len=int(r[3]), bits=float(r[7]), qcov=float(r[8])))
pairs.sort(key=lambda x: x['bits'])
with open(OUT / 'results/candidate_internal_pairs.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(pairs[0].keys())); w.writeheader(); w.writerows(pairs)
brown_pairs = [p for p in pairs if 'Schizocladia' not in p['query'] + p['subject']]
schizo_pairs = [p for p in pairs if 'Schizocladia' in p['query'] + p['subject']]
print('candidate internal pairs n=', len(pairs))
print('brown-brown bits min/max', brown_pairs[0], brown_pairs[-1])
print('brown-Schizocladia bits min/max', schizo_pairs[0], schizo_pairs[-1])
rows = list(csv.DictReader(open(OUT / 'results/diamond_best_subjects.csv')))
para = [r for r in rows if r['category'] == 'paralog']
neg = {'Phaeodactylum_tricornutum','Thalassiosira_pseudonana','Fistulifera_solaris',
       'Skeletonema_marinoi','Pseudo-nitzschia_pungens','Isochrysis_galbana',
       'Prymnesium_parvum','Pelagomonas_calceolata','Microchloropsis_gaditana',
       'Nannochloropsis_oceanica','Hydrurus_foetidus'}
print('top paralogs overall', [(r['subject'], r['bits'], r['pident']) for r in para[:8]])
print('top neg/Hydrurus paralogs',
      [(r['subject'], r['bits'], r['pident']) for r in para if r['species'] in neg][:8])
print('top brown/Schizocladia paralogs (excl same-locus)',
      [(r['subject'], r['bits'], r['pident']) for r in para if r['species'] not in neg][:5])
frag = [r for r in rows if r['category'] == 'candidate_locus_fragment']
print('same-locus fragments', [(r['subject'], r['bits'], r['pident'], r['qrange']) for r in frag])
min_internal = min(p['bits'] for p in pairs)
min_brown = min(p['bits'] for p in brown_pairs)
top_para = float(para[0]['bits'])
print(f'gap: min candidate-internal {min_internal} / top paralog {top_para} = {min_internal/top_para:.2f}x')
print(f'gap brown-only: {min_brown} / {top_para} = {min_brown/top_para:.2f}x')
