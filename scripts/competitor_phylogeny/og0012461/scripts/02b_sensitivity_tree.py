#!/usr/bin/env python3
"""OG0012461 sensitivity phylogeny (expanded paralog inclusion).

Primary tree (02_phylogeny.py) follows stage4 criteria exactly
(length 250-650, bits>=80, top 90 + forced negative): only 10 paralogs
qualify, because the nearest negative-side homologs are long
(601-879 aa) full-length-aligning proteins excluded by the length cap.
This sensitivity tree relaxes inclusion to bits>=60, length 250-900,
alignment length >=200 (excludes 39-67 aa fragment duplicates), all such
paralogs, plus OG0009445 reconstructed members (known FA desaturase OG,
labelled PARA_OG0009445) to test separation from the excluded competitor.
Same CAND/REF taxa, MAFFT --auto, >50% gap trim, IQ-TREE MFP
LG/WAG/JTT/VT + G, UFBoot 1000. Full-length only.
"""
import csv, subprocess
from pathlib import Path

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "competitor_phylogeny/og0012461"
BROWN = ['Ectocarpus_siliculosus', 'Ectocarpus_sp', 'Saccharina_japonica',
         'Saccharina_sculpera', 'Sargassum_hemiphyllum', 'Undaria_pinnatifida']
NEG = ['Phaeodactylum_tricornutum', 'Thalassiosira_pseudonana', 'Fistulifera_solaris',
       'Skeletonema_marinoi', 'Pseudo-nitzschia_pungens', 'Isochrysis_galbana',
       'Prymnesium_parvum', 'Pelagomonas_calceolata', 'Microchloropsis_gaditana',
       'Nannochloropsis_oceanica', 'Hydrurus_foetidus']

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif n: d[n] += l.strip()
    return d

def species_of(member):
    for sp in BROWN + NEG:
        if member.startswith(sp + '__'):
            return sp
    return 'Schizocladia_ischiensis'

def main():
    seqs = read_fa(OUT / 'seqs/tree_input.faa')  # CAND + primary PARA + REF
    cand_ref = {k: v for k, v in seqs.items() if not k.startswith('PARA|')}
    b17 = read_fa(BASE / 'orthogroups/results/all_proteins.faa')
    sch = read_fa(OUT / 'scratch/schizocladia_protein.faa')
    proteome = {f'{species_of(k)}|{k}': v for k, v in b17.items()}
    proteome.update({f'Schizocladia_ischiensis|{k}': v for k, v in sch.items()})
    rows = list(csv.DictReader(open(OUT / 'results/diamond_best_subjects.csv')))
    chosen = [r for r in rows if r['category'] == 'paralog' and float(r['bits']) >= 60
              and 250 <= int(r['slen']) <= 900 and int(r['aln_len']) >= 200]
    out, taxa, seen = dict(cand_ref), [], set(cand_ref.values())
    for k, v in cand_ref.items():
        taxa.append(dict(label=k, category='candidate_or_ref', length=len(v),
                         best_bits='', best_pident=''))
    for r in chosen:
        s = proteome[r['subject']]
        if s in seen:
            print('identical dropped', r['subject']); continue
        seen.add(s)
        label = 'PARA|' + r['subject']
        out[label] = s
        taxa.append(dict(label=label, category='paralog_sensitivity', length=len(s),
                         best_bits=r['bits'], best_pident=r['pident']))
    recon = read_fa(BASE / 'audit_response2/stage2_background14/seqs/reconstructed_brown.faa')
    for k, v in recon.items():
        if k.startswith('OG0009445|'):
            member = k.split('|')[1]; sp = species_of(member)
            if v in seen:
                print('identical OG0009445 dropped', member); continue
            seen.add(v)
            label = f'PARA_OG0009445|{sp}'
            out[label] = v
            taxa.append(dict(label=label, category='og0009445_reconstructed', length=len(v),
                             best_bits='', best_pident=''))
    with open(OUT / 'seqs/tree_input_sensitivity.faa', 'w') as f:
        for k, v in out.items(): f.write(f'>{k}\n{v}\n')
    with open(OUT / 'results/tree_taxa_sensitivity.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(taxa[0].keys())); w.writeheader(); w.writerows(taxa)
    print('sensitivity taxa', len(out), 'paralogs', len(chosen))
    with open(OUT / 'seqs/aln_sensitivity.faa', 'w') as fh:
        subprocess.run([str(BASE / 'tools/env-ortho25/bin/mafft'), '--auto', '--thread', '2',
                        str(OUT / 'seqs/tree_input_sensitivity.faa')], stdout=fh, check=True)
    aln = read_fa(OUT / 'seqs/aln_sensitivity.faa')
    L = len(next(iter(aln.values())))
    keep = [i for i in range(L) if sum(1 for s in aln.values() if s[i] == '-') <= 0.5 * len(aln)]
    with open(OUT / 'seqs/aln_sensitivity_trim.faa', 'w') as f:
        for k, v in aln.items():
            f.write(f">{k}\n{''.join(v[i] for i in keep)}\n")
    print('alignment', L, '-> trimmed', len(keep))
    r = subprocess.run([str(BASE / 'tools/env-ortho25/bin/iqtree3'),
                        '-s', str(OUT / 'seqs/aln_sensitivity_trim.faa'), '-m', 'MFP',
                        '-mset', 'LG,WAG,JTT,VT', '-mrate', 'G', '-B', '1000', '-T', '2',
                        '--prefix', str(OUT / 'results/OG0012461_sensitivity'), '--redo'],
                       capture_output=True, text=True)
    print(r.stdout[-1200:], r.stderr[-300:])
    if r.returncode != 0: raise SystemExit('iqtree sensitivity failed')

if __name__ == '__main__':
    main()
