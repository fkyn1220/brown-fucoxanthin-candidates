#!/usr/bin/env python3
"""OG0012791 (AKR) focus: paralog phylogeny + S. sculpera genome search.

Taxa (mirrors stage2 candidate trees):
- CAND: reconstructed brown sequences (stage2, 5 species) + Schizocladia
  CAM9261603.1 annotation. Ectocarpus sp. kept unless identical to E. siliculosus.
- PARA: DIAMOND blastp --very-sensitive (e<=1e-5) of CAND queries vs B17 proteome
  (218,737 proteins, orthogroups/results/all_proteins.faa) + Schizocladia proteome
  (GCA_964200225.2 protein.faa, 21,272, re-fetched 2026-12-12, scratch).
  Best hit per subject; length 250-650aa; bits>=80; top 90 by bits.
  All negative-side (A-only 8 + outside 2) and Hydrurus subjects with bits>=80
  are force-included even if outside top 90 (absence-interleaving check).
- REF: characterised AKRs from UniProt (fetched by accession, header recorded).
Alignment MAFFT --auto, columns with >50% gaps removed (stage2 rule).
IQ-TREE 3.1.4 -m MFP -mset LG,WAG,JTT,VT -mrate G -B 1000 (UFBoot).
S. sculpera: miniprot projection of CAND queries onto whole genome
GCA_052056835.1 (726.5 Mb, scratch, deleted after) --outs=0.3 --outc=0.05 -p 0.3
(low threshold, as stage3 Sargassum / stage1 Undaria retry) plus standard 0.5.
"""
import csv, os, subprocess, urllib.request, zipfile
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage4_og0012791"
S2 = BASE / "audit_response2/stage2_background14"
BROWN = ['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica',
         'Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']
NEG = ['Phaeodactylum_tricornutum','Thalassiosira_pseudonana','Fistulifera_solaris',
       'Skeletonema_marinoi','Pseudo-nitzschia_pungens','Isochrysis_galbana',
       'Prymnesium_parvum','Pelagomonas_calceolata','Microchloropsis_gaditana',
       'Nannochloropsis_oceanica','Hydrurus_foetidus']
REFS = [('P14550','AKR1A1_human_aldehyde_reductase'),
        ('P15121','AKR1B1_human_aldose_reductase'),
        ('P42330','AKR1C3_human_3alpha_HSD'),
        ('Q04828','AKR1C1_human_dihydrodiol_dehydrogenase'),
        ('P16152','CBR1_human_carbonyl_reductase'),
        ('P38715','GRE3_yeast_NADPH_aldose_reductase'),
        ('P14065','GCY1_yeast_glycerol_dehydrogenase')]

def read_fa(p):
    d, h, n = {}, {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''; h[n] = l[1:].strip()
        elif n: d[n] += l.strip()
    return d, h

def species_of(member):
    for sp in BROWN + NEG:
        if member.startswith(sp + '__'):
            return sp
    return 'Schizocladia_ischiensis'

def main():
    (OUT / 'seqs').mkdir(exist_ok=True); (OUT / 'results').mkdir(exist_ok=True)
    recon, _ = read_fa(S2 / 'seqs/reconstructed_brown.faa')
    cand = {}
    for k, v in recon.items():
        og, member, _ = k.split('|')
        if og == 'OG0012791':
            cand[member] = v
    schizo_best, _ = read_fa(S2 / 'seqs/schizocladia_best_hits.faa')
    schizo_seq = [v for k, v in schizo_best.items() if k.startswith('OG0012791|')][0]
    print('candidates', {k: len(v) for k, v in cand.items()}, 'schizo', len(schizo_seq))
    with open(OUT / 'seqs/candidate_queries.faa', 'w') as f:
        for m, s in cand.items():
            f.write(f'>CAND|{species_of(m)}|{m}\n{s}\n')
        f.write(f'>CAND|Schizocladia_ischiensis|CAM9261603.1\n{schizo_seq}\n')

    # combined proteome B17 + Schizocladia (scratch copy, not retained)
    b17, _ = read_fa(BASE / 'orthogroups/results/all_proteins.faa')
    sch_path = OUT / 'scratch/schizocladia_protein.faa'
    if not sch_path.exists():
        sch_path.parent.mkdir(exist_ok=True)
        zpath = OUT / 'scratch/schizo_prot.zip'
        urllib.request.urlretrieve(
            'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'
            'GCA_964200225.2/download?include_annotation_type=PROT_FASTA', zpath)
        with zipfile.ZipFile(zpath) as z:
            data = z.read('ncbi_dataset/data/GCA_964200225.2/protein.faa')
        sch_path.write_bytes(data)
    sch, _ = read_fa(sch_path)
    combined = OUT / 'scratch/b17_schizo_proteome.faa'
    combined.parent.mkdir(exist_ok=True)
    with open(combined, 'w') as f:
        for k, v in b17.items():
            f.write(f'>{species_of(k)}|{k}\n{v}\n')
        for k, v in sch.items():
            f.write(f'>Schizocladia_ischiensis|{k}\n{v}\n')
    print('proteome denominator', len(b17), '+', len(sch), '=', len(b17) + len(sch))
    diamond = BASE / 'tools/env-predict/bin/diamond'
    subprocess.run([str(diamond), 'makedb', '--in', str(combined),
                    '-d', str(OUT / 'scratch/b17_schizo')], check=True, capture_output=True)
    subprocess.run([str(diamond), 'blastp', '--very-sensitive', '-e', '1e-5',
                    '-q', str(OUT / 'seqs/candidate_queries.faa'),
                    '-d', str(OUT / 'scratch/b17_schizo'),
                    '-k', '200', '-o', str(OUT / 'results/diamond_b17schizo.tsv'),
                    '-f', '6', 'qseqid', 'sseqid', 'pident', 'length', 'qlen', 'slen',
                    'evalue', 'bitscore', 'qcovhsp'], check=True, capture_output=True)

    best = {}
    for r in csv.reader(open(OUT / 'results/diamond_b17schizo.tsv'), delimiter='\t'):
        if r[1] not in best or float(r[7]) > float(best[r[1]][7]):
            best[r[1]] = r
    cand_ids = {f'{species_of(m)}|{m}' for m in cand} | {'Schizocladia_ischiensis|CAM9261603.1'}
    # bitscore gap summary
    gap_rows = []
    for sid, r in sorted(best.items(), key=lambda x: -float(x[1][7])):
        gap_rows.append(dict(subject=sid, species=sid.split('|')[0],
            category='candidate' if sid in cand_ids else 'paralog',
            best_query=r[0], pident=r[2], aln_len=r[3], slen=r[5],
            evalue=r[6], bits=r[7], qcov=r[8]))
    with open(OUT / 'results/diamond_best_subjects.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(gap_rows[0].keys())); w.writeheader(); w.writerows(gap_rows)
    noncand = [g for g in gap_rows if g['category'] == 'paralog']
    print('top paralogs', [(g['subject'], g['bits']) for g in noncand[:10]])
    print('candidate bits range', [g['bits'] for g in gap_rows if g['category'] == 'candidate'])

    # taxa selection
    seqs, rows = {}, []
    seen = {}
    for m, s in cand.items():
        sp = species_of(m)
        if s in seen:
            print('identical candidate sequence dropped:', m, '==', seen[s]); continue
        seen[s] = m
        label = f'CAND_OG0012791|{sp}'
        seqs[label] = s
        rows.append(dict(label=label, category='candidate_reconstructed', species=sp,
                         length=len(s), best_bits='', best_pident='',
                         source='stage2 miniprot locus reconstruction'))
    if schizo_seq not in seen:
        seqs['CAND_OG0012791|Schizocladia_ischiensis'] = schizo_seq
        rows.append(dict(label='CAND_OG0012791|Schizocladia_ischiensis', category='candidate',
                         species='Schizocladia_ischiensis', length=len(schizo_seq),
                         best_bits='', best_pident='', source='CAM9261603.1 annotation'))
    proteome = {}
    for k, v in b17.items():
        proteome[f'{species_of(k)}|{k}'] = v
    for k, v in sch.items():
        proteome[f'Schizocladia_ischiensis|{k}'] = v
    eligible = [g for g in noncand if 250 <= int(g['slen']) <= 650 and float(g['bits']) >= 80]
    top = eligible[:90]
    forced = [g for g in eligible if g['species'] in NEG and g not in top]
    for g in top + forced:
        s = proteome[g['subject']]
        if s in seen:
            continue
        seen[s] = g['subject']
        label = 'PARA|' + g['subject']
        seqs[label] = s
        rows.append(dict(label=label, category='paralog_diamond' + ('_forced_neg' if g in forced else ''),
                         species=g['species'], length=len(s), best_bits=g['bits'],
                         best_pident=g['pident'],
                         source=f"DIAMOND very-sensitive e<=1e-5 best vs {g['best_query']}"))
    for acc, name in REFS:
        try:
            txt = urllib.request.urlopen(
                f'https://rest.uniprot.org/uniprotkb/{acc}.fasta', timeout=60).read().decode()
        except Exception as e:
            print('REF fetch fail', acc, e); continue
        s = ''.join(l.strip() for l in txt.splitlines() if not l.startswith('>'))
        hdr = txt.splitlines()[0]
        label = f'REF|{name}|{acc}'
        seqs[label] = s
        rows.append(dict(label=label, category='known_function_ref', species='',
                         length=len(s), best_bits='', best_pident='', source=f'UniProt {hdr}'))
        print('REF', acc, len(s), hdr[:100])
    with open(OUT / 'seqs/tree_input.faa', 'w') as f:
        for k, v in seqs.items():
            f.write(f'>{k}\n{v}\n')
    with open(OUT / 'results/tree_taxa.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print('tree taxa', len(seqs))

    # MAFFT + trim >50% gaps + IQ-TREE
    mafft = BASE / 'tools/env-ortho25/bin/mafft'
    with open(OUT / 'seqs/aln.faa', 'w') as out:
        subprocess.run([str(mafft), '--auto', '--thread', '2', str(OUT / 'seqs/tree_input.faa')],
                       stdout=out, check=True, capture_output=False)
    aln, _ = read_fa(OUT / 'seqs/aln.faa')
    L = len(next(iter(aln.values())))
    keep = [i for i in range(L)
            if sum(1 for s in aln.values() if s[i] == '-') <= 0.5 * len(aln)]
    with open(OUT / 'seqs/aln_trim.faa', 'w') as f:
        for k, v in aln.items():
            f.write(f">{k}\n{''.join(v[i] for i in keep)}\n")
    print('alignment', L, '-> trimmed', len(keep))
    subprocess.run([str(BASE / 'tools/env-ortho25/bin/iqtree3'),
                    '-s', str(OUT / 'seqs/aln_trim.faa'), '-m', 'MFP',
                    '-mset', 'LG,WAG,JTT,VT', '-mrate', 'G', '-B', '1000', '-T', '2',
                    '--prefix', str(OUT / 'results/OG0012791'), '--redo'],
                   check=True, capture_output=True, text=True)
    print('iqtree done')

if __name__ == '__main__':
    main()
