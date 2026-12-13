#!/usr/bin/env python3
"""OG0010111 (full-length CYP, new competitor) paralog phylogeny.

Mirrors audit_response2/stage4_og0012791/scripts/01_og0012791_tree.py and
audit_response/stage2_phylogeny candidate trees:
- CAND: reconstructed brown sequences (audit_response2/stage2, 6 spp,
  538-548aa) + Schizocladia CAM9902727.1 annotation (540aa).
  Ectocarpus sp. dropped from tree if identical to E. siliculosus
  (distribution still counts it as a separate species).
- PARA: DIAMOND blastp --very-sensitive (e<=1e-5, -k 500; CYP is a large
  paralogous family so -k raised from 200) of CAND queries vs B17 proteome
  (218,737 proteins, orthogroups/results/all_proteins.faa) + Schizocladia
  proteome (GCA_964200225.2 protein.faa, re-fetched, scratch, deleted after).
  Best hit per subject; length 300-700aa (CYP full length ~450-600aa;
  OG0012791 used 250-650aa for AKR); bits>=80; top 90 by bits.
  All negative-side (10 spp) and Hydrurus subjects meeting length/bits
  criteria are force-included even if outside top 90
  (absence-interleaving check, same as OG0012791).
- REF: characterised CYPs from UniProt Swiss-Prot (fetched by accession,
  header recorded in tree_taxa.csv): carotenoid hydroxylases CYP97A3/B3/C1,
  ABA 8'-hydroxylase CYP707A1 (acts downstream of neoxanthin cleavage),
  fatty-acid omega-hydroxylase CYP86A1, CYP51, human CYP3A4.
Alignment MAFFT --auto, columns with >50% gaps removed (stage2 rule).
IQ-TREE 3.1.4 -m MFP -mset LG,WAG,JTT,VT -mrate G -B 1000 (UFBoot).
"""
import csv, subprocess, urllib.request, zipfile
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "competitor_phylogeny/og0010111"
S2 = BASE / "audit_response2/stage2_background14"
BROWN = ['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica',
         'Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']
NEG = ['Phaeodactylum_tricornutum','Thalassiosira_pseudonana','Fistulifera_solaris',
       'Skeletonema_marinoi','Pseudo-nitzschia_pungens','Isochrysis_galbana',
       'Prymnesium_parvum','Pelagomonas_calceolata','Microchloropsis_gaditana',
       'Nannochloropsis_oceanica','Hydrurus_foetidus']
# Same-locus split-model fragments: the OG0010111 brown members are the
# N-terminal 129-179aa fragments of a gene model split in two in every brown
# species (Ectocarpus CBJ48572.1 179aa + CBJ48571.1 377aa, adjacent models,
# same contig/strand in all 6 spp; complementary query ranges q1-150 vs
# q165-538). The reconstructed candidate joins both fragments, so these
# subjects are candidate-locus fragments, NOT paralogs, and are excluded
# from the paralog set / tree (recorded in diamond_best_subjects.csv).
SAME_LOCUS = {'Ectocarpus_siliculosus|Ectocarpus_siliculosus__9040',
              'Ectocarpus_sp|Ectocarpus_sp__1689',
              'Saccharina_japonica|Saccharina_japonica__12917',
              'Saccharina_sculpera|Saccharina_sculpera__11086',
              'Sargassum_hemiphyllum|Sargassum_hemiphyllum__4950',
              'Undaria_pinnatifida|Undaria_pinnatifida__8840'}
REFS = [('Q93VK5','CYP97A3_LUT5_arabidopsis_beta_carotene_hydroxylase'),
        ('O23365','CYP97B3_arabidopsis_carotenoid_hydroxylase'),
        ('Q6TBX7','CYP97C1_LUT1_arabidopsis_epsilon_monooxygenase'),
        ('Q949P1','CYP707A1_arabidopsis_ABA_8prime_hydroxylase'),
        ('P48422','CYP86A1_arabidopsis_fatty_acid_omega_hydroxylase'),
        ('P10613','CYP51_candida_lanosterol_14alpha_demethylase'),
        ('P08684','CYP3A4_human')]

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
    for d in ('seqs','results','scratch'):
        (OUT / d).mkdir(parents=True, exist_ok=True)
    recon = read_fa(S2 / 'seqs/reconstructed_brown.faa')
    cand = {}
    for k, v in recon.items():
        og, member, _ = k.split('|')
        if og == 'OG0010111':
            cand[member] = v
    schizo_best = read_fa(S2 / 'seqs/schizocladia_best_hits.faa')
    schizo_seq = [v for k, v in schizo_best.items() if k.startswith('OG0010111|')][0]
    print('candidates', {k: len(v) for k, v in cand.items()}, 'schizo', len(schizo_seq))
    with open(OUT / 'seqs/candidate_queries.faa', 'w') as f:
        for m, s in cand.items():
            f.write(f'>CAND|{species_of(m)}|{m}\n{s}\n')
        f.write(f'>CAND|Schizocladia_ischiensis|CAM9902727.1\n{schizo_seq}\n')

    b17 = read_fa(BASE / 'orthogroups/results/all_proteins.faa')
    sch_path = OUT / 'scratch/schizocladia_protein.faa'
    if not sch_path.exists():
        zpath = OUT / 'scratch/schizo_prot.zip'
        urllib.request.urlretrieve(
            'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'
            'GCA_964200225.2/download?include_annotation_type=PROT_FASTA', zpath)
        with zipfile.ZipFile(zpath) as z:
            data = z.read('ncbi_dataset/data/GCA_964200225.2/protein.faa')
        sch_path.write_bytes(data)
    sch = read_fa(sch_path)
    combined = OUT / 'scratch/b17_schizo_proteome.faa'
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
                    '-k', '500', '-o', str(OUT / 'results/diamond_b17schizo.tsv'),
                    '-f', '6', 'qseqid', 'sseqid', 'pident', 'length', 'qlen', 'slen',
                    'evalue', 'bitscore', 'qcovhsp', 'qstart', 'qend', 'sstart', 'send'],
                   check=True, capture_output=True)

    best = {}
    for r in csv.reader(open(OUT / 'results/diamond_b17schizo.tsv'), delimiter='\t'):
        if r[1] not in best or float(r[7]) > float(best[r[1]][7]):
            best[r[1]] = r
    cand_ids = {f'{species_of(m)}|{m}' for m in cand} | {'Schizocladia_ischiensis|CAM9902727.1'}
    gap_rows = []
    for sid, r in sorted(best.items(), key=lambda x: -float(x[1][7])):
        gap_rows.append(dict(subject=sid, species=sid.split('|')[0],
            category=('candidate' if sid in cand_ids else
                      'candidate_locus_fragment' if sid in SAME_LOCUS else 'paralog'),
            best_query=r[0], pident=r[2], aln_len=r[3], slen=r[5],
            evalue=r[6], bits=r[7], qcov=r[8],
            qrange=f'{r[9]}-{r[10]}/{r[4]}', srange=f'{r[11]}-{r[12]}/{r[5]}'))
    with open(OUT / 'results/diamond_best_subjects.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(gap_rows[0].keys())); w.writeheader(); w.writerows(gap_rows)
    noncand = [g for g in gap_rows if g['category'] == 'paralog']
    print('unique subjects', len(gap_rows), 'paralogs', len(noncand))
    print('top paralogs', [(g['subject'], g['bits'], g['pident']) for g in noncand[:15]])
    print('candidate bits', [(g['subject'], g['bits']) for g in gap_rows if g['category'] == 'candidate'])

    seqs, rows, seen = {}, [], {}
    for m, s in cand.items():
        sp = species_of(m)
        if s in seen:
            print('identical candidate sequence dropped:', m, '==', seen[s]); continue
        seen[s] = m
        label = f'CAND_OG0010111|{sp}'
        seqs[label] = s
        rows.append(dict(label=label, category='candidate_reconstructed', species=sp,
                         length=len(s), best_bits='', best_pident='',
                         source='stage2 miniprot locus reconstruction'))
    if schizo_seq not in seen:
        seqs['CAND_OG0010111|Schizocladia_ischiensis'] = schizo_seq
        rows.append(dict(label='CAND_OG0010111|Schizocladia_ischiensis', category='candidate',
                         species='Schizocladia_ischiensis', length=len(schizo_seq),
                         best_bits='', best_pident='', source='CAM9902727.1 annotation'))
    proteome = {f'{species_of(k)}|{k}': v for k, v in b17.items()}
    proteome.update({f'Schizocladia_ischiensis|{k}': v for k, v in sch.items()})
    eligible = [g for g in noncand if 300 <= int(g['slen']) <= 700 and float(g['bits']) >= 80]
    top = eligible[:90]
    forced = [g for g in eligible if g['species'] in NEG and g not in top]
    print('eligible paralogs', len(eligible), 'top90 bits range',
          (top[0]['bits'], top[-1]['bits']) if top else None, 'forced neg', len(forced))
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
        txt = urllib.request.urlopen(
            f'https://rest.uniprot.org/uniprotkb/{acc}.fasta', timeout=60).read().decode()
        s = ''.join(l.strip() for l in txt.splitlines() if not l.startswith('>'))
        hdr = txt.splitlines()[0]
        label = f'REF|{name}|{acc}'
        seqs[label] = s
        rows.append(dict(label=label, category='known_function_ref', species='',
                         length=len(s), best_bits='', best_pident='', source=f'UniProt {hdr}'))
        print('REF', acc, len(s), hdr[:110])
    with open(OUT / 'seqs/tree_input.faa', 'w') as f:
        for k, v in seqs.items():
            f.write(f'>{k}\n{v}\n')
    with open(OUT / 'results/tree_taxa.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print('tree taxa', len(seqs))

    mafft = BASE / 'tools/env-ortho25/bin/mafft'
    with open(OUT / 'seqs/aln.faa', 'w') as out:
        subprocess.run([str(mafft), '--auto', '--thread', '2', str(OUT / 'seqs/tree_input.faa')],
                       stdout=out, check=True)
    aln = read_fa(OUT / 'seqs/aln.faa')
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
                    '--prefix', str(OUT / 'results/OG0010111'), '--redo'],
                   check=True, capture_output=True, text=True)
    print('iqtree done')

if __name__ == '__main__':
    main()
