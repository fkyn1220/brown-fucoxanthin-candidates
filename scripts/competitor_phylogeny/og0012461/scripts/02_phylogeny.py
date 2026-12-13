#!/usr/bin/env python3
"""OG0012461 (PF00487 FA_desaturase) paralog phylogeny.

Procedure/criteria copied from audit_response2/stage4_og0012791
(01_og0012791_tree.py + 03_domain_tree.py), which mirrors the candidate
trees in audit_response/stage2_phylogeny:
- CAND: reconstructed brown sequences (stage2_background14, 5 species;
  Ectocarpus sp. dropped if identical to E. siliculosus) + Schizocladia
  CAM9935580.1 annotation (531 aa).
- PARA: DIAMOND blastp --very-sensitive (e<=1e-5, -k 200) of CAND queries vs
  B17 proteome (218,737 proteins, orthogroups/results/all_proteins.faa) +
  Schizocladia proteome (GCA_964200225.2, 21,272, re-fetched 2026-12-12,
  scratch, deleted after) = 240,009 proteins. Best hit per subject;
  length 250-650 aa; bits>=80; top 90 by bits; all negative-side
  (A-only 8 + outside 2) and Hydrurus subjects with bits>=80 force-included.
- REF: characterised PF00487-family enzymes from UniProt (accessions verified
  by header 2026-12-12): desaturases SCD/OLE1/FAD6/FAD7/FAD3/FADS1/FADS2/
  DEGS1, hydroxylases/monooxygenases AlkB/FA2H/FAH12.
- Full-length tree + PF00487-domain-trimmed tree (hmmsearch --cut_ga,
  best domain ali region; taxa without GA hit dropped and recorded).
  MAFFT --auto, columns >50% gaps removed, IQ-TREE 3.1.4
  -m MFP -mset LG,WAG,JTT,VT -mrate G -B 1000 (UFBoot).
- PF00487 GA census over B17+Schizocladia proteome (family denominator).
Outputs: seqs/, results/ (diamond table, best subjects, taxa, domain trim,
treefiles, tree_analysis_{full,domain}.txt with exact candidate split
UFBoot, sister taxa, patristic distances to refs/nearest paralogs).
"""
import csv, subprocess, sys, urllib.request, zipfile
from pathlib import Path

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "competitor_phylogeny/og0012461"
S2 = BASE / "audit_response2/stage2_background14"
BROWN = ['Ectocarpus_siliculosus', 'Ectocarpus_sp', 'Saccharina_japonica',
         'Saccharina_sculpera', 'Sargassum_hemiphyllum', 'Undaria_pinnatifida']
NEG = ['Phaeodactylum_tricornutum', 'Thalassiosira_pseudonana', 'Fistulifera_solaris',
       'Skeletonema_marinoi', 'Pseudo-nitzschia_pungens', 'Isochrysis_galbana',
       'Prymnesium_parvum', 'Pelagomonas_calceolata', 'Microchloropsis_gaditana',
       'Nannochloropsis_oceanica', 'Hydrurus_foetidus']
REFS = [('O00767', 'SCD_human_stearoylCoA_desaturase'),
        ('P21147', 'OLE1_yeast_acylCoA_desaturase'),
        ('P46313', 'FAD6_arabidopsis_delta12_desaturase'),
        ('P46310', 'FAD7_arabidopsis_omega3_desaturase'),
        ('P48623', 'FAD3_arabidopsis_omega3_desaturase'),
        ('O60427', 'FADS1_human_delta5_desaturase'),
        ('O95864', 'FADS2_human_delta6_desaturase'),
        ('O15121', 'DEGS1_human_sphingolipid_delta4_desaturase'),
        ('P12691', 'AlkB_pseudomonas_alkane_1_monooxygenase'),
        ('Q7L5A8', 'FA2H_human_fatty_acid_2_hydroxylase'),
        ('Q41131', 'FAH12_castor_oleate_12_hydroxylase')]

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

def align_and_tree(input_faa, aln_faa, trim_faa, prefix):
    mafft = BASE / 'tools/env-ortho25/bin/mafft'
    with open(aln_faa, 'w') as out:
        subprocess.run([str(mafft), '--auto', '--thread', '2', str(input_faa)],
                       stdout=out, check=True)
    aln, _ = read_fa(aln_faa)
    L = len(next(iter(aln.values())))
    keep = [i for i in range(L)
            if sum(1 for s in aln.values() if s[i] == '-') <= 0.5 * len(aln)]
    with open(trim_faa, 'w') as f:
        for k, v in aln.items():
            f.write(f">{k}\n{''.join(v[i] for i in keep)}\n")
    print(input_faa.name, 'alignment', L, '-> trimmed', len(keep), 'taxa', len(aln), flush=True)
    r = subprocess.run([str(BASE / 'tools/env-ortho25/bin/iqtree3'),
                        '-s', str(trim_faa), '-m', 'MFP',
                        '-mset', 'LG,WAG,JTT,VT', '-mrate', 'G', '-B', '1000', '-T', '2',
                        '--prefix', str(prefix), '--redo'],
                       capture_output=True, text=True)
    print(r.stdout[-1500:], r.stderr[-500:])
    if r.returncode != 0:
        raise SystemExit(f'iqtree failed for {prefix}')
    return L, len(keep)

def main():
    (OUT / 'seqs').mkdir(exist_ok=True); (OUT / 'results').mkdir(exist_ok=True)
    recon, _ = read_fa(S2 / 'seqs/reconstructed_brown.faa')
    cand = {}
    for k, v in recon.items():
        og, member, _ = k.split('|')
        if og == 'OG0012461':
            cand[member] = v
    schizo_best, _ = read_fa(S2 / 'seqs/schizocladia_best_hits.faa')
    schizo_seq = [v for k, v in schizo_best.items() if k.startswith('OG0012461|')][0]
    print('candidates', {k: len(v) for k, v in cand.items()}, 'schizo', len(schizo_seq))
    with open(OUT / 'seqs/candidate_queries.faa', 'w') as f:
        for m, s in cand.items():
            f.write(f'>CAND|{species_of(m)}|{m}\n{s}\n')
        f.write(f'>CAND|Schizocladia_ischiensis|CAM9935580.1\n{schizo_seq}\n')

    b17, _ = read_fa(BASE / 'orthogroups/results/all_proteins.faa')
    sch_path = OUT / 'scratch/schizocladia_protein.faa'
    if not sch_path.exists():
        sch_path.parent.mkdir(parents=True, exist_ok=True)
        zpath = OUT / 'scratch/schizo_prot.zip'
        urllib.request.urlretrieve(
            'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/'
            'GCA_964200225.2/download?include_annotation_type=PROT_FASTA', zpath)
        with zipfile.ZipFile(zpath) as z:
            data = z.read('ncbi_dataset/data/GCA_964200225.2/protein.faa')
        sch_path.write_bytes(data)
    sch, _ = read_fa(sch_path)
    combined = OUT / 'scratch/b17_schizo_proteome.faa'
    with open(combined, 'w') as f:
        for k, v in b17.items():
            f.write(f'>{species_of(k)}|{k}\n{v}\n')
        for k, v in sch.items():
            f.write(f'>Schizocladia_ischiensis|{k}\n{v}\n')
    print('proteome denominator', len(b17), '+', len(sch), '=', len(b17) + len(sch), flush=True)
    diamond = BASE / 'tools/env-predict/bin/diamond'
    subprocess.run([str(diamond), 'makedb', '--in', str(combined),
                    '-d', str(OUT / 'scratch/b17_schizo')], check=True, capture_output=True)
    subprocess.run([str(diamond), 'blastp', '--very-sensitive', '-e', '1e-5',
                    '-q', str(OUT / 'seqs/candidate_queries.faa'),
                    '-d', str(OUT / 'scratch/b17_schizo'),
                    '-k', '200', '-o', str(OUT / 'results/diamond_b17schizo.tsv'),
                    '-f', '6', 'qseqid', 'sseqid', 'pident', 'length', 'qlen', 'slen',
                    'evalue', 'bitscore', 'qcovhsp'], check=True, capture_output=True)

    # PF00487 GA census (family denominator, as stage2 PF01494/PF03171 counts)
    dom = OUT / 'results/hmm_PF00487_b17schizo.domtbl'
    subprocess.run([str(BASE / 'tools/env-predict/bin/hmmsearch'), '--cut_ga', '--cpu', '2',
                    '--domtblout', str(dom), '-o', str(dom) + '.out',
                    str(BASE / 'audit_response/stage6_family_expansion/hmm/PF00487.hmm'),
                    str(combined)], check=True, capture_output=True, text=True)
    ga_targets = set()
    for line in open(dom):
        if not line.startswith('#'):
            ga_targets.add(line.split()[0])
    from collections import Counter
    print('PF00487 GA proteins', len(ga_targets), Counter(t.split('|')[0] for t in ga_targets))

    best = {}
    for r in csv.reader(open(OUT / 'results/diamond_b17schizo.tsv'), delimiter='\t'):
        if r[1] not in best or float(r[7]) > float(best[r[1]][7]):
            best[r[1]] = r
    cand_ids = {f'{species_of(m)}|{m}' for m in cand} | {'Schizocladia_ischiensis|CAM9935580.1'}
    gap_rows = []
    for sid, r in sorted(best.items(), key=lambda x: -float(x[1][7])):
        gap_rows.append(dict(subject=sid, species=sid.split('|')[0],
            category='candidate' if sid in cand_ids else 'paralog',
            best_query=r[0], pident=r[2], aln_len=r[3], slen=r[5],
            evalue=r[6], bits=r[7], qcov=r[8],
            pf00487_ga='yes' if sid in ga_targets else 'no'))
    with open(OUT / 'results/diamond_best_subjects.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(gap_rows[0].keys())); w.writeheader(); w.writerows(gap_rows)
    noncand = [g for g in gap_rows if g['category'] == 'paralog']
    print('top paralogs', [(g['subject'], g['bits'], g['pident']) for g in noncand[:15]])
    print('candidate bits', [(g['subject'], g['bits']) for g in gap_rows if g['category'] == 'candidate'])
    print('neg-side best per species:')
    for sp in NEG:
        gg = [g for g in noncand if g['species'] == sp]
        print(' ', sp, (gg[0]['subject'], gg[0]['bits'], gg[0]['pident']) if gg else 'no hit e<=1e-5')

    seqs, rows, seen = {}, [], {}
    for m, s in cand.items():
        sp = species_of(m)
        if s in seen:
            print('identical candidate sequence dropped:', m, '==', seen[s]); continue
        seen[s] = m
        label = f'CAND_OG0012461|{sp}'
        seqs[label] = s
        rows.append(dict(label=label, category='candidate_reconstructed', species=sp,
                         length=len(s), best_bits='', best_pident='',
                         source='stage2 miniprot locus reconstruction'))
    if schizo_seq not in seen:
        seqs['CAND_OG0012461|Schizocladia_ischiensis'] = schizo_seq
        rows.append(dict(label='CAND_OG0012461|Schizocladia_ischiensis', category='candidate',
                         species='Schizocladia_ischiensis', length=len(schizo_seq),
                         best_bits='', best_pident='', source='CAM9935580.1 annotation'))
    proteome = {f'{species_of(k)}|{k}': v for k, v in b17.items()}
    proteome.update({f'Schizocladia_ischiensis|{k}': v for k, v in sch.items()})
    eligible = [g for g in noncand if 250 <= int(g['slen']) <= 650 and float(g['bits']) >= 80]
    top = eligible[:90]
    forced = [g for g in eligible if g['species'] in NEG and g not in top]
    print('eligible paralogs', len(eligible), 'top', len(top), 'forced neg', len(forced))
    for g in top + forced:
        s = proteome[g['subject']]
        if s in seen:
            print('identical paralog dropped', g['subject']); continue
        seen[s] = g['subject']
        label = 'PARA|' + g['subject']
        seqs[label] = s
        rows.append(dict(label=label,
                         category='paralog_diamond' + ('_forced_neg' if g in forced else ''),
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
    print('tree taxa', len(seqs), flush=True)

    align_and_tree(OUT / 'seqs/tree_input.faa', OUT / 'seqs/aln.faa',
                   OUT / 'seqs/aln_trim.faa', OUT / 'results/OG0012461')

    # domain-trimmed tree (stage4 03_domain_tree.py procedure, PF00487)
    sys.path.insert(0, str(BASE / 'audit_response/stage4_background/scripts'))
    from common import parse_domtbl
    dom2 = OUT / 'results/tree_input_PF00487_cutga.domtbl'
    subprocess.run([str(BASE / 'tools/env-predict/bin/hmmsearch'), '--cut_ga',
                    '--domtblout', str(dom2), '-o', str(dom2) + '.out',
                    str(BASE / 'audit_response/stage6_family_expansion/hmm/PF00487.hmm'),
                    str(OUT / 'seqs/tree_input.faa')],
                   check=True, capture_output=True, text=True)
    best_dom = {}
    for h in parse_domtbl(str(dom2)):
        if h['target'] not in best_dom or h['dom_score'] > best_dom[h['target']]['dom_score']:
            best_dom[h['target']] = h
    drows, trimmed = [], {}
    for k, s in seqs.items():
        h = best_dom.get(k)
        if not h:
            drows.append(dict(label=k, full_len=len(s), domain='', domain_len='',
                              hmm_cov='', dom_score='', note='no GA PF00487 hit, dropped'))
            continue
        sub = s[h['ali_from'] - 1:h['ali_to']]
        trimmed[k] = sub
        drows.append(dict(label=k, full_len=len(s), domain=f"{h['ali_from']}-{h['ali_to']}",
                          domain_len=len(sub), hmm_cov=round(h['hmm_cov'], 3),
                          dom_score=h['dom_score'], note=''))
    with open(OUT / 'results/domain_trim.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(drows[0].keys())); w.writeheader(); w.writerows(drows)
    with open(OUT / 'seqs/tree_input_domain.faa', 'w') as f:
        for k, v in trimmed.items():
            f.write(f'>{k}\n{v}\n')
    print('domain taxa', len(seqs), '->', len(trimmed))
    for r in drows:
        if r['label'].startswith('CAND') or r['note']:
            print(r)
    align_and_tree(OUT / 'seqs/tree_input_domain.faa', OUT / 'seqs/aln_domain.faa',
                   OUT / 'seqs/aln_domain_trim.faa', OUT / 'results/OG0012461_domain')
    print('done')

if __name__ == '__main__':
    main()
