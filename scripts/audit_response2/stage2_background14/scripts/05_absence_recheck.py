#!/usr/bin/env python3
"""Absence recheck with UNIFORM reconstructed queries for all 16 OGs.

Original absence values used truncated OG-member representatives (background)
or the 272aa core (OG0010211). Here the query per OG is the longest
reconstructed brown sequence (candidates: corrected sequences), searched
against the same 10 negative-side genomes (orthogroups/genomes_neg, accessions
as stage6 absence_relaxed_oxido.py) by DIAMOND blastx e<=1e-5 on 20kb
fragments (18kb step), best bits per species. Thresholds bits>=80 / >=50
as before. Absence = 'no detectable homolog found' at these thresholds.
Also: PF00487 His-box sensitivity (stage4 regex H..HH|H.HH vs desaturase
His-box spacing HxH/HxxH/HxxxH, >=2 boxes) for OG0009445/OG0012461.
"""
import csv, re, subprocess, sys, tempfile
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage2_background14"
NEG = {'Phaeodactylum_tricornutum': 'GCA_055434865.1',
       'Thalassiosira_pseudonana': 'GCA_000149405.2',
       'Fistulifera_solaris': 'GCA_030295235.1',
       'Skeletonema_marinoi': 'GCA_030544225.1',
       'Pseudo-nitzschia_pungens': 'GCA_037355855.1',
       'Isochrysis_galbana': 'GCA_018136815.1',
       'Prymnesium_parvum': 'GCA_040529085.1',
       'Pelagomonas_calceolata': 'GCA_918797485.2',
       'Microchloropsis_gaditana': 'GCA_002838785.1',
       'Nannochloropsis_oceanica': 'GCA_051622145.2'}
OG16 = ("OG0001048 OG0001086 OG0006575 OG0007267 OG0007531 OG0009428 OG0009445 "
        "OG0009532 OG0009533 OG0009754 OG0010111 OG0010211 OG0010448 OG0012280 "
        "OG0012461 OG0012791").split()

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif n: d[n] += l.strip()
    return d

def main():
    seqs = read_fa(OUT / 'seqs/all16_reconstructed_brown.faa')
    reps = {}
    for og in OG16:
        cand = {k: v for k, v in seqs.items() if k.startswith(og + '|')}
        clean = {k: v for k, v in cand.items() if '*' not in v}
        pool = clean or cand  # longest stop-free reconstruction (OG0012280 Undaria has 15 stops)
        k = max(pool, key=lambda x: len(pool[x]))
        reps[og] = (k, cand[k])
    with open(OUT / 'seqs/absence_reps_reconstructed.faa', 'w') as f:
        for og, (k, v) in reps.items():
            f.write(f'>{og}|{k.split("|")[1]}\n{v}\n')
    print('reps', {og: len(v) for og, (k, v) in reps.items()})
    # His-box sensitivity
    rows_his = []
    for og in ('OG0009445', 'OG0012461'):
        for k, s in seqs.items():
            if not k.startswith(og + '|'):
                continue
            stage4 = bool(re.search(r'H..HH|H.HH', s))
            boxes = re.findall(r'H.{1,3}H', s)
            rows_his.append(dict(og=og, member=k.split('|')[1], length=len(s),
                                 stage4_regex=stage4, his_boxes_ge2=len(boxes) >= 2,
                                 n_his_box_matches=len(boxes)))
    with open(OUT / 'results/hisbox_sensitivity.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows_his[0].keys())); w.writeheader(); w.writerows(rows_his)
    for r in rows_his:
        print(r)

    BIN = BASE / 'tools/env-predict/bin/diamond'
    scratch = OUT / 'scratch_absence'; scratch.mkdir(exist_ok=True)
    db = scratch / 'reps_recon'
    subprocess.run([str(BIN), 'makedb', '--ignore-warnings', '--in',
                    str(OUT / 'seqs/absence_reps_reconstructed.faa'), '-d', str(db)],
                   check=True, capture_output=True)
    subset = sys.argv[1:] or OG16
    out_rows = []
    for sp, acc in NEG.items():
        genome = BASE / f'orthogroups/genomes_neg/{acc}.fna'
        contigs, name, buf = [], None, []
        for line in open(genome):
            if line.startswith('>'):
                if name: contigs.append((name, ''.join(buf)))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
        if name: contigs.append((name, ''.join(buf)))
        frags = []
        for nm, s in contigs:
            if len(s) <= 20000:
                frags.append((nm, 0, s))
            else:
                for start in range(0, len(s), 18000):
                    frags.append((nm, start, s[start:start+20000]))
                    if start + 20000 >= len(s):
                        break
        best = {}
        with tempfile.TemporaryDirectory(dir=str(scratch)) as td:
            bins, cur, cl = [], [], 0
            for fr in frags:
                if cur and cl + len(fr[2]) > 40_000_000:
                    bins.append(cur); cur, cl = [], 0
                cur.append(fr); cl += len(fr[2])
            if cur: bins.append(cur)
            for i, b in enumerate(bins):
                qf, of = f'{td}/q{i}.fa', f'{td}/o{i}.tsv'
                with open(qf, 'w') as fh:
                    for nm, start, s in b:
                        fh.write(f'>{nm}__{start}\n{s}\n')
                subprocess.run([str(BIN), 'blastx', '-d', str(db), '-q', qf, '-o', of,
                                '-e', '1e-5', '-k', '10', '--threads', '4', '-b', '1.0',
                                '-f', '6', 'qseqid', 'sseqid', 'pident', 'length',
                                'evalue', 'bitscore', 'slen'],
                               check=True, capture_output=True, text=True)
                for line in open(of):
                    f = line.rstrip('\n').split('\t')
                    og = f[1].split('|')[0]
                    rec = dict(species=sp, accession=acc, orthogroup=og,
                               best_bits=float(f[5]), best_pident=float(f[2]),
                               best_aln_len=int(f[3]), best_evalue=float(f[4]))
                    if og not in best or rec['best_bits'] > best[og]['best_bits']:
                        best[og] = rec
        for og in subset:
            out_rows.append(best.get(og, dict(species=sp, accession=acc, orthogroup=og,
                                              best_bits=0, best_pident='', best_aln_len='',
                                              best_evalue='')))
        print(sp, 'done', [(k, v['best_bits']) for k, v in sorted(best.items())
                            if v['best_bits'] >= 50])
    bysp = OUT / 'results/absence_recon_by_species.csv'
    if subset != OG16 and bysp.exists():
        old = [r for r in csv.DictReader(open(bysp)) if r['orthogroup'] not in subset]
        out_rows = old + [{k: str(v) for k, v in r.items()} for r in out_rows]
        for r in out_rows:
            r['best_bits'] = float(r['best_bits'])
    with open(bysp, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys())); w.writeheader(); w.writerows(out_rows)
    summ = []
    for og in OG16:
        sub = [x for x in out_rows if x['orthogroup'] == og]
        summ.append(dict(orthogroup=og, rep=reps[og][0], rep_len=len(reps[og][1]),
                         n_neg_bits80=sum(x['best_bits'] >= 80 for x in sub),
                         n_neg_bits50=sum(x['best_bits'] >= 50 for x in sub),
                         max_bits_neg=max(x['best_bits'] for x in sub),
                         species_bits80=';'.join(x['species'] for x in sub if x['best_bits'] >= 80)))
    with open(OUT / 'results/absence_recon_summary.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(summ[0].keys())); w.writeheader(); w.writerows(summ)
    for s in summ:
        print(s)

if __name__ == '__main__':
    main()
