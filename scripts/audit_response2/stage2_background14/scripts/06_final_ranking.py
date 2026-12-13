#!/usr/bin/env python3
"""Final 16-OG ranking under uniform reconstruction, with two corrections
discovered during this stage, both applied uniformly and labelled:
 (1) PF00487 His-box motif: stage4 regex (H..HH|H.HH) misses desaturase
     His-box spacing (HxH/HxxH/HxxxH); OG0012461 has >=2 His boxes in 5/5
     reconstructed members (results/hisbox_sensitivity.csv). Corrected motif
     = >=2 His boxes for PF00487 OGs; stage4-regex result kept alongside.
 (2) Absence: rechecked with longest reconstructed query for all 16 OGs
     (results/absence_recon_summary.csv) instead of truncated reps.
Sensitivity: funnel re-scored with best-score (not longest-clean) miniprot
model per locus (seqs/reconstructed_brown_bestscore.faa; candidates unchanged).
"""
import csv, collections, subprocess, sys
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage2_background14"
sys.path.insert(0, str(BASE / 'audit_response/stage4_background/scripts'))
from common import BROWN, motif_present, parse_domtbl, species_of, median, write_csv
OG16 = ("OG0001048 OG0001086 OG0006575 OG0007267 OG0007531 OG0009428 OG0009445 "
        "OG0009532 OG0009533 OG0009754 OG0010111 OG0010211 OG0010448 OG0012280 "
        "OG0012461 OG0012791").split()

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif n: d[n] += l.strip()
    return d

def stage_of(low, length, complete, motif, absence):
    s = 'domain'
    if low: s = 'low_copy'
    if low and length: s = 'length'
    if low and length and complete: s = 'completeness'
    if low and length and complete and motif: s = 'motif'
    if low and length and complete and motif and absence: s = 'absence_clean'
    return s

def main():
    rows = {r['orthogroup']: r for r in
            csv.DictReader(open(OUT / 'results/ranking16_uniform_reconstructed.csv'))}
    absence = {r['orthogroup']: r for r in
               csv.DictReader(open(OUT / 'results/absence_recon_summary.csv'))}
    his = collections.defaultdict(list)
    for r in csv.DictReader(open(OUT / 'results/hisbox_sensitivity.csv')):
        his[r['og']].append(r['his_boxes_ge2'] == 'True')
    final = []
    for og in OG16:
        r = dict(rows[og]); a = absence[og]
        motif_corr = int(r['pass_motif'])
        if r['primary_pfam_recon'] == 'PF00487' and his.get(og):
            motif_corr = int(sum(his[og]) / len(his[og]) >= 0.5)
        absence_clean = int(int(a['n_neg_bits80']) == 0)
        r.update(motif_frac_corrected=(round(sum(his[og]) / len(his[og]), 3)
                                       if r['primary_pfam_recon'] == 'PF00487' and his.get(og)
                                       else r['motif_frac_recon']),
                 pass_motif_corrected=motif_corr,
                 absence_recon_n_bits80=a['n_neg_bits80'],
                 absence_recon_max_bits=a['max_bits_neg'],
                 absence_recon_species_bits80=a['species_bits80'],
                 absence_rep_len=a['rep_len'],
                 pass_absence_clean_recon=absence_clean,
                 funnel_stage_final=stage_of(int(r['pass_low_copy']), int(r['pass_length']),
                                             int(r['pass_completeness']), motif_corr,
                                             absence_clean))
        final.append(r)
    stage_rank = {'absence_clean': 6, 'motif': 5, 'completeness': 4, 'length': 3,
                  'low_copy': 2, 'domain': 1}
    final.sort(key=lambda r: (-stage_rank[r['funnel_stage_final']], -int(r['n_brown']),
                              float(r['absence_recon_max_bits'])))
    for i, r in enumerate(final, 1):
        r['rank_funnel'] = i
    write_csv(str(OUT / 'results/ranking16_final.csv'), final)
    for r in final:
        print(r['rank_funnel'], r['orthogroup'], r['primary_family_recon'],
              f"{r['n_brown']}/6", r['funnel_stage_final'],
              'motifcorr', r['pass_motif_corrected'],
              'abs80', r['absence_recon_n_bits80'], 'maxbits', r['absence_recon_max_bits'])
    # funnel counts final
    steps = [('brown>=5, negative-side 0/10', 2948, []),
             ('+ oxidoreductase domain GA (union panels)', 16, OG16)]
    cur = final
    for label, key in [('+ low copy (mean<=1.5, max<=3)', 'pass_low_copy'),
                       ('+ length (max 250-900, median>=200)', 'pass_length'),
                       ('+ domain completeness (hit >=brown-1 sp, HMMcov med>=0.6)', 'pass_completeness'),
                       ('+ catalytic motif >=50% (PF00487 His-box corrected)', 'pass_motif_corrected'),
                       ('+ absence clean, reconstructed query (neg bits>=80 in 0/10)', 'pass_absence_clean_recon')]:
        cur = [x for x in cur if int(x[key])]
        steps.append((label, len(cur), [x['orthogroup'] for x in cur]))
    write_csv(str(OUT / 'results/funnel_final.csv'),
              [dict(step=s, n_ogs=n, orthogroups=';'.join(o)) for s, n, o in steps])
    for s, n, o in steps:
        print(s, n, o)

    # --- sensitivity: best-score model per locus ---
    best = {}
    for k, v in read_fa(OUT / 'seqs/reconstructed_brown_bestscore.faa').items():
        og, member, _ = k.split('|')
        best[f'{og}|{member}'] = v
    recon = read_fa(OUT / 'seqs/all16_reconstructed_brown.faa')
    for k, v in recon.items():
        if k.startswith(('OG0010211|', 'OG0012280|')):
            best[k] = v
    with open(OUT / 'seqs/all16_bestscore_brown.faa', 'w') as f:
        for k, v in best.items():
            f.write(f'>{k}\n{v}\n')
    panels = {'oxido7': BASE / 'orthogroups/results/oxidoreductase7.hmm',
              'partner16': BASE / 'partner_search/partner/hmm/partner16.hmm',
              'expansion12': BASE / 'audit_response/stage6_family_expansion/hmm/expansion12.hmm'}
    hits = collections.defaultdict(list)
    for panel, hmm in panels.items():
        dom = OUT / f'results/all16_bestscore_{panel}_cutga.domtbl'
        subprocess.run([str(BASE / 'tools/env-predict/bin/hmmsearch'), '--cut_ga',
                        '--domtblout', str(dom), '-o', str(dom) + '.out',
                        str(hmm), str(OUT / 'seqs/all16_bestscore_brown.faa')],
                       check=True, capture_output=True, text=True)
        for h in parse_domtbl(str(dom)):
            hits[h['target']].append(h)
    prof = {r['orthogroup']: r for r in
            csv.DictReader(open(BASE / 'orthogroups/results/orthogroup_profiles.csv'))}
    sens = []
    for og in OG16:
        members = [m for m in prof[og]['members'].split(';')
                   if species_of(m) in BROWN and f'{og}|{m}' in best]
        lens = [len(best[f'{og}|{m}']) for m in members]
        pfam_hits = collections.defaultdict(list)
        for m in members:
            for h in hits.get(f'{og}|{m}', []):
                pfam_hits[h['pfam']].append((m, h))
        def stats(p):
            ms = pfam_hits[p]
            return (len(set(species_of(m) for m, _ in ms)),
                    median([h['hmm_cov'] for _, h in ms]), p)
        if pfam_hits:
            hitsp, cov, pfam = sorted([stats(p) for p in pfam_hits], reverse=True)[0]
        else:
            hitsp, cov, pfam = 0, '', ''
        motif = [motif_present(pfam, best[f'{og}|{m}']) for m in members] if pfam else []
        motif = [x for x in motif if x is not None]
        motif_frac = round(sum(motif) / len(motif), 3) if motif else ''
        n_brown = int(prof[og]['n_brown'])
        complete = int(hitsp >= max(4, n_brown - 1) and isinstance(cov, float) and cov >= 0.6)
        sens.append(dict(orthogroup=og, bestscore_len_med=int(median(lens)),
                         bestscore_len_max=max(lens), primary_pfam_bestscore=pfam,
                         hit_species_bestscore=hitsp,
                         hmm_cov_med_bestscore=round(cov, 3) if cov != '' else '',
                         motif_frac_bestscore=motif_frac, pass_completeness_bestscore=complete))
        print('SENS', sens[-1])
    write_csv(str(OUT / 'results/sensitivity_bestscore.csv'), sens)

if __name__ == '__main__':
    main()
