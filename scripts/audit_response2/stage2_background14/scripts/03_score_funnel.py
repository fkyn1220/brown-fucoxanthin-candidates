#!/usr/bin/env python3
"""Re-score all 16 oxidoreductase OGs under a UNIFORM reconstructed-sequence standard.

14 background OGs: miniprot locus reconstructions from 02 (every brown member locus).
2 candidates: existing corrected sequences (stage4 candidates_corrected.faa:
OG0010211 stage1 extended 364-408aa; OG0012280 locus reconstruction 463-480aa).
Criteria identical to stage4 (stage4_6_tables.py funnel + common.py motifs):
 low copy: mean copies per brown species present <=1.5 and max <=3
 length: brown max 250-900aa and median >=200aa
 completeness: primary Pfam GA hit in >=max(4, n_brown-1) brown species and
               median HMM coverage (over GA domain hits) >=0.6
 motif: family catalytic motif (common.py) in >=50% of brown members (NA = not pass)
 absence clean: negative-side 10 genomes bits>=80 in 0 species
   (absence values transcribed: orthogroups absence_verification + stage6
    relaxed_oxido_absence_summary for brown5 OGs; queries were original reps,
    so this axis is unchanged by reconstruction and is labelled as such)
Primary Pfam is re-derived from reconstructed sequences by the stage4 rule
(most brown species covered, then median HMM coverage); the original primary
is also reported so any switch is visible.
HMM panels: oxidoreductase7 + partner16 + expansion12 (union, GA thresholds),
hmmsearch --cut_ga (HMMER, tools/env-predict).
"""
import csv, collections, os, subprocess, sys
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage2_background14"
sys.path.insert(0, str(BASE / 'audit_response/stage4_background/scripts'))
from common import BROWN, FAMILY, motif_present, parse_domtbl, species_of, median, write_csv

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
    prof = {r['orthogroup']: r for r in
            csv.DictReader(open(BASE / 'orthogroups/results/orthogroup_profiles.csv'))}
    orig = {r['orthogroup']: r for r in csv.DictReader(
        open(BASE / 'audit_response/stage4_background/results/background_oxidoreductase_2948_subset.csv'))}
    absence = {}
    for r in csv.DictReader(open(BASE / 'orthogroups/results/absence_verification.csv')):
        absence[r['orthogroup']] = (r['n_neg_species_bits80'], r['max_bits_neg'])
    for r in csv.DictReader(open(BASE / 'audit_response/stage6_family_expansion/results/relaxed_oxido_absence_summary.csv')):
        absence[r['orthogroup']] = (r['n_neg_bits80'], r['max_bits_neg'])

    # reconstructed sequence per brown member
    recon = {}
    for k, v in read_fa(OUT / 'seqs/reconstructed_brown.faa').items():
        og, member, _ = k.split('|')
        recon[member] = v
    cand = read_fa(BASE / 'audit_response/stage4_background/seqs/candidates_corrected.faa')
    # OG0010211ext|Species -> member id via profile; OG0012280|member|recon
    for og in ('OG0010211', 'OG0012280'):
        members = [m for m in prof[og]['members'].split(';') if species_of(m) in BROWN]
        for m in members:
            sp = species_of(m)
            key = f'OG0010211ext|{sp}' if og == 'OG0010211' else f'OG0012280|{m}|recon'
            recon[m] = cand[key]
    missing = []
    seqs16 = {}
    for og in OG16:
        for m in [x for x in prof[og]['members'].split(';') if species_of(x) in BROWN]:
            if m in recon:
                seqs16[f'{og}|{m}'] = recon[m]
            else:
                missing.append((og, m))
    print('missing reconstructions:', missing)
    with open(OUT / 'seqs/all16_reconstructed_brown.faa', 'w') as f:
        for k, v in seqs16.items():
            f.write(f'>{k}\n{v}\n')

    # HMM search, union panels
    panels = {'oxido7': BASE / 'orthogroups/results/oxidoreductase7.hmm',
              'partner16': BASE / 'partner_search/partner/hmm/partner16.hmm',
              'expansion12': BASE / 'audit_response/stage6_family_expansion/hmm/expansion12.hmm'}
    hits_by_target = collections.defaultdict(list)
    for panel, hmm in panels.items():
        dom = OUT / f'results/all16_recon_{panel}_cutga.domtbl'
        subprocess.run([str(BASE / 'tools/env-predict/bin/hmmsearch'), '--cut_ga',
                        '--domtblout', str(dom), '-o', str(dom) + '.out',
                        str(hmm), str(OUT / 'seqs/all16_reconstructed_brown.faa')],
                       check=True, capture_output=True, text=True)
        for h in parse_domtbl(str(dom)):
            h['panel'] = panel
            hits_by_target[h['target']].append(h)
        print(panel, 'done')

    rows = []
    for og in OG16:
        r = prof[og]
        brown = [m for m in r['members'].split(';') if species_of(m) in BROWN and m in recon]
        n_brown = int(r['n_brown'])
        copies = [int(r[f'cnt_{sp}']) for sp in BROWN]
        lens = [len(recon[m]) for m in brown]
        pfam_hits = collections.defaultdict(list)
        for m in brown:
            for h in hits_by_target.get(f'{og}|{m}', []):
                pfam_hits[h['pfam']].append((m, h))
        def pfam_stats(p):
            ms = pfam_hits[p]
            species = set(species_of(m) for m, _ in ms)
            covs = [h['hmm_cov'] for _, h in ms]
            scores = [h['dom_score'] for _, h in ms]
            motif = [motif_present(p, recon[m]) for m in brown]
            motif = [x for x in motif if x is not None]
            return dict(pfam=p, family=FAMILY.get(p, p),
                        n_hit_proteins=len(set(m for m, _ in ms)),
                        n_hit_brown_species=len(species),
                        hmm_cov_med=round(median(covs), 3),
                        dom_score_med=round(median(scores), 1),
                        motif_frac=round(sum(motif) / len(motif), 3) if motif else '')
        stats = sorted([pfam_stats(p) for p in pfam_hits],
                       key=lambda x: (-x['n_hit_brown_species'], -(x['hmm_cov_med'] or 0)))
        prim = stats[0] if stats else dict(pfam='', family='', n_hit_proteins=0,
                    n_hit_brown_species=0, hmm_cov_med='', dom_score_med='', motif_frac='')
        o = orig[og]
        ab_n, ab_max = absence.get(og, ('', ''))
        low = (sum(copies) / max(n_brown, 1) <= 1.5 and max(copies) <= 3)
        length_ok = (250 <= max(lens) <= 900 and median(lens) >= 200)
        complete = (prim['n_hit_brown_species'] >= max(4, n_brown - 1)
                    and isinstance(prim['hmm_cov_med'], (int, float)) and prim['hmm_cov_med'] >= 0.6)
        motif_ok = isinstance(prim['motif_frac'], (int, float)) and prim['motif_frac'] >= 0.5
        absence_clean = (ab_n != '' and int(ab_n) == 0)
        # funnel stage reached (sequential, stage4 order)
        stage = 'domain'
        if low: stage = 'low_copy'
        if low and length_ok: stage = 'length'
        if low and length_ok and complete: stage = 'completeness'
        if low and length_ok and complete and motif_ok: stage = 'motif'
        if low and length_ok and complete and motif_ok and absence_clean: stage = 'absence_clean'
        rows.append(dict(
            orthogroup=og, n_brown=n_brown, brown_copies=';'.join(map(str, copies)),
            brown_copy_mean=round(sum(copies) / max(n_brown, 1), 3), brown_copy_max=max(copies),
            recon_len_min=min(lens), recon_len_med=int(median(lens)), recon_len_max=max(lens),
            orig_len_med=o['brown_len_med'], orig_len_max=o['brown_len_max'],
            domain_pfams_recon=';'.join(sorted(pfam_hits)),
            primary_pfam_recon=prim['pfam'], primary_family_recon=prim['family'],
            primary_pfam_orig=o['primary_pfam'],
            primary_hit_brown_species_recon=prim['n_hit_brown_species'],
            primary_hit_brown_species_orig=o['primary_hit_brown_species'],
            hmm_cov_med_recon=prim['hmm_cov_med'], hmm_cov_med_orig=o['primary_hmm_cov_med'],
            dom_score_med_recon=prim['dom_score_med'],
            motif_frac_recon=prim['motif_frac'], motif_frac_orig=o['primary_motif_frac'],
            absence_neg_species_bits80=ab_n, absence_max_bits_neg=ab_max,
            schizo_tier=o['schizo_tier'], schizo_accession=o['schizo_best_subject'],
            schizo_pident=o['schizo_pident'], schizo_qcov=o['schizo_qcov'],
            pass_low_copy=int(low), pass_length=int(length_ok),
            pass_completeness=int(complete), pass_motif=int(motif_ok),
            pass_absence_clean=int(absence_clean), funnel_stage_reached=stage))
        print(rows[-1]['orthogroup'], prim['pfam'], 'hitsp', prim['n_hit_brown_species'],
              'cov', prim['hmm_cov_med'], 'motif', prim['motif_frac'],
              'len', min(lens), int(median(lens)), max(lens), 'stage', stage)
    write_csv(str(OUT / 'results/ranking16_uniform_reconstructed.csv'), rows)

    # funnel counts under uniform standard (denominator 2948 -> 16 domain OGs)
    steps = [('brown>=5, negative-side 0/10', 2948, []),
             ('+ oxidoreductase domain GA (union panels)', 16, OG16)]
    cur = rows
    for label, key in [('+ low copy (mean<=1.5, max<=3)', 'pass_low_copy'),
                       ('+ length (max 250-900, median>=200)', 'pass_length'),
                       ('+ domain completeness (hit >=brown-1 sp, HMMcov med>=0.6)', 'pass_completeness'),
                       ('+ catalytic motif >=50% brown members', 'pass_motif'),
                       ('+ absence clean (neg genomes bits>=80 in 0/10 sp)', 'pass_absence_clean')]:
        cur = [x for x in cur if x[key]]
        steps.append((label, len(cur), [x['orthogroup'] for x in cur]))
    write_csv(str(OUT / 'results/funnel_uniform_reconstructed.csv'),
              [dict(step=s, n_ogs=n, orthogroups=';'.join(o)) for s, n, o in steps])
    for s, n, o in steps:
        print(s, n, o)

if __name__ == '__main__':
    main()
