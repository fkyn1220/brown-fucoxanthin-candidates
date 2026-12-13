#!/usr/bin/env python3
"""Domain completeness / catalytic motifs / length / copy number / N-terminal
hydrophobicity for OG0010111 (CYP) vs OG0012280 (2OG), same criteria.

Sequences: OG0010111 reconstructed brown 6 + Schizocladia CAM9902727.1;
OG0012280 all16 reconstructed brown 5 (Sargassum absent) + Schizocladia
CAM9596989.1 (stage2 schizocladia_best_hits). OG0010211 included only as
localization reference values from stage7 report (not recomputed here).
- hmmsearch --cut_ga: PF00067 (p450) for OG0010111; PF03171+PF14226 for
  OG0012280 (HMMs from audit_response/stage6 + orthogroups oxidoreductase7).
- CYP motifs: heme FxxGxxxCxG (CxG core), I-helix [AG]Gx[DE]T, K-helix ExxR,
  PERF-like PxxFxP. 2OG motifs: Hx[DE]...H facial triad (H..[DE] spacing
  recorded), RxS (2-oxoglutarate binding, approximate regex R..S in C-term half).
- N-terminal heuristic identical to stage7 v2 core: max 12aa Kyte-Doolittle
  window within N-terminal 35aa (SP-like) + Ser/Thr fraction of following 40aa.
  Controls from stage7: SP 1.25-2.16, TP S/T 0.125-0.275; OG0012280 SP 1.05-1.20.
- Copy number / distribution / absence bits transcribed from
  audit_response2/stage2 ranking16_final.csv (read programmatically).
"""
import csv, re, subprocess
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "competitor_phylogeny/og0010111"
S2 = BASE / "audit_response2/stage2_background14"
BROWN = ['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica',
         'Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']
KD = {'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,
      'H':-3.2,'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,
      'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif n: d[n] += l.strip()
    return d

def species_of(member):
    for sp in BROWN:
        if member.startswith(sp + '__'):
            return sp
    return 'Schizocladia_ischiensis'

def nterm(seq):
    best, pos = -99, None
    for i in range(0, min(35, len(seq) - 11)):  # window start within N-term 35aa (stage7)
        v = sum(KD.get(a, 0) for a in seq[i:i+12]) / 12
        if v > best: best, pos = v, i
    follow = seq[pos+12:pos+52]
    st = sum(1 for a in follow if a in 'ST') / len(follow) if follow else 0
    return round(best, 2), f"{pos+1}-{pos+12}", round(st, 3)

def motifs_cyp(seq):
    out = {}
    for name, pat in [('heme_FxxGxxxCxG', r'F..G...C.G'),
                      ('heme_CxG_core', r'C.G'),
                      ('Ihelix_AGxDT', r'[AG]G.[DE]T'),
                      ('Khelix_ExxR', r'E..R'),
                      ('PERF_PxxFxP', r'P..F.P')]:
        m = [(x.start()+1, x.group()) for x in re.finditer(pat, seq)]
        out[name] = ';'.join(f"{p}:{s}" for p, s in m) if m else ''
        out[name + '_n'] = len(m)
    return out

def motifs_2og(seq):
    out = {}
    triad = [(x.start()+1, x.group()) for x in re.finditer(r'H.[DE]', seq)]
    out['HxDE'] = ';'.join(f"{p}:{s}" for p, s in triad)
    out['HxDE_n'] = len(triad)
    half = len(seq) // 2
    rxs = [(x.start()+1, x.group()) for x in re.finditer(r'R.S', seq) if x.start() >= half]
    out['RxS_Cterm_half'] = ';'.join(f"{p}:{s}" for p, s in rxs)
    out['RxS_n'] = len(rxs)
    return out

def main():
    seqs = {}  # label -> (og, species, seq, source)
    recon = read_fa(S2 / 'seqs/reconstructed_brown.faa')
    for k, v in recon.items():
        og, member, _ = k.split('|')
        if og == 'OG0010111':
            seqs[f'OG0010111|{species_of(member)}'] = (og, species_of(member), v, 'stage2 recon')
    all16 = read_fa(S2 / 'seqs/all16_reconstructed_brown.faa')
    for k, v in all16.items():
        og, member = k.split('|')
        if og == 'OG0012280':
            seqs[f'OG0012280|{species_of(member)}'] = (og, species_of(member), v, 'all16 recon')
    sch = read_fa(S2 / 'seqs/schizocladia_best_hits.faa')
    v = [s for k, s in sch.items() if k.startswith('OG0010111|')][0]
    seqs['OG0010111|Schizocladia_ischiensis'] = (
        'OG0010111', 'Schizocladia_ischiensis', v, 'CAM9902727.1')
    # OG0012280 Schizocladia CAM9596989.1 from stage2 candidate tree input
    tree2280 = read_fa(BASE / 'audit_response/stage2_phylogeny/seqs/OG0012280_tree_input_dedup.faa')
    seqs['OG0012280|Schizocladia_ischiensis'] = (
        'OG0012280', 'Schizocladia_ischiensis',
        tree2280['CAND_OG0012280|Schizocladia_ischiensis'], 'CAM9596989.1')
    fa = OUT / 'seqs/compare_og0010111_og0012280.faa'
    with open(fa, 'w') as f:
        for label, (_, _, s, _) in seqs.items():
            f.write(f'>{label}\n{s}\n')
    # HMM searches
    dom_hits = {}
    for hmm_name, hmm_path in [
            ('PF00067', BASE / 'audit_response/stage6_family_expansion/hmm/PF00067.hmm'),
            ('oxidoreductase7', BASE / 'orthogroups/results/oxidoreductase7.hmm')]:
        dom = OUT / f'results/compare_{hmm_name}_cutga.domtbl'
        subprocess.run([str(BASE / 'tools/env-predict/bin/hmmsearch'), '--cut_ga',
                        '--domtblout', str(dom), '-o', str(dom) + '.out',
                        str(hmm_path), str(fa)], check=True, capture_output=True, text=True)
        for line in open(dom):
            if line.startswith('#') or not line.strip():
                continue
            f = line.split()
            # domtbl: target, tlen? fields: 0 target 1 acc 2 tlen 3 query 4 acc 5 qlen
            # 6 Efull 7 scorefull 8 bias 9 # 10 of 11 cE 12 iE 13 domscore 14 bias
            # 15 hmmfrom 16 hmmto 17 alifrom 18 alito 19 envfrom 20 envto 21 acc
            key = (f[0], f[3])
            rec = dict(dom_score=float(f[13]), hmm_from=int(f[15]), hmm_to=int(f[16]),
                       hmm_len=int(f[5]), ali_from=int(f[17]), ali_to=int(f[18]))
            rec['hmm_cov'] = round((rec['hmm_to'] - rec['hmm_from'] + 1) / rec['hmm_len'], 3)
            if key not in dom_hits or rec['dom_score'] > dom_hits[key]['dom_score']:
                dom_hits[key] = rec
    rows = []
    for label, (og, sp, s, src) in seqs.items():
        kd, window, stfrac = nterm(s)
        row = dict(og=og, species=sp, length=len(s), source=src,
                   start_M=s.startswith('M'), internal_stop='*' in s,
                   nterm_KD12_max=kd, nterm_window=window, follow40_ST_frac=stfrac)
        for pfam in ['p450', '2OG-FeII_Oxy', 'DIOX_N']:
            h = dom_hits.get((label, pfam))
            row[f'{pfam}_dom_score'] = h['dom_score'] if h else ''
            row[f'{pfam}_hmm_cov'] = h['hmm_cov'] if h else ''
            row[f'{pfam}_ali'] = f"{h['ali_from']}-{h['ali_to']}" if h else ''
        row.update(motifs_cyp(s) if og == 'OG0010111' else motifs_2og(s))
        rows.append(row)
        print(row)
    fields = []
    for r in rows:
        for k in r:
            if k not in fields: fields.append(k)
    with open(OUT / 'results/motif_domain_compare.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields); w.writeheader(); w.writerows(rows)
    # ranking16 transcription for copy number etc.
    rank = {r['orthogroup']: r for r in csv.DictReader(
        open(S2 / 'results/ranking16_final.csv'))}
    for og in ['OG0010211', 'OG0010111', 'OG0012461', 'OG0012280', 'OG0012791']:
        r = rank[og]
        print(og, 'rank', r['rank_funnel'], 'n_brown', r['n_brown'],
              'copies', r['brown_copies'], 'len_med', r['recon_len_med'],
              'hmm_cov_med', r['hmm_cov_med_recon'], 'motif', r['motif_frac_corrected'],
              'absence_bits80_spp', r['absence_recon_n_bits80'],
              'absence_max_bits', r['absence_recon_max_bits'],
              'schizo', r['schizo_tier'], r['schizo_accession'],
              r['schizo_pident'], r['schizo_qcov'])

if __name__ == '__main__':
    main()
