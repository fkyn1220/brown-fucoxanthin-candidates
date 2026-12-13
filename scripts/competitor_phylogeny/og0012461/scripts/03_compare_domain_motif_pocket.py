#!/usr/bin/env python3
"""OG0012461 vs OG0012280: domain completeness, catalytic motifs, length,
copy number, membrane character, and pocket-volume estimate.

- Sequences: stage2_background14 reconstructed brown + Schizocladia best hits
  for both OGs (OG0012280 brown from all16_reconstructed_brown.faa).
- hmmsearch --cut_ga: PF00487 (OG0012461), PF03171+PF14226 (OG0012280);
  union HMM coverage across split domain hits (best-single-domain coverage
  is what ranking16 hmm_cov_med reports; union is added here).
- Motifs: PF00487 His boxes H.{1,3}H (stage2 corrected definition, >=2);
  OG0012280 2OG triad approx H.[DE] ... H and RxS (R.S) counts.
- TM-like segments: Kyte-Doolittle window 19, mean >= 1.6, merged
  (crude membrane indicator only, not a TM predictor).
- Pocket: ESMFold API model of OG0012461 Sargassum 507 aa (if reachable);
  local void volume with the SAME definition as audit_response2/stage5
  pocket_unified.py primary row (grid 0.8 A, probe 1.4 A, R=10 A,
  protein_only): OG0012280 = 100.4 A^3, OG0010211 = 399.4, ANS = 426.5.
  Centre = centroid of C-alpha of His residues in His boxes lying inside
  the PF00487 domain span (no superposition transfer available for a
  membrane diiron desaturase; centre definition therefore differs and the
  number is an order-of-magnitude channel/void estimate, not a binding
  pocket measurement). pLDDT (B-factor column) reported for centre residues.
  If ESMFold fails, pocket is recorded as not estimable with the reason.
"""
import csv, re, subprocess, urllib.request
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "competitor_phylogeny/og0012461"
S2 = BASE / "audit_response2/stage2_background14"
KD = {'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,
      'H':-3.2,'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,
      'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2,'X':0.0,'*':0.0,'U':0.0}
VDW = {"C":1.70,"N":1.55,"O":1.52,"S":1.80,"P":1.80,"FE":1.55,"H":1.20,"SE":1.90}

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif n: d[n] += l.strip()
    return d

def tm_segments(s, win=19, thr=1.6):
    vals = [KD.get(a, 0.0) for a in s]
    segs, start = [], None
    for i in range(len(s) - win + 1):
        m = sum(vals[i:i+win]) / win
        if m >= thr and start is None: start = i
        if m < thr and start is not None:
            segs.append((start+1, i+win-1)); start = None
    if start is not None: segs.append((start+1, len(s)))
    return segs

def main():
    recon = read_fa(S2 / 'seqs/reconstructed_brown.faa')
    all16 = read_fa(S2 / 'seqs/all16_reconstructed_brown.faa')
    sch = read_fa(S2 / 'seqs/schizocladia_best_hits.faa')
    seqs = {}
    for k, v in recon.items():
        if k.startswith('OG0012461|'): seqs['OG0012461|' + k.split('|')[1]] = v
    for k, v in all16.items():
        if k.startswith('OG0012280|'): seqs[k] = v
    for k, v in sch.items():
        if k.startswith(('OG0012461|', 'OG0012280|')):
            seqs[k.split('|')[0] + '|Schizocladia_' + k.split('|')[2]] = v
    with open(OUT / 'seqs/compare_og0012461_og0012280.faa', 'w') as f:
        for k, v in seqs.items(): f.write(f'>{k}\n{v}\n')
    print({k: len(v) for k, v in seqs.items()})

    hmms = {'PF00487': BASE / 'audit_response/stage6_family_expansion/hmm/PF00487.hmm'}
    # PF03171/PF14226 are inside oxidoreductase7.hmm; extract single models
    ox = (BASE / 'orthogroups/results/oxidoreductase7.hmm').read_text().split('//\n')
    for chunk in ox:
        m = re.search(r'ACC\s+(PF\d+)', chunk)
        if m and m.group(1) in ('PF03171', 'PF14226'):
            p = OUT / 'scratch' / f'{m.group(1)}.hmm'
            p.parent.mkdir(exist_ok=True); p.write_text(chunk + '//\n')
            hmms[m.group(1)] = p
    hits = {}  # (target, pfam) -> list of dicts
    for pfam, hmm in hmms.items():
        dom = OUT / 'results' / f'compare_{pfam}_cutga.domtbl'
        subprocess.run([str(BASE / 'tools/env-predict/bin/hmmsearch'), '--cut_ga',
                        '--domtblout', str(dom), '-o', str(dom) + '.out',
                        str(hmm), str(OUT / 'seqs/compare_og0012461_og0012280.faa')],
                       check=True, capture_output=True, text=True)
        for line in open(dom):
            if line.startswith('#') or not line.strip(): continue
            f = line.split()
            hits.setdefault((f[0], pfam), []).append(dict(
                dom_score=float(f[13]), hmm_from=int(f[15]), hmm_to=int(f[16]),
                ali_from=int(f[17]), ali_to=int(f[18]), hmm_len=int(f[5])))

    rows = []
    for k, s in seqs.items():
        og = k.split('|')[0]
        pfams = ['PF00487'] if og == 'OG0012461' else ['PF03171', 'PF14226']
        dom_desc, union_cov, best_cov = [], {}, {}
        for pfam in pfams:
            hs = hits.get((k, pfam), [])
            if hs:
                covered = set()
                for h in hs: covered.update(range(h['hmm_from'], h['hmm_to'] + 1))
                union_cov[pfam] = round(len(covered) / hs[0]['hmm_len'], 3)
                best_cov[pfam] = round(max(h['hmm_to'] - h['hmm_from'] + 1 for h in hs) / hs[0]['hmm_len'], 3)
                dom_desc.append(pfam + ':' + ','.join(
                    f"{h['ali_from']}-{h['ali_to']}(hmm{h['hmm_from']}-{h['hmm_to']},score{h['dom_score']})"
                    for h in hs))
            else:
                union_cov[pfam] = 0.0; best_cov[pfam] = 0.0; dom_desc.append(pfam + ':no GA hit')
        his_boxes = [(m.start() + 1, m.group()) for m in re.finditer(r'H.{1,3}H', s)]
        triad = [(m.start() + 1, m.group()) for m in re.finditer(r'H.[DE]', s)]
        rxs = [(m.start() + 1, m.group()) for m in re.finditer(r'R.S', s)]
        segs = tm_segments(s)
        rows.append(dict(og=og, member=k.split('|')[1], length=len(s), starts_M=s.startswith('M'),
                         domains='; '.join(dom_desc),
                         union_hmm_cov=';'.join(f'{p}={union_cov[p]}' for p in pfams),
                         best_single_hmm_cov=';'.join(f'{p}={best_cov[p]}' for p in pfams),
                         n_his_boxes=len(his_boxes),
                         his_boxes=';'.join(f'{p}{g}' for p, g in his_boxes),
                         n_HxDE=len(triad), HxDE=';'.join(f'{p}{g}' for p, g in triad),
                         n_RxS=len(rxs),
                         n_tm_like=len(segs),
                         tm_like=';'.join(f'{a}-{b}' for a, b in segs),
                         hydrophobic_frac=round(sum(1 for a in s if a in 'AILMFVWY') / len(s), 3)))
    with open(OUT / 'results/domain_motif_compare.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    for r in rows: print(r)

    # ---- pocket estimate via ESMFold (Sargassum 507 aa) ----
    sarg = seqs['OG0012461|Sargassum_hemiphyllum__3242']
    pdb_path = OUT / 'results/esmfold_OG0012461_sargassum507.pdb'
    pocket = dict(structure='OG0012461_Sargassum507_ESMFold', status='', centre_def='',
                  void_R10_A3='', void_R12_A3='', centre_residues='', centre_plddt_mean='',
                  note='')
    try:
        construct, offset = sarg, 0
        if not pdb_path.exists():
            try:
                req = urllib.request.Request('https://api.esmatlas.com/foldSequence/v1/pdb/',
                                             data=sarg.encode(), method='POST')
                with urllib.request.urlopen(req, timeout=300) as resp:
                    pdb_path.write_bytes(resp.read())
            except Exception as e_full:
                # ESMFold API rejects 507 aa (HTTP 413); fold PF00487 span 168-507 (340 aa)
                hs0 = hits.get(('OG0012461|Sargassum_hemiphyllum__3242', 'PF00487'), [])
                lo = min(h['ali_from'] for h in hs0); hi = max(h['ali_to'] for h in hs0)
                construct, offset = sarg[lo-1:hi], lo - 1
                pdb_path = OUT / 'results/esmfold_OG0012461_sargassum_domain168-507.pdb'
                req = urllib.request.Request('https://api.esmatlas.com/foldSequence/v1/pdb/',
                                             data=construct.encode(), method='POST')
                with urllib.request.urlopen(req, timeout=300) as resp:
                    pdb_path.write_bytes(resp.read())
                pocket['note'] = f'Full-length 507 aa rejected by ESMFold API ({e_full!r}); '
        else:
            offset = 0
        pocket['structure'] = f'OG0012461_Sargassum_ESMFold_offset{offset}'
        atoms = []
        for line in open(pdb_path):
            if line.startswith('ATOM'):
                atoms.append(dict(name=line[12:16].strip(), res=line[17:20].strip(),
                                  seq=int(line[22:26]),
                                  xyz=np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
                                  plddt=float(line[60:66]),
                                  elem=(line[76:78].strip() or line[12:16].strip()[0]).upper()))
        # catalytic His: His-box His inside PF00487 domain span of Sargassum seq
        hs = hits.get(('OG0012461|Sargassum_hemiphyllum__3242', 'PF00487'), [])
        span = (min(h['ali_from'] for h in hs), max(h['ali_to'] for h in hs))
        # Three canonical desaturase His-box pairs in Sargassum numbering:
        # HDASH 191/195, HHVYGH 228/232 (within 220-233 His cluster),
        # HHLFPSVSH 477/478. Their CA cluster within ~12 A in the model;
        # HLWH 298/301 is ~24 A away, low pLDDT, excluded.
        his_pos = [191, 195, 228, 232, 477, 478]
        assert all(sarg[h-1] == 'H' for h in his_pos)
        ca = [a for a in atoms if a['name'] == 'CA' and a['seq'] + offset in his_pos]
        centre = np.mean([a['xyz'] for a in ca], axis=0)
        pocket['centre_residues'] = ';'.join(f"HIS{a['seq'] + offset}" for a in ca)
        pocket['centre_plddt_mean'] = round(float(np.mean([a['plddt'] for a in ca])), 3)
        pocket['centre_def'] = (f"centroid of CA of three His-box pairs within PF00487 span {span} "
                                f"(ESMFold model, no superposition transfer)")
        xyz = np.array([a['xyz'] for a in atoms])
        radii = np.array([VDW.get(a['elem'], 1.70) for a in atoms])
        tree = cKDTree(xyz)
        for R, key in [(10, 'void_R10_A3'), (12, 'void_R12_A3')]:
            sp = 0.8
            ax = [np.arange(centre[i] - R, centre[i] + R + sp, sp) for i in range(3)]
            grid = np.stack(np.meshgrid(*ax, indexing='ij'), -1).reshape(-1, 3)
            grid = grid[np.linalg.norm(grid - centre, axis=1) <= R]
            # surf = min(dist - vdW) over nearby atoms (stage5 definition)
            idxs = tree.query_ball_point(grid, r=6.0)
            void = 0
            for pt, idx in zip(grid, idxs):
                if not idx:
                    void += 1; continue
                surf = np.min(np.linalg.norm(xyz[idx] - pt, axis=1) - radii[idx])
                if surf > 1.4: void += 1
            pocket[key] = round(void * sp ** 3, 1)
        pocket['status'] = 'estimated'
        pocket['note'] += ('Same grid/probe/R definition as stage5 pocket_unified primary '
                          '(protein_only): OG0012280 100.4, OG0010211 399.4, ANS 426.5 A^3 at R10. '
                          'Membrane diiron enzyme modelled without bilayer/cofactor; void is '
                          'channel/exterior-inclusive and NOT directly a substrate pocket.')
    except Exception as e:
        pocket['status'] = 'not_estimable'
        pocket['note'] = f'ESMFold API/model failed: {e!r}'
    with open(OUT / 'results/pocket_estimate.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(pocket.keys())); w.writeheader(); w.writerow(pocket)
    print(pocket)

if __name__ == '__main__':
    main()
