#!/usr/bin/env python3
"""Uniform locus re-prediction for the 14 background OGs, same standard as OG0010211.

Method (mirrors audit_response/stage1 brown_extended + locus_reprediction):
- Queries per OG (round 1): longest brown member + Schizocladia best-hit protein
  (the extended query that revealed OG0010211 upstream exons) + every brown member
  (so each locus can be recovered by its own / conspecific sequence).
- miniprot 0.18 --outs=0.5 --outc=0.05 -p 0.5 --trans --gff -N 20 on locus +/-40kb.
  (stage1 used --outs=0.5 --outc=0.05 -p 0.5; Undaria retry used 0.3/0.3.)
- Round 2 (extended-query / neighbourhood search): longest round-1 reconstructed
  brown sequence per OG is added as query and all loci re-projected, to catch
  upstream exons only visible with an extended query (OG0010211 lesson).
- Model choice per locus (pre-fixed): among models overlapping the original locus
  span by >=30% of the shorter of (model span, locus span) OR containing the locus
  midpoint, prefer (1) no internal stop, (2) frameshift==0, then maximise
  score_per_query_aa * query_coverage is NOT used; instead maximise reconstructed
  length subject to identity>=0.25 and query coverage>=0.4, because the audit
  question is whether truncation hid a complete domain. The best-scoring model and
  the own-member model are also recorded for comparison, and any locus where the
  chosen model extends >25% beyond the original length is flagged for manual
  inspection (fusion / neighbour-gene risk).
Outputs: results/reconstructed_loci.csv, seqs/reconstructed_brown.faa,
results/miniprot_models_all.csv (every overlapping model, for auditability).
"""
import csv, os, subprocess
from pathlib import Path

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage2_background14"
MINIPROT = BASE / "tools/env-miniprot/bin/miniprot"
OG14 = ("OG0001048 OG0001086 OG0006575 OG0007267 OG0007531 OG0009428 OG0009445 "
        "OG0009532 OG0009533 OG0009754 OG0010111 OG0010448 OG0012461 OG0012791").split()

CODON = {}
_b, _a = 'TCAG', 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for _i, _x in enumerate(_a):
    CODON[_b[_i//16] + _b[(_i//4) % 4] + _b[_i % 4]] = _x
def rc(s): return s.translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))[::-1]
def translate(s): return ''.join(CODON.get(s[i:i+3].upper(), 'X') for i in range(0, len(s)-2, 3))
def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif n: d[n] += l.strip()
    return d

def run_miniprot(region_file, query_file, gff_out):
    if gff_out.exists() and gff_out.stat().st_size > 0:
        return gff_out.read_text()
    cmd = [str(MINIPROT), '-t', '2', '--outs=0.5', '--outc=0.05', '-p', '0.5',
           '--trans', '--gff', '-N', '20', str(region_file), str(query_file)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    gff_out.write_text(r.stdout)
    return r.stdout

def parse_models(gff_text, region_seq, query_lens):
    models = {}
    for line in gff_text.splitlines():
        if line.startswith('#') or not line.strip():
            continue
        f = line.split('\t')
        if len(f) < 9:
            continue
        attr = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
        if f[2] == 'mRNA':
            tgt = attr['Target'].split()
            models[attr['ID']] = dict(query=tgt[0], qs=int(tgt[1]), qe=int(tgt[2]),
                score=float(f[5]), strand=f[6], start=int(f[3]), end=int(f[4]),
                identity=float(attr.get('Identity', 0)), fs=int(attr.get('Frameshift', 0)),
                cds=[])
        elif f[2] == 'CDS' and attr.get('Parent') in models:
            models[attr['Parent']]['cds'].append((int(f[3]), int(f[4])))
    out = []
    for m in models.values():
        if not m['cds']:
            continue
        cds = sorted(m['cds'], reverse=(m['strand'] == '-'))
        dna = ''.join(region_seq[s-1:e] if m['strand'] == '+' else rc(region_seq[s-1:e])
                      for s, e in cds)
        prot = translate(dna).rstrip('*')
        m.update(prot=prot, nexon=len(cds), internal_stops=prot.count('*'),
                 qlen=query_lens.get(m['query'], 0))
        m['qcov'] = (m['qe'] - m['qs'] + 1) / m['qlen'] if m['qlen'] else 0
        out.append(m)
    return out

def overlaps_locus(m, lo, hi):
    ov = max(0, min(m['end'], hi) - max(m['start'], lo) + 1)
    shorter = min(m['end'] - m['start'] + 1, hi - lo + 1)
    mid = (lo + hi) // 2
    return ov >= 0.3 * shorter or (m['start'] <= mid <= m['end'])

def choose(models, member, orig_len=0):
    """Pre-fixed choice; returns (chosen, best_score_model, own_model)."""
    if not models:
        return None, None, None
    best = max(models, key=lambda m: m['score'])
    own = [m for m in models if m['query'] == member]
    own = max(own, key=lambda m: m['score']) if own else None
    elig = [m for m in models if m['identity'] >= 0.25 and m['qcov'] >= 0.4]
    if not elig:
        elig = models
    # guard against a short clean fragment beating a full-length model with
    # 1 internal stop (OG0010448 S. sculpera): restrict to >=70% of original
    # length when such models exist
    pool = [m for m in elig if len(m['prot']) >= 0.7 * orig_len] if orig_len else elig
    if pool:
        elig = pool
    # prefer clean (no internal stop, no frameshift), then longest reconstruction
    elig.sort(key=lambda m: (m['internal_stops'] == 0, m['fs'] == 0, len(m['prot']), m['score']),
              reverse=True)
    return elig[0], best, own

def main():
    loci = list(csv.DictReader(open(OUT / 'results/loci.csv')))
    schizo = read_fa(OUT / 'seqs/schizocladia_best_hits.faa')
    schizo_by_og = {k.split('|')[0]: (k, v) for k, v in schizo.items()}
    (OUT / 'results/miniprot_gff').mkdir(exist_ok=True)

    def project(og, extra_query=None, round_no=1):
        members = read_fa(OUT / f'seqs/{og}_brown_members.faa')
        queries = dict(members)
        if og in schizo_by_og:
            k, v = schizo_by_og[og]
            queries[f'Schizocladia|{k.split("|")[2]}'] = v
        if extra_query:
            queries[extra_query[0]] = extra_query[1]
        qfile = OUT / f'seqs/{og}_queries_round{round_no}.faa'
        with open(qfile, 'w') as f:
            for k, v in queries.items():
                f.write(f'>{k}\n{v}\n')
        qlens = {k: len(v) for k, v in queries.items()}
        results = {}
        for r in [x for x in loci if x['og'] == og]:
            region = ''.join(l.strip() for l in open(OUT / 'scratch_regions' / r['region_file'])
                             if not l.startswith('>')).upper()
            gff = run_miniprot(OUT / 'scratch_regions' / r['region_file'], qfile,
                               OUT / f"results/miniprot_gff/{og}_{r['member']}_r{round_no}.gff")
            models = parse_models(gff, region, qlens)
            lo = int(r['locus_start']) - int(r['region_lo']) + 1
            hi = int(r['locus_end']) - int(r['region_lo']) + 1
            cand = [m for m in models if overlaps_locus(m, lo, hi)]
            results[r['member']] = (r, cand, lo, hi)
        return results

    all_rows, model_rows, recon_seqs, best_seqs = [], [], {}, {}
    for og in OG14:
        res1 = project(og, round_no=1)
        # round 2 extended query = longest clean round-1 reconstruction
        longest = None
        for member, (r, cand, lo, hi) in res1.items():
            ch, _, _ = choose(cand, member, int(r['orig_len']))
            if ch and ch['internal_stops'] == 0:
                if longest is None or len(ch['prot']) > len(longest[1]):
                    longest = (f'EXT2|{og}|{member}', ch['prot'])
        res = project(og, extra_query=longest, round_no=2) if longest else res1
        for member, (r, cand, lo, hi) in sorted(res.items()):
            ch, best, own = choose(cand, member, int(r['orig_len']))
            for m in cand:
                model_rows.append(dict(og=og, member=member, species=r['species'],
                    query=m['query'], qcov=round(m['qcov'], 3), identity=round(m['identity'], 3),
                    score=m['score'], prot_len=len(m['prot']), internal_stops=m['internal_stops'],
                    frameshift=m['fs'], nexon=m['nexon'], span_bp=m['end']-m['start']+1,
                    chosen=int(m is ch)))
            if ch is None:
                all_rows.append(dict(og=og, member=member, species=r['species'],
                    orig_len=r['orig_len'], recon_len='', chosen_query='', note='NO_MODEL'))
                print(og, member, 'NO MODEL'); continue
            recon_seqs[f"{og}|{member}|recon"] = ch['prot']
            best_seqs[f"{og}|{member}|bestscore"] = best['prot']
            ext_frac = len(ch['prot']) / int(r['orig_len']) if int(r['orig_len']) else 0
            all_rows.append(dict(og=og, member=member, species=r['species'],
                orig_len=r['orig_len'], recon_len=len(ch['prot']),
                extension_ratio=round(ext_frac, 3),
                flag_extension_gt25pct=int(ext_frac > 1.25),
                chosen_query=ch['query'], chosen_qcov=round(ch['qcov'], 3),
                chosen_identity=round(ch['identity'], 3), chosen_score=ch['score'],
                nexon=ch['nexon'], span_bp=ch['end']-ch['start']+1,
                internal_stops=ch['internal_stops'], frameshift=ch['fs'],
                starts_M=int(ch['prot'].startswith('M')),
                best_score_query=best['query'], best_score_len=len(best['prot']),
                own_model_len=len(own['prot']) if own else '',
                n_overlapping_models=len(cand),
                contig=r['contig'], strand=r['strand'],
                model_start_genomic=int(r['region_lo']) + ch['start'] - 1,
                model_end_genomic=int(r['region_lo']) + ch['end'] - 1,
                note=''))
            print(og, member, 'orig', r['orig_len'], 'recon', len(ch['prot']),
                  'q', ch['query'], 'id', round(ch['identity'], 2),
                  'stops', ch['internal_stops'], 'fs', ch['fs'])
    with open(OUT / 'results/reconstructed_loci.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys())); w.writeheader(); w.writerows(all_rows)
    with open(OUT / 'results/miniprot_models_all.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(model_rows[0].keys())); w.writeheader(); w.writerows(model_rows)
    with open(OUT / 'seqs/reconstructed_brown.faa', 'w') as f:
        for k, v in recon_seqs.items():
            f.write(f'>{k}\n{v}\n')
    with open(OUT / 'seqs/reconstructed_brown_bestscore.faa', 'w') as f:
        for k, v in best_seqs.items():
            f.write(f'>{k}\n{v}\n')
    print('loci reconstructed', len(recon_seqs), '/', len(all_rows))

if __name__ == '__main__':
    main()
