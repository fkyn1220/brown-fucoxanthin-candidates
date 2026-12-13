#!/usr/bin/env python3
"""Parse miniprot PAFs, classify, merge with B17 distribution, make CSVs + figure."""
import csv, os
BASE = os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/validation/distribution')

# thresholds (see report.md)
# present: identity>=0.30 and query coverage>=0.50
# weak/undetectable: hit with coverage>=0.20 and identity>=0.25 but below present
# absent: no hit, or only hits below weak threshold
def classify(cov, ident):
    if cov >= 0.50 and ident >= 0.30: return 'present'
    if cov >= 0.20 and ident >= 0.25: return 'weak_undetectable'
    return 'absent'

def parse_paf(path):
    hits, sta = [], None
    if not os.path.exists(path): return hits
    lines = open(path).read().splitlines()
    for i, line in enumerate(lines):
        if line.startswith('##STA'):
            if hits: hits[-1]['translated'] = line[5:].strip()
            continue
        f = line.split('\t')
        if len(f) < 12: continue
        ql, qs, qe = int(f[1]), int(f[2]), int(f[3])
        match, aln = int(f[9]), int(f[10])
        tags = {x.split(':')[0]: x.split(':')[-1] for x in f[12:] if ':' in x}
        hits.append(dict(query=f[0], qlen=ql, qstart=qs, qend=qe,
                         coverage=(qe-qs)/ql, identity=match/aln if aln else 0,
                         strand=f[4], contig=f[5], tstart=int(f[7]), tend=int(f[8]),
                         AS=tags.get('AS',''), fs=tags.get('fs',''), st=tags.get('st',''),
                         translated=''))
    return hits

species = []
with open(f'{BASE}/scripts/species.tsv') as fh:
    for r in csv.DictReader(fh, delimiter='\t'): species.append(r)

rows, hit_rows, ctrl_rows = [], [], []
for sp in species:
    name = sp['species']
    for og in ['OG0010211', 'OG0012280']:
        hits = parse_paf(f'{BASE}/results/{name}_{og}.paf')
        for h in hits:
            hit_rows.append(dict(species=name, accession=sp['accession'], orthogroup=og,
                query=h['query'], query_len=h['qlen'], qstart=h['qstart'], qend=h['qend'],
                coverage=round(h['coverage'],4), identity=round(h['identity'],4),
                contig=h['contig'], tstart=h['tstart'], tend=h['tend'], strand=h['strand'],
                AS=h['AS'], frameshifts=h['fs'], stops=h['st']))
        best = max(hits, key=lambda h: h['coverage']*h['identity'], default=None)
        verdict = classify(best['coverage'], best['identity']) if best else 'absent'
        rows.append(dict(species=name, accession=sp['accession'], layer=sp['layer'], role=sp['role'],
            orthogroup=og, verdict=verdict, n_hits=len(hits),
            best_query=best['query'] if best else '',
            best_coverage=round(best['coverage'],4) if best else '',
            best_identity=round(best['identity'],4) if best else '',
            best_locus=f"{best['contig']}:{best['tstart']}-{best['tend']}({best['strand']})" if best else '',
            best_AS=best['AS'] if best else ''))
        # save translated locus seqs for any hit
        if hits:
            with open(f'{BASE}/seqs/{name}_{og}_loci.faa', 'w') as out:
                for h in hits:
                    out.write(f">{name}|{og}|{h['contig']}:{h['tstart']}-{h['tend']}({h['strand']})|cov={h['coverage']:.3f}|id={h['identity']:.3f}|query={h['query']}\n{h['translated']}\n")
    # positive controls: best per gene family
    hits = parse_paf(f'{BASE}/results/{name}_positive_control.paf')
    for fam in ['XACT', 'ZEP2', 'VDE']:
        fh = [h for h in hits if h['query'].startswith(fam+'|')]
        best = max(fh, key=lambda h: h['coverage']*h['identity'], default=None)
        ctrl_rows.append(dict(species=name, accession=sp['accession'], control=fam,
            detected=bool(best and classify(best['coverage'], best['identity'])=='present'),
            best_query=best['query'] if best else '',
            best_coverage=round(best['coverage'],4) if best else '',
            best_identity=round(best['identity'],4) if best else '',
            best_locus=f"{best['contig']}:{best['tstart']}-{best['tend']}({best['strand']})" if best else '',
            best_AS=best['AS'] if best else ''))
        if best:
            with open(f'{BASE}/seqs/{name}_positive_control_loci.faa', 'a') as out:
                out.write(f">{name}|{fam}|{best['contig']}:{best['tstart']}-{best['tend']}({best['strand']})|cov={best['coverage']:.3f}|id={best['identity']:.3f}|query={best['query']}\n{best['translated']}\n")

def write_csv(path, rows):
    if not rows: return
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

write_csv(f'{BASE}/results/distribution_D8_plus_Sargassum.csv', rows)
write_csv(f'{BASE}/results/all_hits.csv', hit_rows)
write_csv(f'{BASE}/results/positive_controls.csv', ctrl_rows)
for r in rows: print(r)
for r in ctrl_rows: print(r)
