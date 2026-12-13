#!/usr/bin/env python3
"""S. sculpera whole-genome search for OG0012791 (and the other brown5/6
background OGs missing S. sculpera: OG0012461, OG0007531).

Genome GCA_052056835.1 (726.5 Mb) re-fetched from NCBI Datasets API into
scratch/ and deleted after analysis. Whole-genome miniprot indexing was
OOM-killed in this environment, so detection is by DIAMOND blastx of genome
fragments (20kb, 18kb step, 40Mb bins; same scheme as absence recheck)
against reconstructed brown + Schizocladia queries (e<=1e-5), followed by
miniprot projection (--outs=0.3 --outc=0.05 -p 0.3 and standard 0.5/0.5)
onto the +-40kb region around any hit with bits>=50.
Absence wording: 'no detectable homolog found' at stated thresholds.
"""
import csv, subprocess, tempfile
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage4_og0012791"
S2 = BASE / "audit_response2/stage2_background14"
GENOME = OUT / 'scratch/sculpera_genome.fna'
OGS = ('OG0012791', 'OG0012461', 'OG0007531')

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif n: d[n] += l.strip()
    return d

def main():
    recon = read_fa(S2 / 'seqs/reconstructed_brown.faa')
    schizo = read_fa(S2 / 'seqs/schizocladia_best_hits.faa')
    queries = {}
    for og in OGS:
        q = {k: v for k, v in recon.items() if k.startswith(og + '|')}
        q.update({k: v for k, v in schizo.items() if k.startswith(og + '|')})
        queries[og] = q
        with open(OUT / f'seqs/{og}_sculpera_queries.faa', 'w') as f:
            for k, v in q.items():
                f.write(f'>{k}\n{v}\n')
    allq = OUT / 'seqs/sculpera_search_queries_all.faa'
    with open(allq, 'w') as f:
        for og, q in queries.items():
            for k, v in q.items():
                f.write(f'>{k}\n{v}\n')
    BIN = BASE / 'tools/env-predict/bin/diamond'
    db = OUT / 'scratch/sculpera_queries'
    subprocess.run([str(BIN), 'makedb', '--ignore-warnings', '--in', str(allq),
                    '-d', str(db)], check=True, capture_output=True)
    # load genome contigs (also kept for region extraction)
    contigs, name, buf = {}, None, []
    for line in open(GENOME):
        if line.startswith('>'):
            if name: contigs[name] = ''.join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if name: contigs[name] = ''.join(buf)
    print('contigs', len(contigs), 'total bp', sum(len(s) for s in contigs.values()))
    frags = []
    for nm, s in contigs.items():
        if len(s) <= 20000:
            frags.append((nm, 0, s))
        else:
            for start in range(0, len(s), 18000):
                frags.append((nm, start, s[start:start+20000]))
                if start + 20000 >= len(s):
                    break
    hits = []
    with tempfile.TemporaryDirectory(dir=str(OUT / 'scratch')) as td:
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
                            'evalue', 'bitscore', 'slen', 'qstart', 'qend'],
                           check=True, capture_output=True, text=True)
            for line in open(of):
                f = line.rstrip('\n').split('\t')
                contig, frag_start = f[0].rsplit('__', 1)
                hits.append(dict(og=f[1].split('|')[0], query=f[1], contig=contig,
                                 frag_start=int(frag_start),
                                 hit_start=int(frag_start) + min(int(f[7]), int(f[8])),
                                 hit_end=int(frag_start) + max(int(f[7]), int(f[8])),
                                 pident=float(f[2]), aln_len=int(f[3]),
                                 evalue=float(f[4]), bits=float(f[5])))
            print('bin', i, '/', len(bins), 'hits so far', len(hits))
    hits.sort(key=lambda x: -x['bits'])
    with open(OUT / 'results/sculpera_genome_blastx_hits.csv', 'w', newline='') as f:
        if hits:
            w = csv.DictWriter(f, fieldnames=list(hits[0].keys())); w.writeheader(); w.writerows(hits)
    for og in OGS:
        sub = [h for h in hits if h['og'] == og]
        print(og, 'blastx hits', len(sub), 'best', sub[0] if sub else None)
    # miniprot refinement around best hit per OG (bits>=50)
    rows = []
    for og in OGS:
        sub = [h for h in hits if h['og'] == og and h['bits'] >= 50]
        if not sub:
            rows.append(dict(og=og, threshold='', query='', qlen='', qstart='', qend='',
                             strand='', contig='', tstart='', tend='', matches='',
                             aln_len='', identity='', score='', frameshift='',
                             stop_codon='', note='no blastx hit bits>=50'))
            continue
        best = sub[0]
        lo = max(0, best['hit_start'] - 40000)
        hi = min(len(contigs[best['contig']]), best['hit_end'] + 40000)
        region = OUT / f'scratch/{og}_sculpera_region.fa'
        region.write_text(f">{best['contig']}:{lo+1}-{hi}\n{contigs[best['contig']][lo:hi]}\n")
        for label, outs, p in [('standard', '0.5', '0.5'), ('low', '0.3', '0.3')]:
            out_paf = OUT / f'results/{og}_sculpera_miniprot_{label}.paf'
            r = subprocess.run([str(BASE / 'tools/env-miniprot/bin/miniprot'),
                                '-t', '2', f'--outs={outs}', '--outc=0.05', '-p', p,
                                str(region), str(OUT / f'seqs/{og}_sculpera_queries.faa')],
                               capture_output=True, text=True)
            out_paf.write_text(r.stdout)
            for line in r.stdout.splitlines():
                if line.startswith('#') or not line.strip():
                    continue
                f = line.split('\t')
                tags = dict(t.split(':', 2)[0:3:2] for t in f[12:] if t.count(':') >= 2)
                rows.append(dict(og=og, threshold=label, query=f[0], qlen=f[1],
                                 qstart=f[2], qend=f[3], strand=f[4], contig=f[5],
                                 tstart=int(f[7]) + lo, tend=int(f[8]) + lo,
                                 matches=f[9], aln_len=f[10],
                                 identity=round(int(f[9]) / max(int(f[10]), 1), 3),
                                 score=tags.get('AS', ''), frameshift=tags.get('fs', ''),
                                 stop_codon=tags.get('st', ''), note=''))
            print(og, label, 'miniprot alignments',
                  sum(1 for l in r.stdout.splitlines() if l and not l.startswith('#')))
    with open(OUT / 'results/sculpera_genome_miniprot.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    for r in sorted([x for x in rows if x['score']],
                    key=lambda x: -float(x['score']))[:15]:
        print(r)

if __name__ == '__main__':
    main()
