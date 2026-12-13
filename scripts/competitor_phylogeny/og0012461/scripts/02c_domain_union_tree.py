#!/usr/bin/env python3
"""OG0012461 PF00487 domain tree, union-span version.

Stage4 procedure (best GA domain by score) is inappropriate here: in the
reconstructed brown sequences PF00487 is split into two GA hits
(hmm 1-186 at ali ~168-353 and hmm 186-248 at ali ~433-506, separated by a
~80 aa insertion), so best-by-score picks only the 63 aa C-terminal fragment
for Saccharina/Sargassum/Undaria, 159 aa for Ectocarpus and 305 aa for
Schizocladia (results/domain_trim.csv, OG0012461_domain.* kept for record).
This version trims each taxon to the union span of all its GA PF00487 hits
(min ali_from .. max ali_to), then MAFFT --auto, >50% gap trim, IQ-TREE
MFP LG/WAG/JTT/VT + G, UFBoot 1000 (identical otherwise)."""
import csv, subprocess, sys
from pathlib import Path

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "competitor_phylogeny/og0012461"
sys.path.insert(0, str(BASE / 'audit_response/stage4_background/scripts'))
from common import parse_domtbl

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif n: d[n] += l.strip()
    return d

def main():
    seqs = read_fa(OUT / 'seqs/tree_input.faa')
    hits = {}
    for h in parse_domtbl(str(OUT / 'results/tree_input_PF00487_cutga.domtbl')):
        hits.setdefault(h['target'], []).append(h)
    rows, trimmed = [], {}
    for k, s in seqs.items():
        hs = hits.get(k, [])
        if not hs:
            rows.append(dict(label=k, full_len=len(s), union_span='', union_len='',
                             n_ga_hits=0, note='no GA PF00487 hit, dropped'))
            continue
        lo = min(h['ali_from'] for h in hs); hi = max(h['ali_to'] for h in hs)
        trimmed[k] = s[lo-1:hi]
        rows.append(dict(label=k, full_len=len(s), union_span=f'{lo}-{hi}',
                         union_len=hi-lo+1, n_ga_hits=len(hs), note=''))
    with open(OUT / 'results/domain_union_trim.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    with open(OUT / 'seqs/tree_input_domain_union.faa', 'w') as f:
        for k, v in trimmed.items(): f.write(f'>{k}\n{v}\n')
    print('union domain taxa', len(seqs), '->', len(trimmed))
    for r in rows:
        if r['label'].startswith('CAND') or r['note']: print(r)
    with open(OUT / 'seqs/aln_domain_union.faa', 'w') as fh:
        subprocess.run([str(BASE / 'tools/env-ortho25/bin/mafft'), '--auto', '--thread', '2',
                        str(OUT / 'seqs/tree_input_domain_union.faa')], stdout=fh, check=True)
    aln = read_fa(OUT / 'seqs/aln_domain_union.faa')
    L = len(next(iter(aln.values())))
    keep = [i for i in range(L) if sum(1 for s in aln.values() if s[i] == '-') <= 0.5 * len(aln)]
    with open(OUT / 'seqs/aln_domain_union_trim.faa', 'w') as f:
        for k, v in aln.items():
            f.write(f">{k}\n{''.join(v[i] for i in keep)}\n")
    print('alignment', L, '-> trimmed', len(keep))
    r = subprocess.run([str(BASE / 'tools/env-ortho25/bin/iqtree3'),
                        '-s', str(OUT / 'seqs/aln_domain_union_trim.faa'), '-m', 'MFP',
                        '-mset', 'LG,WAG,JTT,VT', '-mrate', 'G', '-B', '1000', '-T', '2',
                        '--prefix', str(OUT / 'results/OG0012461_domain_union'), '--redo'],
                       capture_output=True, text=True)
    print(r.stdout[-1200:], r.stderr[-300:])
    if r.returncode != 0: raise SystemExit('iqtree domain_union failed')

if __name__ == '__main__':
    main()
