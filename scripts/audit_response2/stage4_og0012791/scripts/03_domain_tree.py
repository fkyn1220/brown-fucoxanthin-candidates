#!/usr/bin/env python3
"""OG0012791 AKR-domain-only phylogeny (sensitivity to full-length tree).

Reconstructed candidates have heterogeneous N-terminal extensions
(AKR domain starts at aa 1-153 depending on species), which misalign in the
full-length MAFFT alignment. Here each tree taxon is trimmed to its best
PF00248 GA domain alignment region (hmmsearch --cut_ga), then MAFFT --auto,
>50%-gap columns removed, IQ-TREE -m MFP -mset LG,WAG,JTT,VT -mrate G -B 1000,
identical settings to the full-length tree (01_og0012791_tree.py).
Taxa without a GA PF00248 hit are dropped and recorded.
"""
import csv, subprocess, sys
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage4_og0012791"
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
    dom = OUT / 'results/tree_input_PF00248_cutga.domtbl'
    subprocess.run([str(BASE / 'tools/env-predict/bin/hmmsearch'), '--cut_ga',
                    '--domtblout', str(dom), '-o', str(dom) + '.out',
                    str(BASE / 'audit_response/stage6_family_expansion/hmm/PF00248.hmm'),
                    str(OUT / 'seqs/tree_input.faa')],
                   check=True, capture_output=True, text=True)
    best = {}
    for h in parse_domtbl(str(dom)):
        if h['target'] not in best or h['dom_score'] > best[h['target']]['dom_score']:
            best[h['target']] = h
    rows, trimmed = [], {}
    for k, s in seqs.items():
        h = best.get(k)
        if not h:
            rows.append(dict(label=k, full_len=len(s), domain='', note='no GA PF00248 hit, dropped'))
            continue
        sub = s[h['ali_from']-1:h['ali_to']]
        trimmed[k] = sub
        rows.append(dict(label=k, full_len=len(s),
                         domain=f"{h['ali_from']}-{h['ali_to']}", domain_len=len(sub),
                         hmm_cov=round(h['hmm_cov'], 3), dom_score=h['dom_score'], note=''))
    with open(OUT / 'results/domain_trim.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    with open(OUT / 'seqs/tree_input_domain.faa', 'w') as f:
        for k, v in trimmed.items():
            f.write(f'>{k}\n{v}\n')
    print('taxa', len(seqs), '-> domain-trimmed', len(trimmed))
    for r in rows:
        if r['label'].startswith('CAND'):
            print(r)
    with open(OUT / 'seqs/aln_domain.faa', 'w') as out:
        subprocess.run([str(BASE / 'tools/env-ortho25/bin/mafft'), '--auto', '--thread', '2',
                        str(OUT / 'seqs/tree_input_domain.faa')],
                       stdout=out, check=True)
    aln = read_fa(OUT / 'seqs/aln_domain.faa')
    L = len(next(iter(aln.values())))
    keep = [i for i in range(L) if sum(1 for s in aln.values() if s[i] == '-') <= 0.5 * len(aln)]
    with open(OUT / 'seqs/aln_domain_trim.faa', 'w') as f:
        for k, v in aln.items():
            f.write(f">{k}\n{''.join(v[i] for i in keep)}\n")
    print('alignment', L, '-> trimmed', len(keep))
    subprocess.run([str(BASE / 'tools/env-ortho25/bin/iqtree3'),
                    '-s', str(OUT / 'seqs/aln_domain_trim.faa'), '-m', 'MFP',
                    '-mset', 'LG,WAG,JTT,VT', '-mrate', 'G', '-B', '1000', '-T', '2',
                    '--prefix', str(OUT / 'results/OG0012791_domain'), '--redo'],
                   check=True, capture_output=True, text=True)
    print('iqtree domain done')

if __name__ == '__main__':
    main()
