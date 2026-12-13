#!/usr/bin/env python3
"""Split MMseqs2 all-vs-all TSV into OrthoFinder WorkingDirectory Blast{i}_{j}.txt.gz files.
IDs converted to OrthoFinder internal IDs via SequenceIDs.txt."""
import gzip, glob
from pathlib import Path
from collections import defaultdict

BASE = Path.home()/"workspace/carotenoid-brown-fucoxanthin/orthogroups"
WD = Path(sorted(glob.glob(str(BASE/'orthofinder_out/Results_*/WorkingDirectory')))[-1])
seq2internal = {}
for line in open(WD/'SequenceIDs.txt'):
    internal, name = line.strip().split(': ')
    seq2internal[name] = internal
print('ids mapped', len(seq2internal))

# remove incomplete diamond blast files
for p in WD.glob('Blast*.txt.gz'):
    p.unlink()

handles = {}
counts = defaultdict(int)
missing = 0
with open(BASE/'results/mmseqs_aln.tsv') as f:
    for line in f:
        q, t = line.split('\t')[:2]
        qi, ti = seq2internal.get(q), seq2internal.get(t)
        if qi is None or ti is None:
            missing += 1; continue
        i, j = qi.split('_')[0], ti.split('_')[0]
        key = (i, j)
        if key not in handles:
            handles[key] = gzip.open(WD/f'Blast{i}_{j}.txt.gz', 'wt')
        rest = line.rstrip('\n').split('\t')[2:]
        handles[key].write('\t'.join([qi, ti] + rest) + '\n')
        counts[key] += 1
for h in handles.values(): h.close()
# ensure all 289 pair files exist (empty if no hits)
for i in range(17):
    for j in range(17):
        p = WD/f'Blast{i}_{j}.txt.gz'
        if not p.exists():
            gzip.open(p, 'wt').close()
print('pairs', len(counts), 'missing', missing, 'total hits', sum(counts.values()))
