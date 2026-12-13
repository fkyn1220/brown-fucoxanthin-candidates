#!/usr/bin/env python3
"""盲点対策: 酸化還元酵素ドメインシード(917)でB17ゲノムをblastx直接検索し、
MetaEuk予測遺伝子と重ならない座位を洗い出す。あわせて予測タンパク質へHMM検索。
"""
import csv, json, subprocess, sys, time
from collections import defaultdict
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent.parent/'b17'))
from run_b17 import SPECIES, genome_path, OUT

BASE = Path.home()/"workspace/carotenoid-brown-fucoxanthin"
BIN = BASE/"tools/env-predict/bin"
BS = BASE/"gene_prediction/blindspot"

def blastx(key):
    out = BS/f'{key}_blastx.tsv'
    if out.exists():
        print(f'[skip] {key} blastx', flush=True); return
    species, acc, mb, refs, role, annot = SPECIES[key]
    genome = genome_path(acc)
    t0 = time.time()
    # ゲノムを40Mbチャンクに分けてblastx (bad_alloc回避)
    import tempfile, os
    chunks=[]; cur=[]; cur_len=0; name=None; seq=[]
    def flush_contig():
        nonlocal cur_len
        if name is not None:
            cur.append((name,''.join(seq))); cur_len+=len(cur[-1][1])
    contigs=[]
    for line in open(genome):
        if line.startswith('>'):
            if name is not None: contigs.append((name,''.join(seq)))
            name=line[1:].split()[0]; seq=[]
        else: seq.append(line.strip())
    if name is not None: contigs.append((name,''.join(seq)))
    # ゲノムを20kb断片(2kbオーバーラップ)に分割してblastx
    # (contig単位クエリだと-kが染色体あたりの上限になってしまうため)
    import tempfile
    frags=[]
    for nm,s in contigs:
        if len(s)<=20000:
            frags.append((nm,0,s))
        else:
            for start in range(0,len(s),18000):
                frags.append((nm,start,s[start:start+20000]))
                if start+20000>=len(s): break
    bins=[];cur=[];cl=0
    for fr in frags:
        if cur and cl+len(fr[2])>40_000_000:
            bins.append(cur);cur=[];cl=0
        cur.append(fr);cl+=len(fr[2])
    if cur:bins.append(cur)
    with tempfile.TemporaryDirectory(dir=str(BS/'tmpwork')) as td, open(out,'w') as outfh:
        for i,b in enumerate(bins):
            qf=f'{td}/q{i}.fa'; of=f'{td}/o{i}.tsv'
            with open(qf,'w') as fh:
                for nm,start,s in b: fh.write(f'>{nm}__{start}\n{s}\n')
            subprocess.run([str(BIN/'diamond'), 'blastx', '-d', str(BS/'seeds_db'), '-q', qf,
                            '-o', of, '-e', '1e-5', '-k', '5', '--threads', '4', '-b', '1.0',
                            '-f', '6', 'qseqid', 'sseqid', 'pident', 'length', 'qstart', 'qend',
                            'sstart', 'send', 'evalue', 'bitscore', 'qlen', 'slen'],
                           check=True, capture_output=True, text=True)
            for line in open(of):
                f=line.rstrip('\n').split('\t')
                contig,off=f[0].rsplit('__',1); off=int(off)
                f[0]=contig; f[4]=str(int(f[4])+off); f[5]=str(int(f[5])+off)
                outfh.write('\t'.join(f)+'\n')
    n = sum(1 for _ in open(out))
    print(f'[done] {key} blastx {time.time()-t0:.0f}s hits={n}', flush=True)

def hmm_predicted(key):
    out = BS/f'{key}_predicted_hmm.domtbl'
    if out.exists():
        print(f'[skip] {key} hmm', flush=True); return
    subprocess.run([str(BIN/'hmmsearch'), '--cpu', '4', '--cut_ga', '--domtblout', str(out),
                    '-o', str(BS/f'{key}_predicted_hmm.out'),
                    str(BS/'oxidoreductase_families.hmm'), str(OUT/key/'proteins.faa')],
                   check=True, capture_output=True, text=True)
    n = sum(1 for l in open(out) if not l.startswith('#'))
    print(f'[done] {key} hmm predicted domhits={n}', flush=True)

def load_genes(key):
    genes = defaultdict(list)
    for line in open(OUT/key/'prediction.gff3'):
        if line.startswith('#'):
            continue
        f = line.rstrip('\n').split('\t')
        if len(f) >= 9 and f[2] == 'gene':
            genes[f[0]].append((int(f[3]), int(f[4]), f[6]))
    return genes

def loci(key):
    """blastxヒットを座位にクラスタリング（同鎖・2kb以内でマージ）し予測遺伝子との重なりを判定"""
    hits = []
    for line in open(BS/f'{key}_blastx.tsv'):
        f = line.rstrip('\n').split('\t')
        qstart, qend = int(f[4]), int(f[5])
        strand = '+' if qstart <= qend else '-'
        start, end = min(qstart, qend), max(qstart, qend)
        fam = f[1].rsplit('|', 1)[-1]
        hits.append(dict(chrom=f[0], start=start, end=end, strand=strand, fam=fam,
                         seed=f[1], pident=float(f[2]), evalue=float(f[8]), bits=float(f[9])))
    hits.sort(key=lambda h: (h['chrom'], h['strand'], h['start']))
    merged = []
    for h in hits:
        if (merged and merged[-1]['chrom'] == h['chrom'] and merged[-1]['strand'] == h['strand']
                and h['start'] <= merged[-1]['end'] + 2000):
            m = merged[-1]
            m['end'] = max(m['end'], h['end']); m['n_hits'] += 1
            m['fams'].add(h['fam'])
            if h['bits'] > m['best_bits']:
                m['best_bits'] = h['bits']; m['best_seed'] = h['seed']; m['best_pident'] = h['pident']
        else:
            merged.append(dict(chrom=h['chrom'], start=h['start'], end=h['end'], strand=h['strand'],
                               fams={h['fam']}, n_hits=1, best_bits=h['bits'],
                               best_seed=h['seed'], best_pident=h['pident']))
    genes = load_genes(key)
    for m in merged:
        ov = 0
        for s, e, st in genes.get(m['chrom'], []):
            if st != m['strand']:
                continue
            ov = max(ov, min(m['end'], e) - max(m['start'], s) + 1)
        m['gene_overlap_bp'] = max(ov, 0)
        m['overlap_frac'] = round(max(ov, 0)/(m['end']-m['start']+1), 3)
        m['fams'] = ','.join(sorted(m['fams']))
    return merged

if __name__ == '__main__':
    keys = sys.argv[1:] or list(SPECIES.keys())
    for k in keys:
        blastx(k)
        hmm_predicted(k)
    # 集計
    rows = []
    with open(BS/'blindspot_loci.csv', 'w', newline='') as fh:
        w = None
        for k in SPECIES:
            if not (BS/f'{k}_blastx.tsv').exists():
                continue
            for m in loci(k):
                row = dict(species_key=k, species=SPECIES[k][0], role=SPECIES[k][4], **m)
                if w is None:
                    w = csv.DictWriter(fh, fieldnames=list(row.keys())); w.writeheader()
                w.writerow(row); rows.append(row)
    summary = {}
    for k in SPECIES:
        sub = [r for r in rows if r['species_key'] == k]
        if not sub:
            continue
        novel = [r for r in sub if r['gene_overlap_bp'] == 0]
        summary[k] = dict(loci=len(sub), novel_no_overlap=len(novel),
                          novel_by_fam=dict(__import__('collections').Counter(r['fams'] for r in novel)))
    json.dump(summary, open(BS/'blindspot_summary.json', 'w'), indent=2, ensure_ascii=False)
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print('ALL DONE', flush=True)
