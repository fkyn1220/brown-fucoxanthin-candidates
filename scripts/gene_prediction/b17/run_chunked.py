#!/usr/bin/env python3
"""大きなゲノムを~60Mbチャンクに分割してMetaEuk予測しマージする（チャンク単位で再開可能）。
usage: run_chunked.py species_key [...]
"""
import json, re, resource, shutil, subprocess, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from run_b17 import SPECIES, REFS, build_panel, count_faa, genome_path, write_summary, OUT, GP, METAEUK

CHUNK_MB = 60

def split_genome(genome, chunkdir):
    chunkdir.mkdir(parents=True, exist_ok=True)
    existing = sorted(chunkdir.glob('chunk*.fa'))
    if existing:
        return existing
    # contig sizes first
    contigs = []  # (name, seq lines byte length approx via seq len)
    name = None; seq = []
    def flush():
        if name is not None:
            contigs.append((name, ''.join(seq)))
    for line in open(genome):
        if line.startswith('>'):
            flush(); name = line[1:].split()[0]; seq = []
        else:
            seq.append(line.strip())
    flush()
    # greedy bin packing by size desc
    contigs.sort(key=lambda x: -len(x[1]))
    bins = []
    for name, s in contigs:
        placed = False
        for b in bins:
            if b[0] + len(s) <= CHUNK_MB*1_000_000:
                b[0] += len(s); b[1].append((name, s)); placed = True; break
        if not placed:
            bins.append([len(s), [(name, s)]])
    paths = []
    for i, (total, items) in enumerate(bins):
        p = chunkdir/f'chunk{i:02d}.fa'
        with open(p, 'w') as fh:
            for name, s in items:
                fh.write(f'>{name}\n')
                for j in range(0, len(s), 80):
                    fh.write(s[j:j+80]+'\n')
        paths.append(p)
        print(f'  chunk{i:02d}: {total/1e6:.1f} Mb, {len(items)} contigs', flush=True)
    return paths

def run_chunk(key, panel, chunk_fa, chunkdir):
    tag = chunk_fa.stem
    out_prefix = chunkdir/tag
    if (chunkdir/f'{tag}.fas').exists() and (chunkdir/f'{tag}.gff').exists():
        print(f'  [skip] {key} {tag}', flush=True); return 0.0
    tmp = chunkdir/f'{tag}_tmp'
    shutil.rmtree(tmp, ignore_errors=True)
    cmd = [str(METAEUK), 'easy-predict', str(chunk_fa), str(panel), str(out_prefix),
           str(tmp), '--threads', '4', '-s', '4.0', '--protein', '1']
    t0 = time.time()
    with open(chunkdir/f'{tag}.log', 'w') as lf:
        p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
    wall = time.time()-t0
    shutil.rmtree(tmp, ignore_errors=True)
    if p.returncode != 0:
        print(f'  [FAIL] {key} {tag} rc={p.returncode}', flush=True)
        raise SystemExit(p.returncode)
    print(f'  [done] {key} {tag} {wall:.0f}s proteins={count_faa(chunkdir/f"{tag}.fas")}', flush=True)
    return wall

def merge(key, chunkdir, chunks, outdir):
    with open(outdir/'proteins.faa', 'w') as pf, open(outdir/'prediction.gff3', 'w') as gf:
        for chunk_fa in chunks:
            tag = chunk_fa.stem
            for line in open(chunkdir/f'{tag}.fas'):
                if line.startswith('>'):
                    pf.write('>'+tag+'_'+line[1:])
                else:
                    pf.write(line)
            for line in open(chunkdir/f'{tag}.gff'):
                if line.startswith('#'):
                    continue
                line = re.sub(r'(ID=|Parent=)', r'\1'+tag+'_', line)
                gf.write(line)
    shutil.copy(outdir/'proteins.faa', outdir/'metaeuk.fas')
    shutil.copy(outdir/'prediction.gff3', outdir/'metaeuk.gff')

def run_one_chunked(key):
    species, acc, mb, refs, role, annot = SPECIES[key]
    outdir = OUT/key
    outdir.mkdir(parents=True, exist_ok=True)
    if (outdir/'run_meta.json').exists():
        print(f'[skip] {key} done', flush=True); return
    panel = build_panel(key, refs)
    npanel = count_faa(panel)
    genome = genome_path(acc)
    chunkdir = outdir/'chunks'
    print(f'[run-chunked] {key} {mb}Mb panel={refs} n={npanel}', flush=True)
    chunks = split_genome(genome, chunkdir)
    t0 = time.time(); wall_sum = 0.0
    for c in chunks:
        wall_sum += run_chunk(key, panel, c, chunkdir)
    merge(key, chunkdir, chunks, outdir)
    nprot = count_faa(outdir/'proteins.faa')
    ngene = sum(1 for l in open(outdir/'prediction.gff3')
                if not l.startswith('#') and len(l.split('\t')) >= 9 and l.split('\t')[2] == 'gene')
    subprocess.run([sys.executable, str(GP/'evaluate_recovery.py'), '--species', species, '--dir', str(outdir)],
                   check=True, capture_output=True, text=True)
    rec = json.load(open(outdir/'recovery_summary.json'))
    annot_n = None
    if annot:
        shutil.copy(REFS[annot][0], outdir/'annotation_proteins.faa')
        annot_n = count_faa(outdir/'annotation_proteins.faa')
    meta = dict(key=key, species=species, accession=acc, genome_mb=mb, role=role,
                tool='MetaEuk 7.bba0d80 (chunked ~60Mb, merged)', sensitivity=4.0, threads=4,
                panel_refs=refs, panel_proteins=npanel,
                panel_sources={r: REFS[r][1] for r in refs},
                n_chunks=len(chunks), wall_seconds=round(wall_sum, 1),
                sec_per_mb=round(wall_sum/mb, 2),
                max_child_rss_kb=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                predicted_proteins=nprot, predicted_genes=ngene,
                annotation_proteins=annot_n, recovery=rec)
    json.dump(meta, open(outdir/'run_meta.json', 'w'), indent=2, ensure_ascii=False)
    # チャンクゲノムFASTAは削除（出力は保持）
    for c in chunks:
        c.unlink()
    u = rec.get('unique_all', {})
    print(f"[done] {key} chunks={len(chunks)} wall_sum={wall_sum:.0f}s proteins={nprot} genes={ngene} "
          f"recovery any={u.get('any')}/{u.get('n')} gene50={u.get('gene50')}/{u.get('n')}", flush=True)

if __name__ == '__main__':
    for k in sys.argv[1:]:
        run_one_chunked(k)
        write_summary()
    print('ALL DONE', sys.argv[1:], flush=True)
