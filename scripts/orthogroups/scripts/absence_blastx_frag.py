#!/usr/bin/env python3
"""Absence verification via genome blastx (fragmented, blindspot approach).
Query: negative-side genome fragments (20kb, 2kb overlap); DB: strict candidate reps.
Resumable per species."""
import subprocess, sys, time, tempfile
from pathlib import Path
sys.path.insert(0, str(Path.home()/"workspace/carotenoid-brown-fucoxanthin/gene_prediction/b17"))
from run_b17 import SPECIES, genome_path

BASE = Path.home()/"workspace/carotenoid-brown-fucoxanthin"
OG = BASE/"orthogroups"
BIN = BASE/"tools/env-predict/bin"
OUT = OG/'results/absence_blastx'; OUT.mkdir(parents=True, exist_ok=True)
NEG = ['Phaeodactylum_tricornutum','Thalassiosira_pseudonana','Fistulifera_solaris','Skeletonema_marinoi',
       'Pseudo-nitzschia_pungens','Isochrysis_galbana','Prymnesium_parvum','Pelagomonas_calceolata',
       'Microchloropsis_gaditana','Nannochloropsis_oceanica']

def main():
    db = OUT/'strict_reps_db'
    if not Path(str(db)+'.dmnd').exists():
        subprocess.run([str(BIN/'diamond'),'makedb','--ignore-warnings','--in',
                        str(OG/'results/strict_candidate_reps.faa'),'-d',str(db)],check=True)
    for key in NEG:
        out = OUT/f'{key}.tsv'
        if out.exists():
            print('[skip]', key, flush=True); continue
        species, acc, mb, refs, role, annot = SPECIES[key]
        genome = OG/'genomes_neg'/f'{acc}.fna'
        t0 = time.time()
        contigs, name, seq = [], None, []
        for line in open(genome):
            if line.startswith('>'):
                if name is not None: contigs.append((name,''.join(seq)))
                name, seq = line[1:].split()[0], []
            else: seq.append(line.strip())
        if name is not None: contigs.append((name,''.join(seq)))
        frags = []
        for nm, s in contigs:
            if len(s) <= 20000: frags.append((nm,0,s))
            else:
                for start in range(0, len(s), 18000):
                    frags.append((nm,start,s[start:start+20000]))
                    if start+20000 >= len(s): break
        bins, cur, cl = [], [], 0
        for fr in frags:
            if cur and cl+len(fr[2]) > 40_000_000:
                bins.append(cur); cur, cl = [], 0
            cur.append(fr); cl += len(fr[2])
        if cur: bins.append(cur)
        tmpout = OUT/f'{key}.tsv.tmp'
        with tempfile.TemporaryDirectory(dir=str(OUT)) as td, open(tmpout,'w') as outfh:
            for i, b in enumerate(bins):
                qf, of = f'{td}/q{i}.fa', f'{td}/o{i}.tsv'
                with open(qf,'w') as fh:
                    for nm,start,s in b: fh.write(f'>{nm}__{start}\n{s}\n')
                subprocess.run([str(BIN/'diamond'),'blastx','-d',str(db),'-q',qf,'-o',of,
                                '-e','1e-5','-k','10','--threads','4','-b','1.0',
                                '-f','6','qseqid','sseqid','pident','length','qstart','qend',
                                'sstart','send','evalue','bitscore','qlen','slen'],
                               check=True, capture_output=True, text=True)
                for line in open(of):
                    f = line.rstrip('\n').split('\t')
                    contig, off = f[0].rsplit('__',1); off = int(off)
                    f[0] = contig; f[4] = str(int(f[4])+off); f[5] = str(int(f[5])+off)
                    outfh.write('\t'.join(f)+'\n')
        tmpout.rename(out)
        print(f'[done] {key} {time.time()-t0:.0f}s', flush=True)

if __name__ == '__main__':
    main()
