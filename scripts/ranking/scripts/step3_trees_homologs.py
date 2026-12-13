#!/usr/bin/env python3
"""Step3: per-OG trees (domain/paralog), family trees, homolog annotation of reps."""
import csv, subprocess, os
from pathlib import Path
BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"; OUT=BASE/"ranking"
MAFFT=BASE/"tools/env-ortho25/bin/mafft"; IQTREE=BASE/"tools/env-ortho25/bin/iqtree3"
DIAMOND=BASE/"tools/env-predict/bin/diamond"
seqs={};name=None
for line in open(BASE/"orthogroups/results/all_proteins.faa"):
    line=line.strip()
    if line.startswith('>'): name=line[1:].split()[0]; seqs[name]=[]
    else: seqs[name].append(line)
seqs={k:''.join(v) for k,v in seqs.items()}
cand=list(csv.DictReader(open(OUT/"results/candidate_set.csv")))

def run_tree(faa,tag):
    aln=OUT/f"trees/{tag}.aln.faa"; pre=str(OUT/f"trees/{tag}")
    if Path(pre+".treefile").exists(): return "cached"
    with open(aln,'w') as fo:
        subprocess.run([str(MAFFT),"--retree","1","--maxiterate","0","--thread","4",str(faa)],stdout=fo,stderr=subprocess.DEVNULL,check=True)
    subprocess.run([str(IQTREE),"-s",str(aln),"-m","LG+G4","--fast","-nt","4","--prefix",pre,"-redo","-quiet"],
                   check=False,capture_output=True)
    return "done" if Path(pre+".treefile").exists() else "failed"

for r in cand:
    if 'domain' in r['tracks'] or 'paralog' in r['tracks']:
        by={}
        for m in r['members'].split(';'):
            sp=m.rsplit('__',1)[0]
            if sp not in by or len(seqs[m])>len(seqs[by[sp]]): by[sp]=m
        faa=OUT/f"trees/{r['orthogroup']}_rep.faa"
        with open(faa,'w') as f:
            for sp,m in by.items(): f.write(f">{sp}\n{seqs[m]}\n")
        print(r['orthogroup'],len(by),run_tree(faa,r['orthogroup']),flush=True)

# family trees: all OGs with fam, longest member per species per OG, label OG|species
profiles=list(csv.DictReader(open(BASE/"orthogroups/results/orthogroup_profiles.csv")))
for fam in ['PF04116','PF00355','PF03171']:
    faa=OUT/f"trees/family_{fam}.faa"; n=0
    with open(faa,'w') as f:
        for r in profiles:
            if fam not in (r['oxidoreductase_fams'] or ''): continue
            by={}
            for m in r['members'].split(';'):
                sp=m.rsplit('__',1)[0]
                if sp not in by or len(seqs[m])>len(seqs[by[sp]]): by[sp]=m
            for sp,m in by.items():
                f.write(f">{r['orthogroup']}|{sp}\n{seqs[m]}\n"); n+=1
    print('family',fam,n,run_tree(faa,f"family_{fam}"),flush=True)

# homolog annotation: candidate reps vs reference_all (diamond blastp)
reps=OUT/"seqs/candidate_reps.faa"
with open(reps,'w') as f:
    for r in cand: f.write(f">{r['orthogroup']}|{r['rep']}\n{seqs[r['rep']]}\n")
db=str(OUT/"results/reference_all_db")
if not Path(db+".dmnd").exists():
    subprocess.run([str(DIAMOND),"makedb","--in",str(BASE/"gene_prediction/blindspot/reference_all.faa"),"-d",db],
                   check=True,capture_output=True)
subprocess.run([str(DIAMOND),"blastp","-q",str(reps),"-d",db,"-o",str(OUT/"results/rep_homologs.tsv"),
                "-f","6","qseqid","sseqid","pident","length","evalue","bitscore","stitle",
                "--max-target-seqs","5","-e","1e-5","--threads","4"],check=True)
print('homologs done')
