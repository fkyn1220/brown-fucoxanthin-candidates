#!/usr/bin/env python3
import argparse, glob, json, os, resource, subprocess, time
from pathlib import Path
BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"
ENV=BASE/"tools/env-predict"
GENOMES=Path.home()/"workspace/carotenoid-fucoxanthin-census/pathway_screen/genomes"
def genome_path(acc):
    fs=glob.glob(str(GENOMES/acc/"**/*_genomic.fna"),recursive=True)
    assert len(fs)==1,fs
    return Path(fs[0])
ap=argparse.ArgumentParser()
ap.add_argument('--species',required=True); ap.add_argument('--accession',required=True)
ap.add_argument('--reference',required=True); ap.add_argument('--outname',required=True)
ap.add_argument('--threads',type=int,default=4); ap.add_argument('--sensitivity',default='7.5')
a=ap.parse_args()
outdir=BASE/"gene_prediction"/a.outname; outdir.mkdir(parents=True,exist_ok=True)
genome=genome_path(a.accession)
prefix=outdir/"metaeuk"
cmd=[str(ENV/"bin/metaeuk"),"easy-predict",str(genome),a.reference,str(prefix),str(outdir/"tmp"),
     "--threads",str(a.threads),"-s",a.sensitivity,"--protein","1"]
print(' '.join(cmd),flush=True)
t0=time.time()
with open(outdir/"metaeuk.log",'w') as lf:
    p=subprocess.run(cmd,stdout=lf,stderr=subprocess.STDOUT)
wall=time.time()-t0
rss=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
print("rc",p.returncode,"wall",wall,"maxrss_kb",rss)
if p.returncode!=0: raise SystemExit(p.returncode)
# metaeuk outputs: prefix.fas (proteins), prefix.gff ; check variants
print(sorted(str(x) for x in outdir.iterdir()))
# normalize names
for cand in [outdir/"metaeuk.fas",outdir/"metaeuk.fasta"]:
    if cand.exists():
        (outdir/"proteins.faa").write_bytes(cand.read_bytes()); break
for cand in [outdir/"metaeuk.gff",outdir/"metaeuk.gff3"]:
    if cand.exists():
        (outdir/"prediction.gff3").write_bytes(cand.read_bytes()); break
nprot=sum(1 for l in open(outdir/"proteins.faa") if l.startswith('>')) if (outdir/"proteins.faa").exists() else 0
ngene=0
if (outdir/"prediction.gff3").exists():
    ngene=sum(1 for l in open(outdir/"prediction.gff3") if not l.startswith('#') and len(l.split('\t'))>=9 and l.split('\t')[2] in ('gene','mRNA'))
meta=dict(species=a.species,accession=a.accession,tool='MetaEuk 7.bba0d80',reference=a.reference,
          sensitivity=a.sensitivity,threads=a.threads,wall_seconds=round(wall,1),max_child_rss_kb=rss,
          predicted_proteins=nprot,predicted_gene_or_mrna=ngene,genome=str(genome))
json.dump(meta,open(outdir/"run_meta.json",'w'),indent=2)
print(json.dumps(meta,indent=2))
