#!/usr/bin/env python3
import argparse, csv, glob, json, os, re, resource, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"
ENV=BASE/"tools/env-predict"
GENOMES=Path.home()/"workspace/carotenoid-fucoxanthin-census/pathway_screen/genomes"

def genome_path(acc):
    fs=glob.glob(str(GENOMES/acc/"**/*_genomic.fna"),recursive=True)
    if len(fs)!=1: raise SystemExit(f"genome fna not unique {acc}: {fs}")
    return Path(fs[0])

def read_fasta(path):
    name=None; seq=[]
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if name: yield name,''.join(seq)
                name=line[1:].split()[0]; seq=[]
            else: seq.append(line.strip())
    if name: yield name,''.join(seq)

def split_genome(path,outdir,target=25_000_000):
    outdir.mkdir(parents=True,exist_ok=True)
    chunks=[]; cur=[]; curlen=0; idx=0
    def flush():
        nonlocal cur,curlen,idx
        if not cur: return
        p=outdir/f"chunk{idx:03d}.fa"; idx+=1
        with open(p,'w') as out:
            for n,s in cur:
                out.write(f">{n}\n")
                for i in range(0,len(s),70): out.write(s[i:i+70]+"\n")
        chunks.append((p,curlen,[n for n,s in cur])); cur=[]; curlen=0
    for n,s in read_fasta(path):
        if cur and curlen+len(s)>target: flush()
        cur.append((n,s)); curlen+=len(s)
        if curlen>=target: flush()
    flush()
    return chunks

def run_chunk(args):
    chunk,model,outdir=args
    out=outdir/(chunk.stem+".gff3"); log=outdir/(chunk.stem+".log")
    if out.exists() and out.stat().st_size>0:
        return chunk.name,0,0,"cached"
    cmd=[str(ENV/"bin/augustus"),f"--species={model}","--gff3=on","--UTR=off",str(chunk)]
    t0=time.time()
    env=dict(os.environ); env["AUGUSTUS_CONFIG_PATH"]=str(ENV/"config")
    with open(out,'w') as fh, open(log,'w') as lf:
        p=subprocess.run(cmd,stdout=fh,stderr=lf,env=env)
    elapsed=time.time()-t0
    rss=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    if p.returncode!=0:
        raise RuntimeError(f"augustus failed {chunk} rc={p.returncode} see {log}")
    return chunk.name,elapsed,rss,"ok"

CODON={}
bases='TCAG'; aas='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i,a in enumerate(aas): CODON[bases[i//16]+bases[(i//4)%4]+bases[i%4]]=a
COMP=str.maketrans('ACGTNacgtn','TGCANtgcan')
def translate(s):
    s=s.upper(); return ''.join(CODON.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))

def extract_proteins(genome,gff,outfaa):
    seqs=dict(read_fasta(genome))
    cds={}
    for line in open(gff):
        if line.startswith('#') or not line.strip(): continue
        f=line.rstrip('\n').split('\t')
        if len(f)<9 or f[2]!='CDS': continue
        m=re.search(r'Parent=([^;]+)',f[8]) or re.search(r'ID=([^;]+)',f[8])
        if not m: continue
        cds.setdefault(m.group(1),[]).append((f[0],int(f[3]),int(f[4]),f[6]))
    n=0
    with open(outfaa,'w') as out:
        for tid,parts in cds.items():
            strand=parts[0][3]
            parts=sorted(parts,key=lambda x:x[1],reverse=(strand=='-'))
            seq=''.join(seqs[c][s-1:e] for c,s,e,st in parts)
            if strand=='-': seq=seq.translate(COMP)[::-1]
            prot=translate(seq).rstrip('*')
            out.write(f">{tid}\n")
            for i in range(0,len(prot),70): out.write(prot[i:i+70]+"\n")
            n+=1
    return n

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--species',required=True); ap.add_argument('--accession',required=True)
    ap.add_argument('--model',required=True); ap.add_argument('--threads',type=int,default=4)
    ap.add_argument('--outname',default=None)
    a=ap.parse_args()
    slug=a.outname or a.species.replace(' ','_')
    outdir=BASE/"gene_prediction"/slug
    chunkdir=outdir/"chunks"; gffdir=outdir/"chunk_gff"
    gffdir.mkdir(parents=True,exist_ok=True)
    genome=genome_path(a.accession)
    t0=time.time()
    chunks=split_genome(genome,chunkdir)
    split_time=time.time()-t0
    results=[]
    with ThreadPoolExecutor(max_workers=a.threads) as ex:
        futs=[ex.submit(run_chunk,(p,a.model,gffdir)) for p,_,_ in chunks]
        for fut in as_completed(futs):
            r=fut.result(); results.append(r); print(r,flush=True)
    wall=time.time()-t0
    merged=outdir/"prediction.gff3"
    with open(merged,'w') as out:
        out.write("##gff-version 3\n")
        for p,_,_ in chunks:
            for line in open(gffdir/(p.stem+".gff3")):
                if line.startswith('##gff-version'): continue
                # make IDs unique per chunk to avoid collisions
                if '\t' in line and not line.startswith('#'):
                    line=re.sub(r'(ID=|Parent=)',r'\1'+p.stem+'_',line)
                out.write(line)
    nprot=extract_proteins(genome,merged,outdir/"proteins.faa")
    ngene=sum(1 for line in open(merged) if not line.startswith('#') and len(line.split('\t'))>=9 and line.split('\t')[2]=='gene')
    meta=dict(species=a.species,accession=a.accession,model=a.model,genome=str(genome),
              genome_bp=sum(x[1] for x in chunks),n_chunks=len(chunks),threads=a.threads,
              wall_seconds=round(wall,1),split_seconds=round(split_time,1),
              chunk_seconds={r[0]:round(r[1],1) for r in results},
              max_child_rss_kb=max((r[2] for r in results),default=0),
              predicted_genes=ngene,predicted_proteins=nprot)
    json.dump(meta,open(outdir/"run_meta.json",'w'),indent=2)
    print(json.dumps(meta,indent=2))
if __name__=='__main__': main()
