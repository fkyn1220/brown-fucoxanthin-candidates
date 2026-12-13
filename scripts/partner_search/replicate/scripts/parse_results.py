#!/usr/bin/env python3
"""Parse miniprot PAFs for replicate species; classify per stage-6 criteria."""
import csv, os, glob
BASE=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/partner_search/replicate')
SPECIES=[("Ochromonas_danica","GCA_965119565.1"),("Schizocladia_ischiensis","GCA_964200225.2"),
("Pinguiococcus_pyrenoidosus","GCA_019677205.1"),("Phaeothamnion_confervicola","GCA_964200195.2"),
("Heterosigma_akashiwo","GCA_060812625.1")]
GROUPS=["OG0010211","OG0012280","XACT","ZEP2","VDE","VDL1","VDL2","ZEP1","CRTISO5"]
def classify(cov,ident):
    if cov>=0.50 and ident>=0.30: return "present"
    if cov>=0.20 and ident>=0.25: return "weak_undetectable"
    return "absent"
def parse(path):
    hits=[]; lines=open(path).read().splitlines()
    for i,line in enumerate(lines):
        if line.startswith("##STA"):
            if hits: hits[-1]["translated"]=line[5:].strip()
            continue
        f=line.split("\t")
        if len(f)<12: continue
        ql,qs,qe=int(f[1]),int(f[2]),int(f[3]); match,aln=int(f[9]),int(f[10])
        tags={x.split(":")[0]:x.split(":")[-1] for x in f[12:] if ":" in x}
        hits.append(dict(query=f[0],group=f[0].split("|")[0],qlen=ql,qstart=qs,qend=qe,
            coverage=(qe-qs)/ql,identity=match/aln if aln else 0,strand=f[4],contig=f[5],
            tstart=int(f[7]),tend=int(f[8]),AS=tags.get("AS",""),fs=tags.get("fs",""),st=tags.get("st",""),translated=""))
    return hits
rows=[]; hit_rows=[]
os.makedirs(f"{BASE}/seqs",exist_ok=True)
for sp,acc in SPECIES:
    path=f"{BASE}/results/{sp}_all.paf"
    if not os.path.exists(path): print("MISSING",sp); continue
    hits=parse(path)
    for h in hits:
        hit_rows.append(dict(species=sp,accession=acc,group=h["group"],query=h["query"],query_len=h["qlen"],
            qstart=h["qstart"],qend=h["qend"],coverage=round(h["coverage"],4),identity=round(h["identity"],4),
            contig=h["contig"],tstart=h["tstart"],tend=h["tend"],strand=h["strand"],AS=h["AS"],
            frameshifts=h["fs"],stops=h["st"],translated_len=len(h["translated"])))
    # save translated seqs, deduplicated by locus+group (best AS)
    best_by={}
    for h in hits:
        key=(h["group"],h["contig"],h["tstart"]//1000)
        if key not in best_by or int(h["AS"] or 0)>int(best_by[key]["AS"] or 0): best_by[key]=h
    with open(f"{BASE}/seqs/{sp}_loci.faa","w") as out:
        for h in sorted(best_by.values(),key=lambda x:(x["group"],x["contig"],x["tstart"])):
            out.write(f">{sp}|{h['group']}|{h['contig']}:{h['tstart']}-{h['tend']}({h['strand']})|cov={h['coverage']:.3f}|id={h['identity']:.3f}|query={h['query']}\n{h['translated']}\n")
    for g in GROUPS:
        gh=[h for h in hits if h["group"]==g]
        best=max(gh,key=lambda h:h["coverage"]*h["identity"],default=None)
        verdict=classify(best["coverage"],best["identity"]) if best else "absent"
        rows.append(dict(species=sp,accession=acc,group=g,verdict=verdict,n_hits=len(gh),
            best_query=best["query"] if best else "",best_coverage=round(best["coverage"],4) if best else "",
            best_identity=round(best["identity"],4) if best else "",
            best_locus=f"{best['contig']}:{best['tstart']}-{best['tend']}({best['strand']})" if best else "",
            best_AS=best["AS"] if best else ""))
        print(sp,g,verdict,len(gh),rows[-1]["best_coverage"],rows[-1]["best_identity"],rows[-1]["best_locus"])
def write(path,rows):
    with open(path,"w",newline="") as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
write(f"{BASE}/results/screening_summary.csv",rows)
write(f"{BASE}/results/all_hits.csv",hit_rows)
