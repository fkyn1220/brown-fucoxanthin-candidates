#!/usr/bin/env python3
"""Add replicate-species family loci to census family inputs; align (MAFFT) + tree (IQ-TREE).
Locus clustering: hits from family query groups on same contig with overlapping intervals = one locus;
representative = highest AS translated sequence."""
import csv, os, subprocess, sys
BASE=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/partner_search/replicate')
CENSUS=os.path.expanduser('~/workspace/carotenoid-fucoxanthin-census/phase2_sequence')
MAFFT=os.path.expanduser('~/workspace/carotenoid-fucoxanthin-census/phase2_sequence/tools/mafft-linux64/mafft.bat')
IQTREE=os.path.expanduser('~/workspace/carotenoid-fucoxanthin-census/phase2_sequence/tools/iqtree-2.3.6-Linux-intel/bin/iqtree2')
SPECIES=["Ochromonas_danica","Schizocladia_ischiensis","Pinguiococcus_pyrenoidosus","Phaeothamnion_confervicola","Heterosigma_akashiwo"]
FAM={"VDE_family":(["VDE","VDL1","VDL2"],"VDE_family_input.faa"),
     "ZEP_family":(["ZEP2","ZEP1"],"ZEP_family_input.faa"),
     "CRTISO-like":(["CRTISO5"],"CRTISO-like_input.faa")}
def parse(path):
    hits=[]; lines=open(path).read().splitlines()
    for i,line in enumerate(lines):
        if line.startswith("##STA"):
            if hits: hits[-1]["translated"]=line[5:].strip()
            continue
        f=line.split("\t")
        if len(f)<12: continue
        tags={x.split(":")[0]:x.split(":")[-1] for x in f[12:] if ":" in x}
        hits.append(dict(query=f[0],group=f[0].split("|")[0],coverage=(int(f[3])-int(f[2]))/int(f[1]),
            identity=int(f[9])/int(f[10]),strand=f[4],contig=f[5],tstart=int(f[7]),tend=int(f[8]),
            AS=int(tags.get("AS",0) or 0),translated=""))
    return hits
os.makedirs(f"{BASE}/phylogeny",exist_ok=True)
locus_rows=[]
for fam,(groups,infile) in FAM.items():
    new_seqs=[]
    for sp in SPECIES:
        path=f"{BASE}/results/{sp}_all.paf"
        if not os.path.exists(path): print("skip missing",sp); continue
        hits=[h for h in parse(path) if h["group"] in groups and h["coverage"]>=0.20 and h["identity"]>=0.25]
        # cluster overlapping on same contig
        clusters=[]
        for h in sorted(hits,key=lambda x:(x["contig"],x["tstart"])):
            placed=False
            for c in clusters:
                if c[0]["contig"]==h["contig"] and h["tstart"]<=max(x["tend"] for x in c) and h["tend"]>=min(x["tstart"] for x in c):
                    c.append(h); placed=True; break
            if not placed: clusters.append([h])
        for idx,c in enumerate(clusters,1):
            rep=max(c,key=lambda x:x["AS"])
            name=f"NEW_{sp}_{fam}_{idx}"
            seq=rep["translated"].replace("*","")
            if len(seq)<80: print("short skip",name,len(seq)); continue
            new_seqs.append((name,seq))
            locus_rows.append(dict(family=fam,species=sp,locus_name=name,contig=rep["contig"],
                tstart=min(x["tstart"] for x in c),tend=max(x["tend"] for x in c),strand=rep["strand"],
                rep_query=rep["query"],rep_coverage=round(rep["coverage"],3),rep_identity=round(rep["identity"],3),
                translated_len=len(seq),n_hits_in_cluster=len(c),
                query_groups=";".join(sorted(set(x["group"] for x in c)))))
            print(fam,name,len(seq),rep["query"],round(rep["coverage"],2),round(rep["identity"],2))
    # combined fasta: census input (rename REF keep) + new
    combined=f"{BASE}/phylogeny/{fam}_combined.faa"
    with open(combined,"w") as out:
        out.write(open(f"{CENSUS}/inputs/{infile}").read())
        for name,seq in new_seqs: out.write(f">{name}\n{seq}\n")
    aln=f"{BASE}/phylogeny/{fam}_aln.faa"
    if not os.path.exists(aln):
        subprocess.run([MAFFT,"--auto","--thread","4",combined],stdout=open(aln,"w"),
                       stderr=open(f"{BASE}/phylogeny/{fam}_mafft.log","w"),check=True)
    prefix=f"{BASE}/phylogeny/{fam}"
    if not os.path.exists(prefix+".treefile"):
        import os as _os
        if _os.environ.get("SKIP_TREE"): print(fam,"tree skipped")
        else: subprocess.run([IQTREE,"-s",aln,"-m","MFP","-B","1000","--alrt","1000","-T","4","--prefix",prefix,"-redo"],
                       stdout=open(f"{BASE}/phylogeny/{fam}_iqtree.stdout.log","w"),stderr=subprocess.STDOUT,check=True)
    print(fam,"done",len(new_seqs),"new loci")
with open(f"{BASE}/results/family_loci.csv","w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=list(locus_rows[0].keys())); w.writeheader(); w.writerows(locus_rows)
