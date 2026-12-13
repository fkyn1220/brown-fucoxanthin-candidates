import csv, glob, os, shutil
base=os.path.expanduser("~/workspace/carotenoid-brown-fucoxanthin/partner_search/replicate")
# copy candidate + positive control
for name in ["OG0010211_queries.faa","OG0012280_queries.faa","positive_control_queries.faa"]:
    shutil.copy(os.path.expanduser(f"~/workspace/carotenoid-brown-fucoxanthin/validation/distribution/queries/{name}"), f"{base}/queries/{name}")
# load census input sequences
seqs={}
for f in glob.glob(os.path.expanduser("~/workspace/carotenoid-fucoxanthin-census/phase2_sequence/inputs/*.faa")):
    hdr=None
    for line in open(f):
        line=line.strip()
        if line.startswith(">"): hdr=line[1:].split()[0]; seqs[hdr]=""
        elif hdr: seqs[hdr]+=line
rows=list(csv.DictReader(open(os.path.expanduser("~/workspace/carotenoid-fucoxanthin-census/phase2_sequence/locus_assignments.csv"))))
# pick diverse loci per type: Phaeodactylum, Isochrysis, Ectocarpus siliculosus, Pelagomonas calceolata, Hydrurus (if any)
want_species=["Phaeodactylum tricornutum","Isochrysis galbana","Ectocarpus siliculosus","Pelagomonas calceolata","Thalassiosira pseudonana"]
refs={"VDL1":"REF_VDL1_XP_002180635.1","VDL2":"REF_VDL2_XP_002180051.1","ZEP1":"REF_ZEP1_B7FYW4","CRTISO5":"REF_CRTISO5_B7FQF7","VDE":"REF_VDE_XP_002178643.1","ZEP2":"REF_ZEP2_B7FQV6"}
with open(f"{base}/queries/pathway_queries.faa","w") as out:
    for typ,ref in refs.items():
        if typ in ("VDE","ZEP2"): continue  # already in positive control, but add VDL etc below
        out.write(f">{typ}|{ref}\n{seqs[ref]}\n")
        seen=set()
        for sp in want_species:
            for r in rows:
                if r['assigned_type']==typ and r['species']==sp and r['locus_id'] in seqs and sp not in seen:
                    out.write(f">{typ}|{r['locus_id']}\n{seqs[r['locus_id']]}\n"); seen.add(sp); break
        print(typ, "ref+species", seen)
# combined all
with open(f"{base}/queries/all_queries.faa","w") as out:
    for name in ["OG0010211_queries.faa","OG0012280_queries.faa","positive_control_queries.faa","pathway_queries.faa"]:
        out.write(open(f"{base}/queries/{name}").read())
print(open(f"{base}/queries/all_queries.faa").read().count(">"), "queries total")
