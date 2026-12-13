import gzip, collections, re, csv, json
# V1 CDS
cds=collections.defaultdict(list); strand={}; chrom={}; locus={}
for line in gzip.open('data/GCA_000310025.1_ASM31002v1_genomic.gff.gz','rt'):
    if line.startswith('#'): continue
    p=line.rstrip('\n').split('\t')
    if len(p)<9 or p[2]!='CDS': continue
    m=re.search(r'protein_id=([^;]+)',p[8]); 
    if not m: continue
    pid=m.group(1); cds[pid].append((int(p[3]),int(p[4]))); strand[pid]=p[6]; chrom[pid]=p[0]
    lm=re.search(r'locus_tag=([^;]+)',p[8]); locus[pid]=lm.group(1) if lm else ''
def seglens(pid):
    segs=sorted(cds[pid])
    if strand[pid]=='-': segs=segs[::-1]
    return [b-a+1 for a,b in segs]
def span(pid):
    segs=cds[pid]; return min(s for s,e in segs), max(e for s,e in segs)
# Ec genes
ec={}
for line in gzip.open('data/GSE146359_featureCounts_output_rmdup_batch1.txt.gz','rt'):
    if line.startswith('#') or line.startswith('Geneid'): continue
    p=line.rstrip('\n').split('\t')
    starts=[int(x) for x in p[2].split(';')]; ends=[int(x) for x in p[3].split(';')]
    lens=[e-s+1 for s,e in zip(starts,ends)]
    st=p[4].split(';')[0]
    if st=='-': lens=lens[::-1]
    ec[p[0]]=dict(chr=p[1].split(';')[0],strand=st,lens=lens,start=min(starts),end=max(ends))
# index Ec by internal segment triple
from collections import defaultdict
tri=defaultdict(list)
for g,v in ec.items():
    L=v['lens']
    for i in range(len(L)-2):
        tri[(v['strand'],tuple(L[i:i+3]))].append(g)
# map each V1 protein: count triple hits per Ec gene
mapping={}
for pid in cds:
    L=seglens(pid)
    if len(L)<5: continue
    hits=collections.Counter()
    for i in range(1,len(L)-3):  # triples fully internal-ish (start>=1, end<=len-2)
        for g in tri.get((strand[pid],tuple(L[i:i+3])),[]):
            hits[g]+=1
    if not hits: continue
    best=hits.most_common(3)
    # require at least 1 triple and unique best with margin
    if len(best)==1 or best[0][1]>best[1][1]:
        mapping[pid]=(best[0][0],best[0][1],best[1][1] if len(best)>1 else 0)
print('V1 proteins',len(cds),'mapped unique triple',len(mapping))
# check targets
targets={'OG0010211':'CBN74164.1','OG0012280':'CBJ31178.1','VDL1':'CBJ31191.1','VDE':'CBJ26509.1','ZEP2':'CBJ27312.1','XACT':'CBJ25755.1','PSY':'CBJ31337.1','PDS':'CBN77338.1','ZDS':'CBN76924.1','LCYB':'CBN78004.1','VDR':'CBJ31053.1'}
for name,pid in targets.items():
    print(name,pid,locus.get(pid),chrom.get(pid),span(pid) if pid in cds else None,strand.get(pid),seglens(pid) if pid in cds else None,'map',mapping.get(pid))
# synteny: neighbors on same V1 scaffold within 300kb, mapped
by_chrom=defaultdict(list)
for pid in cds:
    s,e=span(pid); by_chrom[chrom[pid]].append((s,e,pid))
for c in by_chrom: by_chrom[c].sort()
for name,pid in targets.items():
    if pid in mapping: continue
    s,e=span(pid); print('\nNEIGHBORS',name,pid,chrom[pid],s,e,strand[pid])
    neigh=[(s2,e2,p2) for s2,e2,p2 in by_chrom[chrom[pid]] if abs(s2-s)<400000]
    for s2,e2,p2 in neigh:
        if p2 in mapping:
            g=mapping[p2][0]; print(f"  {p2} {locus[p2]} {s2}-{e2} {strand[p2]} -> {g} {ec[g]['chr']}:{ec[g]['start']}-{ec[g]['end']} {ec[g]['strand']} triples={mapping[p2][1]}")
json.dump({k:v[0] for k,v in mapping.items()},open('data/v1_to_ec_triple_map.json','w'))

print("\n=== same Esi block neighbors, strong maps ===")
# longest contiguous run between CDS lens and Ec lens
def best_run(a,b):
    best=0
    for i in range(len(a)):
        for j in range(len(b)):
            k=0
            while i+k<len(a) and j+k<len(b) and a[i+k]==b[j+k]: k+=1
            best=max(best,k)
    return best
for name,pid in targets.items():
    block=locus[pid].rsplit('_',1)[0]
    print('\n',name,pid,locus[pid],'block',block)
    rows=[]
    for p2 in cds:
        if locus[p2].rsplit('_',1)[0]!=block: continue
        s2,e2=span(p2); rows.append((s2,p2))
    for s2,p2 in sorted(rows):
        m=mapping.get(p2)
        if m:
            g=m[0]; run=best_run(seglens(p2),ec[g]['lens'])
            print(f"  {p2} {locus[p2]} {chrom[p2]}:{s2} {strand[p2]} -> {g} {ec[g]['chr']}:{ec[g]['start']}-{ec[g]['end']} {ec[g]['strand']} run={run} triples={m[1]}")
        else:
            print(f"  {p2} {locus[p2]} {chrom[p2]}:{s2} {strand[p2]} -> unmapped lens={seglens(p2)}")
