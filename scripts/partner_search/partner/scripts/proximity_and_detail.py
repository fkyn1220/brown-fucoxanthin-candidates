#!/usr/bin/env python3
"""Candidate detail: relaxed strict hits, Ectocarpus GFF proximity, other-brown prediction-GFF proximity, motifs."""
import csv, collections, gzip, json, os, re
BASE = os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin')
OUT = os.path.join(BASE,'partner_search/partner/results')
BROWN = ['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']

def load_faa(p):
    d={}; n=None; s=[]
    for l in open(p):
        if l.startswith('>'):
            if n: d[n]=''.join(s)
            n=l[1:].strip(); s=[]
        else: s.append(l.strip())
    if n: d[n]=''.join(s)
    return d
allp = load_faa(os.path.join(BASE,'orthogroups/results/all_proteins.faa'))
prof = {r['orthogroup']:r for r in csv.DictReader(open(os.path.join(BASE,'orthogroups/results/orthogroup_profiles.csv')))}
prot2og = {}
for og,r in prof.items():
    for m in r['members'].split(';'):
        if m: prot2og[m]=og
cand = list(csv.DictReader(open(os.path.join(OUT,'partner_candidates_distribution_matched.csv'))))
cand_ogs = [c['orthogroup'] for c in cand]

# --- relaxed strict hits: extra OGs beyond GA ---
ga_strict = {r['orthogroup'] for r in cand if r['in_strict']}
relaxed=[]
for line in open(os.path.join(OUT,'strict_members_relaxed.domtbl')):
    if line.startswith('#') or not line.strip(): continue
    p=line.split()
    relaxed.append(dict(protein=p[0],orthogroup=prot2og.get(p[0],''),pfam_name=p[3],
        seq_evalue=float(p[6]),dom_ievalue=float(p[12]),dom_score=float(p[13]),
        ali_from=int(p[17]),ali_to=int(p[18])))
with open(os.path.join(OUT,'strict_relaxed_hits_annotated.csv'),'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(relaxed[0].keys())); w.writeheader(); w.writerows(relaxed)
extra = collections.defaultdict(list)
for h in relaxed:
    if h['orthogroup'] not in ga_strict: extra[h['orthogroup']].append(h)
print('relaxed strict: hits',len(relaxed),'OGs',len({h["orthogroup"] for h in relaxed}),
      'extra OGs beyond GA',len(extra))
for og,hs in sorted(extra.items()):
    print(' EXTRA',og,[(h['protein'],h['pfam_name'],h['dom_score'],h['dom_ievalue']) for h in hs])

# --- Ectocarpus annotation mapping + GFF proximity ---
ann = load_faa(os.path.join(BASE,'gene_prediction/b17/Ectocarpus_siliculosus/annotation_proteins.faa'))
rev={}
for k,v in ann.items(): rev.setdefault(v,[]).append(k)
def ecto_acc(prot):
    hits=rev.get(allp.get(prot,''),[])
    if not hits: return '',''
    m=re.match(r'Ectocarpus\|(\S+) (.*) \[',hits[0])
    return (m.group(1),m.group(2)) if m else (hits[0],'')
# GFF CDS spans by protein_id
spans={}
with gzip.open(os.path.join(BASE,'validation/coexpression/data/GCA_000310025.1_ASM31002v1_genomic.gff.gz'),'rt') as f:
    for line in f:
        if line.startswith('#'): continue
        p=line.rstrip('\n').split('\t')
        if len(p)<9 or p[2]!='CDS': continue
        m=re.search(r'protein_id=([^;]+)',p[8])
        if not m: continue
        pid=m.group(1); s,e=int(p[3]),int(p[4])
        if pid in spans:
            o=spans[pid]; o['start']=min(o['start'],s); o['end']=max(o['end'],e)
        else:
            lt=re.search(r'locus_tag=([^;]+)',p[8])
            spans[pid]=dict(contig=p[0],start=s,end=e,strand=p[6],locus_tag=lt.group(1) if lt else '')
og21_prot='Ectocarpus_siliculosus__10082'
og21_acc,_=ecto_acc(og21_prot); ref=spans[og21_acc]
print('\nOG0010211 Ecto',og21_acc,ref)
rows=[]
for og in cand_ogs+['OG0010211']:
    members=[m for m in prof[og]['members'].split(';') if m.startswith('Ectocarpus_siliculosus__')]
    for prot in members:
        acc,product=ecto_acc(prot); sp=spans.get(acc)
        if sp:
            same = sp['contig']==ref['contig']
            gap = None
            if same:
                gap = max(ref['start']-sp['end'], sp['start']-ref['end'], 0)
            rows.append(dict(orthogroup=og,protein=prot,accession=acc,product=product,
                contig=sp['contig'],start=sp['start'],end=sp['end'],strand=sp['strand'],
                locus_tag=sp['locus_tag'],same_contig_as_OG0010211=same,gap_bp=gap if same else ''))
        else:
            rows.append(dict(orthogroup=og,protein=prot,accession=acc,product=product,contig='',
                start='',end='',strand='',locus_tag='',same_contig_as_OG0010211='',gap_bp=''))
with open(os.path.join(OUT,'ectocarpus_proximity.csv'),'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
for r in rows: print(r)

# --- other brown species: exact seq match to b17 proteins.faa + prediction.gff3 gene spans ---
# prediction.gff3 headers: gene lines with Target_ID=...;TCS_ID=... proteins.faa header format check in code output
other=[]
for sp_name in BROWN[1:]:
    d=os.path.join(BASE,'gene_prediction/b17',sp_name)
    pf=os.path.join(d,'proteins.faa')
    if not os.path.exists(pf): continue
    pred=load_faa(pf)
    prev={}
    for k,v in pred.items(): prev.setdefault(v,[]).append(k)
    # gene spans keyed by TCS_ID
    gene_spans={}
    gff=os.path.join(d,'prediction.gff3')
    if os.path.exists(gff):
        for line in open(gff):
            if line.startswith('#'): continue
            p=line.rstrip('\n').split('\t')
            if len(p)<9 or p[2]!='gene': continue
            m=re.search(r'TCS_ID=([^;]+)',p[8])
            if m: gene_spans[m.group(1)]=dict(contig=p[0],start=int(p[3]),end=int(p[4]),strand=p[6])
    def locate(prot):
        hs=prev.get(allp.get(prot,''),[])
        for h in hs:
            # proteins.faa header may contain TCS id after space or as-is
            for key in [h, h.split()[0]]:
                if key in gene_spans: return h,gene_spans[key]
            # try substring match against gene_spans keys (bounded)
            for k,v in gene_spans.items():
                if k in h or h.split()[0] in k: return h,v
        return (hs[0] if hs else ''),None
    ref_prot=[m for m in prof['OG0010211']['members'].split(';') if m.startswith(sp_name+'__')]
    ref_loc=[locate(p) for p in ref_prot]
    print(f"\n{sp_name}: pred proteins {len(pred)} gene_spans {len(gene_spans)} OG0010211 member {ref_prot} -> {ref_loc}")
    for og in cand_ogs:
        for prot in [m for m in prof[og]['members'].split(';') if m.startswith(sp_name+'__')]:
            hdr,loc=locate(prot)
            rec=dict(species=sp_name,orthogroup=og,protein=prot,pred_header=hdr,
                     contig=loc['contig'] if loc else '',start=loc['start'] if loc else '',
                     end=loc['end'] if loc else '',strand=loc['strand'] if loc else '',
                     same_contig_as_OG0010211='',gap_bp='')
            if loc and ref_loc and ref_loc[0][1]:
                rl=ref_loc[0][1]
                rec['same_contig_as_OG0010211']=loc['contig']==rl['contig']
                if rec['same_contig_as_OG0010211']:
                    rec['gap_bp']=max(rl['start']-loc['end'],loc['start']-rl['end'],0)
            other.append(rec)
with open(os.path.join(OUT,'other_brown_proximity.csv'),'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(other[0].keys())); w.writeheader(); w.writerows(other)
for r in other:
    if r['same_contig_as_OG0010211'] is True or r['gap_bp']!='':
        print(' SAME-CONTIG',r)
print('other-brown located',sum(1 for r in other if r['contig']),'/',len(other))

# --- motifs in top candidates ---
print('\nMotifs (GxGxxG / GxxGxxG) in candidate brown members:')
for og in ['OG0007531','OG0009754','OG0007167','OG0010211','OG0001048']:
    for prot in prof[og]['members'].split(';'):
        if prot.rsplit('__',1)[0] in BROWN:
            seq=allp[prot]
            print(og,prot,len(seq),
                  'GxGxxG',[m.start()+1 for m in re.finditer(r'G.G..G',seq)],
                  'GxxGxxG',[m.start()+1 for m in re.finditer(r'G..G..G',seq)])
