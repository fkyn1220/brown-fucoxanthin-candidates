#!/usr/bin/env python3
"""Other brown species proximity: exact seq match to b17 MetaEuk proteins.faa;
coordinates parsed from MetaEuk header (contig|strand|...|start|end|exons)."""
import csv, os, re
BASE=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin')
OUT=os.path.join(BASE,'partner_search/partner/results')
BROWN=['Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']
def load_faa(p):
    d={}; n=None; s=[]
    for l in open(p):
        if l.startswith('>'):
            if n: d[n]=''.join(s)
            n=l[1:].strip(); s=[]
        else: s.append(l.strip())
    if n: d[n]=''.join(s)
    return d
allp=load_faa(os.path.join(BASE,'orthogroups/results/all_proteins.faa'))
prof={r['orthogroup']:r for r in csv.DictReader(open(os.path.join(BASE,'orthogroups/results/orthogroup_profiles.csv')))}
cand=[c['orthogroup'] for c in csv.DictReader(open(os.path.join(OUT,'partner_candidates_distribution_matched.csv')))]
def parse_header(h):
    # chunkXX_Target|Genus|ACC|CONTIG|STRAND|score|evalue|nexon|start|end|exon...
    p=h.split('|')
    if len(p)>=10 and p[4] in ('+','-'):
        try: return dict(contig=p[3],strand=p[4],start=int(p[8]),end=int(p[9]))
        except ValueError: return None
    return None
rows=[]
for sp in BROWN:
    pred=load_faa(os.path.join(BASE,'gene_prediction/b17',sp,'proteins.faa'))
    rev={}
    for k,v in pred.items(): rev.setdefault(v,[]).append(k)
    def locate(prot):
        for h in rev.get(allp.get(prot,''),[]):
            loc=parse_header(h)
            if loc: return h,loc
        return '',None
    ref=[m for m in prof['OG0010211']['members'].split(';') if m.startswith(sp+'__')]
    ref_loc=locate(ref[0]) if ref else ('',None)
    print(sp,'OG0010211',ref,ref_loc[1])
    for og in cand+['OG0010211']:
        for prot in [m for m in prof[og]['members'].split(';') if m.startswith(sp+'__')]:
            hdr,loc=locate(prot)
            rec=dict(species=sp,orthogroup=og,protein=prot,contig=loc['contig'] if loc else '',
                     start=loc['start'] if loc else '',end=loc['end'] if loc else '',
                     strand=loc['strand'] if loc else '',same_contig_as_OG0010211='',gap_bp='',
                     ref_located=bool(ref_loc[1]))
            if loc and ref_loc[1]:
                rl=ref_loc[1]
                rec['same_contig_as_OG0010211']=loc['contig']==rl['contig']
                if rec['same_contig_as_OG0010211']:
                    rec['gap_bp']=max(rl['start']-loc['end'],loc['start']-rl['end'],0)
            rows.append(rec)
with open(os.path.join(OUT,'other_brown_proximity.csv'),'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print('located',sum(1 for r in rows if r['contig']),'/',len(rows))
for r in rows:
    if r['same_contig_as_OG0010211'] is True and r['orthogroup']!='OG0010211':
        print('SAME CONTIG',r)
