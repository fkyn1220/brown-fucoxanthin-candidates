#!/usr/bin/env python3
"""Parse miniprot PAF STA translations for brown OG0010211 loci (Schizocladia query),
plus Undaria via Ectocarpus-extended query. Record GxGxxG, lengths, splice introns from GFF."""
import glob, re, csv, os, subprocess
BASE=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin')
OUT=f'{BASE}/audit_response/stage1_schizocladia'
species={'Ectocarpus_siliculosus':'Ectocarpus_siliculosus','Ectocarpus_sp':'Ectocarpus_sp',
'Saccharina_japonica':'Saccharina_japonica','Saccharina_sculpera':'Saccharina_sculpera',
'Sargassum_hemiphyllum':'Sargassum_hemiphyllum'}
rows=[]; seqs={}
for p in sorted(glob.glob(f'{OUT}/results/miniprot_brown_loci/*.paf')):
    name=os.path.basename(p)
    sp=[v for k,v in species.items() if k in name]
    if not sp: continue
    sp=sp[0]
    for l in open(p):
        if l.startswith('##STA'):
            s=l.split('\t')[1].strip(); seqs[sp]=s
# Undaria: rerun miniprot with Ect extended query, capture STA+GFF
ect=seqs['Ectocarpus_siliculosus']
open(f'{OUT}/seqs/ect_extended_query.faa','w').write(f'>Ect_extended\n{ect}\n')
r=subprocess.run([f'{BASE}/tools/env-miniprot/bin/miniprot','-t','2','--outs=0.3','--outc=0.05','-p','0.3','--trans','--gff',
 f'{BASE}/locus_reprediction/genome_regions/OG0010211_Undaria_pinnatifida__4609.fa',f'{OUT}/seqs/ect_extended_query.faa'],
 capture_output=True,text=True)
open(f'{OUT}/results/miniprot_brown_loci/OG0010211_Undaria_pinnatifida__4609.gff','w').write(r.stdout)
for l in r.stdout.splitlines():
    if l.startswith('##STA'): seqs['Undaria_pinnatifida']=l.split('\t')[1].strip().rstrip('*')
# brown core queries for comparison
def read_fa(p):
    d={};n=None
    for l in open(p):
        if l.startswith('>'): n=l[1:].split()[0]; d[n]=''
        elif n: d[n]+=l.strip()
    return d
core=read_fa(f'{BASE}/partner_search/replicate/queries/OG0010211_queries.faa')
with open(f'{OUT}/seqs/brown_extended.faa','w') as f:
    for sp,s in seqs.items(): f.write(f'>OG0010211ext|{sp}\n{s}\n')
for sp,s in seqs.items():
    gx=[(m.start()+1,m.group()) for m in re.finditer(r'G.G..G',s)]
    core_seq=[v for k,v in core.items() if sp in k]
    # find core start motif: first 20aa of core in extended (allow mismatch: search core[10:30])
    pos=s.find(core_seq[0][10:30]) if core_seq else -1
    rows.append(dict(species=sp,extended_len=len(s),core_len=len(core_seq[0]) if core_seq else '',
      gxgxxg_positions=';'.join(f'{a}:{b}' for a,b in gx),internal_stops=s.count('*'),
      starts_with_M=s.startswith('M'),n_term=s[:50],c_term=s[-30:],
      core_segment_found_at=pos+1-10 if pos>=0 else ''))
    print(rows[-1])
with open(f'{OUT}/results/brown_extended_summary.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
