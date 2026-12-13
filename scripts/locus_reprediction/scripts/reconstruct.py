import csv, re
from pathlib import Path
base=Path.home()/"workspace/carotenoid-brown-fucoxanthin/locus_reprediction"
CODON={}; bases='TCAG'; aas='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i,a in enumerate(aas): CODON[bases[i//16]+bases[(i//4)%4]+bases[i%4]]=a
def rc(s): return s.translate(str.maketrans('ACGTNacgtn','TGCANtgcan'))[::-1]
def translate(s): return ''.join(CODON.get(s[i:i+3].upper(),'X') for i in range(0,len(s)-2,3))
rows=list(csv.DictReader(open(base/'results/loci.csv')))
# reference query per OG: longest brown member
ref={'OG0007351':'Ectocarpus_siliculosus__8324','OG0010211':'Ectocarpus_siliculosus__10082',
'OG0012280':'Ectocarpus_siliculosus__5679','OG0000809':'Ectocarpus_siliculosus__14907'}
out=[]; prots=[]
for r in rows:
    region=''.join(l.strip() for l in open(base/f"genome_regions/{r['region_file']}") if not l.startswith('>')).upper()
    models={}
    for line in open(base/f"results/miniprot/{r['og']}_{r['member']}.gff"):
        if line.startswith('#') or not line.strip(): continue
        f=line.rstrip('\n').split('\t'); attr=dict(kv.split('=',1) for kv in f[8].split(';') if '=' in kv)
        if f[2]=='mRNA':
            tgt=attr['Target'].split(); models[attr['ID']]=dict(query=tgt[0],qs=int(tgt[1]),qe=int(tgt[2]),score=float(f[5]),strand=f[6],start=int(f[3]),end=int(f[4]),identity=float(attr.get('Identity',0)),fs=int(attr.get('Frameshift',0)),cds=[])
        elif f[2]=='CDS': models[attr['Parent']]['cds'].append((int(f[3]),int(f[4])))
    for m in models.values():
        cds=sorted(m['cds'],reverse=(m['strand']=='-'))
        dna=''.join(region[s-1:e] if m['strand']=='+' else rc(region[s-1:e]) for s,e in cds)
        m['dna']=dna; m['prot']=translate(dna); m['nexon']=len(cds)
    # chosen: ref-query model overlapping locus; fallback best score
    lo=int(r['locus_start'])-int(r['region_lo'])+1; hi=int(r['locus_end'])-int(r['region_lo'])+1
    cand=[m for m in models.values() if m['start']<=hi and m['end']>=lo]
    chosen=[m for m in cand if m['query']==ref[r['og']]]
    m=chosen[0] if chosen else (max(cand,key=lambda x:x['score']) if cand else None)
    if not m: continue
    prot=m['prot'].rstrip('*')
    # upstream in-frame ATG search within first exon extension (genomic, transcript direction)
    # first CDS segment in transcript order
    cds=sorted(m['cds'],reverse=(m['strand']=='-')); s0,e0=cds[0]
    up_atg=''
    if not prot.startswith('M'):
        # walk upstream codon by codon in frame of first exon start, up to 300bp, stop at stop codon
        seq_up=[]
        if m['strand']=='+':
            pos=s0-1  # 0-based index of first base; upstream codons end at pos
            codons=[region[pos-3*(i+1):pos-3*i] for i in range(100) if pos-3*(i+1)>=0]
        else:
            pos=e0  # 0-based index after last base; upstream in transcript = higher coords
            codons=[rc(region[pos+3*i:pos+3*i+3]) for i in range(100) if pos+3*i+3<=len(region)]
        ext=[]
        for c in codons:
            aa=CODON.get(c,'X')
            if aa=='*': break
            ext.append(aa)
            if c=='ATG': up_atg=''.join(reversed(ext)); break
    name=f"{r['og']}|{r['member']}|recon"
    prots.append((name,prot))
    out.append(dict(og=r['og'],member=r['member'],species=r['species'],orig_len=r['length'],ref_query=m['query'],
      qrange=f"{m['qs']}-{m['qe']}",identity=round(m['identity'],3),score=m['score'],nexon=m['nexon'],
      span_bp=m['end']-m['start']+1,recon_len=len(prot),internal_stops=prot.count('*'),frameshift=m['fs'],
      starts_M=prot.startswith('M'),has_stop=m['prot'].endswith('*'),upstream_ATG_ext_aa=len(up_atg),
      upstream_ext_seq=up_atg,nterm=prot[:40],cterm=prot[-25:]))
    print(r['og'],r['member'],'orig',r['length'],'recon',len(prot),'id',round(m['identity'],2),'stops',prot.count('*'),'fs',m['fs'],'M',prot.startswith('M'),'stop',m['prot'].endswith('*'),'upATGext',len(up_atg),up_atg[:40])
with open(base/'results/reconstructed.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
with open(base/'seqs/reconstructed.faa','w') as f:
    for n,p in prots: f.write(f">{n}\n{p}\n")
