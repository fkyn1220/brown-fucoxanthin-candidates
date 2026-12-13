import csv, re
from pathlib import Path
base=Path.home()/"workspace/carotenoid-brown-fucoxanthin/locus_reprediction"
CODON={}
bases='TCAG'; aas='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i,a in enumerate(aas): CODON[bases[i//16]+bases[(i//4)%4]+bases[i%4]]=a
def rc(s): return s.translate(str.maketrans('ACGTNacgtn','TGCANtgcan'))[::-1]
def translate(s):
    return ''.join(CODON.get(s[i:i+3].upper(),'X') for i in range(0,len(s)-2,3))
rows=list(csv.DictReader(open(base/'results/loci.csv')))
out=[]; prots={}
for r in rows:
    region=''.join(l.strip() for l in open(base/f"genome_regions/{r['region_file']}") if not l.startswith('>')).upper()
    models={}
    for line in open(base/f"results/miniprot/{r['og']}_{r['member']}.gff"):
        if line.startswith('#') or not line.strip(): continue
        f=line.rstrip('\n').split('\t'); attr=dict(kv.split('=',1) for kv in f[8].split(';') if '=' in kv)
        if f[2]=='mRNA':
            tgt=attr['Target'].split()
            models[attr['ID']]=dict(id=attr['ID'],query=tgt[0],qstart=int(tgt[1]),qend=int(tgt[2]),score=float(f[5]),strand=f[6],start=int(f[3]),end=int(f[4]),identity=float(attr.get('Identity',0)),frameshift=int(attr.get('Frameshift',0)),cds=[])
        elif f[2]=='CDS':
            models[attr['Parent']]['cds'].append((int(f[3]),int(f[4]),f[6]))
    for m in models.values():
        cds=sorted(m['cds'],reverse=(m['strand']=='-'))
        dna=''.join(region[s-1:e] if m['strand']=='+' else rc(region[s-1:e]) for s,e,_ in cds)
        prot=translate(dna)
        m['prot']=prot; m['cds_len']=len(dna); m['prot_len']=len(prot.rstrip('*'))
        m['internal_stops']=prot.rstrip('*').count('*'); m['has_stop']=prot.endswith('*')
        m['starts_M']=prot.startswith('M')
    # best model overlapping original locus (region coords)
    lo=int(r['locus_start'])-int(r['region_lo'])+1; hi=int(r['locus_end'])-int(r['region_lo'])+1
    cand=[m for m in models.values() if m['start']<=hi and m['end']>=lo]
    cand.sort(key=lambda m:-m['score'])
    selfm=[m for m in cand if m['query']==r['member']]
    otherm=[m for m in cand if m['query'].rsplit('__',1)[0]!=r['species']]
    # longest-query model (full-length reference) among top scores
    best=cand[0] if cand else None
    for label,m in [('best',best),('self',selfm[0] if selfm else None),('other',otherm[0] if otherm else None)]:
        if m: prots[f"{r['og']}|{r['member']}|{label}|{m['query']}"]=m['prot']
    def fmt(m): return '' if not m else f"{m['query']} q{m['qstart']}-{m['qend']} score{m['score']:.0f} id{m['identity']:.2f} prot{m['prot_len']}aa stops{m['internal_stops']} fs{m['frameshift']} M{m['starts_M']} stop{m['has_stop']} span{m['start']}-{m['end']}{m['strand']}"
    print(r['og'],r['member'],'origlen',r['length'],'| BEST',fmt(best),'| OTHER',fmt(otherm[0] if otherm else None))
    out.append({**{k:r[k] for k in ('og','member','species','length','contig2','strand2','locus_start','locus_end')},
      'best_query':best['query'] if best else '','best_prot_len':best['prot_len'] if best else '','best_identity':best['identity'] if best else '',
      'best_internal_stops':best['internal_stops'] if best else '','best_frameshift':best['frameshift'] if best else '',
      'other_query':otherm[0]['query'] if otherm else '','other_qrange':f"{otherm[0]['qstart']}-{otherm[0]['qend']}" if otherm else '',
      'other_prot_len':otherm[0]['prot_len'] if otherm else '','other_identity':otherm[0]['identity'] if otherm else '',
      'other_internal_stops':otherm[0]['internal_stops'] if otherm else '','other_frameshift':otherm[0]['frameshift'] if otherm else '',
      'other_starts_M':otherm[0]['starts_M'] if otherm else '','other_has_stop':otherm[0]['has_stop'] if otherm else ''})
with open(base/'results/miniprot_summary.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
with open(base/'seqs/miniprot_proteins.faa','w') as f:
    for k,v in prots.items(): f.write(f">{k}\n{v}\n")
