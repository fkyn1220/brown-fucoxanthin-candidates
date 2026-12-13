import csv, re, time, urllib.request
from pathlib import Path
base=Path.home()/"workspace/carotenoid-brown-fucoxanthin/locus_reprediction"
rows=list(csv.DictReader(open(base/'results/members.csv')))
# Ectocarpus siliculosus annotation loci from NCBI protein coded_by (fetched 2026-12-12)
ecto={'Ectocarpus_siliculosus__8324':('FN648861.1','-',8863,11290),
'Ectocarpus_siliculosus__10082':('FN647938.1','+',369222,373305),
'Ectocarpus_siliculosus__5679':('FN648417.1','+',112072,121500),
'Ectocarpus_siliculosus__14907':('FN647683.1','-',798741,805500),
'Ectocarpus_siliculosus__4960':('FN648368.1','+',165935,173500)}
# refine ecto ends via coded_by parse
for acc,member in [('CBJ31178.1','Ectocarpus_siliculosus__5679'),('CBN79213.1','Ectocarpus_siliculosus__14907'),('CBJ30458.1','Ectocarpus_siliculosus__4960')]:
    txt=urllib.request.urlopen(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id={acc}&rettype=gb&retmode=text",timeout=60).read().decode()
    m=re.search(r'/coded_by="([^"]+)"',txt,re.S)
    coords=[int(x) for x in re.findall(r':(\d+)\.\.(\d+)',m.group(1)) for x in x]
    c,s,_,_=ecto[member]; ecto[member]=(c,s,min(coords),max(coords)); time.sleep(0.4)
print(ecto)
out=[]
for r in rows:
    if r['member'] in ecto:
        contig,strand,start,end=ecto[r['member']]; start0=start-1
    else:
        contig,strand,start0,end=r['contig'],r['strand'],int(r['start0']),int(r['end'])
    lo=max(1,start0+1-40000); hi=end+40000
    fn=base/f"genome_regions/{r['og']}_{r['member']}.fa"
    if not fn.exists() or fn.stat().st_size<1000:
        url=f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={contig}&seq_start={lo}&seq_stop={hi}&rettype=fasta&retmode=text"
        data=urllib.request.urlopen(url,timeout=120).read().decode()
        if not data.startswith('>'): raise SystemExit(f"fail {r} {data[:200]}")
        # rename header with coords
        lines=data.splitlines(); lines[0]=f">{contig}:{lo}-{hi} {r['og']} {r['member']} strand={strand} locus={start0+1}-{end}"
        fn.write_text("\n".join(lines)+"\n"); time.sleep(0.4)
    seq=''.join(l.strip() for l in open(fn) if not l.startswith('>'))
    out.append({**r,'contig2':contig,'strand2':strand,'locus_start':start0+1,'locus_end':end,'region_lo':lo,'region_hi':hi,'region_len':len(seq),'region_file':fn.name})
    print(r['og'],r['member'],contig,lo,hi,len(seq))
with open(base/'results/loci.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
