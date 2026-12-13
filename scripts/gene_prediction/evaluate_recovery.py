#!/usr/bin/env python3
import argparse, csv, json
from collections import defaultdict
from pathlib import Path
BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"
CENSUS=Path.home()/"workspace/carotenoid-fucoxanthin-census"

def load_gff(path):
    genes=defaultdict(list); cds=defaultdict(list)
    for line in open(path):
        if line.startswith('#') or not line.strip(): continue
        f=line.rstrip('\n').split('\t')
        if len(f)<9: continue
        if f[2]=='gene': genes[f[0]].append((int(f[3]),int(f[4]),f[6]))
        if f[2]=='CDS': cds[f[0]].append((int(f[3]),int(f[4]),f[6]))
    for d in (genes,cds):
        for k in d: d[k].sort()
    return genes,cds

def overlap_frac(intervals,chrom,start,end,strand):
    best=0; total=0
    for s,e,st in intervals.get(chrom,[]):
        if st!=strand: continue
        ov=max(0,min(end,e)-max(start,s)+1)
        best=max(best,ov); total+=ov
    length=end-start+1
    return best/length, min(total,length)/length

def known_loci(species):
    out=[]
    for r in csv.DictReader(open(CENSUS/"phase2_sequence/locus_assignments.csv")):
        if r['species']==species:
            out.append(dict(source='phase2',label=r['assigned_type'],chrom=r['chrom'],start=int(r['start']),end=int(r['end']),strand=r['strand'],
                            strict=(r['assigned_type']!='unresolved')))
    for r in csv.DictReader(open(CENSUS/"pathway_screen/core_locus_coordinates.csv")):
        if r['species']==species:
            out.append(dict(source='phase1_core',label=r['gene'],chrom=r['chrom'],start=int(r['start']),end=int(r['end']),strand=r['strand'],strict=True))
    for r in csv.DictReader(open(BASE/"xact_screen/xact_loci.csv")):
        if r['species']==species:
            out.append(dict(source='xact',label='XACT',chrom=r['chrom'],start=int(r['start']),end=int(r['end']),strand=r['strand'],
                            strict=(r['counted_primary']=='yes')))
    return out

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--species',required=True); ap.add_argument('--dir',required=True)
    a=ap.parse_args(); d=Path(a.dir)
    genes,cds=load_gff(d/"prediction.gff3")
    loci=known_loci(a.species)
    rows=[]
    for loc in loci:
        gf,_=overlap_frac(genes,loc['chrom'],loc['start'],loc['end'],loc['strand'])
        _,cf=overlap_frac(cds,loc['chrom'],loc['start'],loc['end'],loc['strand'])
        rows.append({**loc,'gene_overlap_frac':round(gf,3),'cds_overlap_frac':round(cf,3),
                     'recovered_any':int(gf>0),'recovered_gene50':int(gf>=0.5),'recovered_cds20':int(cf>=0.2)})
    with open(d/"known_locus_recovery.csv",'w',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    summary={}
    for source in sorted(set(r['source'] for r in rows)):
        for strict_only in (False,True):
            sub=[r for r in rows if r['source']==source and (r['strict'] or not strict_only)]
            if not sub: continue
            key=source+('_strict' if strict_only else '_all')
            summary[key]=dict(n=len(sub),
                any=sum(r['recovered_any'] for r in sub),
                gene50=sum(r['recovered_gene50'] for r in sub),
                cds20=sum(r['recovered_cds20'] for r in sub))
            for k in ('any','gene50','cds20'):
                summary[key][k+'_frac']=round(summary[key][k]/len(sub),3)
    # deduplicate loci by coordinates across sources for overall
    uniq={}
    for r in rows: uniq[(r['chrom'],r['start'],r['end'],r['strand'])]=r
    sub=list(uniq.values())
    summary['unique_all']=dict(n=len(sub),any=sum(r['recovered_any'] for r in sub),
        gene50=sum(r['recovered_gene50'] for r in sub),cds20=sum(r['recovered_cds20'] for r in sub))
    for k in ('any','gene50','cds20'): summary['unique_all'][k+'_frac']=round(summary['unique_all'][k]/len(sub),3)
    json.dump(summary,open(d/"recovery_summary.json",'w'),indent=2)
    print(json.dumps(summary,indent=2))
    missed=[r for r in rows if not r['recovered_any']]
    if missed: print('MISSED',[(r['source'],r['label'],r['chrom'],r['start']) for r in missed])
if __name__=='__main__': main()
