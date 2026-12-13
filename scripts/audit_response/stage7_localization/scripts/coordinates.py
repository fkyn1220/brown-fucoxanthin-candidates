#!/usr/bin/env python3
"""Stage7 item3+4: gene-model coordinate table (reproducibility package) and
coexpression contig-mismatch check. Coordinates 1-based inclusive."""
import csv, re
from pathlib import Path
BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"
OUT=BASE/"audit_response/stage7_localization"

def parse_gff(path,target=None):
    """miniprot GFF on a genome-region slice; seqid = contig:lo-hi (region coords 1-based)."""
    mrna=None; cds=[]
    for line in open(path):
        if line.startswith('#') or not line.strip(): continue
        p=line.rstrip('\n').split('\t')
        if len(p)<9: continue
        m=re.match(r'(.+):(\d+)-(\d+)$',p[0])
        contig,lo=m.group(1),int(m.group(2))
        rec=dict(contig=contig,start=lo+int(p[3])-1,end=lo+int(p[4])-1,strand=p[6],attr=p[8])
        if p[2]=='mRNA' and mrna is None and (target is None or f'Target={target} ' in p[8]):
            mrna=rec; mrna_id=re.search(r'ID=([^;]+)',p[8]).group(1)
        if p[2]=='CDS' and 'Rank=1' in p[8]: cds.append(rec)
    if target is not None:
        cds=[c for c in cds if f'Parent={mrna_id}' in c['attr']]
    return mrna,cds

loci={(r['og'],r['species']):r for r in csv.DictReader(open(BASE/"locus_reprediction/results/loci.csv"))}
recon={(r['og'],r['species']):r for r in csv.DictReader(open(BASE/"locus_reprediction/results/reconstructed.csv"))}
ext={r['species']:r for r in csv.DictReader(open(BASE/"audit_response/stage1_schizocladia/results/brown_extended_summary.csv"))}
BROWN=['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera',
       'Undaria_pinnatifida','Sargassum_hemiphyllum']
rows=[]
for sp in BROWN:
    member=loci[('OG0010211',sp)]['member']
    gff=BASE/f"audit_response/stage1_schizocladia/results/miniprot_brown_loci/OG0010211_{member}.gff"
    mrna,cds=parse_gff(gff)
    rows.append(dict(og='OG0010211',species=sp,member=member,
        accession='CBN74164.1 (Ectocarpus annotation, truncated 272aa)' if sp=='Ectocarpus_siliculosus' else '',
        contig=mrna['contig'],strand=mrna['strand'],cds_span_start=min(c['start'] for c in cds),
        cds_span_end=max(c['end'] for c in cds),span_bp=max(c['end'] for c in cds)-min(c['start'] for c in cds)+1,
        n_cds_exons=len(cds),protein_len_aa=ext[sp]['extended_len'],
        len_basis='miniprot extended (stage1), lower bound, no start Met',
        gxgxxg=ext[sp]['gxgxxg_positions'],source='stage1 miniprot GFF (Schizocladia/Ect-extended query)'))
rows.append(dict(og='OG0010211',species='Schizocladia_ischiensis',member='PHAE_SISC_107.1903.1',
    accession='CAN0418357.1',contig='CAXNBR020000107.1',strand='-',
    cds_span_start=135680,cds_span_end=148412,span_bp=148412-135680+1,n_cds_exons=10,
    protein_len_aa=489,len_basis='annotated full length (ATG-TAA verified stage1)',
    gxgxxg='72:GGGPAG',source='GCA_964200225.2 annotation (stage1)'))
for sp in BROWN:
    if sp=='Sargassum_hemiphyllum':
        rows.append(dict(og='OG0012280',species=sp,member='',accession='',contig='',strand='',
            cds_span_start='',cds_span_end='',span_bp='',n_cds_exons='',protein_len_aa='',
            len_basis='absent (genome direct search, stage6)',gxgxxg='',
            source='validation/distribution'))
        continue
    member=loci[('OG0012280',sp)]['member']
    gff=BASE/f"locus_reprediction/results/miniprot/OG0012280_{member}.gff"
    mrna,cds=parse_gff(gff,target='Ectocarpus_siliculosus__5679')
    rc=recon[('OG0012280',sp)]
    acc='CBJ31178.1' if sp=='Ectocarpus_siliculosus' else ''
    note='annotated 463aa' if sp.startswith('Ectocarpus') else f"recon {rc['recon_len']}aa stops={rc['internal_stops']} fs={rc['frameshift']}"
    rows.append(dict(og='OG0012280',species=sp,member=member,accession=acc,
        contig=mrna['contig'],strand=mrna['strand'],cds_span_start=min(c['start'] for c in cds),
        cds_span_end=max(c['end'] for c in cds),span_bp=max(c['end'] for c in cds)-min(c['start'] for c in cds)+1,
        n_cds_exons=len(cds),protein_len_aa=rc['recon_len'],len_basis=note,
        gxgxxg='',source='locus_reprediction miniprot GFF (Ectocarpus query, Rank1)'))
rows.append(dict(og='OG0012280',species='Schizocladia_ischiensis',member='',accession='unknown (not retrieved)',
    contig='CAXNBR020000013.1',strand='+',cds_span_start=2102504,cds_span_end=2110912,
    span_bp=2110912-2102504+1,n_cds_exons='',protein_len_aa='',
    len_basis='two miniprot hits (q26-308 + q282-470 of 470aa query), split projection',
    gxgxxg='',source='partner_search/replicate all_hits.csv (tstart 0-based converted +1)'))
with open(OUT/"results/gene_model_coordinates.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows: print(r['og'],r['species'],r['contig'],r['strand'],r['cds_span_start'],r['cds_span_end'],
                     r['span_bp'],'exons',r['n_cds_exons'],'len',r['protein_len_aa'])

# item4: contig mismatch
a=[(112072,112227),(114084,114146),(117428,117652),(118199,118306),(118840,118975),
   (119341,119489),(120696,120863),(121077,121181),(122499,122780)]  # CBJ31178.1 coded_by FN648417.1
b=[(2596301,2596456),(2598313,2598375),(2601657,2601881),(2602428,2602535),(2603069,2603204),
   (2603570,2603718),(2604925,2605092),(2605306,2605410),(2606728,2607009)]  # GFF FN649743.1 CDS
with open(OUT/"results/contig_mismatch_check.csv",'w',newline='') as f:
    w=csv.writer(f); w.writerow(['cds_exon','FN648417.1_coded_by','len','FN649743.1_GFF_CDS','len','offset'])
    for i,((x1,y1),(x2,y2)) in enumerate(zip(a,b),1):
        w.writerow([i,f'{x1}-{y1}',y1-x1+1,f'{x2}-{y2}',y2-x2+1,x2-x1])
print('contig check: exon lengths identical, offset constant',b[0][0]-a[0][0])
