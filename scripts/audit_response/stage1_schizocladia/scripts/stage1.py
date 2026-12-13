#!/usr/bin/env python3
import re, csv, json, os
BASE=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin')
OUT=os.path.join(BASE,'audit_response/stage1_schizocladia')
def read_fa(p):
    d={};n=None;h={}
    for l in open(p):
        if l.startswith('>'): n=l[1:].split()[0]; d[n]=''; h[n]=l[1:].strip()
        elif n: d[n]+=l.strip()
    return d,h
reg,_=read_fa(f'{OUT}/seqs/region_120001_165000.fna')
genome=list(reg.values())[0].upper(); OFFSET=120000  # seq_start=120000, 1-based coord = OFFSET+index
def genomic(a,b): # 1-based inclusive
    return genome[a-OFFSET:b-OFFSET+1]
# verify: genomic(120000,120000) should be genome[0]
assert genomic(120000,120000)==genome[0]
comp=str.maketrans('ACGTNacgtn','TGCANtgcan')
def rc(s): return s.translate(comp)[::-1]
# CDS exons from GFF / coded_by, transcript order (minus strand: descending coords)
exons=[(148195,148412),(147799,147964),(145920,146063),(144176,144278),(142606,142754),
       (141706,141797),(139222,139315),(137979,138152),(137067,137186),(135680,135889)]
cds=''.join(rc(genomic(a,b)) for a,b in exons)
CODON={}
bases='TCAG'; aas='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
for i,a in enumerate(bases):
 for j,b in enumerate(bases):
  for k,c in enumerate(bases): CODON[a+b+c]=aas[i*16+j*4+k]
prot=''.join(CODON.get(cds[i:i+3],'X') for i in range(0,len(cds)-2,3))
annot,_=read_fa(f'{BASE}/partner_search/replicate/seqs/Schizocladia_ischiensis_candidate_proteins_annotated.faa')
ref=annot['CAN0418357.1']
print('cds nt',len(cds),'prot',len(prot),'match_ref',prot[:-1]==ref,'stop',prot[-1],'internal_stops',prot[:-1].count('*'),'start_codon',cds[:3],'stop_codon',cds[-3:])
rows=[];cum=0
for i,(a,b) in enumerate(exons,1):
    L=b-a+1; cum_before=cum; cum+=L
    # intron after this exon in transcript direction: genomic between next exon end+1 .. a-1
    intron=None; donor=acceptor=None
    if i<len(exons):
        na,nb=exons[i]; intron=(nb+1,a-1)
        intron_seq_rc=rc(genomic(intron[0],intron[1]))  # transcript orientation
        donor=intron_seq_rc[:2]; acceptor=intron_seq_rc[-2:]
    rows.append(dict(exon=i,genomic_start=a,genomic_end=b,strand='-',length_nt=L,
        cds_nt_start=cum_before+1,cds_nt_end=cum,aa_start_approx=round(cum_before/3+1,2),aa_end_approx=round(cum/3,2),
        phase_at_exon_start=cum_before%3,intron_after_start=intron[0] if intron else '',
        intron_after_end=intron[1] if intron else '',intron_length=(intron[1]-intron[0]+1) if intron else '',
        donor_transcript=donor or '',acceptor_transcript=acceptor or ''))
    print(rows[-1])
with open(f'{OUT}/results/exon_structure.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
# motifs
motifs=[]
for pat,name in [(r'G.G..G','GxGxxG'),(r'GDG','GDG'),(r'F..G...H...Y','FMO_FxGxxxHxxxY-like')]:
    for m in re.finditer(pat,ref): motifs.append(dict(motif=name,pattern=pat,start=m.start()+1,end=m.end(),match=m.group(),context=ref[max(0,m.start()-10):m.end()+10]))
with open(f'{OUT}/results/motifs.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=motifs[0].keys());w.writeheader();w.writerows(motifs)
print(motifs)
# N-term hydrophobicity
kd={'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
best=max((sum(kd.get(c,0) for c in ref[i:i+12])/12,i+1) for i in range(0,60))
print('Nterm max12aa KD window first60',best,'seq',ref[best[1]-1:best[1]+11])
print('residues 1-90',ref[:90]); print('91-230',ref[90:230])
# upstream/downstream in transcript orientation around CDS: 5' flank = genomic >148412 revcomp; 3' flank <135680
up=rc(genomic(148413,148712)); down=rc(genomic(135380,135679))
print('5prime flank first60 (transcript orient)',up[:60])
print('3prime flank first60',down[:60])
# in-frame stop upstream of ATG in exon1 extension? scan 5' flank frame aligned to ATG: positions -3,-6..
print('upstream in-frame codons', [up[i:i+3] for i in range(len(up)-3,-1,-3)][:10])
json.dump(dict(cds_nt=len(cds),protein_aa=len(ref),match=prot[:-1]==ref,internal_stops=prot[:-1].count('*'),
  start_codon=cds[:3],stop_codon=cds[-3:],gene_span=[134875,148496],cds_span=[135680,148412],
  n_exons=len(exons),intron_lengths=[r['intron_length'] for r in rows if r['intron_length']!=''],
  splice_donors=[r['donor_transcript'] for r in rows if r['donor_transcript']],
  splice_acceptors=[r['acceptor_transcript'] for r in rows if r['acceptor_transcript']],
  nterm_best_window=dict(kd=round(best[0],2),start=best[1],seq=ref[best[1]-1:best[1]+11])),
  open(f'{OUT}/results/gene_model_summary.json','w'),indent=2)
# write seqs: full, N(1-217 placeholder updated later), brown queries + schizo for alignment
with open(f'{OUT}/seqs/schizocladia_CAN0418357.1.faa','w') as f: f.write(f'>CAN0418357.1 Schizocladia_ischiensis PHAE_SISC_107.1903.1\n{ref}\n')
