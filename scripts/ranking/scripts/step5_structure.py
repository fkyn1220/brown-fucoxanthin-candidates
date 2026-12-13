#!/usr/bin/env python3
"""Step5: AlphaFold DB structures for top candidates; pocket hydrophobicity near motif.
Rejection material only - not identification evidence."""
import csv, json, math, re, subprocess
from pathlib import Path
BASE=Path.home()/"workspace/carotenoid-brown-fucoxanthin"; OUT=BASE/"ranking"
# OG -> (Ectocarpus locus tag, UniProt, motif regex, label)
TARGETS={
 'OG0007351':('CBJ33839','D7G5E5',r'H....H','PF04116 His-box'),
 'OG0000809':('CBN79213','D8LC30',r'F..G...C.G','CYP heme Cys'),
 'OG0012280':('CBJ31178','D7FSN7',r'H.[DE]','2OG HxD/E'),
 'OG0005639':('CBN75826','D8LGX3',r'C.H','Rieske CxH'),
 'OG0010211':('CBN74164','D8LE88',r'G.G..G','FAD GxGxxG'),
 'OG0008347':('CBJ33551',None,r'F.G...H...Y','FMO motif'),
 'OG0009281':('CBJ25758',None,r'G.G..G','FAD GxGxxG'),
 'OG0010448':('CBN76497',None,r'G.G..G','FMO GxGxxG'),
}
seqs={};name=None
for line in open(BASE/"orthogroups/input/Ectocarpus_siliculosus.faa"):
    line=line.strip()
    if line.startswith('>'): name=line[1:].split()[0]; seqs[name]=[]
    else: seqs[name].append(line)
seqs={k:''.join(v) for k,v in seqs.items()}
ann={}
for r in csv.DictReader(open(BASE/"orthogroups/input/Ectocarpus_siliculosus_mapping.tsv"),delimiter='\t'):
    m=re.search(r'\|([A-Z]{3}\d+\.\d+)\s',r['original_header'])
    if m: ann[m.group(1).split('.')[0]]=r['new_id']

rows=[]
for og,(tag,uni,pat,label) in TARGETS.items():
    if uni is None:
        out=subprocess.run(['curl','-s',f'https://rest.uniprot.org/uniprotkb/search?query={tag}&fields=accession&format=tsv&size=1'],
                           capture_output=True,text=True).stdout.strip().splitlines()
        uni=out[1] if len(out)>1 else None
    seq=seqs.get(ann.get(tag,''),'')
    motif_pos=[m.start()+1 for m in re.finditer(pat,seq)]
    pdb=OUT/f"results/AF-{uni}.pdb"; plddt=None
    if uni and not pdb.exists():
        meta=json.loads(subprocess.run(['curl','-s',f'https://alphafold.ebi.ac.uk/api/prediction/{uni}'],
                                       capture_output=True,text=True).stdout or '[]')
        if meta:
            plddt=meta[0].get('globalMetricValue')
            # NOTE: AFDB file download returned 403 from this VM (2026-12-12);
            # only metadata pLDDT recorded, pocket geometry not assessed.
    # parse CA + residue names + pLDDT (B-factor)
    residues={}
    if pdb.exists() and pdb.stat().st_size>1000:
        for line in open(pdb):
            if line.startswith('ATOM') and line[12:16].strip()=='CA':
                rn=int(line[22:26]); residues[rn]=(line[17:20].strip(),
                    float(line[30:38]),float(line[38:46]),float(line[46:54]),float(line[60:66]))
    hydro={'ALA','VAL','ILE','LEU','MET','PHE','TRP','TYR'}
    pocket=''
    if residues and motif_pos:
        # use last motif occurrence for CYP heme (C-terminal), first otherwise
        mp=motif_pos[-1] if 'heme' in label else motif_pos[0]
        if mp in residues:
            _,x,y,z,_=residues[mp]
            near=[(rn,v) for rn,v in residues.items()
                  if math.dist((x,y,z),(v[1],v[2],v[3]))<=12 and abs(rn-mp)>3]
            nh=sum(1 for _,v in near if v[0] in hydro)
            pocket=f"motif@{mp}; residues<=12A:{len(near)}; hydrophobic:{nh} ({nh/max(1,len(near)):.2f}); mean_pLDDT_near:{sum(v[4] for _,v in near)/max(1,len(near)):.0f}"
    rows.append(dict(orthogroup=og,ecto_tag=tag,uniprot=uni or '',seq_len=len(seq),
                     motif=label,motif_positions=';'.join(map(str,motif_pos)),
                     af_global_plddt=plddt or '',pocket=pocket))
    print(rows[-1])
with open(OUT/"results/structure_check.csv",'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys()));w.writeheader();w.writerows(rows)
