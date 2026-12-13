import sys, subprocess, tempfile, os, collections
sys.path.insert(0,'audit_response/stage4_background/scripts')
from common import *
# reps of relaxed oxidoreductase OGs (26) from stage4 table
rows=list(csv.DictReader(open('audit_response/stage6_family_expansion/results/relaxed3418_domain_table.csv')))
ox=[r for r in rows if r['domain_pfams']]
prof={r['orthogroup']:r for r in load_profiles()}; seqs=load_seqs()
rep_path='audit_response/stage6_family_expansion/seqs/relaxed_oxido_reps.faa'
with open(rep_path,'w') as out:
    for r in ox:
        og=r['orthogroup']; rep=max(prof[og]['brown_members'],key=lambda m:len(seqs[m]))
        out.write(f">{og}|{rep}\n{seqs[rep]}\n")
print('reps',len(ox),[r['orthogroup'] for r in ox])
BIN=f'{BASE}/tools/env-predict/bin/diamond'
db='audit_response/scratch_stage456/relaxed_oxido_reps'
subprocess.run([BIN,'makedb','--ignore-warnings','--in',rep_path,'-d',db],check=True,capture_output=True)
NEG={'Phaeodactylum_tricornutum':'GCA_055434865.1','Thalassiosira_pseudonana':'GCA_000149405.2',
 'Fistulifera_solaris':'GCA_030295235.1','Skeletonema_marinoi':'GCA_030544225.1',
 'Pseudo-nitzschia_pungens':'GCA_037355855.1','Isochrysis_galbana':'GCA_018136815.1',
 'Prymnesium_parvum':'GCA_040529085.1','Pelagomonas_calceolata':'GCA_918797485.2',
 'Microchloropsis_gaditana':'GCA_002838785.1','Nannochloropsis_oceanica':'GCA_051622145.2'}
out_rows=[]
for sp,acc in NEG.items():
    genome=f'{BASE}/orthogroups/genomes_neg/{acc}.fna'
    contigs=[];name=None;buf=[]
    for line in open(genome):
        if line.startswith('>'):
            if name: contigs.append((name,''.join(buf)))
            name=line[1:].split()[0];buf=[]
        else: buf.append(line.strip())
    if name: contigs.append((name,''.join(buf)))
    frags=[]
    for nm,s in contigs:
        if len(s)<=20000: frags.append((nm,0,s))
        else:
            for start in range(0,len(s),18000):
                frags.append((nm,start,s[start:start+20000]))
                if start+20000>=len(s): break
    best={}
    with tempfile.TemporaryDirectory(dir='audit_response/scratch_stage456') as td:
        # bins 40Mb
        bins=[];cur=[];cl=0
        for fr in frags:
            if cur and cl+len(fr[2])>40_000_000: bins.append(cur);cur=[];cl=0
            cur.append(fr);cl+=len(fr[2])
        if cur: bins.append(cur)
        for i,b in enumerate(bins):
            qf=f'{td}/q{i}.fa'; of=f'{td}/o{i}.tsv'
            with open(qf,'w') as fh:
                for nm,start,s in b: fh.write(f'>{nm}__{start}\n{s}\n')
            subprocess.run([BIN,'blastx','-d',db,'-q',qf,'-o',of,'-e','1e-5','-k','10','--threads','4','-b','1.0',
                '-f','6','qseqid','sseqid','pident','length','evalue','bitscore','slen'],check=True,capture_output=True,text=True)
            for line in open(of):
                f=line.rstrip('\n').split('\t'); og=f[1].split('|')[0]
                rec=dict(species=sp,orthogroup=og,best_bits=float(f[5]),best_pident=float(f[2]),best_aln_len=int(f[3]),best_evalue=float(f[4]))
                if og not in best or rec['best_bits']>best[og]['best_bits']: best[og]=rec
    for r in ox:
        og=r['orthogroup']
        out_rows.append(best.get(og,dict(species=sp,orthogroup=og,best_bits=0,best_pident='',best_aln_len='',best_evalue='')))
    print(sp,'done',[(k,v['best_bits']) for k,v in sorted(best.items()) if v['best_bits']>=50])
write_csv('audit_response/stage6_family_expansion/results/relaxed_oxido_absence_blastx_by_species.csv',out_rows)
# summary per OG
summ=[]
for r in ox:
    og=r['orthogroup']; sub=[x for x in out_rows if x['orthogroup']==og]
    summ.append(dict(orthogroup=og,n_neg_bits80=sum(x['best_bits']>=80 for x in sub),
        n_neg_bits50=sum(x['best_bits']>=50 for x in sub),max_bits_neg=max(x['best_bits'] for x in sub),
        species_bits80=';'.join(x['species'] for x in sub if x['best_bits']>=80)))
write_csv('audit_response/stage6_family_expansion/results/relaxed_oxido_absence_summary.csv',summ)
for s in summ: print(s)
