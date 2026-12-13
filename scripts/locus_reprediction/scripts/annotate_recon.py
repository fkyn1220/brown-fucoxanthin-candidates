import csv, re
from pathlib import Path
base=Path.home()/"workspace/carotenoid-brown-fucoxanthin/locus_reprediction"
KD={'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
def nterm(seq):
    n=seq[:90]; best=(-9,0)
    for i in range(0,max(1,min(35,len(n)-11))):
        w=n[i:i+12]; m=sum(KD.get(a,0) for a in w)/len(w)
        if m>best[0]: best=(m,i)
    sp,ss=best; tp=n[ss+12:ss+52]
    return round(sp,2),ss+1,round(sum(tp.count(a) for a in 'ST')/max(1,len(tp)),3)
seqs={};n=None
for l in open(base/'seqs/reconstructed.faa'):
 l=l.strip()
 if l.startswith('>'): n=l[1:];seqs[n]=''
 else: seqs[n]+=l
recon={r['member']:r for r in csv.DictReader(open(base/'results/reconstructed.csv'))}
# HMM GA + noGA
def parse_domtbl(p):
 hits={}
 for line in open(p):
  if line.startswith('#') or not line.strip(): continue
  f=line.split(); hits.setdefault(f[3],[]).append(dict(name=f[0],fam=f[1].split('.')[0],e=float(f[6]),score=float(f[7]),hmm_from=int(f[15]),hmm_to=int(f[16]),hmm_len=int(f[2]),ali_from=int(f[17]),ali_to=int(f[18])))
 return hits
ga=parse_domtbl(base/'results/recon_hmm.domtbl'); noga=parse_domtbl(base/'results/recon_hmm_noga.domtbl')
pats={'His_HxxxxH':r'H....H','His_HxxHH':r'H..HH','CYP_heme_FxxGxxxCxG':r'F..G...C.G','FAD_GxGxxG':r'G.G..G','2OG_HxDE_H':r'H.[DE].{20,60}H','2OG_RxS':r'R.S'}
rows=[]
for name,seq in seqs.items():
 og,member,_=name.split('|'); r=recon[member]
 ext=r['upstream_ext_seq']; full=ext+seq if ext else seq
 sp,ss,st=nterm(full)
 def fmt(hits): return ';'.join(f"{h['fam']}({h['name']}) e={h['e']:.1e} hmm{h['hmm_from']}-{h['hmm_to']}/{h['hmm_len']} ali{h['ali_from']}-{h['ali_to']}" for h in hits.get(name,[]))
 motifs={p:[m.start()+1 for m in re.finditer('(?='+pat+')',seq)] for p,pat in pats.items()}
 rows.append(dict(og=og,member=member,species=r['species'],orig_len=r['orig_len'],recon_len=r['recon_len'],
   upstream_ext_aa=r['upstream_ATG_ext_aa'],full_len_est=len(full),internal_stops=r['internal_stops'],frameshift=r['frameshift'],
   starts_M=r['starts_M'],has_stop=r['has_stop'],hmm_GA=fmt(ga),hmm_best_noga=fmt(noga),
   motifs=';'.join(f"{p}:{v}" for p,v in motifs.items() if v),sp_kd=sp,sp_start=ss,tp_st=st,nterm_full=full[:60]))
 print(og,member,'full',len(full),'GA',fmt(ga) or '-','motifs',{p:v for p,v in motifs.items() if v},'SPkd',sp)
with open(base/'results/recon_annotation.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
