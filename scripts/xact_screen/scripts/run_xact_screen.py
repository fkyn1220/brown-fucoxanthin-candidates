#!/usr/bin/env python3
"""XACT homology screen across 45 census genomes. Phase 1 method:
miniprot direct genome search, strict identity>=0.35 & query coverage>=0.50,
lenient >=0.25/>=0.30 recorded separately, overlap-only locus clustering.
Genomes >400 Mb reuse Phase 1 scaffold bins (<=250 Mb)."""
import subprocess, os, glob, csv, json, collections, sys
BASE = os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/xact_screen')
CENSUS = os.path.expanduser('~/workspace/carotenoid-fucoxanthin-census')
MP = f'{CENSUS}/pilot/tools/miniprot'
os.makedirs(f'{BASE}/results', exist_ok=True)

def read_faa(path):
    entries=[]; hdr=None; seq=[]
    for line in open(path):
        line=line.rstrip('\n')
        if line.startswith('>'):
            if hdr: entries.append((hdr,''.join(seq)))
            hdr=line[1:]; seq=[]
        else: seq.append(line.strip())
    if hdr: entries.append((hdr,''.join(seq)))
    return entries

refs = read_faa(f'{BASE}/xact_references.faa')
queries = [e for e in refs if not e[0].startswith('ATF1_outgroup')]
qpath = f'{BASE}/xact_queries.faa'
with open(qpath,'w') as o:
    for hdr,seq in queries:
        o.write('>'+hdr+'\n')
        for i in range(0,len(seq),60): o.write(seq[i:i+60]+'\n')
qlens = {hdr.split()[0]: len(seq) for hdr,seq in queries}
print('queries', len(queries), qlens, flush=True)

matrix = list(csv.DictReader(open(f'{CENSUS}/phase2_sequence/copy_number_matrix.csv')))
meta = {r['binomial_species']: r for r in csv.DictReader(open(f'{CENSUS}/species_list_fucoxanthin.csv'))}
assert len(matrix) == 45

COMP = str.maketrans('ACGTNacgtn','TGCANtgcan')
def revcomp(s): return s.translate(COMP)[::-1]
CODON={}; bases='TCAG'; aas='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'; i=0
for a in bases:
    for b in bases:
        for c in bases: CODON[a+b+c]=aas[i]; i+=1
def translate(s):
    s=s.upper(); return ''.join(CODON.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
def load_genome(path):
    seqs={}; name=None; buf=[]
    for line in open(path):
        if line.startswith('>'):
            if name: seqs[name]=''.join(buf)
            name=line[1:].split()[0]; buf=[]
        else: buf.append(line.strip())
    if name: seqs[name]=''.join(buf)
    return seqs
def parse_gff(path):
    mrnas={}; cds=collections.defaultdict(list)
    for line in open(path):
        if line.startswith('#') or not line.strip(): continue
        f=line.rstrip('\n').split('\t')
        if len(f)<9: continue
        attrs=dict(kv.split('=',1) for kv in f[8].split(';') if '=' in kv)
        if f[2]=='mRNA':
            tgt=attrs.get('Target','').split(); qid=tgt[0] if tgt else '?'
            ts,te=(int(tgt[1]),int(tgt[2])) if len(tgt)>=3 else (0,0)
            ql=qlens.get(qid,0)
            mrnas[(f[0],attrs.get('ID',''))]=dict(chrom=f[0],start=int(f[3]),end=int(f[4]),strand=f[6],q=qid,
                ident=float(attrs.get('Identity',0)),cov=(te-ts+1)/ql if ql else 0,cds=[])
        elif f[2]=='CDS': cds[(f[0],attrs.get('Parent',''))].append((int(f[3]),int(f[4])))
    hits=[]
    for mid,h in mrnas.items():
        h['cds']=sorted(cds.get(mid,[])); hits.append(h)
    return hits
def cluster_overlap(hits):
    hits=sorted(hits,key=lambda h:(h['chrom'],h['start'])); loci=[]
    for h in hits:
        for L in loci:
            if L['chrom']==h['chrom'] and h['start']<=L['end'] and h['end']>=L['start']:
                L['start']=min(L['start'],h['start']); L['end']=max(L['end'],h['end']); L['hits'].append(h); break
        else: loci.append(dict(chrom=h['chrom'],start=h['start'],end=h['end'],hits=[h]))
    for L in loci: L['best']=max(L['hits'],key=lambda h:(h['ident'],h['cov']))
    return loci
def locus_protein(genome,L):
    h=L['best']
    if not h['cds']: return ''
    chrom=genome.get(L['chrom'],''); parts=[]
    if h['strand']=='-':
        for s,e in sorted(h['cds'],reverse=True): parts.append(revcomp(chrom[s-1:e]))
    else:
        for s,e in sorted(h['cds']): parts.append(chrom[s-1:e])
    return translate(''.join(parts).upper())

def slug(sp): return sp.replace(' ','_').replace('.','')
only = sys.argv[1:]  # optional species slugs for pilot
all_loci = []
for r in matrix:
    sp = r['species']
    if only and slug(sp) not in only: continue
    acc = meta[sp]['best_assembly_accession']
    gpath = glob.glob(f'{CENSUS}/pathway_screen/genomes/{acc}/ncbi_dataset/data/{acc}/*_genomic.fna')
    assert gpath, (sp,acc)
    gpath = gpath[0]
    out = f'{BASE}/results/{slug(sp)}_XACT.gff'
    if not os.path.exists(out):
        asm_bp = int(meta[sp]['assembly_total_sequence_length_bp'] or 0)
        if asm_bp > 400_000_000:
            bins = sorted(glob.glob(f'{CENSUS}/pathway_screen/work/bins/{acc}/bin*.fna'))
            assert bins, (sp,'bins missing')
            parts=[]
            for bp in bins:
                bi = bp + '.mpi'
                if not os.path.exists(bi):
                    subprocess.run([MP,'-t','2','-d',bi,bp],check=True,capture_output=True)
                bout = f'{BASE}/results/{slug(sp)}_{os.path.basename(bp)}.gff'
                if not os.path.exists(bout):
                    subprocess.run([MP,'-t','2','--gff','-P','XACT',bi,qpath],
                                   stdout=open(bout,'w'),check=True)
                parts.append(bout)
            with open(out,'w') as o:
                for p in parts: o.write(open(p).read())
        else:
            idx = f'{BASE}/results/{acc}.mpi'
            if not os.path.exists(idx):
                subprocess.run([MP,'-t','2','-d',idx,gpath],check=True,capture_output=True)
            subprocess.run([MP,'-t','2','--gff','-P','XACT',idx,qpath],
                           stdout=open(out,'w'),check=True)
            os.remove(idx)
    hits = parse_gff(out)
    strict = [h for h in hits if h['ident']>=0.35 and h['cov']>=0.50]
    lenient = [h for h in hits if h['ident']>=0.25 and h['cov']>=0.30]
    sloci = cluster_overlap(strict)
    lloci = cluster_overlap(lenient)
    lonly = [L for L in lloci if not any(L['chrom']==S['chrom'] and L['start']<=S['end'] and L['end']>=S['start'] for S in sloci)]
    print(sp, 'raw', len(hits), 'strict_loci', len(sloci), 'lenient_only', len(lonly),
          'best', [(L['best']['q'].split('|')[0], round(L['best']['ident'],3), round(L['best']['cov'],2)) for L in sloci+lonly], flush=True)
    genome = None
    for tier, lset in [('strict',sloci),('lenient_only',lonly)]:
        for i,L in enumerate(lset,1):
            if genome is None: genome = load_genome(gpath)
            prot = locus_protein(genome,L)
            b = L['best']
            all_loci.append(dict(species=sp, subgroup=r['subgroup'], coarse_group=r['coarse_group'],
                role=r['role'], accession=acc, tier=tier, locus_index=i,
                chrom=L['chrom'], start=L['start'], end=L['end'], strand=b['strand'],
                best_query=b['q'], best_identity=round(b['ident'],4), best_coverage=round(b['cov'],4),
                n_hits=len(L['hits']),
                strict_queries=';'.join(sorted({h['q'] for h in L['hits'] if h['ident']>=0.35 and h['cov']>=0.50})),
                protein_length=len(prot.rstrip('*')), protein=prot))
    del genome

with open(f'{BASE}/results/loci_raw.json','w') as f: json.dump(all_loci,f)
print('total loci (strict+lenient_only):', len(all_loci))
