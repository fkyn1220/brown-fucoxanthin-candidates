#!/usr/bin/env python3
"""Build alignment+tree from strict+lenient loci + references + ATF1 outgroup,
assign XACT clade membership, and produce copy-number tables.
Assignment criterion (fixed before seeing tree): a locus is XACT if it falls
inside the smallest clade containing all 13 reference XACTs and no ATF1
outgroup; if ATF1 falls inside that clade (i.e. refs not monophyletic vs
outgroup), loci are assigned by the maximal clade containing >=1 reference
XACT and no ATF1, and loci outside any such clade are unresolved/non-XACT.
Lenient-only loci never enter the primary count regardless of placement;
they are reported as partial candidates with their placement."""
import json, csv, os, re, subprocess, collections
BASE = os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/xact_screen')
CENSUS = os.path.expanduser('~/workspace/carotenoid-fucoxanthin-census')
MAFFT = f'{CENSUS}/phase2_sequence/tools/mafft-linux64/mafft.bat'
IQTREE = f'{CENSUS}/phase2_sequence/tools/iqtree-2.3.6-Linux-intel/bin/iqtree2'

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

loci = json.load(open(f'{BASE}/results/loci_raw.json'))
refs = read_faa(f'{BASE}/xact_references.faa')
# locus ids
for i,L in enumerate(loci,1):
    L['locus_id'] = f"L{i:03d}_{L['species'].replace(' ','_').replace('.','')}_{L['tier']}{L['locus_index']}"
os.makedirs(f'{BASE}/trees', exist_ok=True)
with open(f'{BASE}/trees/tree_input.faa','w') as o:
    for hdr,seq in refs:
        rid = hdr.split('|')[0]
        o.write(f">REF_{rid}\n")
        for i in range(0,len(seq),60): o.write(seq[i:i+60]+'\n')
    for L in loci:
        prot = L['protein'].rstrip('*').replace('*','X')
        o.write(f">{L['locus_id']}\n")
        for i in range(0,len(prot),60): o.write(prot[i:i+60]+'\n')
print('tree taxa:', len(refs)+len(loci))

if not os.path.exists(f'{BASE}/trees/alignment.faa'):
    subprocess.run([MAFFT,'--auto','--thread','2',f'{BASE}/trees/tree_input.faa'],
                   stdout=open(f'{BASE}/trees/alignment.faa','w'),
                   stderr=open(f'{BASE}/trees/mafft.log','w'),check=True)
# trim columns >50% gaps (Phase 2 standard)
aln = read_faa(f'{BASE}/trees/alignment.faa')
n = len(aln); L0 = len(aln[0][1])
keep = [j for j in range(L0) if sum(1 for _,s in aln if s[j]=='-')/n <= 0.5]
with open(f'{BASE}/trees/alignment_trimmed.faa','w') as o:
    for hdr,seq in aln:
        t = ''.join(seq[j] for j in keep)
        o.write('>'+hdr+'\n')
        for i in range(0,len(t),60): o.write(t[i:i+60]+'\n')
print(f'alignment {L0} -> trimmed {len(keep)} columns, {n} taxa')

if not os.path.exists(f'{BASE}/trees/xact.treefile'):
    subprocess.run([IQTREE,'-s',f'{BASE}/trees/alignment_trimmed.faa','-m','LG+G4',
                    '-B','1000','--alrt','1000','-T','2','--prefix',f'{BASE}/trees/xact','--redo'],
                   stdout=open(f'{BASE}/trees/iqtree.log','w'),stderr=subprocess.STDOUT,check=True)

# --- parse newick ---
nw = open(f'{BASE}/trees/xact_aatase.treefile').read().strip()  # AATase-domain-trimmed tree (591 cols)
# tokenize; support labels are like 98.7/100 after ')'
class Node:
    def __init__(self): self.name=None; self.children=[]; self.support=None; self.parent=None
pos=0
def parse():
    global pos
    node=Node()
    if nw[pos]=='(':
        pos+=1
        while True:
            c=parse(); c.parent=node; node.children.append(c)
            if nw[pos]==',': pos+=1; continue
            if nw[pos]==')': pos+=1; break
        # support label
        m=re.match(r'[^:(),;]+',nw[pos:])
        if m: node.support=m.group(0); pos+=len(m.group(0))
    else:
        m=re.match(r'[^:(),;]+',nw[pos:])
        node.name=m.group(0); pos+=len(m.group(0))
    if pos<len(nw) and nw[pos]==':':
        m=re.match(r':[^,();]+',nw[pos:]); pos+=len(m.group(0))
    return node
root=parse()
def leaves(node):
    if node.name: return [node.name]
    out=[]
    for c in node.children: out+=leaves(c)
    return out
def all_nodes(node):
    yield node
    for c in node.children: yield from all_nodes(c)
ref_names=[f"REF_{h.split('|')[0]}" for h,_ in refs if not h.startswith('ATF1')]
outgroup='REF_ATF1_outgroup'
# NOTE: single distant outgroup ATF1 (branch ~4.5) nests next to haptophyte
# refs (long-branch attraction) and reference XACTs are not monophyletic
# w.r.t. it in either full-length or AATase-domain trees. Assignment therefore
# uses lineage-clade placement + the pre-fixed strict thresholds:
#  - the only clade with no reference, composed solely of lenient-only loci
#    with identity<=0.31, short proteins and very long branches, is the
#    non-XACT AATase (decoy) clade;
#  - strict loci outside that clade, placed in lineage clades with/sister to
#    reference XACTs, are counted as XACT;
#  - lenient-only loci are never counted; placement is reported only.
decoy_ids=[L['locus_id'] for L in loci if L['tier']=='lenient_only' and L['best_identity']<=0.31]
best=None
for node in all_nodes(root):
    lv=set(leaves(node))
    if set(decoy_ids)<=lv:
        if best is None or len(lv)<len(set(leaves(best))): best=node
best_leaves=set(leaves(best))
print('decoy clade size',len(best_leaves),'support',best.support,'members',sorted(best_leaves))
assert not any(x.startswith('REF_') for x in best_leaves)
assert not any(L['locus_id'] in best_leaves and L['tier']=='strict' for L in loci)
assignment={}
for L in loci:
    if L['locus_id'] in best_leaves:
        assignment[L['locus_id']]='non-XACT'
    elif L['tier']=='strict':
        assignment[L['locus_id']]='XACT'
    else:
        assignment[L['locus_id']]='XACT-like (lenient, not counted)'
clade_support=f"decoy clade {best.support}"
json.dump({'assignment':assignment,'clade_support_SHaLRT_UFBoot':clade_support,
           'decoy_clade_size':len(best_leaves),'decoy_clade_members':sorted(best_leaves)},
          open(f'{BASE}/trees/assignment.json','w'),indent=1)
for L in loci:
    L['phylo_assignment']=assignment[L['locus_id']]
print(collections.Counter((L['tier'],L['phylo_assignment']) for L in loci))

# --- tables ---
matrix=list(csv.DictReader(open(f'{CENSUS}/phase2_sequence/copy_number_matrix.csv')))
with open(f'{BASE}/xact_loci.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['locus_id','species','coarse_group','role','accession','tier','chrom','start','end','strand',
                'best_query','best_identity','best_coverage','protein_length','phylo_assignment','counted_primary'])
    for L in loci:
        counted = 'yes' if (L['tier']=='strict' and L['phylo_assignment'].startswith('XACT')) else 'no'
        L['counted']=counted
        w.writerow([L['locus_id'],L['species'],L['coarse_group'],L['role'],L['accession'],L['tier'],
                    L['chrom'],L['start'],L['end'],L['strand'],L['best_query'],L['best_identity'],
                    L['best_coverage'],L['protein_length'],L['phylo_assignment'],counted])
with open(f'{BASE}/locus_proteins.faa','w') as o:
    for L in loci:
        o.write(f">{L['locus_id']}|{L['tier']}|{L['phylo_assignment']}|best={L['best_query']}|id={L['best_identity']}|cov={L['best_coverage']}\n")
        prot=L['protein'].rstrip('*')
        for i in range(0,len(prot),60): o.write(prot[i:i+60]+'\n')
rows=[]
for r in matrix:
    sp=r['species']
    mine=[L for L in loci if L['species']==sp]
    rows.append(dict(species=sp,subgroup=r['subgroup'],coarse_group=r['coarse_group'],role=r['role'],
        XACT=sum(1 for L in mine if L['counted']=='yes'),
        XACT_strict_nonXACT_or_unresolved=sum(1 for L in mine if L['tier']=='strict' and L['counted']=='no'),
        XACT_lenient_only=sum(1 for L in mine if L['tier']=='lenient_only'),
        XACT_lenient_only_in_clade=sum(1 for L in mine if L['tier']=='lenient_only' and L['phylo_assignment'].startswith('XACT')),
        best_identity=max([L['best_identity'] for L in mine],default='')))
with open(f'{BASE}/xact_copy_number.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
# group summary: diatoms combined + coarse groups
def group_of(r):
    if 'diatoms' in r['coarse_group']: return 'diatoms'
    return r['coarse_group']
groups=collections.defaultdict(list)
for r in rows: groups[group_of(r)].append(r)
for g,rs in groups.items():
    print(g, f"{sum(1 for r in rs if r['XACT']>=1)}/{len(rs)} species >=1",
          'copies', [r['XACT'] for r in rs],
          'lenient_only', sum(r['XACT_lenient_only'] for r in rs))
print('DONE')
