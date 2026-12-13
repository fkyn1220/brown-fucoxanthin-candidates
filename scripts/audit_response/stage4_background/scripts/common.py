import csv, collections, re, statistics, os
BASE=os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin')
BROWN=['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']
AONLY=['Phaeodactylum_tricornutum','Thalassiosira_pseudonana','Fistulifera_solaris','Skeletonema_marinoi','Pseudo-nitzschia_pungens','Isochrysis_galbana','Prymnesium_parvum','Pelagomonas_calceolata']
OUTSIDE=['Microchloropsis_gaditana','Nannochloropsis_oceanica']
SPECIES=BROWN+['Hydrurus_foetidus']+AONLY+OUTSIDE
def species_of(member):
    for sp in SPECIES:
        if member.startswith(sp+'__'): return sp
    return 'unknown'
def load_profiles():
    rows=list(csv.DictReader(open(f'{BASE}/orthogroups/results/orthogroup_profiles.csv')))
    for r in rows:
        for k in ['n_species','n_proteins','n_brown','n_Aonly','n_outside','hydrurus','max_len','median_len']:
            r[k]=int(r[k])
        r['member_list']=r['members'].split(';') if r['members'] else []
        r['brown_members']=[m for m in r['member_list'] if species_of(m) in BROWN]
    return rows
def load_seqs(path=None):
    path=path or f'{BASE}/orthogroups/results/all_proteins.faa'
    seqs={}; name=None; buf=[]
    for line in open(path):
        if line.startswith('>'):
            if name: seqs[name]=''.join(buf)
            name=line[1:].split()[0]; buf=[]
        else: buf.append(line.strip())
    if name: seqs[name]=''.join(buf)
    return seqs
def parse_domtbl(path):
    hits=[]
    for line in open(path):
        if line.startswith('#') or not line.strip(): continue
        f=line.split()
        hits.append(dict(target=f[0],tlen=int(f[2]),query=f[3],pfam=f[4].split('.')[0],qlen=int(f[5]),
            evalue=float(f[6]),score=float(f[7]),dom_evalue=float(f[12]),dom_score=float(f[13]),
            hmm_from=int(f[15]),hmm_to=int(f[16]),ali_from=int(f[17]),ali_to=int(f[18]),
            hmm_cov=(int(f[16])-int(f[15])+1)/int(f[5])))
    return hits
FAMILY={
 'PF00067':'CYP','PF04116':'nonheme_diiron_FA_hydroxylase','PF00355':'Rieske','PF03171':'2OG','PF14226':'2OG_DIOX_N',
 'PF00743':'FMO_like','PF01494':'FAD_binding_3',
 'PF00070':'Pyr_redox','PF00175':'NAD_binding_1','PF00258':'Flavodoxin_1','PF00441':'AcylCoA_dh','PF00667':'FAD_binding_1',
 'PF00890':'FAD_binding_2','PF00941':'FAD_binding_5','PF00970':'FAD_binding_6','PF01266':'DAO','PF01613':'Flavin_Reduct',
 'PF02770':'AcylCoA_dh_M','PF02852':'Pyr_redox_dim','PF07992':'Pyr_redox_2','PF08031':'BBE',
 'PF00106':'SDR','PF13561':'SDR_C2','PF00248':'AKR','PF00732':'GMC_N','PF05199':'GMC_C',
 'PF00394':'Multicopper','PF07731':'Multicopper_2','PF07732':'Multicopper_3','PF03055':'BCO_RPE65','PF00487':'nonheme_diiron_FA_desaturase'}
MOTIFS={
 'PF01494':('GxGxxG',re.compile(r'G.G..G')),
 'PF00743':('GxGxxG+FMO_Y',re.compile(r'G.G..G')),
 'PF00067':('FxxGxxxCxG',re.compile(r'F..G...C.G')),
 'PF04116':('His_box_HxxHH/HxxxxH',re.compile(r'H..HH|H....H')),
 'PF00487':('His_box_H..HH',re.compile(r'H..HH|H.HH')),
 'PF00355':('CxH..CxxH',re.compile(r'C.H..C..H')),
 'PF03171':('HxD/E..H',re.compile(r'H.[DE]')),
 'PF00106':('TGxxxGxG+YxxxK',None),
 'PF13561':('TGxxxGxG+YxxxK',None),
 'PF00248':('AKR_D..Y..K..H_approx',re.compile(r'D.{3,8}Y.{18,40}K.{20,45}H')),
 'PF00732':('GxGxxG',re.compile(r'G.G..G')),
 'PF05199':('His_pair',re.compile(r'H.{5,80}H')),
 'PF00394':('HxH_x2',None),'PF07731':('HxH_x2',None),'PF07732':('HxH_x2',None),
 'PF03055':('His_x4',None),
}
def motif_present(pfam,seq):
    if pfam in ('PF00106','PF13561'):
        return bool(re.search(r'TG...G.G',seq)) and bool(re.search(r'Y...K',seq))
    if pfam in ('PF00394','PF07731','PF07732'):
        return len(re.findall(r'H.H',seq))>=2
    if pfam=='PF03055':
        return seq.count('H')>=4
    m=MOTIFS.get(pfam)
    if not m or m[1] is None: return None
    return bool(m[1].search(seq))
def write_csv(path,rows,fields=None):
    if not rows:
        open(path,'w').write(''); return
    fields=fields or list(rows[0].keys())
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore'); w.writeheader(); w.writerows(rows)
def median(xs):
    return statistics.median(xs) if xs else ''
