#!/usr/bin/env python3
"""B案17種 MetaEuk統一予測ランナー (感度4.0, 系統群別参照パネル, leave-one-out).
usage: run_b17.py [species_key ...]   (省略時は全17種、完了済みはskip)
"""
import csv, glob, json, os, resource, shutil, subprocess, sys, time
from pathlib import Path

BASE = Path.home()/"workspace/carotenoid-brown-fucoxanthin"
GP = BASE/"gene_prediction"
REF = GP/"reference_proteomes"
PANELS = GP/"panels"
OUT = GP/"b17"
GENOMES = Path.home()/"workspace/carotenoid-fucoxanthin-census/pathway_screen/genomes"
METAEUK = BASE/"tools/env-predict/bin/metaeuk"

# 参照プロテオーム: key -> (file, 出典)
REFS = {
 'EctoSil': (REF/'Ectocarpus.faa', 'NCBI注釈 GCA_000310025.1 protein.faa'),
 'Phaeo':   (REF/'Phaeodactylum.faa', 'NCBI注釈 GCA_055434865.1 protein.faa'),
 'Thal':    (REF/'Thalassiosira.faa', 'NCBI注釈 GCA_000149405.2 protein.faa'),
 'Fist':    (REF/'Fistulifera_solaris_uniprot.faa', 'UniProt UP000198406'),
 'Skel':    (REF/'Skeletonema_marinoi_uniprot.faa', 'UniProt UP001224775'),
 'Pmult':   (REF/'Pseudo-nitzschia_multistriata_uniprot.faa', 'UniProt UP000291116'),
 'Prym':    (REF/'Prymnesium_parvum_uniprot.faa', 'UniProt UP001515480'),
 'Pelag':   (REF/'Pelagomonas_calceolata_uniprot.faa', 'UniProt UP000789595'),
 'Aureo':   (REF/'Aureococcus_anophagefferens_uniprot.faa', 'UniProt UP000002729'),
 'Emil':    (PANELS/'emiliania_clu90_rep_seq.fasta', 'UniProt UP000013827 Emiliania huxleyi を90%クラスタリングした代表配列'),
 'Chryso':  (REF/'Chrysochromulina_tobinii_uniprot.faa', 'UniProt UP000037460'),
 'Mgad':    (REF/'Microchloropsis_gaditana_uniprot.faa', 'UniProt UP000019335 (Nannochloropsis gaditana)'),
 'Nsal':    (REF/'Nannochloropsis_salina_uniprot.faa', 'UniProt UP000355283'),
}

# key: (species, accession, genome Mb, panel refs, 群/役割, 注釈プロテオーム(感度分析用, あれば))
SPECIES = {
 'Ectocarpus_siliculosus': ('Ectocarpus siliculosus','GCA_000310025.1',195.8,['Phaeo','Thal','Fist','Skel'],'褐藻・陽性','EctoSil'),
 'Ectocarpus_sp': ('Ectocarpus sp.','GCA_004764655.1',195.8,['EctoSil','Phaeo','Thal'],'褐藻・陽性',None),
 'Saccharina_japonica': ('Saccharina japonica','GCA_059791855.1',575.1,['EctoSil','Phaeo','Thal'],'褐藻・陽性',None),
 'Saccharina_sculpera': ('Saccharina sculpera','GCA_052056835.1',726.5,['EctoSil','Phaeo','Thal'],'褐藻・陽性',None),
 'Sargassum_hemiphyllum': ('Sargassum hemiphyllum','GCA_062053382.1',507.0,['EctoSil','Phaeo','Thal'],'褐藻・陽性',None),
 'Undaria_pinnatifida': ('Undaria pinnatifida','GCA_020975765.1',634.1,['EctoSil','Phaeo','Thal'],'褐藻・陽性',None),
 'Hydrurus_foetidus': ('Hydrurus foetidus','GCA_978795795.1',206.6,['EctoSil','Phaeo','Thal','Pelag'],'黄金色藻・陽性候補(証拠弱)',None),
 'Microchloropsis_gaditana': ('Microchloropsis gaditana','GCA_002838785.1',30.7,['Nsal','Phaeo','Thal'],'ユースティグマ藻・陰性対照','Mgad'),
 'Nannochloropsis_oceanica': ('Nannochloropsis oceanica','GCA_051622145.2',31.0,['Mgad','Nsal','Phaeo'],'ユースティグマ藻・陰性対照',None),
 'Phaeodactylum_tricornutum': ('Phaeodactylum tricornutum','GCA_055434865.1',30.5,['Thal','Fist','Skel','Pmult'],'珪藻・陰性(珪藻型経路)','Phaeo'),
 'Thalassiosira_pseudonana': ('Thalassiosira pseudonana','GCA_000149405.2',32.4,['Phaeo','Fist','Skel','Pmult'],'珪藻・陰性(珪藻型経路)','Thal'),
 'Fistulifera_solaris': ('Fistulifera solaris','GCA_030295235.1',51.2,['Phaeo','Thal','Skel','Pmult'],'珪藻・陰性(珪藻型経路)','Fist'),
 'Skeletonema_marinoi': ('Skeletonema marinoi','GCA_030544225.1',65.0,['Phaeo','Thal','Fist','Pmult'],'珪藻・陰性(珪藻型経路)','Skel'),
 'Pseudo-nitzschia_pungens': ('Pseudo-nitzschia pungens','GCA_037355855.1',67.1,['Phaeo','Thal','Fist','Skel','Pmult'],'珪藻・陰性(珪藻型経路)',None),
 'Isochrysis_galbana': ('Isochrysis galbana','GCA_018136815.1',92.7,['Prym','Emil'],'ハプト藻・陰性(珪藻型経路)',None),
 'Prymnesium_parvum': ('Prymnesium parvum','GCA_040529085.1',237.1,['Emil','Chryso','Pelag'],'ハプト藻・陰性(珪藻型経路)','Prym'),
 'Pelagomonas_calceolata': ('Pelagomonas calceolata','GCA_918797485.2',32.3,['Aureo','Prym','Phaeo'],'ペラゴ藻・陰性(珪藻型経路)','Pelag'),
}

def count_faa(p):
    return sum(1 for l in open(p) if l.startswith('>'))

def build_panel(key, refs):
    PANELS.mkdir(parents=True, exist_ok=True)
    out = PANELS/f'panel_{key}.faa'
    if out.exists():
        return out
    with open(out,'w') as fh:
        for r in refs:
            src = REFS[r][0]
            for line in open(src):
                if line.startswith('>'):
                    fh.write('>'+r+'|'+line[1:].split()[0]+'\n')
                else:
                    fh.write(line)
    return out

def genome_path(acc):
    fs = glob.glob(str(GENOMES/acc/'**/*_genomic.fna'), recursive=True)
    assert len(fs)==1, (acc, fs)
    return Path(fs[0])

def run_one(key):
    species, acc, mb, refs, role, annot = SPECIES[key]
    outdir = OUT/key
    outdir.mkdir(parents=True, exist_ok=True)
    if (outdir/'run_meta.json').exists():
        print(f'[skip] {key} done', flush=True); return
    panel = build_panel(key, refs)
    npanel = count_faa(panel)
    genome = genome_path(acc)
    print(f'[run] {key} {mb}Mb panel={refs} n={npanel}', flush=True)
    cmd = [str(METAEUK),'easy-predict',str(genome),str(panel),str(outdir/'metaeuk'),
           str(outdir/'tmp'),'--threads','4','-s','4.0','--protein','1']
    t0=time.time()
    with open(outdir/'metaeuk.log','w') as lf:
        p = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
    wall = time.time()-t0
    shutil.rmtree(outdir/'tmp', ignore_errors=True)
    if p.returncode!=0:
        print(f'[FAIL] {key} rc={p.returncode}', flush=True); raise SystemExit(p.returncode)
    shutil.copy(outdir/'metaeuk.fas', outdir/'proteins.faa')
    shutil.copy(outdir/'metaeuk.gff', outdir/'prediction.gff3')
    nprot = count_faa(outdir/'proteins.faa')
    ngene = sum(1 for l in open(outdir/'prediction.gff3')
                if not l.startswith('#') and len(l.split('\t'))>=9 and l.split('\t')[2]=='gene')
    # 既知座位回収率
    subprocess.run([sys.executable, str(GP/'evaluate_recovery.py'),'--species',species,'--dir',str(outdir)],
                   check=True, capture_output=True, text=True)
    rec = json.load(open(outdir/'recovery_summary.json'))
    # 注釈プロテオーム(感度分析用)
    annot_n = None
    if annot:
        shutil.copy(REFS[annot][0], outdir/'annotation_proteins.faa')
        annot_n = count_faa(outdir/'annotation_proteins.faa')
    meta = dict(key=key, species=species, accession=acc, genome_mb=mb, role=role,
                tool='MetaEuk 7.bba0d80', sensitivity=4.0, threads=4,
                panel_refs=refs, panel_proteins=npanel,
                panel_sources={r:REFS[r][1] for r in refs},
                wall_seconds=round(wall,1), sec_per_mb=round(wall/mb,2),
                max_child_rss_kb=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                predicted_proteins=nprot, predicted_genes=ngene,
                annotation_proteins=annot_n, recovery=rec)
    json.dump(meta, open(outdir/'run_meta.json','w'), indent=2, ensure_ascii=False)
    u = rec.get('unique_all',{})
    print(f"[done] {key} {wall:.0f}s proteins={nprot} genes={ngene} "
          f"recovery any={u.get('any')}/{u.get('n')} gene50={u.get('gene50')}/{u.get('n')}", flush=True)

def write_summary():
    rows=[]
    for key,(species,acc,mb,refs,role,annot) in SPECIES.items():
        mpath = OUT/key/'run_meta.json'
        if not mpath.exists(): continue
        m=json.load(open(mpath)); u=m['recovery'].get('unique_all',{})
        x=m['recovery'].get('xact_strict',{})
        rows.append(dict(key=key,species=species,role=role,genome_mb=mb,
            panel='+'.join(refs),panel_proteins=m['panel_proteins'],
            wall_min=round(m['wall_seconds']/60,1),sec_per_mb=m['sec_per_mb'],
            predicted_proteins=m['predicted_proteins'],predicted_genes=m['predicted_genes'],
            annotation_proteins=m['annotation_proteins'],
            known_loci=u.get('n'),recovered_any=u.get('any'),recovered_any_frac=u.get('any_frac'),
            recovered_gene50=u.get('gene50'),recovered_gene50_frac=u.get('gene50_frac'),
            xact_strict_n=x.get('n'),xact_recovered_any=x.get('any')))
    if rows:
        with open(OUT/'b17_summary.csv','w',newline='') as fh:
            w=csv.DictWriter(fh,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    return rows

if __name__=='__main__':
    keys = sys.argv[1:] or list(SPECIES.keys())
    for k in keys:
        run_one(k)
        write_summary()
    print('ALL DONE', keys, flush=True)
