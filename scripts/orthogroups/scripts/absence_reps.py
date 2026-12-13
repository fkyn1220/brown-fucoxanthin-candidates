#!/usr/bin/env python3
"""Absence verification: representative brown protein of each strict candidate OG
DIAMOND blastx against negative-side genomes (A_only 8 + outside 2).
A hit with bits>=80 and pident>=30 in a negative genome weakens 'absence'
(prediction miss / divergent homolog), bits 50-80 = ambiguous.
Resumable per species (skip existing TSV)."""
import csv, glob, subprocess, sys
from pathlib import Path

BASE = Path.home()/"workspace/carotenoid-brown-fucoxanthin"
OG = BASE/"orthogroups"
DIAMOND = BASE/"tools/env-ortho25/bin/diamond"
GENOMES_ROOT = Path.home()/"workspace/carotenoid-fucoxanthin-census/pathway_screen/genomes"

# accession per species from run_b17 SPECIES (hardcode negative side)
NEG = {
 'Phaeodactylum_tricornutum':'GCA_055434865.1','Thalassiosira_pseudonana':'GCA_000149405.2',
 'Fistulifera_solaris':'GCA_030295235.1','Skeletonema_marinoi':'GCA_030544225.1',
 'Pseudo-nitzschia_pungens':'GCA_037355855.1','Isochrysis_galbana':'GCA_018136815.1',
 'Prymnesium_parvum':'GCA_040529085.1','Pelagomonas_calceolata':'GCA_000788215.1',
 'Microchloropsis_gaditana':'GCA_002838785.1','Nannochloropsis_oceanica':'GCA_051622145.2',
}
# Pelagomonas accession may differ; resolve by glob fallback in find_genome

def find_genome(acc):
    hits = glob.glob(str(GENOMES_ROOT/acc/'**/*.fna'), recursive=True)
    hits = [h for h in hits if 'genomic' in h]
    return hits[0] if hits else None

def load_seqs():
    seqs, name = {}, None
    for line in open(OG/'results/all_proteins.faa'):
        if line.startswith('>'): name = line[1:].strip(); seqs[name] = []
        else: seqs[name].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}

def main():
    rows = list(csv.DictReader(open(OG/'results/orthogroup_profiles.csv')))
    cand = [r for r in rows if int(r['n_brown'])==6 and int(r['n_Aonly'])==0 and int(r['n_outside'])==0]
    # also relaxed domain candidates for paralog track? keep strict only here
    print('strict candidates', len(cand))
    seqs = load_seqs()
    plen = {k: len(v) for k, v in seqs.items()}
    BROWN = ['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica','Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']
    rep_faa = OG/'results/strict_candidate_reps.faa'
    with open(rep_faa,'w') as fo:
        for r in cand:
            members = r['members'].split(';')
            brown_members = [m for m in members if any(m.startswith(b+'__') for b in BROWN)]
            rep = max(brown_members, key=lambda m: plen.get(m,0))
            fo.write(f">{r['orthogroup']}|{rep}\n{seqs[rep]}\n")
    outdir = OG/'results/absence_blastx'; outdir.mkdir(exist_ok=True)
    for sp, acc in NEG.items():
        out = outdir/f'{sp}.tsv'
        if out.exists() and out.stat().st_size > 0:
            print('skip', sp); continue
        genome = find_genome(acc)
        if not genome:
            print('GENOME NOT FOUND', sp, acc); continue
        db = outdir/f'{sp}_genome_db'
        if not Path(str(db)+'.dmnd').exists():
            subprocess.run([str(DIAMOND),'makedb','--ignore-warnings','--in',genome,'-d',str(db)],check=True)
        print('blastx vs', sp, genome)
        # query = protein, subject = translated genome => diamond blastp with genome DB?
        # DIAMOND: blastx translates query DNA vs protein DB. Here reverse: use tblastn equivalent
        # DIAMOND has no tblastn; instead fragment genome and blastx fragments vs candidate DB (blindspot approach).
        # Implement that in absence_blastx_frag.py; this script only builds reps + DBs.
        print('  (fragment blastx handled by absence_blastx_frag.py)')
    print('reps written', rep_faa)

if __name__ == '__main__':
    main()
