#!/usr/bin/env python3
"""Fetch loci for the 14 background OGs (16 oxidoreductase OGs minus 2 candidates).

Reuses existing materials:
- orthogroups/results/orthogroup_profiles.csv (OG membership, B17)
- orthogroups/input/<species>_mapping.tsv (MetaEuk header with contig/strand/coords,
  or Ectocarpus siliculosus NCBI protein accession)
- audit_response/stage4_background/results/background_oxidoreductase_2948_subset.csv
  (Schizocladia best-hit accession per OG)

Genome regions: locus +/-40 kb via NCBI eutils efetch (nuccore), same flank as
locus_reprediction/fetch_regions.py. Ectocarpus siliculosus loci from protein
coded_by. Schizocladia best-hit proteins via efetch (protein fasta).
Regions cached in scratch_regions/ (deleted after analysis; loci.csv records coords).
"""
import csv, os, re, time, urllib.request
from pathlib import Path

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage2_background14"
BROWN = ['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica',
         'Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']
OG16 = ("OG0001048 OG0001086 OG0006575 OG0007267 OG0007531 OG0009428 OG0009445 "
        "OG0009532 OG0009533 OG0009754 OG0010111 OG0010211 OG0010448 OG0012280 "
        "OG0012461 OG0012791").split()
CANDIDATES = {'OG0010211', 'OG0012280'}
OG14 = [o for o in OG16 if o not in CANDIDATES]
FLANK = 40000

def species_of(m):
    for sp in BROWN:
        if m.startswith(sp + '__'):
            return sp
    return None

def fetch(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read().decode()
        except Exception as e:
            if i == tries - 1:
                raise
            time.sleep(2 * (i + 1))

def main():
    (OUT / 'results').mkdir(parents=True, exist_ok=True)
    (OUT / 'seqs').mkdir(parents=True, exist_ok=True)
    regions = OUT / 'scratch_regions'
    regions.mkdir(exist_ok=True)

    prof = {r['orthogroup']: r for r in
            csv.DictReader(open(BASE / 'orthogroups/results/orthogroup_profiles.csv'))}
    subset = {r['orthogroup']: r for r in csv.DictReader(
        open(BASE / 'audit_response/stage4_background/results/background_oxidoreductase_2948_subset.csv'))}
    mapping = {}
    for sp in BROWN:
        for r in csv.DictReader(open(BASE / f'orthogroups/input/{sp}_mapping.tsv'), delimiter='\t'):
            mapping[r['new_id']] = r
    # sequences
    seqs, name = {}, None
    for line in open(BASE / 'orthogroups/results/all_proteins.faa'):
        if line.startswith('>'):
            name = line[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(line.strip())
    seqs = {k: ''.join(v) for k, v in seqs.items()}

    # --- Schizocladia best-hit proteins (extended queries) ---
    schizo = {}
    for og in OG14:
        acc = subset[og]['schizo_best_subject']
        if not acc:
            continue
        txt = fetch(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                    f"?db=protein&id={acc}&rettype=fasta&retmode=text")
        time.sleep(0.35)
        s = ''.join(l.strip() for l in txt.splitlines() if not l.startswith('>'))
        schizo[og] = (acc, s)
        print('schizo', og, acc, len(s))
    with open(OUT / 'seqs/schizocladia_best_hits.faa', 'w') as f:
        for og, (acc, s) in schizo.items():
            f.write(f">{og}|Schizocladia_ischiensis|{acc}\n{s}\n")

    # --- brown members + loci ---
    rows = []
    for og in OG14:
        members = [m for m in prof[og]['members'].split(';') if species_of(m)]
        with open(OUT / f'seqs/{og}_brown_members.faa', 'w') as f:
            for m in members:
                f.write(f">{m}\n{seqs[m]}\n")
        for m in members:
            sp = species_of(m)
            hdr = mapping[m]['original_header']
            if sp == 'Ectocarpus_siliculosus':
                acc = hdr.split('|')[1].split()[0]
                txt = fetch(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                            f"?db=protein&id={acc}&rettype=gb&retmode=text")
                time.sleep(0.35)
                mm = re.search(r'/coded_by="([^"]+)"', txt, re.S)
                coded = mm.group(1).replace('\n', '').replace(' ', '')
                contig = re.search(r'(?:complement\(|join\()*([A-Z0-9_.]+):', coded).group(1)
                strand = '-' if coded.startswith('complement') else '+'
                coords = [int(x) for pair in re.findall(r':(\d+)\.\.(\d+)', coded) for x in pair]
                start, end = min(coords), max(coords)
                annotation = hdr
            else:
                f = hdr.split('|')
                # chunk|refgenus|refacc|contig|strand|score|evalue|nexon|start|end|exons
                contig, strand = f[3], f[4]
                start, end = int(f[8]), int(f[9])
                acc, annotation = '', hdr
            lo, hi = max(1, start - FLANK), end + FLANK
            fn = regions / f"{og}_{m}.fa"
            if not fn.exists() or fn.stat().st_size < 1000:
                txt = fetch(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                            f"?db=nuccore&id={contig}&seq_start={lo}&seq_stop={hi}"
                            f"&rettype=fasta&retmode=text")
                time.sleep(0.35)
                if not txt.startswith('>'):
                    raise SystemExit(f'fetch fail {og} {m} {contig}:{lo}-{hi}: {txt[:200]}')
                lines = txt.splitlines()
                lines[0] = f">{contig}:{lo}-{hi} {og} {m} strand={strand} locus={start}-{end}"
                fn.write_text('\n'.join(lines) + '\n')
            region_len = sum(len(l.strip()) for l in open(fn) if not l.startswith('>'))
            rows.append(dict(og=og, member=m, species=sp, orig_len=len(seqs[m]),
                             protein_accession=acc, contig=contig, strand=strand,
                             locus_start=start, locus_end=end, region_lo=lo, region_hi=hi,
                             region_len=region_len, region_file=fn.name,
                             schizo_accession=schizo.get(og, ('', ''))[0],
                             schizo_len=len(schizo.get(og, ('', ''))[1]),
                             original_header=annotation))
            print(og, m, contig, strand, start, end, 'region', region_len)
    with open(OUT / 'results/loci.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print('loci', len(rows))

if __name__ == '__main__':
    main()
