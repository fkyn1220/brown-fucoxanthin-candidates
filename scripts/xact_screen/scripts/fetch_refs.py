#!/usr/bin/env python3
"""Fetch XACT reference sequences with provenance.
Sources:
 - Cao et al. 2026 PNAS supplementary Dataset S4 (sequences used for targeting
   analysis), via Europe PMC PMC13080032 supplementaryFiles.
 - UniProt REST for B8BUF6/B8C3R0 (Thalassiosira paralogs; Dataset S3 IDs
   Thaps3|2465 / Thaps3|22887), W7TVP6 full length, and outgroup ATF1 P40353.
Note: Dataset S4 'Thalassiosira pseudonana 1' sequence is identical to its
'Breviolum minutum' sequence and does not match UniProt B8BUF6; excluded.
"""
import openpyxl, re, urllib.request, csv, os
BASE = os.path.expanduser('~/workspace/carotenoid-brown-fucoxanthin/xact_screen')
S4 = f'{BASE}/raw/supp/pnas.2525772123.sd04.xlsx'
# species row label in S4 -> (ref_id, note)
WANT = {
 'Phaeodactylum tricornutum': ('PtXACT', 'lipocalin Y; KO-validated Phatr3_J36932'),
 'Pseudo-nitzschia multistriata': ('PmuXACT', 'pennate diatom'),
 'Seminavis robusta': ('SrXACT', 'pennate diatom, short model 599aa'),
 'Nannochloropsis oceanica': ('NoXACT', 'KO-validated; lipocalin N'),
 'Ectocarpus siliculosus': ('EsXACT', 'brown alga; in vitro validated; lipocalin N'),
 'Fucus serratus': ('FsXACT', 'brown alga (Fucales)'),
 'Saccharina japonica': ('SjXACT', 'brown alga (Laminariales); census species'),
 'Isochrysis galbana 1': ('IgXACT', 'haptophyte; in vitro validated; lipocalin N'),
 'Prymnesium parvum': ('PpXACT', 'haptophyte; census species'),
 'Symbiodinium tridacnidorum': ('StXACT', 'dinoflagellate; in vitro validated; lipocalin Y'),
}
wb = openpyxl.load_workbook(S4, read_only=True, data_only=True)
ws = wb.active
refs = []  # dict
for row in ws.iter_rows(min_row=4, values_only=True):
    if row[0] in WANT and row[6]:
        seq = re.sub(r'[^A-Z]', '', str(row[6]).upper())
        rid, note = WANT[row[0]]
        refs.append(dict(ref_id=rid, species=row[0], strain=row[1], database=row[2],
                         accession=str(row[3]).strip(), seq=seq,
                         source='Cao et al. 2026 Dataset S4 via Europe PMC PMC13080032 supplementaryFiles',
                         note=note))
assert len(refs) == len(WANT), [r['ref_id'] for r in refs]

UNIPROT = [
 ('TpXACT1', 'Thalassiosira pseudonana', 'CCMP1335', 'B8BUF6',
  'centric diatom paralog1; Dataset S3 Thaps3|2465, lipocalin Y, 1029aa'),
 ('TpXACT2', 'Thalassiosira pseudonana', 'CCMP1335', 'B8C3R0',
  'centric diatom paralog2; Dataset S3 Thaps3|22887, lipocalin N, 693aa'),
 ('NgXACT', 'Nannochloropsis gaditana', 'B-31', 'W7TVP6',
  'eustigmatophyte; full-length UniProt (S4 had N-term 26aa deleted); census negative control'),
 ('ATF1_outgroup', 'Saccharomyces cerevisiae', 'S288C', 'P40353',
  'OUTGROUP decoy: alcohol O-acetyltransferase 1, non-XACT AATase'),
]
for rid, sp, strain, acc, note in UNIPROT:
    url = f'https://rest.uniprot.org/uniprotkb/{acc}.fasta'
    txt = urllib.request.urlopen(url, timeout=60).read().decode()
    seq = ''.join(l.strip() for l in txt.splitlines() if not l.startswith('>'))
    refs.append(dict(ref_id=rid, species=sp, strain=strain, database='UniProt',
                     accession=acc, seq=seq, source=url, note=note))

with open(f'{BASE}/xact_references.faa', 'w') as o:
    for r in refs:
        o.write(f">{r['ref_id']}|{r['species'].replace(' ','_')}|{r['accession']}\n")
        for i in range(0, len(r['seq']), 60):
            o.write(r['seq'][i:i+60] + '\n')
with open(f'{BASE}/xact_references.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['ref_id','species','strain','database','accession','length_aa','source','note'])
    for r in refs:
        w.writerow([r['ref_id'], r['species'], r['strain'], r['database'],
                    r['accession'], len(r['seq']), r['source'], r['note']])
        print(r['ref_id'], r['species'], r['accession'], len(r['seq']))
print('refs:', len(refs))
