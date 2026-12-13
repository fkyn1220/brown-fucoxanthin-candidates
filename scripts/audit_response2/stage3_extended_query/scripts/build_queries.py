#!/usr/bin/env python3
"""Build symmetric OLD (272-276aa) vs EXT (364-408aa) query sets + Schizocladia supplement.
Sources (verbatim sequences, only headers renamed):
  OLD: partner_search/replicate/queries/OG0010211_queries.faa (6 brown recon)
  EXT: audit_response/stage1_schizocladia/seqs/brown_extended.faa (6 brown extended, lower bound)
  SCHIZO (supplement, not in main 6v6 comparison):
       audit_response/stage1_schizocladia/seqs/schizocladia_CAN0418357.1.faa (489aa)
"""
import csv
from pathlib import Path

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage3_extended_query/seqs"
OUT.mkdir(parents=True, exist_ok=True)

def read_faa(p):
    out, name, seq = [], None, []
    for line in Path(p).read_text().splitlines():
        if line.startswith(">"):
            if name: out.append((name, "".join(seq)))
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    if name: out.append((name, "".join(seq)))
    return out

def species_of_old(header):  # OG0010211|Ectocarpus_siliculosus__10082|recon
    return header.split("|")[1].rsplit("__", 1)[0]
def species_of_ext(header):  # OG0010211ext|Ectocarpus_siliculosus
    return header.split("|")[1]

old = read_faa(BASE / "partner_search/replicate/queries/OG0010211_queries.faa")
ext = read_faa(BASE / "audit_response/stage1_schizocladia/seqs/brown_extended.faa")
sch = read_faa(BASE / "audit_response/stage1_schizocladia/seqs/schizocladia_CAN0418357.1.faa")
assert len(old) == 6 and len(ext) == 6 and len(sch) == 1

rows, combined = [], []
for tag, seqs, spfn, src in [
    ("OLD", old, species_of_old, "partner_search/replicate/queries/OG0010211_queries.faa"),
    ("EXT", ext, species_of_ext, "audit_response/stage1_schizocladia/seqs/brown_extended.faa"),
]:
    with open(OUT / f"queries_{tag}.faa", "w") as fh:
        for header, seq in seqs:
            sp = spfn(header)
            new = f"{tag}|{sp}"
            fh.write(f">{new}\n{seq}\n")
            combined.append((new, seq))
            rows.append(dict(query_set=tag, query=new, representative_species=sp.replace("_", " "),
                             length_aa=len(seq), source_header=header, source_file=src,
                             gxxgxxg_positions=";".join(str(i+1) for i in range(len(seq)-5)
                                 if seq[i] == "G" and seq[i+2] == "G" and seq[i+5] == "G")))
# Schizocladia supplement
header, seq = sch[0]
new = "SCHIZO|Schizocladia_ischiensis_CAN0418357.1"
with open(OUT / "queries_SCHIZO.faa", "w") as fh:
    fh.write(f">{new}\n{seq}\n")
combined.append((new, seq))
rows.append(dict(query_set="SCHIZO", query=new, representative_species="Schizocladia ischiensis",
                 length_aa=len(seq), source_header=header,
                 source_file="audit_response/stage1_schizocladia/seqs/schizocladia_CAN0418357.1.faa",
                 gxxgxxg_positions=";".join(str(i+1) for i in range(len(seq)-5)
                     if seq[i] == "G" and seq[i+2] == "G" and seq[i+5] == "G")))

with open(OUT / "queries_all.faa", "w") as fh:
    for name, seq in combined:
        fh.write(f">{name}\n{seq}\n")
with open(OUT / "query_inventory.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
