#!/usr/bin/env python3
"""Targeted re-evaluation of the Skeletonema costatum weak fragment.
Re-downloads GCA_046619385.1 (deleted afterwards), runs tblastn with ALL
13 queries (OLD 6 + EXT 6 + SCHIZO 1), and extracts:
  - HSPs at the known weak locus CM102624.1:4698496-4698721 (+-5 kb window)
  - best HSP / best locus per query genome-wide (family-level context, e.g. ZEP)
Also hmmsearch (PF01494) of the translated weak fragment from
validation/distribution/seqs/Skeletonema_costatum_OG0010211_loci.faa.
Outputs results/skeletonema_tblastn_all.tsv, skeletonema_weak_locus_hsps.csv,
skeletonema_hmmsearch_pf01494.domtbl
"""
import csv, shutil, subprocess
from pathlib import Path

HOME = Path.home()
BASE = HOME / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage3_extended_query"
ACC = "GCA_046619385.1"
gdir = OUT / "genomes_tmp/Skeletonema_targeted"
gdir.mkdir(parents=True, exist_ok=True)
genome = gdir / "Skeletonema_costatum.fna"
if not genome.exists():
    datasets = HOME / "workspace/carotenoid-crustacean-astaxanthin/env/bin/datasets"
    subprocess.run([str(datasets), "download", "genome", "accession", ACC,
                    "--include", "genome", "--filename", str(gdir / "ncbi_dataset.zip")],
                   check=True, capture_output=True)
    subprocess.run(["unzip", "-o", "-q", str(gdir / "ncbi_dataset.zip"), "-d", str(gdir)], check=True)
    fna = sorted(gdir.rglob("*.fna"))[0]
    shutil.move(str(fna), str(genome))
    shutil.rmtree(gdir / "ncbi_dataset", ignore_errors=True)
    (gdir / "ncbi_dataset.zip").unlink(missing_ok=True)
print("genome", genome.stat().st_size)

db = gdir / "blastdb/db"; db.parent.mkdir(exist_ok=True)
subprocess.run([str(BASE / "tools/env-ortho25/bin/makeblastdb"), "-in", str(genome),
                "-dbtype", "nucl", "-out", str(db), "-parse_seqids"], check=True,
               capture_output=True)
out_tsv = OUT / "results/skeletonema_tblastn_all.tsv"
with open(out_tsv, "w") as fh:
    subprocess.run([str(BASE / "tools/env-ortho25/bin/tblastn"),
                    "-query", str(OUT / "seqs/queries_all.faa"), "-db", str(db),
                    "-evalue", "10", "-num_threads", "2",
                    "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen frames",
                    "-max_target_seqs", "10000", "-max_hsps", "20"],
                   stdout=fh, check=True)
print("tblastn rows", sum(1 for _ in open(out_tsv)))

rows = []
for line in open(out_tsv):
    f = line.rstrip("\n").split("\t")
    contig = f[1].split("|")[-2] if "|" in f[1] else f[1]
    rows.append(dict(query=f[0], contig=contig, pident=float(f[2]), length=int(f[3]),
                     qstart=int(f[6]), qend=int(f[7]), sstart=int(f[8]), send=int(f[9]),
                     evalue=float(f[10]), bitscore=float(f[11]), qlen=int(f[12])))
weak = [r for r in rows if r["contig"] == "CM102624.1"
        and min(r["sstart"], r["send"]) < 4698721 + 5000
        and max(r["sstart"], r["send"]) > 4698496 - 5000]
weak.sort(key=lambda r: -r["bitscore"])
with open(OUT / "results/skeletonema_weak_locus_hsps.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(weak)
print(f"weak-locus HSPs: {len(weak)}")
for r in weak[:20]: print(r)
for q in sorted({r["query"] for r in rows}):
    best = max((r for r in rows if r["query"] == q), key=lambda r: r["bitscore"])
    print("genome-wide best", q, best)

# PF01494 hmmscan of translated weak fragment (longest, Undaria-query derived)
frag = OUT / "seqs/skeletonema_weak_fragment.faa"
frag.write_text(">Skeletonema_costatum_weak_fragment_CM102624.1_4698496-4698721\n"
                "RWTDGRIGLIGDAAHAMLPPVGSRGAMAPIIDAMMLRDAFFLKDNERPVPTSQALRLYHQMRYKGATLHQQKYRMQ\n")
subprocess.run([str(BASE / "tools/env-predict/bin/hmmsearch"), "--domtblout",
                str(OUT / "results/skeletonema_hmmsearch_pf01494.domtbl"),
                str(BASE / "partner_search/partner/hmm/PF01494.hmm"), str(frag)],
               check=True, capture_output=True, text=True)
print(open(OUT / "results/skeletonema_hmmsearch_pf01494.domtbl").read())

shutil.rmtree(gdir, ignore_errors=True)
print("genome + blastdb deleted")
