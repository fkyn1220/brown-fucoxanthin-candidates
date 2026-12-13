#!/usr/bin/env python3
"""Classify EXT-query weak loci in non-brown/Schizocladia species.

EXT (full-length) queries contain the PF01494 N-terminal FAD-binding region
shared with ZEP/VDE-family paralogs, so miniprot can chain distant family
members that OLD core queries did not report. For every species whose EXT
verdict is weak_undetectable (plus Skeletonema costatum OLD-weak locus),
extract the best-hit translated sequence and DIAMOND blastp --very-sensitive
against: candidate EXT 6 + Schizocladia, stage2 OG0010211 tree input
(candidate clade + PF01494 paralogs from B17), and ZEP2/VDE references.
Top hit per category decides candidate-like vs paralog-like.
Outputs: seqs/ext_weak_loci_translated.faa,
         results/ext_weak_loci_diamond.tsv, results/ext_weak_loci_classification.csv
"""
import csv, subprocess
from pathlib import Path

HOME = Path.home()
BASE = HOME / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage3_extended_query"
DIAMOND = BASE / "tools/env-predict/bin/diamond"

def read_faa(p):
    out, name, seq = [], None, []
    for line in Path(p).read_text().splitlines():
        if line.startswith(">"):
            if name: out.append((name, "".join(seq)))
            name, seq = line[1:].split()[0], []
        else: seq.append(line.strip())
    if name: out.append((name, "".join(seq)))
    return out

best = list(csv.DictReader(open(OUT / "results/best_hits_30species.csv")))
targets = []
for r in best:
    if r["query_set"] == "EXT" and r["verdict"] == "weak_undetectable":
        targets.append((r["key"], "EXT"))
# Near-weak: high coverage, identity just below the 0.25 weak threshold
targets += [("Heterosigma_akashiwo", "EXT"), ("Pseudo-nitzschia_pungens", "EXT")]
# Skeletonema OLD weak locus for comparison
targets.append(("Skeletonema_costatum", "OLD"))

seqs = []
for key, qset in targets:
    # translated sequence of the max-AS hit in this query set (best locus)
    lines = open(OUT / f"results/{key}.miniprot.paf").read().splitlines()
    cands = []
    for i, l in enumerate(lines):
        if l.startswith(qset + "|") and i + 1 < len(lines) and lines[i+1].startswith("##STA"):
            f = l.split("\t")
            AS = int([t for t in f[12:] if t.startswith("AS:i:")][0].split(":")[-1])
            cands.append((AS, f[0], lines[i+1][5:].strip().rstrip("*")))
    AS, query, seq = max(cands)
    seqs.append((f"{key}_{qset}locus", seq))
    print(key, query, "AS", AS, len(seq))
with open(OUT / "seqs/ext_weak_loci_translated.faa", "w") as fh:
    for n, s in seqs: fh.write(f">{n}\n{s}\n")

# subject set with category prefixes
subjects = []
for n, s in read_faa(OUT / "seqs/queries_EXT.faa"):
    subjects.append((f"CANDIDATE_EXT|{n}", s))
for n, s in read_faa(OUT / "seqs/queries_SCHIZO.faa"):
    subjects.append((f"CANDIDATE_SCHIZO|{n}", s))
for n, s in read_faa(BASE / "audit_response/stage2_phylogeny/seqs/OG0010211_tree_input.faa"):
    cat = "TREE_CANDIDATE" if n.startswith("CAND_") else "TREE_PARALOG"
    subjects.append((f"{cat}|{n}", s))
for n, s in read_faa(BASE / "partner_search/replicate/queries/positive_control_queries.faa"):
    if n.startswith(("ZEP2|", "VDE|")):
        subjects.append((f"PATHWAY_REF|{n}", s))
subj_path = OUT / "seqs/classify_subjects.faa"
with open(subj_path, "w") as fh:
    for n, s in subjects: fh.write(f">{n}\n{s}\n")

db = OUT / "results/classify_subjects_db"
subprocess.run([str(DIAMOND), "makedb", "--in", str(subj_path), "-d", str(db)],
               check=True, capture_output=True)
out_tsv = OUT / "results/ext_weak_loci_diamond.tsv"
subprocess.run([str(DIAMOND), "blastp", "-d", str(db),
                "-q", str(OUT / "seqs/ext_weak_loci_translated.faa"),
                "-o", str(out_tsv), "-f", "6",
                "qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore",
                "--max-target-seqs", "30", "-p", "2", "--very-sensitive",
                "--evalue", "10"], check=True, capture_output=True)
for suffix in (".dmnd",):
    Path(str(db) + suffix).unlink(missing_ok=True)

rows = []
hits = {}
for line in open(out_tsv):
    f = line.rstrip("\n").split("\t")
    hits.setdefault(f[0], []).append(dict(subject=f[1], category=f[1].split("|")[0],
                                          pident=float(f[2]), length=int(f[3]),
                                          evalue=float(f[6]), bitscore=float(f[7])))
for q, _ in seqs:
    hs = hits.get(q, [])
    row = dict(query=q)
    for cat in ["CANDIDATE_EXT", "CANDIDATE_SCHIZO", "TREE_CANDIDATE", "TREE_PARALOG", "PATHWAY_REF"]:
        ch = [h for h in hs if h["category"] == cat]
        top = max(ch, key=lambda h: h["bitscore"], default=None)
        row[f"{cat}_top"] = top["subject"] if top else ""
        row[f"{cat}_bits"] = top["bitscore"] if top else ""
        row[f"{cat}_pident"] = top["pident"] if top else ""
    top_all = max(hs, key=lambda h: h["bitscore"], default=None)
    row["overall_top"] = top_all["subject"] if top_all else ""
    row["overall_top_bits"] = top_all["bitscore"] if top_all else ""
    rows.append(row)
    print(row)
with open(OUT / "results/ext_weak_loci_classification.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
