#!/usr/bin/env python3
"""Parse stage3 miniprot PAFs + tblastn representative hits.

Primary verdict (identical to validation/distribution + partner_search/replicate):
  present            identity >= 0.30 and coverage >= 0.50
  weak_undetectable  coverage >= 0.20 and identity >= 0.25 (but not present)
  absent             otherwise / no hit  ("検出可能な相同配列が見つからなかった")
  identity = PAF matches / alignment block length (original definition)
  coverage = (qend-qstart)/qlen
  best hit per query set = max(coverage*identity), as in replicate/parse_results.py
tblastn representative (Ectocarpus OLD/EXT, Schizocladia) supplies bitscore/E-value
for the best HSP; it is NOT used for the primary verdict (family-level HSPs, e.g.
ZEP/VDE-like PF01494 members, occur in negative species).
Outputs: results/all_hits_miniprot.csv, results/best_hits_30species.csv,
         results/comparison_old_vs_ext.csv, results/threshold_sensitivity.csv,
         results/tblastn_best_rep.csv
"""
import csv
from pathlib import Path

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage3_extended_query"
SETS = ["OLD", "EXT", "SCHIZO"]

def classify(cov, ident):
    if cov >= 0.50 and ident >= 0.30: return "present"
    if cov >= 0.20 and ident >= 0.25: return "weak_undetectable"
    return "absent"

def parse_paf(path):
    hits = []
    for line in open(path):
        if line.startswith("##STA"):
            if hits: hits[-1]["translated"] = line[5:].strip()
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 12: continue
        ql, qs, qe = int(f[1]), int(f[2]), int(f[3])
        match, aln = int(f[9]), int(f[10])
        tags = {x.split(":")[0]: x.split(":")[-1] for x in f[12:] if ":" in x}
        hits.append(dict(query=f[0], query_set=f[0].split("|")[0], qlen=ql, qstart=qs, qend=qe,
                         coverage=(qe-qs)/ql, identity=match/aln if aln else 0.0,
                         strand=f[4], contig=f[5], tstart=int(f[7]), tend=int(f[8]),
                         AS=int(tags.get("AS", 0) or 0), fs=tags.get("fs", ""), st=tags.get("st", ""),
                         translated=""))
    return hits

def parse_tblastn(path):
    rows = []
    if not path.exists(): return rows
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 15: continue
        q = f[0]
        rows.append(dict(query=q, query_set=q.split("|")[0],
                         contig=f[1].split("|")[-2] if "|" in f[1] else f[1],
                         pident=float(f[2]), length=int(f[3]), qstart=int(f[6]), qend=int(f[7]),
                         sstart=int(f[8]), send=int(f[9]), evalue=float(f[10]),
                         bitscore=float(f[11]), qlen=int(f[12])))
    return rows

def tblastn_locus_aggregate(rows):
    """Best locus by summed bits of query-non-overlapping HSPs.
    Cluster HSPs by (contig, strand) with <=100 kb chaining; within a cluster
    greedily accept HSPs by bitscore if query interval overlaps accepted
    intervals by <50% of its length. Returns dict or None."""
    if not rows: return None
    for r in rows:
        r["strand"] = "+" if r["send"] >= r["sstart"] else "-"
        r["gstart"], r["gend"] = min(r["sstart"], r["send"]), max(r["sstart"], r["send"])
    clusters = []
    for (contig, strand), grp in sorted(
            {k: [r for r in rows if (r["contig"], r["strand"]) == k]
             for k in {(r["contig"], r["strand"]) for r in rows}}.items()):
        grp = sorted(grp, key=lambda r: r["gstart"])
        cur, cur_end = [], -10**9
        for r in grp:
            if r["gstart"] - cur_end > 100_000 and cur:
                clusters.append(cur); cur = []
            cur.append(r); cur_end = max(cur_end, r["gend"])
        if cur: clusters.append(cur)
    best = None
    for cl in clusters:
        accepted = []
        for r in sorted(cl, key=lambda r: -r["bitscore"]):
            qlen_hsp = r["qend"] - r["qstart"] + 1
            overlap = sum(max(0, min(r["qend"], a["qend"]) - max(r["qstart"], a["qstart"]) + 1)
                          for a in accepted)
            if overlap < 0.5 * qlen_hsp:
                accepted.append(r)
        if not accepted: continue
        # union query coverage
        iv = sorted((a["qstart"], a["qend"]) for a in accepted)
        union, cs, ce = 0, iv[0][0], iv[0][1]
        for s, e in iv[1:]:
            if s > ce + 1: union += ce - cs + 1; cs, ce = s, e
            else: ce = max(ce, e)
        union += ce - cs + 1
        cand = dict(contig=accepted[0]["contig"], strand=accepted[0]["strand"],
                    gstart=min(a["gstart"] for a in accepted),
                    gend=max(a["gend"] for a in accepted),
                    n_hsps=len(accepted), sum_bits=round(sum(a["bitscore"] for a in accepted), 1),
                    union_qcov=round(union / accepted[0]["qlen"], 4),
                    qrange_union=f"{min(a['qstart'] for a in accepted)}-{max(a['qend'] for a in accepted)}/{accepted[0]['qlen']}")
        if best is None or cand["sum_bits"] > best["sum_bits"]: best = cand
    return best

def write_csv(path, rows):
    if not rows: print("no rows", path); return
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print(path.name, len(rows))

species = list(csv.DictReader(open(OUT / "scripts/species.tsv"), delimiter="\t"))
all_hits, best_rows, tbl_best = [], [], {}
for sp in species:
    key = sp["key"]
    paf = OUT / "results" / f"{key}.miniprot.paf"
    hits = parse_paf(paf) if paf.exists() else []
    for h in hits:
        all_hits.append(dict(species=sp["species"], key=key, accession=sp["accession"],
                             query_set=h["query_set"], query=h["query"], query_len=h["qlen"],
                             qstart=h["qstart"], qend=h["qend"],
                             coverage=round(h["coverage"], 4), identity=round(h["identity"], 4),
                             contig=h["contig"], tstart=h["tstart"], tend=h["tend"],
                             strand=h["strand"], AS=h["AS"], frameshifts=h["fs"], stops=h["st"],
                             translated_len=len(h["translated"])))
    tbl = parse_tblastn(OUT / "results" / f"{key}.tblastn_rep.tsv")
    for qset in SETS:
        gh = [h for h in hits if h["query_set"] == qset]
        best = max(gh, key=lambda h: h["coverage"] * h["identity"], default=None)
        best_as = max(gh, key=lambda h: h["AS"], default=None)
        verdict = classify(best["coverage"], best["identity"]) if best else "absent"
        # tblastn representative best HSP for this set (OLD/EXT = Ectocarpus rep)
        th = [r for r in tbl if r["query_set"] == qset]
        tb = max(th, key=lambda r: r["bitscore"], default=None)
        tbl_best[(key, qset)] = tb
        agg = tblastn_locus_aggregate(th)
        best_rows.append(dict(
            species=sp["species"], key=key, layer=sp["layer"], set30=sp["set"],
            accession=sp["accession"], query_set=qset, verdict=verdict, n_hits=len(gh),
            best_query=best["query"] if best else "",
            best_coverage=round(best["coverage"], 4) if best else "",
            best_identity=round(best["identity"], 4) if best else "",
            best_AS=best["AS"] if best else "",
            best_locus=f"{best['contig']}:{best['tstart']}-{best['tend']}({best['strand']})" if best else "",
            best_qrange=f"{best['qstart']}-{best['qend']}/{best['qlen']}" if best else "",
            max_AS=best_as["AS"] if best_as else "",
            tblastn_rep_query=tb["query"] if tb else "",
            tblastn_bitscore=tb["bitscore"] if tb else "",
            tblastn_evalue=tb["evalue"] if tb else "",
            tblastn_pident=tb["pident"] if tb else "",
            tblastn_qcov_hsp=round((tb["qend"]-tb["qstart"]+1)/tb["qlen"], 4) if tb else "",
            tblastn_locus=f"{tb['contig']}:{min(tb['sstart'],tb['send'])}-{max(tb['sstart'],tb['send'])}" if tb else "",
            tblastn_qrange=f"{tb['qstart']}-{tb['qend']}/{tb['qlen']}" if tb else "",
            tblastn_agg_sum_bits=agg["sum_bits"] if agg else "",
            tblastn_agg_n_hsps=agg["n_hsps"] if agg else "",
            tblastn_agg_union_qcov=agg["union_qcov"] if agg else "",
            tblastn_agg_qrange=agg["qrange_union"] if agg else "",
            tblastn_agg_locus=f"{agg['contig']}:{agg['gstart']}-{agg['gend']}({agg['strand']})" if agg else ""))
    print(key, {r["query_set"]: r["verdict"] for r in best_rows[-3:]},
          {r["query_set"]: (r["best_coverage"], r["best_identity"], r["tblastn_bitscore"]) for r in best_rows[-3:]})

write_csv(OUT / "results/all_hits_miniprot.csv", all_hits)
write_csv(OUT / "results/best_hits_30species.csv", best_rows)

# --- OLD vs EXT comparison (main) ---
comp = []
for sp in species:
    key = sp["key"]
    o = next(r for r in best_rows if r["key"] == key and r["query_set"] == "OLD")
    e = next(r for r in best_rows if r["key"] == key and r["query_set"] == "EXT")
    s = next(r for r in best_rows if r["key"] == key and r["query_set"] == "SCHIZO")
    def num(r, f): return r[f] if isinstance(r[f], (int, float)) else None
    comp.append(dict(
        species=sp["species"], key=key, layer=sp["layer"], accession=sp["accession"],
        old_verdict_published=sp["old_verdict_OG0010211"],
        OLD_verdict=o["verdict"], EXT_verdict=e["verdict"], SCHIZO_verdict=s["verdict"],
        verdict_changed_OLD_to_EXT="yes" if o["verdict"] != e["verdict"] else "no",
        OLD_cov=o["best_coverage"], EXT_cov=e["best_coverage"],
        OLD_id=o["best_identity"], EXT_id=e["best_identity"],
        OLD_AS=o["best_AS"], EXT_AS=e["best_AS"],
        OLD_n_hits=o["n_hits"], EXT_n_hits=e["n_hits"],
        OLD_tblastn_bits=o["tblastn_bitscore"], EXT_tblastn_bits=e["tblastn_bitscore"],
        delta_bits_EXT_minus_OLD=(round(e["tblastn_bitscore"]-o["tblastn_bitscore"], 1)
                                  if num(o, "tblastn_bitscore") is not None and num(e, "tblastn_bitscore") is not None else ""),
        OLD_tblastn_agg_bits=o["tblastn_agg_sum_bits"], EXT_tblastn_agg_bits=e["tblastn_agg_sum_bits"],
        delta_agg_bits_EXT_minus_OLD=(round(e["tblastn_agg_sum_bits"]-o["tblastn_agg_sum_bits"], 1)
                                  if num(o, "tblastn_agg_sum_bits") is not None and num(e, "tblastn_agg_sum_bits") is not None else ""),
        SCHIZO_tblastn_bits=s["tblastn_bitscore"],
        SCHIZO_tblastn_agg_bits=s["tblastn_agg_sum_bits"]))
write_csv(OUT / "results/comparison_old_vs_ext.csv", comp)

# --- threshold sensitivity: verdict counts over cov/id grids, OLD and EXT ---
# A species counts by its BEST hit (cov,id); no-hit species stay absent at all thresholds
# (miniprot output floor --outc=0.05 / chaining; see report).
sens = []
for qset in ["OLD", "EXT", "SCHIZO"]:
    rows = [r for r in best_rows if r["query_set"] == qset]
    for cov_t in [0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80]:
        for id_t in [0.20, 0.25, 0.30, 0.35, 0.40, 0.50]:
            present = [r["species"] for r in rows
                       if isinstance(r["best_coverage"], float)
                       and r["best_coverage"] >= cov_t and r["best_identity"] >= id_t]
            sens.append(dict(query_set=qset, cov_threshold=cov_t, id_threshold=id_t,
                             n_present=len(present), present_species="; ".join(present)))
write_csv(OUT / "results/threshold_sensitivity.csv", sens)

# weak-threshold sensitivity (cov>=x, id>=y) for non-present species
weak = []
for qset in ["OLD", "EXT", "SCHIZO"]:
    rows = [r for r in best_rows if r["query_set"] == qset]
    for cov_t in [0.05, 0.10, 0.15, 0.20, 0.25, 0.30]:
        for id_t in [0.20, 0.25, 0.30]:
            hits = [r["species"] for r in rows
                    if isinstance(r["best_coverage"], float)
                    and r["best_coverage"] >= cov_t and r["best_identity"] >= id_t]
            weak.append(dict(query_set=qset, weak_cov_threshold=cov_t, weak_id_threshold=id_t,
                             n_at_or_above=len(hits), species="; ".join(hits)))
write_csv(OUT / "results/threshold_sensitivity_weak.csv", weak)

# --- genome inventory from run log ---
import re
log_path = OUT / "results/run_all.log"
if log_path.exists():
    log = log_path.read_text()
    inv = []
    for sp in species:
        key = sp["key"]
        m = re.search(rf"{re.escape(key)} {re.escape(sp['accession'])} source=(.+?) bytes=(\d+) seqs=(\d+) bases=(\d+)", log)
        chunk = re.search(rf"{re.escape(key)} miniprot chunked into (\d+) chunks", log)
        inv.append(dict(species=sp["species"], key=key, accession=sp["accession"],
                        genome_source=m.group(1) if m else "",
                        genome_bytes=m.group(2) if m else "",
                        n_seqs=m.group(3) if m else "",
                        total_bases=m.group(4) if m else "",
                        miniprot_chunks=chunk.group(1) if chunk else "1"))
    write_csv(OUT / "results/genome_inventory_30species.csv", inv)
