#!/usr/bin/env python3
"""OG0012461 30-species genome-direct distribution (same criteria as candidates).

Mirrors audit_response2/stage3_extended_query (OG0010211 EXT) and the candidate
30-species distribution: miniprot 0.18 -t 2 --outs=0.5 --outc=0.05 -p 0.5 --trans
against each of the same 30 genomes (same accessions, scripts/species30.tsv
copied verbatim from stage3). Genomes retained in orthogroups/genomes_neg
(10 spp.) used as-is; others re-downloaded via NCBI Datasets (same accession)
and deleted after search. Genomes >150 Mb chunked by contig (<=150 Mb).

Queries (seqs/queries_distribution.faa, built here):
  RECON|<species>  reconstructed brown sequences, stage2_background14
                   (Ectocarpus siliculosus/sp. 356 aa - contig-end truncated,
                    Saccharina japonica 496, Sargassum hemiphyllum 507,
                    Undaria pinnatifida 497; S. sculpera has no member)
  SCHIZO|Schizocladia_ischiensis  CAM9935580.1 annotation, 531 aa (auxiliary)
Verdict (identical thresholds to stage3/candidates):
  present            identity >= 0.30 and coverage >= 0.50
  weak_undetectable  coverage >= 0.20 and identity >= 0.25 (not present)
  absent             otherwise / no hit
  identity = PAF matches / alignment block length; coverage = (qend-qstart)/qlen
  best hit per query set = max(coverage*identity)
Sets reported: RECON (5 queries), RECON_FULL (only 496-507 aa queries,
sensitivity to the truncated Ectocarpus queries), SCHIZO (auxiliary).
tblastn representative query RECON|Sargassum_hemiphyllum (507 aa) supplies
best-HSP and locus-aggregated bitscore/E-value; not used for the verdict
(PF00487 family HSPs occur in negative species).

Usage: 01_distribution30.py [KEY ...]   (default all 30; resumable via .ok)
       01_distribution30.py --parse     (write distribution30.csv etc.)
"""
import csv, shutil, subprocess, sys, time
from datetime import datetime
from pathlib import Path

HOME = Path.home()
BASE = HOME / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "competitor_phylogeny/og0012461"
MINIPROT = BASE / "tools/env-miniprot/bin/miniprot"
TBLASTN = BASE / "tools/env-ortho25/bin/tblastn"
MAKEBLASTDB = BASE / "tools/env-ortho25/bin/makeblastdb"
DATASETS = HOME / "workspace/carotenoid-crustacean-astaxanthin/env/bin/datasets"
CHUNK_LIMIT = 150_000_000
BROWN = ['Ectocarpus_siliculosus', 'Ectocarpus_sp', 'Saccharina_japonica',
         'Sargassum_hemiphyllum', 'Undaria_pinnatifida']

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif n: d[n] += l.strip()
    return d

def build_queries():
    recon = read_fa(BASE / "audit_response2/stage2_background14/seqs/reconstructed_brown.faa")
    sch = read_fa(BASE / "audit_response2/stage2_background14/seqs/schizocladia_best_hits.faa")
    rows = []
    with open(OUT / "seqs/queries_distribution.faa", "w") as f:
        for k, v in recon.items():
            if not k.startswith("OG0012461|"): continue
            member = k.split("|")[1]
            sp = next(s for s in BROWN if member.startswith(s + "__"))
            f.write(f">RECON|{sp}\n{v}\n")
            rows.append(dict(query=f"RECON|{sp}", length=len(v),
                             source=f"stage2_background14 reconstructed_brown.faa {k}"))
        for k, v in sch.items():
            if k.startswith("OG0012461|"):
                f.write(f">SCHIZO|Schizocladia_ischiensis\n{v}\n")
                rows.append(dict(query="SCHIZO|Schizocladia_ischiensis", length=len(v),
                                 source=f"stage2_background14 schizocladia_best_hits.faa {k}"))
    with open(OUT / "seqs/query_inventory.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    # representative tblastn query
    q = read_fa(OUT / "seqs/queries_distribution.faa")
    with open(OUT / "seqs/queries_representative.faa", "w") as f:
        f.write(f">RECON|Sargassum_hemiphyllum\n{q['RECON|Sargassum_hemiphyllum']}\n")
    print("queries", [(r["query"], r["length"]) for r in rows])

def log(msg, fh=None):
    line = f"[{datetime.now().astimezone().isoformat(timespec='seconds')}] {msg}"
    print(line, flush=True)
    if fh: fh.write(line + "\n"); fh.flush()

def genome_stats(path):
    n, bases = 0, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"): n += 1
            else: bases += len(line.strip())
    return n, bases

def chunk_genome(path, outdir):
    outdir.mkdir(parents=True, exist_ok=True)
    chunks, fh, size, idx = [], None, 0, 0
    with open(path) as src:
        for line in src:
            if line.startswith(">") and (fh is None or size >= CHUNK_LIMIT):
                if fh: fh.close()
                idx += 1; size = 0
                p = outdir / f"chunk{idx:02d}.fna"
                fh = open(p, "w"); chunks.append(p)
            fh.write(line); size += len(line)
    if fh: fh.close()
    return chunks

def run_species(row):
    key, acc = row["key"], row["accession"]
    res = OUT / "results"; res.mkdir(parents=True, exist_ok=True)
    paf, tbl = res / f"dist30_{key}.miniprot.paf", res / f"dist30_{key}.tblastn_rep.tsv"
    if (res / f"dist30_{key}.ok").exists() and paf.exists() and tbl.exists():
        print(f"skip {key} (done)"); return True
    logfh = open(res / f"dist30_{key}.log", "a")
    local = BASE / "orthogroups/genomes_neg" / f"{acc}.fna"
    gdir = OUT / "scratch" / key
    downloaded = False
    try:
        if local.exists():
            genome, source = local, f"local retained orthogroups/genomes_neg/{acc}.fna"
        else:
            gdir.mkdir(parents=True, exist_ok=True)
            genome = gdir / f"{key}.fna"
            if not genome.exists():
                log(f"{key} {acc} downloading via NCBI Datasets", logfh)
                zip_path = gdir / "ncbi_dataset.zip"
                r = subprocess.run([str(DATASETS), "download", "genome", "accession", acc,
                                    "--include", "genome", "--filename", str(zip_path)],
                                   capture_output=True, text=True)
                logfh.write(r.stdout[-2000:] + r.stderr[-2000:])
                if r.returncode != 0 or not zip_path.exists() or zip_path.stat().st_size == 0:
                    log(f"DOWNLOAD FAILED {key} {acc} rc={r.returncode}", logfh); return False
                subprocess.run(["unzip", "-o", "-q", str(zip_path), "-d", str(gdir)], check=True)
                fnas = sorted(gdir.rglob("*.fna"))
                if not fnas:
                    log(f"NO FNA {key} {acc}", logfh); return False
                shutil.move(str(fnas[0]), str(genome))
                shutil.rmtree(gdir / "ncbi_dataset", ignore_errors=True)
                zip_path.unlink(missing_ok=True)
                for extra in ("README.md", "md5sum.txt"):
                    (gdir / extra).unlink(missing_ok=True)
            source = f"NCBI Datasets download {acc} (deleted after search)"
            downloaded = True
        nseq, bases = genome_stats(genome)
        log(f"{key} {acc} source={source} bytes={genome.stat().st_size} seqs={nseq} bases={bases}", logfh)
        t0 = time.time()
        chunks = chunk_genome(genome, gdir / "chunks") if genome.stat().st_size > CHUNK_LIMIT else [genome]
        if len(chunks) > 1:
            log(f"{key} miniprot chunked into {len(chunks)} chunks (<=150Mb by contig)", logfh)
        with open(paf, "w") as out:
            for i, chunk in enumerate(chunks, 1):
                r = subprocess.run([str(MINIPROT), "-t", "2", "--outs=0.5", "--outc=0.05",
                                    "-p", "0.5", "--trans", str(chunk),
                                    str(OUT / "seqs/queries_distribution.faa")],
                                   stdout=out, stderr=subprocess.PIPE, text=True)
                logfh.write(f"--- miniprot chunk {i}/{len(chunks)} rc={r.returncode}\n{r.stderr}")
                if r.returncode != 0:
                    log(f"MINIPROT FAILED {key} chunk {i}", logfh); return False
        log(f"{key} miniprot done {time.time()-t0:.1f}s paf_lines={sum(1 for _ in open(paf))}", logfh)
        if (gdir / "chunks").exists():
            shutil.rmtree(gdir / "chunks")
        t0 = time.time()
        dbdir = gdir / "blastdb"; dbdir.mkdir(parents=True, exist_ok=True)
        r = subprocess.run([str(MAKEBLASTDB), "-in", str(genome), "-dbtype", "nucl",
                            "-out", str(dbdir / "db"), "-parse_seqids"],
                           capture_output=True, text=True)
        if r.returncode != 0:
            log(f"MAKEBLASTDB FAILED {key}: {r.stderr[-500:]}", logfh); return False
        with open(tbl, "w") as out:
            r = subprocess.run([str(TBLASTN), "-query", str(OUT / "seqs/queries_representative.faa"),
                                "-db", str(dbdir / "db"), "-evalue", "10", "-num_threads", "2",
                                "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen frames",
                                "-max_target_seqs", "10000", "-max_hsps", "20"],
                               stdout=out, stderr=subprocess.PIPE, text=True)
        logfh.write(f"--- tblastn rc={r.returncode}\n{r.stderr}")
        if r.returncode != 0:
            log(f"TBLASTN FAILED {key}", logfh); return False
        log(f"{key} tblastn done {time.time()-t0:.1f}s rows={sum(1 for _ in open(tbl))}", logfh)
        shutil.rmtree(dbdir, ignore_errors=True)
        if downloaded:
            genome.unlink(missing_ok=True)
            log(f"{key} downloaded genome deleted", logfh)
        (res / f"dist30_{key}.ok").touch()
        log(f"{key} DONE", logfh)
        return True
    finally:
        logfh.close()

def classify(cov, ident):
    if cov >= 0.50 and ident >= 0.30: return "present"
    if cov >= 0.20 and ident >= 0.25: return "weak_undetectable"
    return "absent"

def parse_paf(path):
    hits = []
    if not path.exists(): return hits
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
                         coverage=(qe - qs) / ql, identity=match / aln if aln else 0.0,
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
        rows.append(dict(query=f[0], contig=f[1].split("|")[-2] if "|" in f[1] else f[1],
                         pident=float(f[2]), length=int(f[3]), qstart=int(f[6]), qend=int(f[7]),
                         sstart=int(f[8]), send=int(f[9]), evalue=float(f[10]),
                         bitscore=float(f[11]), qlen=int(f[12])))
    return rows

def tblastn_locus_aggregate(rows):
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

def parse_all():
    species = list(csv.DictReader(open(OUT / "scripts/species30.tsv"), delimiter="\t"))
    all_hits, rows = [], []
    for sp in species:
        key = sp["key"]
        hits = parse_paf(OUT / "results" / f"dist30_{key}.miniprot.paf")
        for h in hits:
            all_hits.append(dict(species=sp["species"], key=key, accession=sp["accession"],
                                 query_set=h["query_set"], query=h["query"], query_len=h["qlen"],
                                 qstart=h["qstart"], qend=h["qend"],
                                 coverage=round(h["coverage"], 4), identity=round(h["identity"], 4),
                                 contig=h["contig"], tstart=h["tstart"], tend=h["tend"],
                                 strand=h["strand"], AS=h["AS"], frameshifts=h["fs"], stops=h["st"],
                                 translated_len=len(h["translated"])))
        tbl = parse_tblastn(OUT / "results" / f"dist30_{key}.tblastn_rep.tsv")
        tb = max(tbl, key=lambda r: r["bitscore"], default=None)
        agg = tblastn_locus_aggregate(tbl)
        sets = {
            "RECON": [h for h in hits if h["query_set"] == "RECON"],
            "RECON_FULL": [h for h in hits if h["query"] in
                           ("RECON|Saccharina_japonica", "RECON|Sargassum_hemiphyllum",
                            "RECON|Undaria_pinnatifida")],
            "SCHIZO": [h for h in hits if h["query_set"] == "SCHIZO"],
        }
        row = dict(species=sp["species"], key=key, layer=sp["layer"], set30=sp["set"],
                   accession=sp["accession"])
        for name, gh in sets.items():
            best = max(gh, key=lambda h: h["coverage"] * h["identity"], default=None)
            row[f"{name}_verdict"] = classify(best["coverage"], best["identity"]) if best else "absent"
            row[f"{name}_n_hits"] = len(gh)
            row[f"{name}_best_query"] = best["query"] if best else ""
            row[f"{name}_best_coverage"] = round(best["coverage"], 4) if best else ""
            row[f"{name}_best_identity"] = round(best["identity"], 4) if best else ""
            row[f"{name}_best_AS"] = best["AS"] if best else ""
            row[f"{name}_best_locus"] = (f"{best['contig']}:{best['tstart']}-{best['tend']}({best['strand']})"
                                         if best else "")
            row[f"{name}_best_qrange"] = (f"{best['qstart']}-{best['qend']}/{best['qlen']}" if best else "")
            row[f"{name}_max_AS"] = max((h["AS"] for h in gh), default="")
        row["tblastn_rep_query"] = "RECON|Sargassum_hemiphyllum"
        row["tblastn_best_bits"] = tb["bitscore"] if tb else ""
        row["tblastn_best_evalue"] = tb["evalue"] if tb else ""
        row["tblastn_best_pident"] = tb["pident"] if tb else ""
        row["tblastn_best_locus"] = f"{tb['contig']}:{tb['sstart']}-{tb['send']}" if tb else ""
        row["tblastn_agg_sum_bits"] = agg["sum_bits"] if agg else ""
        row["tblastn_agg_n_hsps"] = agg["n_hsps"] if agg else ""
        row["tblastn_agg_union_qcov"] = agg["union_qcov"] if agg else ""
        row["tblastn_agg_locus"] = (f"{agg['contig']}:{agg['gstart']}-{agg['gend']}({agg['strand']})"
                                    if agg else "")
        rows.append(row)
    for path, data in [(OUT / "results/distribution30.csv", rows),
                       (OUT / "results/distribution30_all_hits.csv", all_hits)]:
        if data:
            with open(path, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(data[0].keys())); w.writeheader(); w.writerows(data)
            print(path.name, len(data))
    for name in ("RECON", "RECON_FULL", "SCHIZO"):
        from collections import Counter
        print(name, Counter(r[f"{name}_verdict"] for r in rows))
    for r in rows:
        print(r["key"], r["RECON_verdict"], r["RECON_best_coverage"], r["RECON_best_identity"],
              r["RECON_FULL_verdict"], r["SCHIZO_verdict"], r["tblastn_agg_sum_bits"])

def main():
    build_queries()
    if sys.argv[1:] == ["--parse"]:
        parse_all(); return 0
    rows = list(csv.DictReader(open(OUT / "scripts/species30.tsv"), delimiter="\t"))
    keys = sys.argv[1:]
    if keys:
        by_key = {r["key"]: r for r in rows}
        missing = set(keys) - set(by_key)
        if missing: print("unknown keys:", missing); return 1
        rows = [by_key[k] for k in keys]
    ok = [run_species(r) for r in rows]
    print(f"completed {sum(ok)}/{len(rows)}")
    return 0 if all(ok) else 1

if __name__ == "__main__":
    sys.exit(main())
