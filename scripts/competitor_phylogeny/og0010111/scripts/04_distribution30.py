#!/usr/bin/env python3
"""OG0010111 30-species genome-direct distribution search.

Same design/criteria as audit_response2/stage3_extended_query (OG0010211):
- Species/accessions: stage3 scripts/species.tsv verbatim (30 spp).
- Genome: orthogroups/genomes_neg/<accession>.fna if retained (10 spp),
  else NCBI Datasets download of SAME accession, deleted after search.
  Genomes >150 Mb chunked by contig into <=150 Mb pieces for miniprot.
- Queries: reconstructed brown 6 spp (538-548aa, stage2) + Schizocladia
  CAM9902727.1 (540aa). Query set label RECON (brown) / SCHIZO.
- miniprot 0.18 -t 2 --outs=0.5 --outc=0.05 -p 0.5 --trans (stage3 identical).
- Verdict: present identity>=0.30 & coverage>=0.50;
  weak_undetectable coverage>=0.20 & identity>=0.25 (not present);
  absent otherwise ("no detectable homolog found", not proof of absence).
  identity = PAF matches/alignment block length; coverage = query coverage;
  best hit = max(coverage*identity) over all 7 queries (and per set).
- tblastn representative queries (Ectocarpus recon 538aa, Undaria recon
  548aa = absence-check representative, Schizocladia 540aa),
  -evalue 10 -max_target_seqs 10000 -max_hsps 20, for bitscore/E-value only.
- Copy number: distinct present loci = greedy non-overlapping target
  intervals among present hits (same contig/strand overlap <50% of shorter).
Usage: 04_distribution30.py [KEY ...]  (default all 30; resumable via .ok)
       04_distribution30.py --parse   (build distribution_30species.csv)
"""
import csv, shutil, subprocess, sys, time
from datetime import datetime
from pathlib import Path

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "competitor_phylogeny/og0010111"
S2 = BASE / "audit_response2/stage2_background14"
SPECIES_TSV = BASE / "audit_response2/stage3_extended_query/scripts/species.tsv"
MINIPROT = BASE / "tools/env-miniprot/bin/miniprot"
TBLASTN = BASE / "tools/env-ortho25/bin/tblastn"
MAKEBLASTDB = BASE / "tools/env-ortho25/bin/makeblastdb"
DATASETS = Path.home() / "workspace/carotenoid-crustacean-astaxanthin/env/bin/datasets"
CHUNK_LIMIT = 150_000_000
BROWN = ['Ectocarpus_siliculosus','Ectocarpus_sp','Saccharina_japonica',
         'Saccharina_sculpera','Sargassum_hemiphyllum','Undaria_pinnatifida']

def read_fa(p):
    d, n = {}, None
    for l in open(p):
        if l.startswith('>'): n = l[1:].split()[0]; d[n] = ''
        elif n: d[n] += l.strip()
    return d

def build_queries():
    recon = read_fa(S2 / 'seqs/reconstructed_brown.faa')
    cand = {}
    for k, v in recon.items():
        og, member, _ = k.split('|')
        if og == 'OG0010111':
            sp = next(s for s in BROWN if member.startswith(s + '__'))
            cand[sp] = v
    sch = [v for k, v in read_fa(S2 / 'seqs/schizocladia_best_hits.faa').items()
           if k.startswith('OG0010111|')][0]
    (OUT / 'seqs').mkdir(parents=True, exist_ok=True)
    with open(OUT / 'seqs/queries_distribution.faa', 'w') as f:
        for sp in BROWN:
            f.write(f'>RECON|{sp}\n{cand[sp]}\n')
        f.write(f'>SCHIZO|Schizocladia_ischiensis_CAM9902727.1\n{sch}\n')
    with open(OUT / 'seqs/queries_representative.faa', 'w') as f:
        f.write(f">REP|Ectocarpus_siliculosus\n{cand['Ectocarpus_siliculosus']}\n")
        f.write(f">REP|Undaria_pinnatifida\n{cand['Undaria_pinnatifida']}\n")
        f.write(f">REP|Schizocladia_ischiensis_CAM9902727.1\n{sch}\n")
    print('queries', {sp: len(cand[sp]) for sp in BROWN}, 'schizo', len(sch))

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
    res = OUT / "results" / "distribution30"; res.mkdir(parents=True, exist_ok=True)
    paf, tbl = res / f"{key}.miniprot.paf", res / f"{key}.tblastn_rep.tsv"
    if (res / f"{key}.ok").exists() and paf.exists() and tbl.exists():
        print(f"skip {key} (done)"); return True
    logfh = open(res / f"{key}.log", "a")
    local = BASE / "orthogroups/genomes_neg" / f"{acc}.fna"
    gdir = OUT / "scratch" / "genomes_tmp" / key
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
            log(f"{key} miniprot chunked into {len(chunks)} chunks", logfh)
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
        (res / f"{key}.ok").touch()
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
    for line in open(path):
        if line.startswith("##STA"):
            if hits: hits[-1]["translated_len"] = len(line[5:].strip())
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 12: continue
        ql, qs, qe = int(f[1]), int(f[2]), int(f[3])
        match, aln = int(f[9]), int(f[10])
        tags = {x.split(":")[0]: x.split(":")[-1] for x in f[12:] if ":" in x}
        hits.append(dict(query=f[0], qlen=ql, qstart=qs, qend=qe,
                         coverage=(qe-qs)/ql, identity=match/aln if aln else 0.0,
                         strand=f[4], contig=f[5], tstart=int(f[7]), tend=int(f[8]),
                         AS=int(tags.get("AS", 0) or 0), fs=tags.get("fs", ""),
                         st=tags.get("st", ""), translated_len=""))
    return hits

def distinct_present_loci(hits):
    pres = [h for h in hits if classify(h["coverage"], h["identity"]) == "present"]
    pres.sort(key=lambda h: -h["coverage"] * h["identity"])
    kept = []
    for h in pres:
        dup = False
        for k in kept:
            if h["contig"] == k["contig"] and h["strand"] == k["strand"]:
                ov = max(0, min(h["tend"], k["tend"]) - max(h["tstart"], k["tstart"]))
                if ov >= 0.5 * min(h["tend"]-h["tstart"], k["tend"]-k["tstart"]):
                    dup = True; break
        if not dup:
            kept.append(h)
    return kept

def parse_all():
    rows = list(csv.DictReader(open(SPECIES_TSV), delimiter="\t"))
    res = OUT / "results" / "distribution30"
    out_rows, all_hits = [], []
    for row in rows:
        key = row["key"]
        hits = parse_paf(res / f"{key}.miniprot.paf")
        for h in hits:
            all_hits.append(dict(species=row["species"], key=key, **h,
                                 verdict=classify(h["coverage"], h["identity"])))
        best = max(hits, key=lambda h: h["coverage"] * h["identity"]) if hits else None
        loci = distinct_present_loci(hits)
        # tblastn best HSP per representative query
        tbl_best = {}
        tbl_path = res / f"{key}.tblastn_rep.tsv"
        if tbl_path.exists():
            for line in open(tbl_path):
                f = line.rstrip("\n").split("\t")
                if len(f) < 15: continue
                q = f[0]
                rec = dict(pident=float(f[2]), evalue=float(f[10]), bits=float(f[11]),
                           contig=f[1].split("|")[-2] if "|" in f[1] else f[1])
                if q not in tbl_best or rec["bits"] > tbl_best[q]["bits"]:
                    tbl_best[q] = rec
        tbl_overall = max(tbl_best.values(), key=lambda r: r["bits"]) if tbl_best else None
        verdict = classify(best["coverage"], best["identity"]) if best else "absent"
        out_rows.append(dict(
            species=row["species"], key=key, layer=row["layer"], set30=row["set"],
            accession=row["accession"], verdict=verdict,
            n_miniprot_hits=len(hits), n_present_loci=len(loci),
            best_query=best["query"] if best else "",
            best_coverage=round(best["coverage"], 4) if best else "",
            best_identity=round(best["identity"], 4) if best else "",
            best_AS=best["AS"] if best else "",
            best_locus=(f"{best['contig']}:{best['tstart']}-{best['tend']}({best['strand']})"
                        if best else ""),
            best_qrange=(f"{best['qstart']}-{best['qend']}/{best['qlen']}" if best else ""),
            best_fs=best["fs"] if best else "", best_st=best["st"] if best else "",
            second_locus_query=loci[1]["query"] if len(loci) > 1 else "",
            second_locus_coverage=round(loci[1]["coverage"], 4) if len(loci) > 1 else "",
            second_locus_identity=round(loci[1]["identity"], 4) if len(loci) > 1 else "",
            tblastn_best_bits=tbl_overall["bits"] if tbl_overall else "",
            tblastn_best_evalue=tbl_overall["evalue"] if tbl_overall else "",
            tblastn_best_pident=tbl_overall["pident"] if tbl_overall else "",
            tblastn_best_contig=tbl_overall["contig"] if tbl_overall else ""))
        print(key, verdict, 'hits', len(hits), 'present_loci', len(loci),
              'best', (best["query"], round(best["coverage"],3), round(best["identity"],3)) if best else None,
              'tbl_bits', tbl_overall["bits"] if tbl_overall else None)
    with open(OUT / "results/distribution_30species.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys())); w.writeheader(); w.writerows(out_rows)
    with open(OUT / "results/distribution30_all_hits_miniprot.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_hits[0].keys())); w.writeheader(); w.writerows(all_hits)
    from collections import Counter
    print(Counter(r["verdict"] for r in out_rows))

def main():
    build_queries()
    if "--parse" in sys.argv:
        parse_all(); return 0
    rows = list(csv.DictReader(open(SPECIES_TSV), delimiter="\t"))
    keys = [a for a in sys.argv[1:] if not a.startswith("-")]
    if keys:
        by_key = {r["key"]: r for r in rows}
        rows = [by_key[k] for k in keys]
    ok = [run_species(r) for r in rows]
    print(f"completed {sum(ok)}/{len(rows)}")
    return 0 if all(ok) else 1

if __name__ == "__main__":
    sys.exit(main())
