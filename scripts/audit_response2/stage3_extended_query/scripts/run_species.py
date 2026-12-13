#!/usr/bin/env python3
"""Stage3 extended-query genome-direct re-search, per species (resumable).

For each species in scripts/species.tsv:
  genome: orthogroups/genomes_neg/<accession>.fna if retained locally (10 spp.),
          else NCBI Datasets download of the SAME accession, deleted after search.
  miniprot 0.18-r281 -t 2 --outs=0.5 --outc=0.05 -p 0.5 --trans
          queries_all.faa = OLD 6 (272-276aa) + EXT 6 (364-408aa) + SCHIZO 1 (489aa)
          (genomes >150 Mb chunked by contig into <=150 Mb pieces for memory;
           PAFs concatenated; chunking recorded in log)
  tblastn 2.17.0+ representative queries (Ectocarpus OLD/EXT + Schizocladia),
          -evalue 10 -max_target_seqs 10000 -max_hsps 20, for bitscore/E-value
          (miniprot PAF carries AS score only, no bitscore/E-value).
          Best-HSP bits alone cannot see the N-terminal extension in spliced
          genomes (HSPs split at introns), so parse_results.py also aggregates
          non-overlapping-query HSPs at the best locus (summed bits, union qcov).
Usage: run_species.py [KEY ...]   (default: all 30, species.tsv order)
"""
import csv, os, shutil, subprocess, sys, time
from datetime import datetime
from pathlib import Path

HOME = Path.home()
BASE = HOME / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage3_extended_query"
MINIPROT = BASE / "tools/env-miniprot/bin/miniprot"
TBLASTN = BASE / "tools/env-ortho25/bin/tblastn"
MAKEBLASTDB = BASE / "tools/env-ortho25/bin/makeblastdb"
DATASETS = HOME / "workspace/carotenoid-crustacean-astaxanthin/env/bin/datasets"
CHUNK_LIMIT = 150_000_000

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
    """Split by contig into <=CHUNK_LIMIT pieces; a single larger contig stays whole."""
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
    paf, tbl = res / f"{key}.miniprot.paf", res / f"{key}.tblastn_rep.tsv"
    if (res / f"{key}.ok").exists() and paf.exists() and tbl.exists():
        print(f"skip {key} (done)"); return True
    logfh = open(res / f"{key}.log", "a")
    local = BASE / "orthogroups/genomes_neg" / f"{acc}.fna"
    gdir = OUT / "genomes_tmp" / key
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

        # --- miniprot (chunked if large) ---
        t0 = time.time()
        if genome.stat().st_size > CHUNK_LIMIT:
            chunks = chunk_genome(genome, gdir / "chunks")
            log(f"{key} miniprot chunked into {len(chunks)} chunks (<=150Mb by contig)", logfh)
        else:
            chunks = [genome]
        with open(paf, "w") as out:
            for i, chunk in enumerate(chunks, 1):
                r = subprocess.run([str(MINIPROT), "-t", "2", "--outs=0.5", "--outc=0.05",
                                    "-p", "0.5", "--trans", str(chunk),
                                    str(OUT / "seqs/queries_all.faa")],
                                   stdout=out, stderr=subprocess.PIPE, text=True)
                logfh.write(f"--- miniprot chunk {i}/{len(chunks)} rc={r.returncode}\n{r.stderr}")
                if r.returncode != 0:
                    log(f"MINIPROT FAILED {key} chunk {i}", logfh); return False
        log(f"{key} miniprot done {time.time()-t0:.1f}s paf_lines={sum(1 for _ in open(paf))}", logfh)
        if gdir.joinpath("chunks").exists():
            shutil.rmtree(gdir / "chunks")

        # --- tblastn representative (bitscore / E-value) ---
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

def main():
    rows = list(csv.DictReader(open(OUT / "scripts/species.tsv"), delimiter="\t"))
    keys = sys.argv[1:]
    if keys:
        by_key = {r["key"]: r for r in rows}
        missing = set(keys) - set(by_key)
        if missing: print("unknown keys:", missing); return 1
        rows = [by_key[k] for k in keys]  # respect argument order
    ok = [run_species(r) for r in rows]
    print(f"completed {sum(ok)}/{len(rows)}")
    return 0 if all(ok) else 1

if __name__ == "__main__":
    sys.exit(main())
