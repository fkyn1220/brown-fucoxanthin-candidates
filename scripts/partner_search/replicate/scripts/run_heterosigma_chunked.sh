#!/bin/bash
# Heterosigma 1.18Gb genome OOMs miniprot indexing whole; split by contig into ~200Mb chunks.
set -u
BASE=$HOME/workspace/carotenoid-brown-fucoxanthin/partner_search/replicate
MINIPROT=$HOME/workspace/carotenoid-brown-fucoxanthin/tools/env-miniprot/bin/miniprot
GDIR=$BASE/genomes_tmp/Heterosigma_akashiwo
GENOME=$GDIR/Heterosigma_akashiwo.fna
LOG=$BASE/results/Heterosigma_akashiwo.log
mkdir -p $GDIR/chunks
python3 - "$GENOME" "$GDIR/chunks" << 'PY'
import sys,os
genome,outdir=sys.argv[1],sys.argv[2]
chunk=0; size=0; out=None; limit=200_000_000
for line in open(genome):
    if line.startswith(">"):
        if out is None or size>=limit:
            if out: out.close()
            chunk+=1; size=0; out=open(f"{outdir}/chunk{chunk:02d}.fna","w")
    out.write(line); size+=len(line)
if out: out.close()
print("chunks",chunk)
PY
echo "[$(date -Is)] chunked miniprot start" >> "$LOG"
> $BASE/results/Heterosigma_akashiwo_all.paf.tmp
for chunk in $GDIR/chunks/chunk*.fna; do
  name=$(basename $chunk .fna)
  out=$BASE/results/Heterosigma_akashiwo_${name}.paf
  if [ -s "$out" ] && [ -f "$out.ok" ]; then echo "skip $name" >> "$LOG";
  else
    $MINIPROT -t 2 --outs=0.5 --outc=0.05 -p 0.5 --trans "$chunk" "$BASE/queries/all_queries.faa" > "$out" 2> "$BASE/results/Heterosigma_akashiwo_${name}.miniprot.log"
    rc=$?; echo "chunk $name rc=$rc lines=$(wc -l < $out)" >> "$LOG"
    if [ $rc -ne 0 ]; then echo "CHUNK FAILED $name" >> "$LOG"; exit 1; fi
    touch "$out.ok"
  fi
  cat "$out" >> $BASE/results/Heterosigma_akashiwo_all.paf.tmp
done
mv $BASE/results/Heterosigma_akashiwo_all.paf.tmp $BASE/results/Heterosigma_akashiwo_all.paf
touch $BASE/results/Heterosigma_akashiwo_all.ok
rm -rf $GDIR/chunks "$GENOME"
echo "[$(date -Is)] done Heterosigma_akashiwo chunked, genome deleted" >> "$LOG"
touch $BASE/results/Heterosigma_akashiwo_done.txt
