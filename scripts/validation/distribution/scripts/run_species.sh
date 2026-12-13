#!/bin/bash
# Usage: run_species.sh SPECIES ACCESSION
# Resumable: skips download if genome present, skips miniprot sets already done.
# Deletes genome FASTA after all searches complete (results kept).
set -u
SP=$1; ACC=$2
BASE=$HOME/workspace/carotenoid-brown-fucoxanthin/validation/distribution
MINIPROT=$HOME/workspace/carotenoid-brown-fucoxanthin/tools/env-miniprot/bin/miniprot
DATASETS=$HOME/workspace/carotenoid-crustacean-astaxanthin/env/bin/datasets
GDIR=$BASE/genomes_tmp/$SP
mkdir -p "$GDIR" "$BASE/results"
LOG=$BASE/results/${SP}.log
echo "[$(date -Is)] start $SP $ACC" >> "$LOG"

GENOME=$(ls "$GDIR"/*.fna 2>/dev/null | head -1)
if [ -z "$GENOME" ]; then
  if [ -f "$BASE/results/${SP}_done.txt" ]; then echo "already done, genome deleted" >> "$LOG"; exit 0; fi
  cd "$GDIR" || exit 1
  rm -f ncbi_dataset.zip
  $DATASETS download genome accession "$ACC" --include genome --filename ncbi_dataset.zip >> "$LOG" 2>&1
  if [ ! -s ncbi_dataset.zip ]; then echo "DOWNLOAD FAILED $SP $ACC" >> "$LOG"; exit 1; fi
  unzip -o -q ncbi_dataset.zip >> "$LOG" 2>&1
  FNA=$(find ncbi_dataset -name "*.fna" | head -1)
  if [ -z "$FNA" ]; then echo "NO FNA in zip $SP" >> "$LOG"; exit 1; fi
  mv "$FNA" "$GDIR/${SP}.fna"
  rm -rf ncbi_dataset ncbi_dataset.zip README.md md5sum.txt
  GENOME=$GDIR/${SP}.fna
fi
echo "genome: $GENOME $(stat -c%s "$GENOME") bytes, $(grep -c '^>' "$GENOME") seqs" >> "$LOG"

for SET in OG0010211 OG0012280 positive_control; do
  OUT=$BASE/results/${SP}_${SET}.paf
  if [ -s "$OUT" ] && [ -f "$BASE/results/${SP}_${SET}.ok" ]; then
    echo "skip $SET (done)" >> "$LOG"; continue
  fi
  $MINIPROT -t 4 --outs=0.5 --outc=0.05 -p 0.5 --trans \
    "$GENOME" "$BASE/queries/${SET}_queries.faa" \
    > "$OUT" 2> "$BASE/results/${SP}_${SET}.miniprot.log"
  RC=$?
  echo "miniprot $SET rc=$RC lines=$(wc -l < "$OUT")" >> "$LOG"
  if [ $RC -ne 0 ]; then echo "MINIPROT FAILED $SP $SET" >> "$LOG"; exit 1; fi
  touch "$BASE/results/${SP}_${SET}.ok"
done

# all searches done -> delete genome FASTA (per task), keep results
rm -f "$GENOME"
echo "[$(date -Is)] done $SP, genome deleted" >> "$LOG"
touch "$BASE/results/${SP}_done.txt"
