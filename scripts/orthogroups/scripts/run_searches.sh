#!/bin/bash
# Resumable all-vs-all DIAMOND searches in OrthoFinder WorkingDirectory format.
# Skips completed (gzip-valid) Blast{i}_{j}.txt.gz files.
set -u
WD=$(ls -d ~/workspace/carotenoid-brown-fucoxanthin/orthogroups/orthofinder_out/Results_*/WorkingDirectory)
DIAMOND=~/workspace/carotenoid-brown-fucoxanthin/tools/env-ortho25/bin/diamond
cd "$WD" || exit 1
echo "WD=$WD $(date)"
for i in $(seq 0 16); do
  for j in $(seq 0 16); do
    out="Blast${i}_${j}.txt.gz"
    if [ -s "$out" ] && gzip -t "$out" 2>/dev/null; then
      echo "skip $out"; continue
    fi
    rm -f "$out" "Blast${i}_${j}.txt"
    echo "run $i vs $j $(date +%H:%M:%S)"
    "$DIAMOND" blastp --ignore-warnings -d "diamondDBSpecies${j}" -q "Species${i}.fa" \
      -o "Blast${i}_${j}.txt" --more-sensitive -p 4 --quiet -e 0.001 --compress 1
    # --compress 1 writes .gz directly in newer diamond; handle both
    if [ -f "Blast${i}_${j}.txt" ]; then gzip -f "Blast${i}_${j}.txt"; fi
  done
done
echo "ALL_SEARCHES_DONE $(date)"
ls Blast*.txt.gz | wc -l
