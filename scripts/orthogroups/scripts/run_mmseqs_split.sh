#!/bin/bash
set -u
cd ~/workspace/carotenoid-brown-fucoxanthin/orthogroups/results
MM=~/workspace/carotenoid-brown-fucoxanthin/tools/env-predict/bin/mmseqs
mkdir -p per_species
for fa in ../input_fasta/*.faa; do
  sp=$(basename "$fa" .faa)
  out="per_species/${sp}.tsv"
  if [ -s "$out" ]; then echo "skip $sp"; continue; fi
  echo "=== $sp $(date) ==="
  rm -rf "per_species/${sp}_tmp" "per_species/${sp}_db"* "per_species/${sp}_aln"*
  "$MM" createdb "$fa" "per_species/${sp}_db" -v 1 || exit 1
  "$MM" search "per_species/${sp}_db" mmseqs_db "per_species/${sp}_aln" "per_species/${sp}_tmp" -s 5.7 --max-seqs 50 -e 0.001 --threads 4 -v 1 || exit 1
  "$MM" convertalis "per_species/${sp}_db" mmseqs_db "per_species/${sp}_aln" "${out}.tmp" --format-output query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits --threads 4 -v 1 || exit 1
  mv "${out}.tmp" "$out"
  rm -rf "per_species/${sp}_tmp" "per_species/${sp}_db"* "per_species/${sp}_aln"*
  wc -l "$out"
done
cat per_species/*.tsv > mmseqs_aln.tsv
echo ALL_SPECIES_DONE
wc -l mmseqs_aln.tsv
