#!/bin/bash
# MMseqs2 all-vs-all (resumable: mmseqs tmp checkpointing), then convertalis.
set -eu
cd ~/workspace/carotenoid-brown-fucoxanthin/orthogroups/results
MM=~/workspace/carotenoid-brown-fucoxanthin/tools/env-predict/bin/mmseqs
if [ ! -f mmseqs_db.dbtype ]; then
  "$MM" createdb all_proteins.faa mmseqs_db
fi
# sensitivity 5.7 (BLAST-class; 7.5 too slow under CPU cap, absence verified by genome blastx); max-seqs 50 (OrthoFinder/DIAMOND default cap is 25)
"$MM" search mmseqs_db mmseqs_db mmseqs_aln mmseqs_tmp -s 5.7 --max-seqs 50 -e 0.001 --threads 4
"$MM" convertalis mmseqs_db mmseqs_db mmseqs_aln mmseqs_aln.tsv \
  --format-output query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits --threads 4
echo MMSEQS_DONE
wc -l mmseqs_aln.tsv
