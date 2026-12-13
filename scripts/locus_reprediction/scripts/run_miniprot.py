import csv, subprocess
from pathlib import Path
base=Path.home()/"workspace/carotenoid-brown-fucoxanthin"
mp=base/"tools/env-miniprot/bin/miniprot"
rows=list(csv.DictReader(open(base/'locus_reprediction/results/loci.csv')))
outdir=base/'locus_reprediction/results/miniprot'; outdir.mkdir(exist_ok=True)
for r in rows:
    out=outdir/f"{r['og']}_{r['member']}.gff"
    if out.exists() and out.stat().st_size>0: continue
    cmd=[str(mp),'-t','4','--gff','-N','5','--outs=0.5',str(base/f"locus_reprediction/genome_regions/{r['region_file']}"),str(base/f"locus_reprediction/seqs/{r['og']}_members.faa")]
    res=subprocess.run(cmd,capture_output=True,text=True)
    out.write_text(res.stdout)
    print(r['og'],r['member'],len(res.stdout.splitlines()),res.stderr.strip()[-200:])
