#!/usr/bin/env python3
"""Plot OG0010111 trees reusing audit_response/stage2_phylogeny plot_tree.py.
Titles/notes are filled from results/tree_analysis_*.txt by hand after
03_analyze_tree.py runs; edit NOTES below to match measured supports."""
import subprocess, sys
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "competitor_phylogeny/og0010111"
PLOT = BASE / 'audit_response/stage2_phylogeny/scripts/plot_tree.py'

FULL_TITLE = 'OG0010111 CYP full-length tree (88 taxa, LG+G4, UFBoot)'
FULL_NOTE = ('CAND (red) = reconstructed brown 5 spp (Ectocarpus sp. identical, '
             'dropped) + Schizocladia CAM9902727.1; exact candidate split '
             'UFBoot 100, sister = eustigmatophyte pair (Microchloropsis + '
             'Nannochloropsis, non-producer controls). PARA = nearest DIAMOND '
             'paralogs B17+Schizocladia (240,009 proteins). REF (purple) = '
             'characterised CYPs. MAFFT, >50% gap columns removed (480 aa).')
DOMAIN_TITLE = 'OG0010111 CYP PF00067 domain tree (88 taxa, LG+G4, UFBoot)'
DOMAIN_NOTE = ('PF00067 domain-trimmed version (413 aa after trimming); '
               'exact candidate split UFBoot 100, same sister pair as '
               'full-length tree.')

if __name__ == '__main__':
    for tree, fig, title, note in [
            ('OG0010111.treefile', 'fig_OG0010111_full_tree', FULL_TITLE, FULL_NOTE),
            ('OG0010111_domain.treefile', 'fig_OG0010111_domain_tree', DOMAIN_TITLE, DOMAIN_NOTE)]:
        subprocess.run([sys.executable, str(PLOT),
                        str(OUT / 'results' / tree),
                        str(OUT / 'figures' / fig), title, note], check=True)
        print('plotted', fig)
