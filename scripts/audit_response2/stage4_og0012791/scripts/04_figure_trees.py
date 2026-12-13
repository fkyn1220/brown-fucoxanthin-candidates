#!/usr/bin/env python3
"""Plot OG0012791 trees reusing stage2 plot_tree.py."""
import subprocess, sys
from pathlib import Path
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage4_og0012791"
PLOT = BASE / 'audit_response/stage2_phylogeny/scripts/plot_tree.py'
subprocess.run([sys.executable, str(PLOT),
                str(OUT / 'results/OG0012791_domain.treefile'),
                str(OUT / 'figures/fig_OG0012791_domain_tree'),
                'OG0012791 AKR domain tree (57 taxa, LG+G4, UFBoot)',
                'CAND (red) = reconstructed brown 5 spp (Ectocarpus sp. identical, '
                'dropped) + Schizocladia; exact candidate split UFBoot 100. '
                'PARA = nearest DIAMOND paralogs B17+Schizocladia (240,009 proteins); '
                'REF (purple) = characterised AKRs. PF00248 domain-trimmed, MAFFT, '
                '>50% gap columns removed (317 aa).'], check=True)
subprocess.run([sys.executable, str(PLOT),
                str(OUT / 'results/OG0012791.treefile'),
                str(OUT / 'figures/fig_OG0012791_full_tree'),
                'OG0012791 full-length tree (58 taxa, LG+G4, UFBoot)',
                'Full-length reconstructed sequences; exact candidate split UFBoot 100. '
                'See domain tree for main figure.'], check=True)
