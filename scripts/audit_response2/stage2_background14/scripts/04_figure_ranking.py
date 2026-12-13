#!/usr/bin/env python3
"""Figure: uniform-reconstruction funnel + 16-OG criteria matrix."""
import csv
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage2_background14"
rows = list(csv.DictReader(open(OUT / 'results/ranking16_final.csv')))
funnel = list(csv.DictReader(open(OUT / 'results/funnel_final.csv')))
# old funnels (stage4 report): uniform OG-member / candidate-corrected only
old_uniform = [2948, 16, 13, 9, 3, 2, 0]
old_corrected = [2948, 16, 13, 9, 5, 4, 1]
new = [int(r['n_ogs']) for r in funnel]
labels = ['brown>=5\nneg 0/10', 'oxidoreductase\ndomain GA', 'low copy', 'length',
          'domain\ncompleteness', 'motif >=50%', 'absence clean\n(bits>=80: 0/10)']
# order rows by funnel stage then OG
stage_rank = {'absence_clean': 6, 'motif': 5, 'completeness': 4, 'length': 3,
              'low_copy': 2, 'domain': 1}
rows.sort(key=lambda r: (-stage_rank[r['funnel_stage_final']], r['orthogroup']))
crit = [('pass_low_copy', 'low\ncopy'), ('pass_length', 'length'),
        ('pass_completeness', 'complete'), ('pass_motif_corrected', 'motif*'),
        ('pass_absence_clean_recon', 'absence\nclean*')]
mat = np.array([[int(r[k]) for k, _ in crit] for r in rows], dtype=float)

fig, axes = plt.subplots(1, 2, figsize=(13, 7), gridspec_kw={'width_ratios': [1.15, 1]})
ax = axes[0]
x = np.arange(len(labels))
for vals, lab, mk in [(old_uniform, 'old: OG members (uniform)', 'o'),
                      (old_corrected, 'old: candidates corrected only', 's'),
                      (new, 'new: all 16 reconstructed, motif/absence corrected', 'D')]:
    ax.plot(x, vals, marker=mk, label=lab, lw=2)
    for xi, v in zip(x[1:], vals[1:]):
        ax.annotate(str(v), (xi, v), textcoords='offset points', xytext=(0, 7),
                    ha='center', fontsize=8)
ax.set_yscale('log'); ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel('OGs remaining (log scale)'); ax.legend(fontsize=8, loc='lower left')
ax.set_title('Background funnel: asymmetry removed', loc='left', fontsize=11)
ax.grid(alpha=0.3)

ax = axes[1]
ax.imshow(mat, cmap=plt.cm.RdYlGn, vmin=0, vmax=1, aspect='auto')
ax.set_xticks(range(len(crit))); ax.set_xticklabels([c[1] for c in crit], fontsize=8)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([f"{r['orthogroup']} {r['primary_family_recon']} "
                    f"({r['n_brown']}/6)" for r in rows], fontsize=8)
for i, r in enumerate(rows):
    for j, (k, _) in enumerate(crit):
        ax.text(j, i, 'PASS' if int(r[k]) else 'fail', ha='center', va='center', fontsize=7)
ax.set_title('16 oxidoreductase OGs, uniform reconstructed standard', loc='left', fontsize=11)
fig.tight_layout()
for fmt in ('png', 'pdf'):
    fig.savefig(OUT / f'figures/fig_stage2_uniform_funnel_matrix.{fmt}', dpi=300,
                bbox_inches='tight')
print('figure done', new)
