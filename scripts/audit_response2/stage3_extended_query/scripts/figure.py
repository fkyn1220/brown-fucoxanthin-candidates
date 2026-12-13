#!/usr/bin/env python3
"""Figure: 30 species x OLD/EXT verdict matrix + best-hit cov/id + tblastn delta-bits."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage3_extended_query"
comp = list(csv.DictReader(open(OUT / "results/comparison_old_vs_ext.csv")))
best = list(csv.DictReader(open(OUT / "results/best_hits_30species.csv")))

def fnum(x):
    try: return float(x)
    except (TypeError, ValueError): return np.nan

species = [r["species"] for r in comp]
y = np.arange(len(species))
colors = {"present": "#1b7837", "weak_undetectable": "#e08214", "absent": "#d9d9d9"}

fig, axes = plt.subplots(1, 4, figsize=(13, 11), gridspec_kw=dict(width_ratios=[1.1, 2.2, 2.2, 1.8]),
                         sharey=True)
fig.suptitle("OG0010211 genome-direct re-search: OLD core (272-276 aa) vs EXT full-length (364-408 aa)\n"
             "30 species, miniprot --outs=0.5 --outc=0.05 -p 0.5 (6 queries per set)", fontsize=11)

# Panel A: verdict matrix
ax = axes[0]
for j, col in enumerate(["OLD_verdict", "EXT_verdict", "SCHIZO_verdict"]):
    for i, r in enumerate(comp):
        ax.add_patch(plt.Rectangle((j, i - 0.42), 0.92, 0.84,
                                   facecolor=colors[r[col]], edgecolor="white"))
ax.set_xlim(0, 3); ax.set_ylim(len(species) - 0.5, -0.5)
ax.set_xticks([0.46, 1.46, 2.46]); ax.set_xticklabels(["OLD", "EXT", "SCHIZO\n(supp.)"], fontsize=8)
ax.set_yticks(y); ax.set_yticklabels(species, fontsize=7.5)
ax.set_title("A. Verdict\n(id>=0.30, cov>=0.50)", fontsize=9)
ax.tick_params(length=0)
for s in ax.spines.values(): s.set_visible(False)
ax.legend(handles=[Patch(color=colors[k], label=k) for k in colors],
          loc="lower center", bbox_to_anchor=(0.5, -0.09), fontsize=7, frameon=False)

# Panels B/C: coverage and identity of best miniprot hit
for ax, field, title, thr in [
    (axes[1], "cov", "B. Best-hit coverage", 0.50),
    (axes[2], "id", "C. Best-hit identity (PAF)", 0.30)]:
    old = [fnum(r[f"OLD_{field}"]) for r in comp]
    ext = [fnum(r[f"EXT_{field}"]) for r in comp]
    ax.scatter(old, y - 0.18, s=28, color="#4575b4", label="OLD", zorder=3)
    ax.scatter(ext, y + 0.18, s=28, color="#d73027", marker="s", label="EXT", zorder=3)
    for i, (a, b) in enumerate(zip(old, ext)):
        if not (np.isnan(a) or np.isnan(b)):
            ax.plot([a, b], [i - 0.18, i + 0.18], color="#999999", lw=0.7, zorder=1)
    ax.axvline(thr, color="black", ls="--", lw=1)
    ax.set_xlim(-0.03, 1.05); ax.set_title(title, fontsize=9); ax.grid(axis="x", alpha=0.3)
    ax.tick_params(labelsize=8)
axes[1].legend(fontsize=8, loc="lower right")

# Panel D: tblastn representative delta bits
ax = axes[3]
delta = [fnum(r["delta_agg_bits_EXT_minus_OLD"]) for r in comp]
cols = ["#1b7837" if r["EXT_verdict"] == "present" else "#969696" for r in comp]
ax.barh(y, [0 if np.isnan(d) else d for d in delta], color=cols, height=0.6)
for i, d in enumerate(delta):
    if not np.isnan(d):
        ax.text(d + (4 if d >= 0 else -4), i, f"{d:+.0f}", va="center",
                ha="left" if d >= 0 else "right", fontsize=7)
ax.axvline(0, color="black", lw=1)
ax.set_title("D. tblastn rep. Δ locus bits\n(EXT-OLD, Ectocarpus)", fontsize=9)
ax.grid(axis="x", alpha=0.3); ax.tick_params(labelsize=8)
ax.set_xlabel("summed bits at best locus, difference", fontsize=8)

# layer separators
layers = [r["layer"] for r in comp]
for ax in axes:
    for i in range(1, len(comp)):
        if layers[i] != layers[i-1]:
            ax.axhline(i - 0.5, color="#cccccc", lw=0.8)
plt.tight_layout(rect=[0, 0.02, 1, 0.96])
for ext_ in ("png", "pdf"):
    fig.savefig(OUT / f"figures/fig_stage3_old_vs_ext_30species.{ext_}", dpi=200)
print("saved figures/fig_stage3_old_vs_ext_30species.{png,pdf}")
