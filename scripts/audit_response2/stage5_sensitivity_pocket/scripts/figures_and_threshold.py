#!/usr/bin/env python3
"""Figures + identity-threshold sensitivity table for stage5 (audit-response-2).
Reads results/simulation_summary_n100.csv, short_vs_full_comparison.csv,
simulation_replicates_n100.csv, pocket_unified.csv, neoxanthin_size.csv.
Writes figures/fig1_simulation_n100.{png,pdf}, fig2_pocket_unified.{png,pdf},
results/threshold_sensitivity.csv.
"""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

BASE = Path.home() / "workspace/carotenoid-brown-fucoxanthin"
OUT = BASE / "audit_response2/stage5_sensitivity_pocket"
for f in fm.findSystemFonts():
    if "NotoSansCJK" in f:
        fm.fontManager.addfont(f)
plt.rcParams.update({"font.family": "Noto Sans CJK JP", "font.size": 9,
                     "axes.unicode_minus": False})

summ = list(csv.DictReader(open(OUT / "results/simulation_summary_n100.csv")))
comp = list(csv.DictReader(open(OUT / "results/short_vs_full_comparison.csv")))
rep = list(csv.DictReader(open(OUT / "results/simulation_replicates_n100.csv")))
pocket = list(csv.DictReader(open(OUT / "results/pocket_unified.csv")))
neo = list(csv.DictReader(open(OUT / "results/neoxanthin_size.csv")))

# ---------- threshold sensitivity ----------
rows = []
for q in ["OG0010211_full408", "OG0010211_short272", "OG0010211_mid364", "OG0012280_full463"]:
    for model in ["site_weighted", "conservative", "uniform"]:
        for lev in [0.45, 0.4, 0.35, 0.3, 0.25, 0.2]:
            sub = [r for r in rep if r["query_id"] == q and r["model"] == model
                   and float(r["target_identity"]) == lev]
            if not sub:
                continue

            def cnt(idmin, covmin=0.5):
                return sum(1 for r in sub if r["best_coverage"] != ""
                           and float(r["best_coverage"]) >= covmin
                           and float(r["best_identity"]) >= idmin)
            rows.append(dict(
                query_id=q, model=model, target_identity=lev, n=len(sub),
                actual_identity=sub[0]["actual_identity_to_original"],
                n_any_hit=sum(1 for r in sub if r["best_coverage"] != ""),
                n_aligned_cov50_any_identity=cnt(0.0),
                n_cov50_id28=cnt(0.28), n_cov50_id29=cnt(0.29),
                n_cov50_id30_present=cnt(0.30), n_cov50_id31=cnt(0.31),
                n_cov50_id35_strict=cnt(0.35)))
with open(OUT / "results/threshold_sensitivity.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("threshold_sensitivity", len(rows))

# ---------- fig1 simulation ----------
def series(q, model):
    sub = sorted([r for r in summ if r["query_id"] == q and r["model"] == model],
                 key=lambda r: float(r["target_identity"]))
    x = [float(r["target_identity"]) for r in sub]
    y = [float(r["rate_present"]) for r in sub]
    lo = [y[i] - float(sub[i]["wilson95_lo"]) for i in range(len(sub))]
    hi = [float(sub[i]["wilson95_hi"]) - y[i] for i in range(len(sub))]
    return x, y, lo, hi


fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
ax = axes[0]
for q, lab, mk in [("OG0010211_full408", "OG0010211 全長408aa", "o"),
                   ("OG0010211_mid364", "OG0010211 中間364aa", "s"),
                   ("OG0010211_short272", "OG0010211 短縮272aa", "^"),
                   ("OG0012280_full463", "OG0012280 463aa", "D")]:
    x, y, lo, hi = series(q, "site_weighted")
    ax.errorbar(x, y, yerr=[lo, hi], marker=mk, capsize=2, lw=1.4, label=lab)
ax.set_xlabel("目標同一性"); ax.set_ylabel("検出率（存在判定 id≥0.30, cov≥0.50）")
ax.set_title("A. 部位加重モデル（主解析）n=100/条件\n誤差棒=Wilson 95%信頼区間")
ax.set_ylim(-0.05, 1.08); ax.grid(alpha=0.3); ax.legend(fontsize=8)

ax = axes[1]
for q, lab in [("OG0010211_full408", "OG0010211 全長408"), ("OG0012280_full463", "OG0012280 463")]:
    for model, ls, mk in [("site_weighted", "-", "o"), ("conservative", "--", "s"),
                          ("uniform", ":", "^")]:
        x, y, lo, hi = series(q, model)
        ax.errorbar(x, y, yerr=[lo, hi], marker=mk, ls=ls, capsize=2, lw=1.2,
                    label=f"{lab} {model}")
ax.set_xlabel("目標同一性"); ax.set_ylabel("検出率（存在判定）")
ax.set_title("B. 変異モデル比較（全長クエリ）\nuniform=悲観側下限")
ax.set_ylim(-0.05, 1.08); ax.grid(alpha=0.3); ax.legend(fontsize=7)

ax = axes[2]
sub = sorted([r for r in comp if r["comparison"] == "OG0010211_full408_minus_short272"
              and r["model"] == "site_weighted"],
             key=lambda r: float(r["target_identity"]))
x = [float(r["target_identity"]) for r in sub]
y = [float(r["diff_full_minus_short"]) for r in sub]
lo = [y[i] - float(sub[i]["newcombe95_lo"]) for i in range(len(sub))]
hi = [float(sub[i]["newcombe95_hi"]) - y[i] for i in range(len(sub))]
ax.errorbar(x, y, yerr=[lo, hi], marker="o", capsize=3, color="darkred")
ax.axhline(0, color="k", lw=0.8)
ax.annotate("0.30級の逆転は判定閾値\nアーティファクト（本文参照）",
            xy=(0.3, -0.13), xytext=(0.36, -0.22), fontsize=8,
            arrowprops=dict(arrowstyle="->", lw=0.8))
ax.set_xlabel("目標同一性"); ax.set_ylabel("検出率差（全長408 − 短縮272）")
ax.set_title("C. 短縮 vs 全長（部位加重）\n誤差棒=Newcombe 95%信頼区間")
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(OUT / "figures/fig1_simulation_n100.png", dpi=200)
fig.savefig(OUT / "figures/fig1_simulation_n100.pdf")
plt.close(fig)

# ---------- fig2 pocket ----------
structs = ["OG0010211_full_ESM9-408", "HpxO_3RP7_chainA_native",
           "OG0012280_AF-D7FSN7", "ANS_1GP6_chainA_native",
           "OG0010211_old272_AF-D8LE88"]
labels = ["OG0010211\n全長モデル\n(ESM 9–408)", "HpxO 天然\n3RP7 chain A", "OG0012280\nAF D7FSN7",
          "ANS 天然\n1GP6 chain A", "OG0010211\n旧272aa\n（参考）"]
neo_vol = float([r for r in neo if r["include_H"] == "True" and r["spacing_A"] == "0.5"][0]["vdw_union_vol_A3"])

def prow(struct, occ, probe="1.4", spacing="0.8", alt=False):
    for r in pocket:
        if (r["structure"] == struct and r["occupancy"] == occ
                and r["probe_A"] == probe and r["spacing_A"] == spacing
                and r["centre_def"].startswith("ALT") == alt):
            return r
    return None

fig, axes = plt.subplots(1, 3, figsize=(13, 4.4))
ax = axes[0]
xs = range(len(structs))
for occ, lab, dx in [("protein_only", "タンパク質のみ（MSE含む）", -0.19),
                     ("protein_cofactor", "＋補因子占有", 0.19)]:
    vals = [float(prow(s, occ)["void_R10_A3"]) for s in structs]
    bars = ax.bar([i + dx for i in xs], vals, width=0.38, label=lab)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 18, f"{v:.0f}", ha="center", fontsize=8)
ax.axhline(neo_vol, color="darkgreen", ls="--", lw=1.2,
           label=f"neoxanthin vdW体積 {neo_vol:.0f} Å³（訂正値）")
ax.set_xticks(list(xs)); ax.set_xticklabels(labels, fontsize=8)
ax.set_ylabel("中心から10 Å球内の空隙体積 (Å³)")
ax.set_title("A. 統一条件（格子0.8 Å, プローブ1.4 Å, R=10 Å）")
ax.set_ylim(0, 1080); ax.grid(axis="y", alpha=0.3); ax.legend(fontsize=8)

ax = axes[1]
for s, lab, mk in zip(structs, ["OG0010211全長", "HpxO 3RP7", "OG0012280", "ANS 1GP6", "旧272aa"],
                      ["o", "s", "D", "^", "x"]):
    r = prow(s, "protein_only")
    ax.plot([8, 10, 12, 15],
            [float(r[f"void_R{R}_A3"]) for R in (8, 10, 12, 15)],
            marker=mk, label=lab)
ax.axhline(neo_vol, color="darkgreen", ls="--", lw=1)
ax.set_xlabel("球半径 R (Å)"); ax.set_ylabel("空隙体積 (Å³)")
ax.set_title("B. 半径依存性（タンパク質のみ）")
ax.grid(alpha=0.3); ax.legend(fontsize=8)

ax = axes[2]
for s, lab, mk in zip(structs[:4], ["OG0010211全長", "HpxO 3RP7", "OG0012280", "ANS 1GP6"],
                      ["o", "s", "D", "^"]):
    probes = [0.0, 1.0, 1.4, 2.0, 2.5]
    vals = [float(prow(s, "protein_only", probe=str(p))["void_R10_A3"]) for p in probes]
    ax.plot(probes, vals, marker=mk, label=lab)
ax.set_yscale("log")
ax.set_xlabel("プローブ半径 (Å)"); ax.set_ylabel("R=10 Å空隙体積 (Å³, log)")
ax.set_title("C. プローブ半径感度（タンパク質のみ）\n定義依存性が大きい点に注意")
ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(OUT / "figures/fig2_pocket_unified.png", dpi=200)
fig.savefig(OUT / "figures/fig2_pocket_unified.pdf")
plt.close(fig)
print("figures done; neoxanthin vol", neo_vol)
