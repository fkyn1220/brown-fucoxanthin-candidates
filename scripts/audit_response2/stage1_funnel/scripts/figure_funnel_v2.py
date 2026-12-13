import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import matplotlib.font_manager as fm

for p in ["/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
          "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc"]:
    fm.fontManager.addfont(p)
plt.rcParams["font.family"] = "Noto Sans CJK JP"

fig, ax = plt.subplots(figsize=(16, 10))
ax.set_xlim(0, 160); ax.set_ylim(0, 100); ax.axis("off")
fig.patch.set_facecolor("white")

def box(x, y, w, h, title, body, fc, ec="#33566e", tc="white", fs=11):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.35,rounding_size=1.2",
                                fc=fc, ec=ec, lw=1.4))
    ax.text(x+w/2, y+h-2.2, title, ha="center", va="top", fontsize=fs+2.5,
            fontweight="bold", color=tc)
    ax.text(x+w/2, y+h-6.4, body, ha="center", va="top", fontsize=fs, color=tc, linespacing=1.45)

def arrow(x1, y1, x2, y2, label=None, lx=None):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=18,
                                 color="#33566e", lw=1.8, shrinkA=1, shrinkB=1))
    if label:
        ax.text(lx if lx else (x1+x2)/2+1, (y1+y2)/2, label, fontsize=9.5,
                color="#33566e", va="center", ha="left")

ax.text(80, 98.5, "候補タンパク質の優先順位付け：全体漏斗と背景群漏斗",
        ha="center", fontsize=19, fontweight="bold", color="#17384f")
ax.text(80, 95.3, "主張の上限は候補提示まで（同定・確定・唯一の酵素とは書かない）",
        ha="center", fontsize=11.5, color="#526b7a")

# Left overall funnel
ax.text(28, 92.5, "A. 全体漏斗（17種）", ha="center", fontsize=14, fontweight="bold", color="#17384f")
box(3, 81, 50, 10, "218,737 タンパク質", "B案17種の統一予測等\n（E. siliculosusは注釈版が主解析）", "#4d7fa3")
arrow(28, 81, 28, 77.5)
box(3, 67, 50, 10, "27,514 オルソグループ（OG）", "MMseqs2全対全＋OrthoFinder MCL", "#5d8fb3")
arrow(28, 67, 28, 63.5, "層別プロファイリング")
box(3, 50, 50, 13, "厳密 1,724 OG", "褐藻6/6・珪藻型0/8・陰性対照0/2\nHydrurus有 72 OG\n※候補数は種構成依存（LOO 1,724–2,329）", "#6f9fc0", fs=10.5)
arrow(28, 50, 28, 46.5, "既存7ファミリー")
box(3, 36, 50, 10, "ドメイン有 7 OG", "厳密条件内・既存7ファミリーのみ\n（拡張パネル和集合では12 OG）", "#87aeca")
arrow(28, 36, 28, 32.5, "座位再予測・構造等")
box(3, 19, 50, 13, "候補 3 件（順位確定）", "OG0010211（第一）＞OG0012461（第二）\n＞OG0012280（第三/Supplement）", "#2e7d6b", fs=10.5)
ax.text(28, 15.5, "30種検証：OG0010211 present 7・weak 5・absent 18\nOG0012461 present 6・weak 2・absent 22\nOG0012280 present 6・absent 24",
        ha="center", fontsize=9.5, color="#33566e", linespacing=1.5,
        bbox=dict(boxstyle="round,pad=0.5", fc="#eef5f2", ec="#9fc4b8"))

# Right background funnel
ax.text(111, 92.5, "B. 背景群漏斗（単系統交絡への対処）", ha="center", fontsize=14,
        fontweight="bold", color="#17384f")
box(68, 81, 86, 10, "2,948 OG", "褐藻≥5/6・陰性側0/10（厳密1,724＋褐藻5/6の1,224）", "#7a6a9e")
arrow(111, 81, 111, 77.5, "酸化還元酵素ドメイン（和集合・GA閾値）", lx=113)
box(68, 67, 86, 10, "16 OG（0.54%）", "※0.54%は定義された背景OG群2,948件における割合\n既存7＋パートナー16 HMM＋拡張パネルの和集合", "#8d7fb0", fs=10)
arrow(111, 67, 111, 63.5, "低コピー → 13 OG　／　長さ → 11 OG（14件再予測後）", lx=113)

# Two criteria branches
box(68, 41.5, 41, 20.5, "再予測前（一律基準）", "OGメンバー配列のまま\n\nドメイン完全性 3 OG\nモチーフ≥50% 2 OG\n（OG0009445、OG0012791）\n不在きれい 0 OG", "#b08968", fs=10)
box(113, 41.5, 41, 20.5, "14件再予測後（一律再構築）", "16件すべて再構築配列で評価\n\nドメイン完全性 8 OG\nモチーフ≥50% 6 OG\n不在きれい 1 OG\n（OG0010211のみ・不変）", "#2e7d6b", fs=10)
arrow(95, 63.5, 88, 62.5); arrow(127, 63.5, 133, 62.5)

ax.add_patch(FancyBboxPatch((68, 26.5), 86, 12.5, boxstyle="round,pad=0.35,rounding_size=1.2",
                            fc="#fff3e0", ec="#c07a2c", lw=1.8))
ax.text(111, 37, "非対称性は解消。ただし競合が格上げされた", ha="center",
        fontsize=12.5, fontweight="bold", color="#8a4b08")
ax.text(111, 33.3, "OG0012461が第二候補、OG0012280は第三/Supplement。\nOG0010111（CYP）・OG0012791は除外競合。第一候補OG0010211を上回る競合はなし",
        ha="center", fontsize=10.5, color="#6b3a06", linespacing=1.5)

ax.text(111, 21, "モチーフ段6件の機械的順位：OG0010211＞OG0009445＞OG0010111＞OG0012461＞OG0012280＞OG0012791\nOG0012791は系統樹でも除外競合を維持\nSchizocladia保有は背景でも珍しくない（厳密1,724中strong 580件＝33.6%）",
        ha="center", fontsize=9.5, color="#33566e", linespacing=1.55,
        bbox=dict(boxstyle="round,pad=0.5", fc="#eef2f7", ec="#a9bfd1"))

ax.text(80, 3.2, "不在は「検出可能な相同配列が見つからなかった」まで。同一性0.30以下に分岐したオルソログは否定できない。\n数値出典：audit_response/report.md、stage4_background/report.md（2026-12-12）",
        ha="center", fontsize=9.5, color="#526b7a", linespacing=1.5)

plt.tight_layout()
out = os.path.expanduser("~/workspace/carotenoid-brown-fucoxanthin/audit_response2/stage1_funnel/figures/fig_funnel_integrated_v2")
plt.savefig(out + ".png", dpi=220, bbox_inches="tight")
plt.savefig(out + ".pdf", bbox_inches="tight")
print(out)
