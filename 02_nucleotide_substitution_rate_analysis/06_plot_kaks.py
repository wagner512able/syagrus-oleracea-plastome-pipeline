#!/usr/bin/env python3
"""
06_plot_kaks.py

Generates the Ka, Ks, and Ka/Ks plot among the 6 Syagrus species pairs,
based on the concatenated analysis (79 PCGs, 22,760 codons) -- the main
metric reported in the article.

Outputs: figures/KaKs_Syagrus_concatenated.png (300 dpi) and .pdf (vector, for
submission).
"""

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from pathlib import Path

RESULTS_DIR = Path("/home/claude/kaks/results")
FIG_DIR = Path("/home/claude/kaks/figures")
FIG_DIR.mkdir(exist_ok=True, parents=True)

df = pd.read_csv(RESULTS_DIR / "concatenated_kaks.csv")

# short and readable names for the pairs
short = {
    "Scoronata": "S. coronata",
    "Soleracea": "S. oleracea",
    "Sromanzoffiana": "S. romanzoffiana",
    "Swedellianum": "S. weddellianum",
}
df["pair"] = df["species1"].map(short) + "\nx\n" + df["species2"].map(short)

# sort by Ka/Ks values for easier reading
df = df.sort_values("KaKs_omega").reset_index(drop=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.8,
})

fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.6), gridspec_kw={"width_ratios": [1.3, 1]})

# ---- Panel A: Ka and Ks side by side ----
ax = axes[0]
x = range(len(df))
width = 0.35
bars_ka = ax.bar([i - width/2 for i in x], df["Ka_dN"], width, label="Ka (dN)", color="#2E75B6")
bars_ks = ax.bar([i + width/2 for i in x], df["Ks_dS"], width, label="Ks (dS)", color="#E8A33D")

ax.set_xticks(list(x))
ax.set_xticklabels(df["pair"], fontsize=8, style="italic", linespacing=1.4)
ax.set_ylabel("Substitutions per site", labelpad=10)
ax.set_title("A) Ka and Ks — concatenated plastome (79 PCGs)", fontsize=10, fontweight="bold", loc="left", pad=12)
ax.legend(frameon=False, fontsize=9)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.yaxis.set_major_formatter(mticker.FormatStrFormatter("%.4f"))
ax.tick_params(axis="x", pad=8)

for b in list(bars_ka) + list(bars_ks):
    h = b.get_height()
    ax.annotate(f"{h:.4f}", (b.get_x() + b.get_width()/2, h), textcoords="offset points",
                xytext=(0, 2), ha="center", fontsize=6.5, color="#333333")

# ---- Panel B: Ka/Ks (omega) ----
ax2 = axes[1]
colors = ["#4E7F3F" if v < 1 else "#B23A3A" for v in df["KaKs_omega"]]
bars = ax2.bar(x, df["KaKs_omega"], color=colors, width=0.55)

lrt_concat = pd.read_csv(RESULTS_DIR / "LRT_omega_greater_than_1.csv")
lrt_concat = lrt_concat[lrt_concat["level"] == "concatenated"]
ns_pairs_concat = set(zip(lrt_concat["species1"], lrt_concat["species2"]))

ax2.axhline(1.0, color="#555555", linestyle="--", linewidth=1)
ax2.text(len(df) - 0.4, 1.03, "ω = 1", fontsize=8, color="#555555", va="bottom", ha="right")

ax2.set_xticks(list(x))
ax2.set_xticklabels(df["pair"], fontsize=8, style="italic", linespacing=1.4)
ax2.set_ylabel("Ka/Ks (ω)", labelpad=10)
ax2.set_title("B) Ka/Ks ratio by species pair", fontsize=10, fontweight="bold", loc="left", pad=12)
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)
ax2.tick_params(axis="x", pad=8)
ax2.set_ylim(0, max(df["KaKs_omega"].max() * 1.25, 1.3))

for b, v, sp1, sp2 in zip(bars, df["KaKs_omega"], df["species1"], df["species2"]):
    label = f"{v:.2f}"
    if (sp1, sp2) in ns_pairs_concat:
        label += "\n(n.s.)"
    ax2.annotate(label, (b.get_x() + b.get_width()/2, b.get_height()),
                 textcoords="offset points", xytext=(0, 3), ha="center", fontsize=8, fontweight="bold",
                 linespacing=1.3)

# color legend for panel B
from matplotlib.patches import Patch
legend_elems = [
    Patch(facecolor="#4E7F3F", label="ω < 1 (purifying selection)"),
    Patch(facecolor="#B23A3A", label="ω ≥ 1 (relaxed/positive selection)"),
]
ax2.legend(handles=legend_elems, frameon=False, fontsize=7.5, loc="upper left")

fig.suptitle("Nucleotide substitution rate (Ka, Ks and Ka/Ks) among Syagrus plastomes",
             fontsize=12, fontweight="bold", y=0.99)
fig.tight_layout(rect=[0, 0.03, 1, 0.94])
fig.subplots_adjust(bottom=0.22, wspace=0.3)

png_path = FIG_DIR / "KaKs_Syagrus_concatenated.png"
pdf_path = FIG_DIR / "KaKs_Syagrus_concatenated.pdf"
fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.25)
fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.25)
print(f"Figure saved to: {png_path}")
print(f"Figure saved to: {pdf_path}")
