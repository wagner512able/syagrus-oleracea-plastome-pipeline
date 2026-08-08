#!/usr/bin/env python3
"""
08_plot_kaks_per_gene.py

Generates the Ka/Ks plot per gene (Camellia reference style): X-axis =
genes in real genomic order (LSC -> IR -> SSC, obtained from S. oleracea's
annotated GenBank), Y-axis = Ka/Ks, one colored bar per species pair for
each gene where the estimate is a genuine ML (Ka>0 and Ks>=0.001; see script
07). Genes with no reliable comparison have no bar (as in the reference plot).
"""

import json
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path

RESULTS_DIR = Path("/home/claude/kaks/results")
CLEAN_DIR = Path("/home/claude/kaks/clean")
FIG_DIR = Path("/home/claude/kaks/figures")
FIG_DIR.mkdir(exist_ok=True, parents=True)

with open(CLEAN_DIR / "gene_order.json") as fh:
    order_data = json.load(fh)
gene_order = order_data["order"]
gene_region = order_data["region"]

master = pd.read_csv(RESULTS_DIR / "master_table_kaks.csv")
reliable = master[master["reliable"] == "YES"].copy()

lrt = pd.read_csv(RESULTS_DIR / "LRT_omega_greater_than_1.csv")
lrt_gene = lrt[lrt["level"] == "gene"]
ns_set = set(zip(lrt_gene["gene"], lrt_gene["species1"], lrt_gene["species2"]))

short = {
    "Scoronata": "S. coronata",
    "Soleracea": "S. oleracea",
    "Sromanzoffiana": "S. romanzoffiana",
    "Swedellianum": "S. weddellianum",
}
reliable["pair"] = reliable["species1"].map(short) + " x " + reliable["species2"].map(short)

pairs = sorted(reliable["pair"].unique())
palette = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b"]
pair_color = {p: palette[i % len(palette)] for i, p in enumerate(pairs)}

gene_x = {g: i for i, g in enumerate(gene_order)}
n_genes = len(gene_order)
n_pairs = len(pairs)
bar_w = 0.8 / max(n_pairs, 1)

fig, ax = plt.subplots(figsize=(22, 7.2))

for j, p in enumerate(pairs):
    sub = reliable[reliable["pair"] == p]
    xs = [gene_x[g] + (j - n_pairs/2) * bar_w + bar_w/2 for g in sub["gene"]]
    ax.bar(xs, sub["KaKs_omega"], width=bar_w, color=pair_color[p], label=p)
    for x, g, sp1, sp2, val in zip(xs, sub["gene"], sub["species1"], sub["species2"], sub["KaKs_omega"]):
        if (g, sp1, sp2) in ns_set:
            ax.annotate("n.s.", (x, val), textcoords="offset points", xytext=(0, 2),
                        ha="center", fontsize=6, color="#555555", rotation=90)

ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1, zorder=0)

ax.set_xlim(-1, n_genes)
ax.set_xticks(range(n_genes))
ax.set_xticklabels(gene_order, rotation=90, fontsize=7, style="italic")
ax.set_ylabel("Ka/Ks", labelpad=10)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.tick_params(axis="x", pad=3)

ymax = max(reliable["KaKs_omega"].max() * 1.15, 1.2)
ax.set_ylim(0, ymax)

# region bands (LSC / IR / SSC) below the X axis -- uses mixed transform
# (x in data coords, y in axis fraction) so position does NOT depend on Ka/Ks scale
# (avoids overlapping with gene labels)
region_colors = {"LSC": "#c0392b", "IR": "#27ae60", "SSC": "#2980b9"}
trans = ax.get_xaxis_transform()  # x: data, y: axis fraction (0=axis, 1=top)
Y_BAR = -0.19
Y_TEXT = -0.235

start_i = 0
cur_region = gene_region[gene_order[0]]
for i in range(1, n_genes + 1):
    reg = gene_region[gene_order[i]] if i < n_genes else None
    if reg != cur_region:
        ax.plot([start_i - 0.4, i - 1 + 0.4], [Y_BAR, Y_BAR], transform=trans,
                 color=region_colors[cur_region], linewidth=5, clip_on=False, solid_capstyle="butt")
        mid = (start_i + i - 1) / 2
        ax.text(mid, Y_TEXT, cur_region, transform=trans, ha="center", va="top",
                fontsize=11, fontweight="bold", color=region_colors[cur_region])
        start_i = i
        cur_region = reg

ax.legend(loc="upper left", frameon=False, fontsize=9, ncol=2)
ax.set_title("Ka/Ks per gene among Syagrus species pairs (genes ordered by position in the plastome)\n"
              "Only comparisons with genuine maximum likelihood estimate (Ka > 0 and Ks ≥ 0.001) are shown · "
              "n.s. = ω does not differ significantly from 1 (LRT, p > 0.05)",
              fontsize=11, fontweight="bold", pad=14)

fig.subplots_adjust(bottom=0.30, top=0.87, left=0.045, right=0.995)
png_path = FIG_DIR / "KaKs_per_gene_genomic_order.png"
pdf_path = FIG_DIR / "KaKs_per_gene_genomic_order.pdf"
fig.savefig(png_path, dpi=300, bbox_inches="tight", pad_inches=0.25)
fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.25)
print(f"Figure saved to: {png_path}")
print(f"Figure saved to: {pdf_path}")
