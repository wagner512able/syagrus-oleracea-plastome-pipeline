#!/usr/bin/env python3
"""
05_build_excel.py

Builds the final Excel workbook (Ka_Ks_Syagrus_plastome.xlsx) with:
  - Readme: summarized methodology and how to interpret the data
  - Concatenated: whole-CDS Ka/Ks per species pair (most robust result)
  - All_genes_pairs: master table, 79 genes x 6 pairs (474 rows)
  - One tab per species pair (79 rows each), to facilitate choice
  - Reliable_genes: subset with only statistically reliable comparisons (Ks >= 0.001)
"""

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
from pathlib import Path

RESULTS_DIR = Path("/home/claude/kaks/results")
OUT_XLSX = RESULTS_DIR / "Ka_Ks_Syagrus_plastome.xlsx"

FONT_NAME = "Arial"
HEADER_FILL = PatternFill(start_color="1F4E78", end_color="1F4E78", fill_type="solid")
HEADER_FONT = Font(name=FONT_NAME, bold=True, color="FFFFFF")
BASE_FONT = Font(name=FONT_NAME, size=10)
TITLE_FONT = Font(name=FONT_NAME, bold=True, size=14)
SUBTITLE_FONT = Font(name=FONT_NAME, bold=True, size=11)
THIN = Side(style="thin", color="B7B7B7")
BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)

FILL_OK = PatternFill(start_color="C6EFCE", end_color="C6EFCE", fill_type="solid")
FILL_BAD = PatternFill(start_color="FFC7CE", end_color="FFC7CE", fill_type="solid")
FILL_WARN = PatternFill(start_color="FFEB9C", end_color="FFEB9C", fill_type="solid")

def style_header_row(ws, row_idx, ncols):
    for c in range(1, ncols + 1):
        cell = ws.cell(row=row_idx, column=c)
        cell.fill = HEADER_FILL
        cell.font = HEADER_FONT
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = BORDER

def write_df(ws, df, start_row=1, reliable_col=None):
    ncols = len(df.columns)
    for j, col in enumerate(df.columns, start=1):
        ws.cell(row=start_row, column=j, value=col)
    style_header_row(ws, start_row, ncols)

    for i, (_, row) in enumerate(df.iterrows(), start=start_row + 1):
        conf_val = row[reliable_col] if reliable_col else None
        for j, col in enumerate(df.columns, start=1):
            val = row[col]
            cell = ws.cell(row=i, column=j, value=val)
            cell.font = BASE_FONT
            cell.border = BORDER
            if reliable_col:
                if conf_val == "YES":
                    cell.fill = FILL_OK
                elif conf_val == "NO":
                    cell.fill = FILL_BAD
                elif conf_val == "REVIEW":
                    cell.fill = FILL_WARN

    ws.freeze_panes = ws.cell(row=start_row + 1, column=1)
    for j, col in enumerate(df.columns, start=1):
        max_len = max([len(str(col))] + [len(str(v)) for v in df[col].astype(str)])
        ws.column_dimensions[get_column_letter(j)].width = min(max(max_len + 2, 10), 40)

master = pd.read_csv(RESULTS_DIR / "master_table_kaks.csv")
concat_df = pd.read_csv(RESULTS_DIR / "concatenated_kaks.csv")

wb = Workbook()

# ---------- Readme ----------
ws = wb.active
ws.title = "Readme"
ws.column_dimensions["A"].width = 100
r = 1
ws.cell(row=r, column=1, value="Nucleotide substitution rate analysis (Ka, Ks, Ka/Ks) — Plastid PCGs of 4 Syagrus species").font = TITLE_FONT
r += 2
intro = [
 "Compared species: Syagrus coronata, Syagrus oleracea, Syagrus romanzoffiana, Syagrus weddellianum.",
 "Analyzed genes: 79 plastid PCGs (protein-coding genes) in single copy, common to all 4 species,",
 "after resolving duplicated/redundant sequences in the original annotation (see 'Cleaning_Methodology' tab).",
 "",
 "Method: amino acid alignment per gene (MAFFT v7.505) of the 4 species, back-translation to codon",
 "alignment (equivalent to PAL2NAL), and pairwise estimation of Ka (dN), Ks (dS), and Ka/Ks (ω) via maximum",
 "likelihood in codeml (PAML v4.10.10; runmode=-2, seqtype=1, CodonFreq=2/F3x4, model=0).",
 "Comparison scheme: all possible pairs among the 4 species (6 pairs).",
 "",
 "WARNING — important finding about the data:",
 "The synonymous divergence (Ks) among these 4 Syagrus species is extremely low gene by gene",
 "(median ~0.0000–0.0005), which is expected for congeneric species using the plastid genome",
 "(evolves slowly) and results in numerically unstable Ka/Ks estimates per gene in most",
 "cases (few synonymous substitutions observed per gene = unreliable ratio).",
 "Out of 474 gene x pair comparisons (79 genes x 6 pairs), only 45 (9.5%) meet the minimum reliability",
 "criterion adopted (Ks >= 0.001). This is flagged in the 'reliable' column of each tab.",
 "",
 "Therefore, this workbook provides TWO levels of results:",
 "  1) 'Concatenated' — the most robust estimate: the 79 PCGs concatenated into a single supermatrix",
 "     (22,760 codons) per species pair, which greatly increases the number of sites and stabilizes the",
 "     estimate. This is the recommended analysis to report a global Ka/Ks in the article.",
 "  2) Gene-by-gene results ('All_genes_pairs' and the pair tabs) — useful for identifying candidate genes",
 "     for positive/relaxed selection, but must be interpreted with caution when",
 "     reliable = NO (Ks near zero).",
 "",
 "Tabs in this file:",
 "  - Concatenated: whole-CDS Ka/Ks per species pair (recommended main result)",
 "  - All_genes_pairs: complete master table (79 genes x 6 pairs = 474 rows)",
 "  - <species1>_vs_<species2> (6 tabs): same information, one tab per pair, to facilitate comparison",
 "  - Reliable_genes: only the 45 rows with reliable = YES",
 "",
 "Colors: green = reliable comparison (Ks >= 0.001); yellow = review (Ks > 3, possible saturation);",
 "red = unreliable (Ks < 0.001).",
]
for line in intro:
    ws.cell(row=r, column=1, value=line).font = BASE_FONT if line else BASE_FONT
    r += 1

# ---------- Concatenated ----------
ws2 = wb.create_sheet("Concatenated")
concat_display = concat_df.rename(columns={
    "species1": "Species 1", "species2": "Species 2", "n_genes": "N concatenated genes",
    "length_bp": "Length (bp)", "N_nonsyn_sites": "N (nonsyn. sites)",
    "S_syn_sites": "S (syn. sites)", "Ka_dN": "Ka (dN)", "Ks_dS": "Ks (dS)",
    "KaKs_omega": "Ka/Ks (ω)", "obs": "Observations",
})
write_df(ws2, concat_display)

# ---------- All_genes_pairs ----------
ws3 = wb.create_sheet("All_genes_pairs")
master_display = master.rename(columns={
    "gene": "Gene", "species1": "Species 1", "species2": "Species 2",
    "N_nonsyn_sites": "N (nonsyn. sites)", "S_syn_sites": "S (syn. sites)",
    "Ka_dN": "Ka (dN)", "Ks_dS": "Ks (dS)", "KaKs_omega": "Ka/Ks (ω)",
    "reliable": "Reliable", "obs": "Observations",
})
write_df(ws3, master_display, reliable_col="Reliable")

# ---------- one tab per pair ----------
for (sp1, sp2), sub in master.groupby(["species1", "species2"]):
    sheet_name = f"{sp1}_vs_{sp2}"[:31]
    ws_p = wb.create_sheet(sheet_name)
    sub_display = sub.drop(columns=["species1", "species2"]).rename(columns={
        "gene": "Gene", "N_nonsyn_sites": "N (nonsyn. sites)", "S_syn_sites": "S (syn. sites)",
        "Ka_dN": "Ka (dN)", "Ks_dS": "Ks (dS)", "KaKs_omega": "Ka/Ks (ω)",
        "reliable": "Reliable", "obs": "Observations",
    })
    write_df(ws_p, sub_display, reliable_col="Reliable")

# ---------- Reliable_genes ----------
ws4 = wb.create_sheet("Reliable_genes")
reliable = master[master["reliable"] == "YES"].copy()
reliable_display = reliable.rename(columns={
    "gene": "Gene", "species1": "Species 1", "species2": "Species 2",
    "N_nonsyn_sites": "N (nonsyn. sites)", "S_syn_sites": "S (syn. sites)",
    "Ka_dN": "Ka (dN)", "Ks_dS": "Ks (dS)", "KaKs_omega": "Ka/Ks (ω)",
    "reliable": "Reliable", "obs": "Observations",
})
write_df(ws4, reliable_display, reliable_col="Reliable")

wb.save(OUT_XLSX)
print(f"Workbook saved to: {OUT_XLSX}")
print(f"Tabs: {wb.sheetnames}")
