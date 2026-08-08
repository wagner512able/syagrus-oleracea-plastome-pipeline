#!/usr/bin/env python3
"""
04_concatenated_codeml.py

Complements the gene-by-gene analysis (script 03). Since most of the 79 PCGs
show Ks ~ 0 among the 4 Syagrus species (very low synonymous divergence,
expected for congeneric species using the plastid genome, which evolves
slowly), the Ka/Ks per individual gene is statistically unstable in most
cases (few variable sites).

To obtain a more robust estimate at the "coding plastid genome" level (CDS-wide),
this script concatenates the 79 codon alignments (4 species) into a single
super-matrix and runs pairwise codeml (same model as script 03) for each of
the 6 species pairs. This drastically increases the number of synonymous and
non-synonymous sites per comparison, improving the precision of the global
Ka, Ks, and Ka/Ks estimates.

Outputs: kaks/results/concatenated_kaks.csv
"""

import subprocess
import re
from pathlib import Path
from itertools import combinations
from Bio import SeqIO
import csv

ALN_FASTA_DIR = Path("/home/claude/kaks/results/alignments_fasta")
RUNS_DIR = Path("/home/claude/kaks/codeml_runs_concat")
RUNS_DIR.mkdir(exist_ok=True, parents=True)
RESULTS_DIR = Path("/home/claude/kaks/results")

CODEML_BIN = "/home/claude/paml/src/codeml"
SPECIES = ["Scoronata", "Soleracea", "Sromanzoffiana", "Swedellianum"]
PAIRS = list(combinations(SPECIES, 2))

CTL_TEMPLATE = """seqfile = {seqfile}
treefile = {treefile}
outfile = {outfile}

noisy = 0
verbose = 1
runmode = -2

seqtype = 1
CodonFreq = 2
clock = 0
model = 0
NSsites = 0
icode = 0
fix_kappa = 0
kappa = 2
fix_omega = 0
omega = 0.5
cleandata = 0
"""

LINE_RE = re.compile(
    r"t=\s*([\-\d.]+)\s+S=\s*([\-\d.]+)\s+N=\s*([\-\d.]+)\s+dN/dS=\s*([\-\d.]+)\s+dN\s*=\s*([\-\d.]+)\s+dS\s*=\s*([\-\d.]+)"
)

def parse_codeml_output(text):
    m = LINE_RE.search(text)
    if not m:
        return None
    t, S, N, omega, dN, dS = (float(x) for x in m.groups())
    return {"t": t, "S": S, "N": N, "omega": omega, "dN": dN, "dS": dS}

# concatenates all genes per species (keeping only columns where at least
# one sequence in the pair is not a gap -- done per pair, below)
gene_files = sorted(ALN_FASTA_DIR.glob("*_codon_alignment.fasta"))
full_concat = {sp: [] for sp in SPECIES}
gene_order = []
for gf in gene_files:
    gene = gf.name.replace("_codon_alignment.fasta", "")
    gene_order.append(gene)
    codon_aln = {r.id: str(r.seq) for r in SeqIO.parse(gf, "fasta")}
    for sp in SPECIES:
        full_concat[sp].append(codon_aln[sp])

for sp in SPECIES:
    full_concat[sp] = "".join(full_concat[sp])

lens = set(len(s) for s in full_concat.values())
assert len(lens) == 1, f"concatenation with different lengths: {lens}"
total_len = lens.pop()
print(f"Concatenated supermatrix: {len(gene_order)} genes, {total_len} bp ({total_len//3} codons) per species.")

rows = []
for sp1, sp2 in PAIRS:
    s1, s2 = full_concat[sp1], full_concat[sp2]
    out1, out2 = [], []
    for i in range(0, len(s1), 3):
        c1, c2 = s1[i:i+3], s2[i:i+3]
        if c1 == "---" and c2 == "---":
            continue
        out1.append(c1)
        out2.append(c2)
    seq1, seq2 = "".join(out1), "".join(out2)

    pair_dir = RUNS_DIR / f"{sp1}_vs_{sp2}"
    pair_dir.mkdir(exist_ok=True, parents=True)
    phy = pair_dir / "concat.phy"
    tree = pair_dir / "concat.tree"
    ctl = pair_dir / "codeml.ctl"
    outf = pair_dir / "concat.out"

    with open(phy, "w") as fh:
        fh.write(f" 2 {len(seq1)}\n{sp1}\n{seq1}\n{sp2}\n{seq2}\n")
    with open(tree, "w") as fh:
        fh.write(f"2 1\n({sp1},{sp2});\n")
    with open(ctl, "w") as fh:
        fh.write(CTL_TEMPLATE.format(seqfile=phy.name, treefile=tree.name, outfile=outf.name))

    result = subprocess.run([CODEML_BIN, ctl.name], cwd=str(pair_dir),
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=300)
    out_text = outf.read_text() if outf.exists() else ""
    parsed = parse_codeml_output(out_text)

    if parsed is None:
        rows.append({"species1": sp1, "species2": sp2, "n_genes": len(gene_order),
                      "length_bp": len(seq1), "N_nonsyn_sites": "", "S_syn_sites": "",
                      "Ka_dN": "", "Ks_dS": "", "KaKs_omega": "", "obs": "failed to run/interpret codeml"})
        continue

    rows.append({
        "species1": sp1, "species2": sp2, "n_genes": len(gene_order),
        "length_bp": len(seq1),
        "N_nonsyn_sites": round(parsed["N"], 2),
        "S_syn_sites": round(parsed["S"], 2),
        "Ka_dN": round(parsed["dN"], 5),
        "Ks_dS": round(parsed["dS"], 5),
        "KaKs_omega": round(parsed["omega"], 5),
        "obs": "",
    })
    print(f"{sp1} x {sp2}: Ka={parsed['dN']:.5f}  Ks={parsed['dS']:.5f}  Ka/Ks={parsed['omega']:.5f}")

out_csv = RESULTS_DIR / "concatenated_kaks.csv"
fieldnames = ["species1", "species2", "n_genes", "length_bp", "N_nonsyn_sites",
              "S_syn_sites", "Ka_dN", "Ks_dS", "KaKs_omega", "obs"]
with open(out_csv, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)

print(f"\nSaved to: {out_csv}")
