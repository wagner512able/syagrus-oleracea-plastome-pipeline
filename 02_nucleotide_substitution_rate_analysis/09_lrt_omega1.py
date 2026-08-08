#!/usr/bin/env python3
"""
09_lrt_omega1.py

For the 8 gene x pair comparisons with Ka/Ks > 1 (genuine ML estimates,
Ka>0 and Ks>=0.001), tests if omega differs SIGNIFICANTLY from 1 (neutral expectation)
via Likelihood Ratio Test (LRT):

  LRT = 2 * (lnL_free - lnL_fixed_omega=1)   ~   chi-square, 1 df

lnL_free = log-likelihood of the model with freely estimated omega
           (already calculated in script 03/04; re-obtained here by running again with
           verbose=1 to capture the lnL value from the output file)
lnL_fixed = log-likelihood of the model with omega fixed at 1
           (fix_omega=1, omega=1)

A non-significant LRT (p >= 0.05) indicates that the data DO NOT allow
rejecting the null hypothesis of neutral evolution (omega=1) -- i.e., the point
value of omega > 1 could be entirely due to statistical chance given the
small number of observed substitutions, and should not be interpreted as
evidence for positive selection.
"""

import re
import subprocess
from pathlib import Path
from itertools import combinations
import pandas as pd
from scipy.stats import chi2
from Bio import SeqIO

RESULTS_DIR = Path("/home/claude/kaks/results")
ALN_FASTA_DIR = Path("/home/claude/kaks/results/alignments_fasta")
RUNS_DIR = Path("/home/claude/kaks/codeml_lrt_omega1")
RUNS_DIR.mkdir(exist_ok=True, parents=True)
CODEML_BIN = "/home/claude/paml/src/codeml"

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
fix_omega = {fix_omega}
omega = {omega}
cleandata = 0
"""

LNL_RE = re.compile(r"lnL\s*=\s*(-?\d+\.\d+)")
LINE_RE = re.compile(
    r"t=\s*([\-\d.]+)\s+S=\s*([\-\d.]+)\s+N=\s*([\-\d.]+)\s+dN/dS=\s*([\-\d.]+)\s+dN\s*=\s*([\-\d.]+)\s+dS\s*=\s*([\-\d.]+)"
)

def extract_pair_alignment(codon_aln, sp1, sp2):
    s1, s2 = codon_aln[sp1], codon_aln[sp2]
    out1, out2 = [], []
    for i in range(0, len(s1), 3):
        c1, c2 = s1[i:i+3], s2[i:i+3]
        if c1 == "---" and c2 == "---":
            continue
        out1.append(c1)
        out2.append(c2)
    return "".join(out1), "".join(out2)

def run_codeml_variant(gene, sp1, sp2, seq1, seq2, fix_omega, omega_init, tag):
    d = RUNS_DIR / gene / f"{sp1}_vs_{sp2}_{tag}"
    d.mkdir(exist_ok=True, parents=True)
    phy, tree, ctl, outf = d / "p.phy", d / "p.tree", d / "codeml.ctl", d / "p.out"
    with open(phy, "w") as fh:
        fh.write(f" 2 {len(seq1)}\n{sp1}\n{seq1}\n{sp2}\n{seq2}\n")
    with open(tree, "w") as fh:
        fh.write(f"2 1\n({sp1},{sp2});\n")
    with open(ctl, "w") as fh:
        fh.write(CTL_TEMPLATE.format(seqfile=phy.name, treefile=tree.name, outfile=outf.name,
                                      fix_omega=fix_omega, omega=omega_init))
    subprocess.run([CODEML_BIN, ctl.name], cwd=str(d), stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE, text=True, timeout=120)
    text = outf.read_text() if outf.exists() else ""
    m_lnl = LNL_RE.search(text)
    m_line = LINE_RE.search(text)
    lnl = float(m_lnl.group(1)) if m_lnl else None
    omega_est = float(m_line.group(4)) if m_line else None
    return lnl, omega_est

master = pd.read_csv(RESULTS_DIR / "master_table_kaks.csv")
flagged = master[(master["reliable"] == "YES") & (master["KaKs_omega"] > 1)].copy()

rows = []
for _, r in flagged.iterrows():
    gene, sp1, sp2 = r["gene"], r["species1"], r["species2"]
    gf = ALN_FASTA_DIR / f"{gene}_codon_alignment.fasta"
    codon_aln = {rec.id: str(rec.seq) for rec in SeqIO.parse(gf, "fasta")}
    seq1, seq2 = extract_pair_alignment(codon_aln, sp1, sp2)

    lnl_free, omega_free = run_codeml_variant(gene, sp1, sp2, seq1, seq2,
                                               fix_omega=0, omega_init=0.5, tag="free")
    lnl_fix1, _ = run_codeml_variant(gene, sp1, sp2, seq1, seq2,
                                      fix_omega=1, omega_init=1, tag="fixomega1")

    lrt = 2 * (lnl_free - lnl_fix1)
    lrt = max(lrt, 0)  # by definition cannot be negative; numerical rounding
    pval = chi2.sf(lrt, df=1)

    rows.append({
        "gene": gene, "species1": sp1, "species2": sp2,
        "omega_ML": round(r["KaKs_omega"], 4),
        "lnL_free": round(lnl_free, 4), "lnL_fixed_omega_1": round(lnl_fix1, 4),
        "LRT_statistic": round(lrt, 4), "p_value": round(pval, 4),
        "significant_p<0.05": "YES" if pval < 0.05 else "NO",
    })
    print(f"{gene} {sp1} x {sp2}: omega={r['KaKs_omega']:.3f}  LRT={lrt:.3f}  p={pval:.4f}  "
          f"{'SIGNIFICANT' if pval < 0.05 else 'not significant'}")

out_df = pd.DataFrame(rows)
out_df.to_csv(RESULTS_DIR / "LRT_omega_greater_than_1.csv", index=False)
print(f"\nSaved to: {RESULTS_DIR / 'LRT_omega_greater_than_1.csv'}")
