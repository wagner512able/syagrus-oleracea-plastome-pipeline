#!/usr/bin/env python3
"""
03_run_codeml.py

For each of the 79 core PCGs and for each of the 6 species pairs (all
against all, C(4,2)=6), extracts the pairwise codon sub-alignment from
the multiple 4-species alignment (generated in script 02), removes columns
where BOTH sequences in the pair have a gap, and runs PAML's codeml in
pairwise maximum likelihood mode (runmode = -2, seqtype = 1, model = 0,
CodonFreq = 2 / F3x4) to estimate Ka (dN), Ks (dS), and the Ka/Ks ratio (omega)
per gene, per species pair.

Outputs:
  - kaks/codeml_runs/<gene>/<pair>/  (codeml input/output files, for
    auditing/reproducibility)
  - kaks/results/master_table_kaks.csv (consolidated table with all
    results: gene, species1, species2, N, S, Ka, Ks, Ka/Ks, reliability)
"""

import subprocess
import re
from pathlib import Path
from itertools import combinations
from Bio import SeqIO
import csv

ALN_FASTA_DIR = Path("/home/claude/kaks/results/alignments_fasta")
RUNS_DIR = Path("/home/claude/kaks/codeml_runs")
RUNS_DIR.mkdir(exist_ok=True, parents=True)
RESULTS_DIR = Path("/home/claude/kaks/results")

CODEML_BIN = "/home/claude/paml/src/codeml"

SPECIES = ["Scoronata", "Soleracea", "Sromanzoffiana", "Swedellianum"]
PAIRS = list(combinations(SPECIES, 2))  # 6 pairs, all against all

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

DS_UNRELIABLE_THRESHOLD = 0.001  # Ks below this => Ka/Ks numerically unstable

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

def write_paml_inputs(gene_pair_dir, sp1, sp2, seq1, seq2):
    gene_pair_dir.mkdir(exist_ok=True, parents=True)
    phy = gene_pair_dir / "pair.phy"
    tree = gene_pair_dir / "pair.tree"
    ctl = gene_pair_dir / "codeml.ctl"
    outf = gene_pair_dir / "pair.out"

    with open(phy, "w") as fh:
        fh.write(f" 2 {len(seq1)}\n")
        fh.write(f"{sp1}\n{seq1}\n")
        fh.write(f"{sp2}\n{seq2}\n")

    with open(tree, "w") as fh:
        fh.write("2 1\n")
        fh.write(f"({sp1},{sp2});\n")

    with open(ctl, "w") as fh:
        fh.write(CTL_TEMPLATE.format(seqfile=phy.name, treefile=tree.name, outfile=outf.name))

    return ctl, outf

def run_codeml(ctl_path, outfile_path):
    result = subprocess.run(
        [CODEML_BIN, ctl_path.name],
        cwd=str(ctl_path.parent),
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=120
    )
    if not outfile_path.exists():
        return None, result.stdout + result.stderr
    return outfile_path.read_text(), None

LINE_RE = re.compile(
    r"t=\s*([\-\d.]+)\s+S=\s*([\-\d.]+)\s+N=\s*([\-\d.]+)\s+dN/dS=\s*([\-\d.]+)\s+dN\s*=\s*([\-\d.]+)\s+dS\s*=\s*([\-\d.]+)"
)

def parse_codeml_output(text):
    m = LINE_RE.search(text)
    if not m:
        return None
    t, S, N, omega, dN, dS = (float(x) for x in m.groups())
    return {"t": t, "S": S, "N": N, "omega": omega, "dN": dN, "dS": dS}

def main():
    gene_files = sorted(ALN_FASTA_DIR.glob("*_codon_alignment.fasta"))
    print(f"{len(gene_files)} genes found to process.")

    rows = []
    n_total = len(gene_files) * len(PAIRS)
    n_done = 0
    n_fail = 0

    for gf in gene_files:
        gene = gf.name.replace("_codon_alignment.fasta", "")
        codon_aln = {r.id: str(r.seq) for r in SeqIO.parse(gf, "fasta")}

        for sp1, sp2 in PAIRS:
            n_done += 1
            seq1, seq2 = extract_pair_alignment(codon_aln, sp1, sp2)
            if len(seq1) == 0 or len(seq1) % 3 != 0:
                rows.append({
                    "gene": gene, "species1": sp1, "species2": sp2,
                    "N_nonsyn_sites": "", "S_syn_sites": "",
                    "Ka_dN": "", "Ks_dS": "", "KaKs_omega": "",
                    "reliable": "NO", "obs": "invalid pair alignment (length 0 or not multiple of 3)"
                })
                n_fail += 1
                continue

            pair_dir = RUNS_DIR / gene / f"{sp1}_vs_{sp2}"
            ctl_path, outfile_path = write_paml_inputs(pair_dir, sp1, sp2, seq1, seq2)
            out_text, err = run_codeml(ctl_path, outfile_path)

            if out_text is None:
                rows.append({
                    "gene": gene, "species1": sp1, "species2": sp2,
                    "N_nonsyn_sites": "", "S_syn_sites": "",
                    "Ka_dN": "", "Ks_dS": "", "KaKs_omega": "",
                    "reliable": "NO", "obs": f"codeml failed: {err}"
                })
                n_fail += 1
                continue

            parsed = parse_codeml_output(out_text)
            if parsed is None:
                rows.append({
                    "gene": gene, "species1": sp1, "species2": sp2,
                    "N_nonsyn_sites": "", "S_syn_sites": "",
                    "Ka_dN": "", "Ks_dS": "", "KaKs_omega": "",
                    "reliable": "NO", "obs": "unable to interpret codeml output"
                })
                n_fail += 1
                continue

            obs = ""
            reliable_status = "YES"
            if parsed["dS"] < DS_UNRELIABLE_THRESHOLD:
                reliable_status = "NO"
                obs = f"Ks < {DS_UNRELIABLE_THRESHOLD} (saturation/near-zero) — Ka/Ks numerically unstable"
            elif parsed["dS"] > 3:
                reliable_status = "REVIEW"
                obs = "Ks very high — possible saturation of synonymous substitutions"

            rows.append({
                "gene": gene, "species1": sp1, "species2": sp2,
                "N_nonsyn_sites": round(parsed["N"], 2),
                "S_syn_sites": round(parsed["S"], 2),
                "Ka_dN": round(parsed["dN"], 5),
                "Ks_dS": round(parsed["dS"], 5),
                "KaKs_omega": round(parsed["omega"], 5),
                "reliable": reliable_status,
                "obs": obs,
            })

        if n_done % 60 == 0:
            print(f"  progress: {n_done}/{n_total} pairs processed...")

    print(f"\nFinished: {n_done} pairs processed, {n_fail} failed/invalid.")

    out_csv = RESULTS_DIR / "master_table_kaks.csv"
    fieldnames = ["gene", "species1", "species2", "N_nonsyn_sites", "S_syn_sites",
                  "Ka_dN", "Ks_dS", "KaKs_omega", "reliable", "obs"]
    with open(out_csv, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Master table saved to: {out_csv}")

if __name__ == "__main__":
    main()
