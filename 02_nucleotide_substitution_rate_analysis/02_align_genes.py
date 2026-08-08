#!/usr/bin/env python3
"""
02_align_genes.py

For each of the 79 core PCGs (present in all 4 species after cleaning):
  1. Translates the CDS (table 11 - plastid/bacterial genetic code),
     removing the terminal stop codon.
  2. Aligns the 4 orthologous protein sequences with MAFFT (--auto).
  3. Back-translates the protein alignment to a codon alignment
     (equivalent to PAL2NAL implemented in Python).
  4. Saves the codon alignment of the 4 species (FASTA) for
     documentation/reproducibility.

The alignment with the 4 species is done once per gene (not pair-wise)
to guarantee positional homology consistency across all subsequent
pair-wise comparisons -- the pairwise sub-matrices are extracted
from this same alignment in script 03.
"""

from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
import subprocess

CLEAN_DIR = Path("/home/claude/kaks/clean")
ALN_DIR = Path("/home/claude/kaks/alignments")
ALN_DIR.mkdir(exist_ok=True, parents=True)
FASTA_OUT_DIR = Path("/home/claude/kaks/results/alignments_fasta")
FASTA_OUT_DIR.mkdir(exist_ok=True, parents=True)

SPECIES = ["Scoronata", "Soleracea", "Sromanzoffiana", "Swedellianum"]

with open(CLEAN_DIR / "core_genes.txt") as fh:
    CORE_GENES = [l.strip() for l in fh if l.strip()]

# load all clean CDS per species
species_cds = {}
for sp in SPECIES:
    d = {}
    for r in SeqIO.parse(CLEAN_DIR / f"{sp}_clean_PCGs.fasta", "fasta"):
        gname = r.id.split("|")[-1]
        d[gname] = str(r.seq).upper()
    species_cds[sp] = d

def strip_terminal_stop(nt_seq):
    stops = {"TAA", "TAG", "TGA"}
    if nt_seq[-3:] in stops:
        return nt_seq[:-3]
    return nt_seq

def translate_11(nt_seq):
    return str(Seq(nt_seq).translate(table=11))

def back_translate_alignment(aligned_prot, orig_nt):
    """Given an aligned protein sequence (with '-') and the original CDS (no
    gaps, no stop), returns the nucleotide sequence with codon gaps
    ('---') inserted in the same positions -- equivalent to PAL2NAL."""
    out = []
    ptr = 0
    for aa in aligned_prot:
        if aa == "-":
            out.append("---")
        else:
            out.append(orig_nt[ptr:ptr + 3])
            ptr += 3
    assert ptr == len(orig_nt), f"final pointer {ptr} != CDS length {len(orig_nt)}"
    return "".join(out)

problem_genes = []
n_ok = 0

for gene in CORE_GENES:
    gene_dir = ALN_DIR / gene
    gene_dir.mkdir(exist_ok=True, parents=True)

    nt_seqs = {}
    prot_seqs = {}
    ok = True
    for sp in SPECIES:
        nt = strip_terminal_stop(species_cds[sp][gene])
        if len(nt) % 3 != 0:
            problem_genes.append((gene, sp, "length not multiple of 3 after stop removal"))
            ok = False
            continue
        prot = translate_11(nt)
        if "*" in prot:
            problem_genes.append((gene, sp, "internal stop codon in translation"))
            ok = False
            continue
        nt_seqs[sp] = nt
        prot_seqs[sp] = prot
    if not ok:
        continue

    # write protein fasta for MAFFT
    prot_fasta = gene_dir / f"{gene}_protein.fasta"
    with open(prot_fasta, "w") as fh:
        for sp in SPECIES:
            fh.write(f">{sp}\n{prot_seqs[sp]}\n")

    # run MAFFT
    aligned_fasta = gene_dir / f"{gene}_protein_aligned.fasta"
    with open(aligned_fasta, "w") as out_fh:
        result = subprocess.run(
            ["mafft", "--auto", "--quiet", str(prot_fasta)],
            stdout=out_fh, stderr=subprocess.PIPE, text=True
        )
    if result.returncode != 0:
        problem_genes.append((gene, "ALL", f"MAFFT failed: {result.stderr}"))
        continue

    aligned_prot = {r.id: str(r.seq) for r in SeqIO.parse(aligned_fasta, "fasta")}

    # back-translation for codon alignment
    codon_aln = {}
    try:
        for sp in SPECIES:
            codon_aln[sp] = back_translate_alignment(aligned_prot[sp], nt_seqs[sp])
    except AssertionError as e:
        problem_genes.append((gene, "ALL", f"back-translation error: {e}"))
        continue

    # check if all have the same length
    lens = set(len(s) for s in codon_aln.values())
    if len(lens) != 1:
        problem_genes.append((gene, "ALL", f"divergent alignment lengths: {lens}"))
        continue

    # save codon alignment (4 species) for documentation
    codon_fasta_path = FASTA_OUT_DIR / f"{gene}_codon_alignment.fasta"
    with open(codon_fasta_path, "w") as fh:
        for sp in SPECIES:
            fh.write(f">{sp}\n{codon_aln[sp]}\n")

    n_ok += 1

print(f"Genes successfully aligned: {n_ok} / {len(CORE_GENES)}")
if problem_genes:
    print("\nProblems found:")
    for g, sp, msg in problem_genes:
        print(f"  {g} ({sp}): {msg}")
else:
    print("No problems found.")
