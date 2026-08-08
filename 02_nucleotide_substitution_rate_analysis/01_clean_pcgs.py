#!/wagner.ribeiro/bin/env python3
"""
01_clean_pcgs.py

Cleans the raw PCG files (plastid genomes of 4 Syagrus species)
and resolves duplicated/redundant sequences according to the rules defined
in conjunction with the user (Wagner), in order to obtain exactly 1 sequence per
gene per species, ready for Ka/Ks analysis.

Resolution rules applied (see methods_kaks.md for full justification):

1. Genes with 2 IDENTICAL copies (genes duplicated in the IR: ndhB, rpl2, rpl23,
   rps7, rps12, ycf2; and also atpF, pafI, rps16, whose 2 copies are identical
   in all 4 genomes) -> keep only 1 copy (the first one found in the file).

2. ycf1 -> keep only the full-length functional copy
   (~5590-5600 bp); discard the truncated pseudogene copy (~1347 bp,
   identical in the 4 species), which corresponds to the IRa/SSC boundary.

3. rps19 -> keep the complete 279 bp copy; discard the truncated
   231 bp copy when present (LSC/IR boundary variable among species).

4. Suspected redundant annotation pairs (same genomic location, 2 different
   predictions) -> keep the canonical length copy, based on
   comparison with reference plastomes in Arecaceae (Cocos nucifera,
   Lodoicea, Elaeis):
     - rbcL: keep 1440 bp (discard 1450 bp, present only in S. coronata and
       S. weddellianum)
     - psbC: keep 1422 bp, ATG start (discard 1386 bp, internal GTG start)
     - ndhK: keep 768 bp (discard 744 bp)
     - petD: keep 483 bp, mature/spliced CDS (discard 518 bp, present only
       in S. coronata and S. weddellianum, probable partially retained intron)

5. rps16 -> both copies have the SAME length (261 bp, 87 codons, both
   complete ORFs with ATG...stop) but differ by exactly 1 nucleotide in the
   4 species (>99.6% identity). This is not compatible with a true duplication
   in the IR (rps16 is a single-copy gene in the LSC) but rather with an
   annotation redundancy (2 almost identical predictions of the same locus, diverging by 1
   ambiguous base). Keep the 1st occurrence in the file deterministically; the
   difference of 1 bp in 261 bp is irrelevant for the Ka/Ks calculation.

Output: a clean FASTA per species in kaks/clean/, with 1 sequence per gene,
and a text report summarizing what was kept/discarded.
"""

from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq
from collections import OrderedDict, defaultdict

RAW_DIR = Path("/home/claude/kaks/raw")
CLEAN_DIR = Path("/home/claude/kaks/clean")
CLEAN_DIR.mkdir(exist_ok=True, parents=True)

SPECIES_FILES = OrderedDict([
    ("Scoronata", "PCGs_Syagrus_coronata.fasta"),
    ("Soleracea", "PCGs_Syagrus_oleracea.fasta"),
    ("Sromanzoffiana", "PCGs_Syagrus_romanzoffiana.fasta"),
    ("Swedellianum", "PCGs_Syagrus_weddellianum.fasta"),
])

# target length (bp) to keep for genes with "suspect"/redundant pairs
TARGET_LEN = {
    "rbcL": 1440,
    "psbC": 1422,
    "ndhK": 768,
    "petD": 483,
}

# genes where the LONGEST copy should be kept (real biology: complete functional copy 
# vs. truncated copy/pseudogene)
KEEP_LONGEST = {"ycf1", "rps19"}

report_lines = []

def gene_name_from_header(rec_id):
    return rec_id.split("_-_")[-1]

def resolve_gene_copies(gene, seqs, species):
    """Receives the list of sequences (str) for a gene in a species and returns
    the single chosen sequence, along with a note of what was done."""
    uniq = list(dict.fromkeys(seqs))  # remove identical duplicates preserving order

    if len(uniq) == 1:
        note = "single" if len(seqs) == 1 else f"identical duplicate copy (kept 1 out of {len(seqs)})"
        return uniq[0], note

    # from here, there are >=2 DIFFERENT sequences for the same gene
    if gene in KEEP_LONGEST:
        chosen = max(uniq, key=len)
        note = f"multiple different copies ({[len(s) for s in uniq]} bp); kept the longest ({len(chosen)} bp, functional copy); others treated as pseudogene/truncated copy"
        return chosen, note

    if gene in TARGET_LEN:
        target = TARGET_LEN[gene]
        matches = [s for s in uniq if len(s) == target]
        if matches:
            chosen = matches[0]
            note = f"multiple copies ({[len(s) for s in uniq]} bp); kept the canonical copy of {target} bp"
            return chosen, note
        # fallback: none match exactly -> keep the closest to the target
        chosen = min(uniq, key=lambda s: abs(len(s) - target))
        note = f"WARNING: no copy with exactly {target} bp ({[len(s) for s in uniq]} bp); kept the closest ({len(chosen)} bp)"
        return chosen, note

    # gene not previously categorized. If the copies have the SAME length and
    # are almost identical (>=99% identity), treat as annotation redundancy
    # (same locus, 1-few base discrepancies) -> keep the 1st occurrence deterministically.
    lens = [len(s) for s in uniq]
    if len(set(lens)) == 1:
        s1, s2 = uniq[0], uniq[1]
        n_diff = sum(1 for a, b in zip(s1, s2) if a != b)
        pct_id = 100 * (1 - n_diff / len(s1))
        if pct_id >= 99:
            note = f"copies of same length ({lens[0]} bp) and {pct_id:.1f}% identical ({n_diff} bp difference); treated as annotation redundancy, kept 1st occurrence"
            return uniq[0], note

    # if it really doesn't fit anything known -> keep the longest and flag for manual review
    chosen = max(uniq, key=len)
    note = f"WARNING -- uncategorized gene with different copies ({lens} bp); kept the longest by default, REVIEW"
    return chosen, note

all_species_genes = {}

for sp, fname in SPECIES_FILES.items():
    fpath = RAW_DIR / fname
    recs = list(SeqIO.parse(fpath, "fasta"))
    gene_seqs = defaultdict(list)
    for r in recs:
        gname = gene_name_from_header(r.id)
        gene_seqs[gname].append(str(r.seq).upper())

    resolved = OrderedDict()
    report_lines.append(f"\n=== {sp} ({fname}) — {len(recs)} raw sequences, {len(gene_seqs)} unique genes ===")
    for gname in sorted(gene_seqs.keys()):
        chosen, note = resolve_gene_copies(gname, gene_seqs[gname], sp)
        resolved[gname] = chosen
        if len(gene_seqs[gname]) > 1:
            report_lines.append(f"  {gname:10s}: {note}")

    all_species_genes[sp] = resolved

    # save clean fasta
    out_path = CLEAN_DIR / f"{sp}_clean_PCGs.fasta"
    with open(out_path, "w") as fh:
        for gname, seq in resolved.items():
            fh.write(f">{sp}|{gname}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i+70] + "\n")

# genes present in all 4 species (core ortholog set)
common_genes = set(all_species_genes[list(SPECIES_FILES.keys())[0]].keys())
for sp in SPECIES_FILES:
    common_genes &= set(all_species_genes[sp].keys())

report_lines.append(f"\n\n=== SUMMARY ===")
for sp in SPECIES_FILES:
    report_lines.append(f"{sp}: {len(all_species_genes[sp])} genes")
report_lines.append(f"\nGenes common to all 4 species (core ortholog set for Ka/Ks): {len(common_genes)}")

only_some = set()
for sp in SPECIES_FILES:
    only_some |= set(all_species_genes[sp].keys())
only_some -= common_genes
if only_some:
    report_lines.append(f"\nGenes NOT present in all 4 species (excluded from Ka/Ks): {sorted(only_some)}")
    for g in sorted(only_some):
        presence = [sp for sp in SPECIES_FILES if g in all_species_genes[sp]]
        report_lines.append(f"  {g}: present in {presence}")

# check multiples of 3 (valid CDS) and internal stop codons
report_lines.append(f"\n=== CDS VALIDATION (multiple of 3 / internal stop) ===")
STOPS = {"TAA", "TAG", "TGA"}
problems = []
for sp in SPECIES_FILES:
    for gname in sorted(common_genes):
        seq = all_species_genes[sp][gname]
        if len(seq) % 3 != 0:
            problems.append(f"{sp} / {gname}: length {len(seq)} is not a multiple of 3")
            continue
        codons = [seq[i:i+3] for i in range(0, len(seq), 3)]
        internal_stops = [i for i, c in enumerate(codons[:-1]) if c in STOPS]
        if internal_stops:
            problems.append(f"{sp} / {gname}: internal stop codon at codon position {internal_stops}")

if problems:
    for p in problems:
        report_lines.append(f"  WARNING: {p}")
else:
    report_lines.append("  OK — no problems found (all CDS are multiples of 3 and without internal stop codons).")

report_txt = "\n".join(report_lines)
print(report_txt)

with open(CLEAN_DIR / "00_cleaning_report.txt", "w") as fh:
    fh.write(report_txt + "\n")

# save the core genes list for use in the next script
with open(CLEAN_DIR / "core_genes.txt", "w") as fh:
    for g in sorted(common_genes):
        fh.write(g + "\n")

print(f"\n\nClean files saved to: {CLEAN_DIR}")
