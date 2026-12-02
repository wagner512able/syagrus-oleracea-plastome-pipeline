# Syagrus oleracea Plastome — Analysis Pipeline

Scripts used in the assembly, comparative genomics, and nucleotide substitution
rate (Ka/Ks) analysis of the chloroplast genome (plastome) of *Syagrus oleracea*,
in comparison with *S. coronata*, *S. romanzoffiana*, and *S. weddelliana*.

Author: Wagner N. Ribeiro

## Repository structure

```
01_quality_control_assembly/       Read QC, trimming, and cpDNA assembly (GetOrganelle)
02_nucleotide_substitution_rate_analysis/   Ka/Ks pipeline across 79 plastid protein-coding genes (PAML codeml)
03_phylogenetic_analysis/          Alignment, trimming, and ML phylogeny (IQ-TREE3)
04_dispersed_repeats_analysis/     Dispersed (direct and palindromic) repeat detection (Vmatch)
```

### 01_quality_control_assembly

| File | Description |
|---|---|
| `01_quality_control.sh` | Read QC with FastQC and adapter/quality trimming with Trimmomatic (repeated across Phred 15–30). |
| `adapters_illumina_dna_prep.fa` | Adapter sequences used by Trimmomatic's `ILLUMINACLIP` step. |
| `02_cpDNA_assembly_getorganelle.sh` | De novo assembly of the plastid (and mitochondrial) genome from trimmed reads using GetOrganelle v1.7.7.0. |

### 02_nucleotide_substitution_rate_analysis

Numbered pipeline (run in order, `01` → `09`). Each script's docstring describes
its inputs/outputs in detail.

| Script | Purpose |
|---|---|
| `01_clean_pcgs.py` | Cleans raw PCG FASTA files and resolves duplicated/redundant gene copies (IR duplicates, ycf1, rps19, rps16) down to one sequence per gene per species. |
| `02_align_genes.py` | Translates CDS (genetic code table 11), aligns orthologous proteins with MAFFT, back-translates to codon alignments (79 core PCGs, 4 species). |
| `03_run_codeml.py` | Runs PAML `codeml` (pairwise, CodonFreq=2/F3x4) per gene per species pair to estimate Ka, Ks, and ω (Ka/Ks). |
| `04_concatenated_codeml.py` | Complementary whole-plastome (concatenated CDS) Ka/Ks estimate — the primary metric reported, since most individual genes have Ks ≈ 0. |
| `05_build_excel.py` | Builds the final formatted Excel workbook (`Ka_Ks_Syagrus_plastome.xlsx`) with results, color-coded reliability flags, and a methods sheet. |
| `06_plot_kaks.py` | Publication figure: Ka, Ks, and Ka/Ks across the 6 species pairs (concatenated analysis). |
| `07_refine_reliability.py` | Refines the reliability criterion for each Ka/Ks estimate (reliable / KA_ZERO / unreliable / review). |
| `08_plot_kaks_per_gene.py` | Publication figure: per-gene Ka/Ks in real genomic order (LSC → IR → SSC). |
| `09_lrt_omega1.py` | Likelihood ratio test (LRT) of ω ≠ 1 for gene×pair comparisons with Ka/Ks > 1, to test for significant departure from neutral expectation. |

### 03_phylogenetic_analysis

| File | Description |
|---|---|
| `phylogenetic_analysis.sh` | MAFFT alignment, trimAl filtering, concatenation (catfasta2phyml), partition definition (65 plastid PCGs), and maximum-likelihood tree inference with IQ-TREE3 (1000 ultrafast bootstraps). |

### 04_dispersed_repeats_analysis

| File | Description |
|---|---|
| `01_vmatch_dispersed_repeats.sh` | Dispersed repeat detection in the four plastomes with Vmatch v2.3.1: suffix-array indexing (`mkvtree -dna -pl 7 -allout`) followed by `vmatch -d -p -l 30 -h 3` (direct and palindromic repeats, minimum length 30 bp, up to 3 mismatches). |

Usage: `bash 04_dispersed_repeats_analysis/01_vmatch_dispersed_repeats.sh <dir_with_fastas> <output_dir>`
## Dependencies

**External tools** (installed separately, e.g. via conda/bioconda):
- FastQC
- Trimmomatic
- GetOrganelle (v1.7.7.0)
- MAFFT
- trimAl
- catfasta2phyml.pl
- IQ-TREE3
- PAML (`codeml`)
- Vmatch (v2.3.1)

**Python** — see `requirements.txt`.

## Citation

If you use these scripts, please cite the associated manuscript:
Wagner Nunes Ribeiro. (2026). wagner512able/syagrus-oleracea-plastome-pipeline: Syagrus-oleracea-plastome-pipeline (Version 1.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24751684
