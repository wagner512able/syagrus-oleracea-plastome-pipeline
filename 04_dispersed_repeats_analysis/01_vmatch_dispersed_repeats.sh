#!/usr/bin/env bash
# Dispersed repeat analysis of Syagrus plastomes with Vmatch v2.3.1
#
# For each plastome FASTA:
#   1) mkvtree builds the suffix-array index
#        -dna      : nucleotide sequences
#        -pl 7     : prefix length used for the bucket table
#        -allout   : write all index tables needed by vmatch
#   2) vmatch searches for dispersed repeats
#        -d        : direct (forward) repeats
#        -p        : palindromic (reverse-complement) repeats
#        -l 30     : minimum repeat length of 30 bp
#        -h 3      : Hamming distance of up to 3 mismatches
#
# Usage:   bash 01_vmatch_dispersed_repeats.sh [input_dir] [output_dir]
# Requires: Vmatch v2.3.1 (mkvtree and vmatch in PATH)

set -euo pipefail

INPUT_DIR="${1:-.}"
OUTPUT_DIR="${2:-results}"
mkdir -p "$OUTPUT_DIR"

# "input FASTA|output file"
SAMPLES=(
  "01_Syagrus_oleracea.fasta|resultados_Soleracea_repeticoes.txt"
  "02_Syagrus_romanzoffiana.fasta|resultados_Sromanzoffiana_repeticoes.txt"
  "03_Syagrus_coronata.fasta|resultados_Coronata_repeticoes.txt"
  "04_Syagrus_weddelliana.fasta|resultados_04_Sweddelliana_repeticoes.txt"
)

command -v mkvtree >/dev/null || { echo "mkvtree not found in PATH" >&2; exit 1; }
command -v vmatch  >/dev/null || { echo "vmatch not found in PATH"  >&2; exit 1; }

# mkvtree writes index files next to the FASTA, so run from the input directory
cd "$INPUT_DIR"
OUT_ABS="$(cd - >/dev/null && cd "$OUTPUT_DIR" && pwd)"

for entry in "${SAMPLES[@]}"; do
  fasta="${entry%%|*}"
  out="${entry##*|}"

  echo "==> $fasta"
  mkvtree -db "$fasta" -dna -pl 7 -allout
  vmatch -d -p -l 30 -h 3 "$fasta" > "$OUT_ABS/$out"
done

echo "Done. Results in: $OUT_ABS"
