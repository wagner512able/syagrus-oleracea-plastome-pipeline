#!/bin/bash
# Author: Wagner N. Ribeiro

# ACTIVATE CONDA ENVIRONMENT IF USING IT
# conda activate getorganelle_env

# DEFINE VARIABLES FOR INPUT FILES
READS1="output_R1_paired.fastq" # Forward reads file
READS2="output_R2_paired.fastq" # Reverse reads file
OUTPUT_DIR="seq_organelas_getorganelle" # Output directory
THREADS=30 # Number of threads

# CREATE OUTPUT DIRECTORY IF IT DOES NOT EXIST
mkdir -p $OUTPUT_DIR

# RUN GETORGANELLE TO ASSEMBLE CHLOROPLAST AND MITOCHONDRIAL GENOMES
get_organelle_from_reads.py \
-1 $READS1 \
-2 $READS2 \
-o $OUTPUT_DIR \
-F embplant_pt,embplant_mt \ # asks getorganelle to use its cpDNA and mtDNA database
-t $THREADS \
-R 20 \ # number of rounds (15 by default)
-k 21,45,65,85,105 \ # default kmer values
--reduce-reads-for-coverage inf \
--overwrite \
--verbose
