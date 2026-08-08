#!/bin/bash
# Author: Wagner N. Ribeiro

# ESTIMATE SEQUENCING QUALITY AND QUANTITY OF RAW READS WITH FASTQC
# fastqc Sol-01_S1_L001_R1_001.fastq.gz Sol-01_S1_L001_R2_001.fastq.gz -t 30

# QUALITY CONTROL USING DIFFERENT PHRED VALUES
# trimmomatic PE -threads 50 -phred33 \
# Sol-01_S1_L001_R1_001.fastq.gz Sol-01_S1_L001_R2_001.fastq.gz \
# output_R1_paired.fastq output_R1_unpaired.fastq \
# output_R2_paired.fastq output_R2_unpaired.fastq \
# ILLUMINACLIP:adapters_illumina_dna_prep.fa:2:30:10:2:keepBothReads \
# SLIDINGWINDOW:4:25 MINLEN:50

# The file "adapters_illumina_dna_prep" with the adapter sequences is on the next page
# Repeat the analyses using Phred 15, 20, 25, and 30 (To do this, replace the SLIDINGWINDOW values according to the phred values).

# ESTIMATE DATA AND READ QUALITY WITH FASTQC AGAIN AFTER TRIMMING WITH PHRED VALUES
# fastqc output_R1_paired.fastq output_R2_paired.fastq -t 30

# PERFORM ORGANELLE READ ASSEMBLY WITH GETORGANELLE
# separate script located later

# CONCATENATE THE OBTAINED CHLOROPLAST AND MITOCHONDRIAL SEQUENCES TO CREATE THE INDEX FILE
# cat embplant_pt.K85.complete.graph1.2.path_sequence.fasta embplant_mt.K85.scaffolds.graph1.1.path_sequence.fasta > organelles_ref.fasta
