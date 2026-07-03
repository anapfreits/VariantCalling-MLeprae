#!/usr/bin/env bash

# =============================================================
# Alinhamento (minimap2) + Filtragem (samtools)
# 
# Uso:
#   bash Alig_MLeprae.sh \
#     -i /home/user/results/processed_reads \
#     -o /home/user/results/alignment_data \
#     -r /home/user/data/ref/Mycobacterium_leprae_TN.fasta \
#     -b /home/user/data/ref/amplicons.bed \
#     -p /home/user/data/ref/primers.bed
# =============================================================

set -euo pipefail

#==============================
# Parameters
#==============================

while getopts "i:o:r:b:p:" opt; do
	case $opt in 
		i) INPUT_DIR="$OPTARG" ;; # Reads processadas do script QC_MLaprae.sh
		o) o="$OPTARG" ;; # output directory
		r) r="$OPTARG" ;; # .fasta file with reference genome
		b) b="$OPTARG" ;; # .bed file with amplicons coordinates
		p) p="$OPTARG" ;; # .bed file with primers coordinates
	esac
done

# outputs directories
alignment_results="$o/alignment_data" # Alignment results
coverage_results="$alignment_results/coverage_results" # Covarage results

mkdir -p \
        "$alignment_results" \
        "$coverage_results"

# inputs base name

for i in "$INPUT_DIR"/*fastq.gz; do

	base_name=$(basename "$i" .fastq.gz)
	base_name=${base_name#processed_}

	echo "Processando amostra: $base_name"

#===============================
# Alignment reads
#===============================

# reads name .bam/.sam
sam_file="$alignment_results/aln_${base_name}.sam"
bam_file="$alignment_results/aln_${base_name}.bam"

# Alignment with reference genoma

if [[ ! -f "$bam_file" ]]; then
        minimap2 -ax map-ont "$r" "$i" > "$sam_file" # Alinhamento de pares 

        # Convertendo arquivos .sam para .bam, ampli, sort and index
        samtools view -L "$b" \
        -q 30 \
        -F 2308 \
        -b "$sam_file" |\
        samtools ampliconclip \
        -b "$p" \
        --both-ends \
        --clipped \
        -@ 8 \
        -o - - |\
        samtools sort -@ 8 -o "$bam_file" -
        samtools index "$bam_file"

else
        echo "Pulando alinhamento: arquivo .bam já existe!"
fi 

coverage="$coverage_results/cov_${base_name}.txt"

if [[ ! -f "$coverage" ]]; then
        bedtools coverage -a "$b" -b "$bam_file" > "$coverage"
else
        echo "Coverage computed... Skipping depth estimation..."
fi
done




