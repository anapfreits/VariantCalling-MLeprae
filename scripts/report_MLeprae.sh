#!/bin/env bash

# =============================================================
# Verificar qualidade das amostras (NanoPlot) 
# 
# Uso:
#   bash report_MLeprae.sh \
#     -i /home/user/results/processed_reads \
#     -o /home/user/results/report_reads
# =============================================================

set -euo pipefail

#=============================
# Script arguments
#============================

while getopts "i:o:" opt; do
        case $opt in
                i) INPUT_DIR="$OPTARG" ;;
                o) OUTPUT_DIR="$OPTARG" ;;
        esac
done


#===========================
# Criar saída
#============================

REPORT="$OUTPUT_DIR/report_reads"
mkdir -p "$REPORT"

#===========================
# Report 01 - NanoStat
#==========================

for file in "$INPUT_DIR"/*fastq.gz; do
	
	[ -e "$file" ] || continue

        base=$(basename "$file" .fastq.gz)

        echo ""
        echo "Processando amostra: $base"

        nanoplot="$REPORT/NanoStat_${base}_report"
	echo "Executando NanoPlot para: $base"

	NanoPlot \
		--fastq "$file" -o "$nanoplot"
done 
echo "Processamento finalizado..."
