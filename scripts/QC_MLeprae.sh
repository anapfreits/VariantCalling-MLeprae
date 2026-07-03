#!/usr/bin/env bash

# =================================================================
# Filtragem (filtlong) + Remocao de barcodes (porechop) por amostra
# 
# Uso:
#   bash QC_MLeprae.sh \
#     -i /home/user/data/all_reads \
#     -o /home/user/results/processed_reads
# ================================================================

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

FILTERED="$OUTPUT_DIR/processed_reads"
mkdir -p "$FILTERED"

#=============================
# Verificoes
#============================

if [[ -z "${INPUT_DIR:-}" ]]
then
    echo "Erro: informe diretório de entrada (-i)"
    exit 1
fi

if [[ -z "${OUTPUT_DIR:-}" ]]
then
    echo "Erro: informe diretório de saída (-o)"
    exit 1
fi

if [[ ! -d "$INPUT_DIR" ]]
then
    echo "Erro: diretório $INPUT_DIR não existe"
    exit 1
fi

if ! command -v filtlong >/dev/null 2>&1
then
    echo "Erro: filtlong não encontrado"
    exit 1
fi

if ! command -v porechop >/dev/null 2>&1
then
    echo "Erro: porechop não encontrado"
    exit 1
fi

#=============================
# Quality control
#============================

echo "Iniciando processamento das amostras para QC..."

for file in "$INPUT_DIR"/*fastq.gz
	do

	[ -e "$file" ] || continue

	base=$(basename "$file" .fastq.gz)

	echo ""
	echo "Processando amostra: $base"

	trimmed="$FILTERED/trimmed_${base}.fastq.gz"
	processed="$FILTERED/processed_${base}.fastq.gz"

	if [[ -f "$processed" ]]; then
		echo "Pulando amostra: $base já processada"
		continue
	fi

	echo "Executando Filtlong para: $base"

	filtlong \
		--max_length 1000 \
		--min_length 200 \
		--mean_q_weight 8 \
		"$file" | gzip > "$trimmed"

	echo "Executando porechop para: $base"

#remover adaptadores/barcodes Nanopore
	porechop \
		-i "$trimmed" \
		-o "$processed" 

	rm -f "$trimmed"
	echo "$base concluído"

done
echo ""
echo "Pipeline finalizado"
