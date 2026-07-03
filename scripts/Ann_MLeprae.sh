#!/usr/bin/env bash

# =============================================================
# Filtragem (bcftools) + Anotação (snpEff) por amostra
# 
# Uso:
#   bash annotate_variants.sh \
#     -i /home/user/results/VC_results \
#     -o /home/user/results/annotation_results \
#     -r Mycobacterium_leprae_tn \
#     -m /home/user/data/ref/rename_map.txt
# =============================================================

set -euo pipefail

#=============================
# Script arguments
#============================

while getopts "i:o:r:m:" opt; do
    case $opt in
        i) INPUT_DIR="$OPTARG";; # Amostras do script VariantC_MLeprae.sh
        o) OUTPUT_DIR="$OPTARG";; # output directory
        r) SNPEFF_DB="$OPTARG";; # arquivo de anotacao
	m) REMAP="$OPTARG";; # txt para mudança de nome no cromossomo 
    esac
done

: "${INPUT_DIR:?  ERRO: informe o diretório de entrada com -i}"
: "${OUTPUT_DIR:?  ERRO: informe o diretório de saída com -o}"
: "${SNPEFF_DB:?  ERRO: informe o banco snpEff com -r}"

mkdir -p "$OUTPUT_DIR"

# =============================================================
# Loop por cada subpasta de amostra
# =============================================================
for SAMPLE_DIR in "$INPUT_DIR"/*/; do

    SAMPLE=$(basename "$SAMPLE_DIR")
    RAW_VCF="$SAMPLE_DIR/merge_output.vcf.gz"

    # também merge_output.vcf (sem gz)
    if [[ ! -f "$RAW_VCF" ]]; then
        RAW_VCF="$SAMPLE_DIR/merge_output.vcf"
    fi

    # Pular se não encontrar VCF na subpasta
    if [[ ! -f "$RAW_VCF" ]]; then
        echo "[AVISO] VCF não encontrado em: $SAMPLE_DIR — pulando."
        continue
    fi

    echo "============================================="
    echo "Processando amostra: $SAMPLE"
    echo "============================================="

    SAMPLE_OUT="$OUTPUT_DIR/$SAMPLE"
    mkdir -p "$SAMPLE_OUT"

    FILTERED_VCF="$SAMPLE_OUT/${SAMPLE}_filtered.vcf.gz"
    TEMP_VCF="$SAMPLE_OUT/${SAMPLE}_temp_filtered.vcf.gz"
    ANN_VCF="$SAMPLE_OUT/${SAMPLE}_annotated.vcf"
    EXTRACTED_TSV="$SAMPLE_OUT/${SAMPLE}_variants.tsv"

    # ---------------------------------------------------------
    # ETAPA 1 — Filtragem com bcftools
    # ---------------------------------------------------------
    if [[ ! -f "$FILTERED_VCF" ]]; then
        echo "  [1/3] Filtrando variantes..."

        # Garantir que o VCF está indexado se for .gz
        if [[ "$RAW_VCF" == *.gz ]] && [[ ! -f "${RAW_VCF}.tbi" ]]; then
            tabix -p vcf "$RAW_VCF"
        fi


	bcftools filter \
	   -e 'FILTER="LowQual" || FORMAT/DP<15 || QUAL<15' \
	   -s FILTERED \
	    "$RAW_VCF" | \
	bcftools view \
	    -f PASS \
	    -Oz \
	    -o "$TEMP_VCF"

	tabix -p vcf "$TEMP_VCF"

	# etapa necessaria para o mLeprae 
	bcftools annotate \
	    --rename-chrs "$REMAP" \
	    "$TEMP_VCF" \
	    -Oz \
	    -o "$FILTERED_VCF"

	tabix -p vcf "$FILTERED_VCF"	

        rm -f "$TEMP_VCF" "${TEMP_VCF}.tbi"

        N_VARS=$(bcftools stats "$FILTERED_VCF" | grep "^SN.*number of SNPs:" | cut -f4)
        echo "  Variantes PASS após filtro: ${N_VARS:-desconhecido}"
    else
        echo "  [1/4] Filtro já aplicado — pulando."
    fi

    # ---------------------------------------------------------
    # ETAPA 2 — Anotação com snpEff
    # ---------------------------------------------------------
    if [[ ! -f "$ANN_VCF" ]]; then
        echo "  [2/4] Anotando com snpEff ($SNPEFF_DB)..."

        snpEff -Xmx2g \
            -v \
            -noStats \
            "$SNPEFF_DB" \
            "$FILTERED_VCF" \
            > "$ANN_VCF"
    else
        echo "  [2/4] Anotação já existe — pulando."
    fi

    # ---------------------------------------------------------
    # ETAPA 3 — selecionando apenas: posição, gene, efeito, impacto, HGVS DNA, 
    #         HGVS proteína, posição no CDS, posição no aminoácido, cobertura, AF
    # ---------------------------------------------------------
    if [[ ! -f "$EXTRACTED_TSV" ]]; then
        echo "  [3/4] Extraindo campos para tabela..."

        SnpSift extractFields \
            "$ANN_VCF" \
            CHROM \
            POS \
            REF \
            ALT \
            QUAL \
            "ANN[0].GENE" \
            "ANN[0].EFFECT" \
            "ANN[0].IMPACT" \
            "ANN[0].HGVS_C" \
            "ANN[0].HGVS_P" \
            "ANN[0].CDS_POS" \
            "ANN[0].AA_POS" \
            "GEN[0].DP" \
            "GEN[0].AD" \
            "GEN[0].AF" \
            > "$EXTRACTED_TSV"

        echo "  Tabela salva em: $EXTRACTED_TSV"
    else
        echo "  [3/3] Tabela já existe — pulando."
    fi

    echo "  Concluído: $SAMPLE"

	#======================================================
	# ETAPA 4 - converter anotação HGVS de 3 letras para 1
	#======================================================

	EXTRACTED_1L="$SAMPLE_OUT/${SAMPLE}_variants_1L.tsv"
	
	if [[ ! -f "$EXTRACTED_1L" ]]; then
	echo "[4/4] Convertendo notação de aminoácidos..."
	
	sed \
	-e 's/Ala/A/g' -e 's/Arg/R/g' -e 's/Asn/N/g' -e 's/Asp/D/g' \
        -e 's/Cys/C/g' -e 's/Gln/Q/g' -e 's/Glu/E/g' -e 's/Gly/G/g' \
        -e 's/His/H/g' -e 's/Ile/I/g' -e 's/Leu/L/g' -e 's/Lys/K/g' \
        -e 's/Met/M/g' -e 's/Phe/F/g' -e 's/Pro/P/g' -e 's/Ser/S/g' \
        -e 's/Thr/T/g' -e 's/Trp/W/g' -e 's/Tyr/Y/g' -e 's/Val/V/g' \
        -e 's/Ter/*/g' \
	"$EXTRACTED_TSV" > "$EXTRACTED_1L"
	
	fi

	#===============================================================
	# ETAPA 4b - extraindo apenas as variantes missense do gene folp
	#===============================================================

	FOLP1_TSV="$SAMPLE_OUT/${SAMPLE}_folp1_missense.tsv"

	if [[ ! -f "$FOLP1_TSV" ]]; then
	echo "Extraíndo variantes missense do gene folP1..."

	awk 'NR==1 || ($6=="folP" && $7=="missense_variant")' \
	    "$EXTRACTED_1L" > "$FOLP1_TSV"

	echo "Variantes folp1 missense: $(( $(wc -l < "$FOLP1_TSV") - 1 ))"
	
	fi
done

echo ""
echo "============================================="
echo "Todas as amostras processadas."
echo "Resultados em: $OUTPUT_DIR"
echo "============================================="
