#!/usr/bin/env bash

# =============================================================
# Variant calling (Clair3) 
# 
# Uso:
#   bash VariantC_MLeprae.sh \
#     -i /home/user/results/alignment_data \
#     -o /home/user/results/annotation_results \
#     -r /home/user/data/ref/Mycobacterium_leprae_TN.fasta \
#     -m /home/user/data/clair3_models/ont_pytorch
# =============================================================

set -euo pipefail

#==============================
# Parameters
#==============================

while getopts "i:r:m:o:" opt; do
    case $opt in
        i) BAM_DIR="$OPTARG" ;; # amostras alinhadas do script Alig_MLeprae.sh
        r) REF="$OPTARG" ;; # arquivo fasta de genoma de ref
        m) MODEL_DIR="$OPTARG" ;; # modelo utilizado para o VC
        o) OUT="$OPTARG" ;; # output
    esac
done

: "${BAM_DIR:?Missing -b}"
: "${REF:?Missing -r}"
: "${MODEL_DIR:?Missing -m}"
: "${OUT:?Missing -o}"

THREADS=4

#==================================
# Variant Calling
#==================================

for BAM in "$BAM_DIR"/*.bam; do

    SAMPLE=$(basename "$BAM" .bam)

    echo ""
    echo "====================================="
    echo "Processing sample: $SAMPLE"
    echo "====================================="

    SAMPLE_OUT="$OUT/$SAMPLE"
    mkdir -p "$SAMPLE_OUT"
    ################################
    # Clair3 bacteria
    ################################

    if [[ ! -f "$SAMPLE_OUT/$SAMPLE_OUT.vcf.gz" ]]; then

        echo "Running Clair3..."

        run_clair3.sh \
            --bam_fn="$BAM" \
            --ref_fn="$REF" \
            --platform=ont \
            --no_phasing_for_fa \
            --haploid_sensitive \
            --include_all_ctgs \
            --enable_variant_calling_at_sequence_head_and_tail \
            --var_pct_full=1 \
            --ref_pct_full=1 \
            --threads="$THREADS" \
            --model_path="$MODEL_DIR" \
            --output="$SAMPLE_OUT"

    fi
done
