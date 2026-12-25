#!/usr/bin/env bash
# Gene-level mutation probability estimation
mkdir -p output

# 1. Reference files
GTF="ref/gencode.v38.annotation.gtf"
FASTA="ref/GRCh38.p13.genome.fa"

# 2. Input and output files
GENES="data/genes_115_denovonear.tsv"
OUT="output/denovonear_transcript_rates_115.tsv"
LOG="output/denovonear_rates.log"

# 3. Check required inputs
for f in "$GTF" "$FASTA" "$GENES"; do
    if [[ ! -s "$f" ]]; then
        echo "Missing or empty file: $f" >&2
        exit 1
    fi
done

# 4. Check the number of unique genes
N_GENES=$(awk 'NF {print $1}' "$GENES" | sort -u | wc -l)

if [[ "$N_GENES" -ne 115 ]]; then
    echo "Expected 115 genes, found $N_GENES" >&2
    exit 1
fi

# 5. Estimate gene-specific mutation probabilities
denovonear rates \
    --genes "$GENES" \
    --out "$OUT" \
    --genome-build GRCh38 \
    --gencode "$GTF" \
    --fasta "$FASTA" \
    > "$LOG" 2>&1
