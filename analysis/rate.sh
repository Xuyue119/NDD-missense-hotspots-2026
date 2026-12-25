#!/bin/bash
#SBATCH -J dnn_rate44
#SBATCH -p wang1
#SBATCH -c 2
#SBATCH -o logs/slurm_rates_%j.out
#SBATCH -e logs/slurm_rates_%j.err

set -euo pipefail

# 1. Working directory
cd "${SLURM_SUBMIT_DIR:?Run sbatch from variant_valid}"
mkdir -p input output logs

# 2. Reference files
GTF="/gdata01/user/xuy/project/2026hotspot/denovonear/ref/gencode.v38.annotation.gtf"
FASTA="/gdata01/user/xuy/project/2026hotspot/denovonear/ref/GRCh38.p13.genome.fa"

# 3. Input and output
GENES="input/genes_44_denovonear_fixed.tsv"
OUT="output/denovonear_transcript_rates_44.tsv"
LOG="logs/denovonear_rates_44.log"

# 4. Check input files
test -s "$GTF" || { echo "Missing GTF: $GTF"; exit 1; }
test -s "$FASTA" || { echo "Missing FASTA: $FASTA"; exit 1; }
test -s "$GENES" || { echo "Missing genes file: $GENES"; exit 1; }

N_GENES=$(wc -l < "$GENES")
if [ "$N_GENES" -ne 44 ]; then
    echo "ERROR: Expected 44 gene-transcript pairs, found $N_GENES"
    exit 1
fi

# 5. Runtime information
echo "Working directory: $(pwd)"
echo "Job ID: ${SLURM_JOB_ID:-NA}"
echo "Input genes: $N_GENES"
echo "GTF: $GTF"
echo "FASTA: $FASTA"
echo "Python: $(which python)"
echo "Denovonear: $(which denovonear)"
date

# 6. Run denovonear transcript mutation rates
denovonear rates \
    --genes "$GENES" \
    --out "$OUT" \
    --genome-build GRCh38 \
    --gencode "$GTF" \
    --fasta "$FASTA" \
    > "$LOG" 2>&1

# 7. Check output
test -s "$OUT" || { echo "ERROR: Rate output is missing or empty"; exit 1; }

echo "Completed denovonear rates"
echo "Output: $OUT"
wc -l "$OUT"
head -5 "$OUT"
date
