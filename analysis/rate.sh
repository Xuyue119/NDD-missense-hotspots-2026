# 1. Working directory
cd "${SLURM_SUBMIT_DIR:?Run sbatch from variant_valid}"

# 2. Reference files
GTF="ref/gencode.v38.annotation.gtf"
FASTA="ref/GRCh38.p13.genome.fa"

# 3. Input and output
GENES="data/genes_115_denovonear.tsv"
OUT="output/denovonear_transcript_rates_115.tsv"

# 4. Check input files
test -s "$GTF" || { echo "Missing GTF: $GTF"; exit 1; }
test -s "$FASTA" || { echo "Missing FASTA: $FASTA"; exit 1; }
test -s "$GENES" || { echo "Missing genes file: $GENES"; exit 1; }

N_GENES=$(wc -l < "$GENES")
if [ "$N_GENES" -ne 44 ]; then
    echo "ERROR: Expected 44 gene-transcript pairs, found $N_GENES"
    exit 1
fi

# 5. Run denovonear transcript mutation rates
denovonear rates \
    --genes "$GENES" \
    --out "$OUT" \
    --genome-build GRCh38 \
    --gencode "$GTF" \
    --fasta "$FASTA" \
    > "$LOG" 2>&1

# 6. Check output
test -s "$OUT" || { echo "ERROR: Rate output is missing or empty"; exit 1; }
