#!/bin/bash
set -euo pipefail

BASE_DIR="/home/jovyan/work/shared/FullProjectFolder"
CASOFFINDER="/home/jovyan/work/shared/cas-offinder/cas-offinder"
GENOME="$BASE_DIR/reference/GRCh38.primary_assembly.genome.fa"
CHR_DIR="$BASE_DIR/reference/chromosomes"
INPUT_DIR="$BASE_DIR/offtarget/casoffinder/inputs"
OUTPUT_DIR="$BASE_DIR/offtarget/casoffinder/outputs_cpu"
LOG_DIR="$BASE_DIR/offtarget/casoffinder/logs_cpu"
MAX_JOBS=$(nproc)

mkdir -p "$CHR_DIR" "$OUTPUT_DIR" "$LOG_DIR"

# --- Pulizia file vecchi ---
echo "=== Pulizia file vecchi ==="
# Input vecchi (genome_lenXX.txt e transcriptome_lenXX.txt senza _chr/_chunk)
find "$INPUT_DIR" -maxdepth 1 -name "genome_len*.txt" ! -name "*_chr*" -delete
find "$INPUT_DIR" -maxdepth 1 -name "transcriptome_len*.txt" ! -name "*_chunk*" -delete
# Output e log vecchi
rm -f "$OUTPUT_DIR"/*.tsv
rm -f "$LOG_DIR"/*.log
echo "Pulizia completata."
echo

# --- Step 1: split genome per cromosoma ---
echo "=== Split genome per cromosoma ==="
while read -r chr _rest; do
    out_fa="$CHR_DIR/${chr}.fa"
    if [[ ! -f "$out_fa" ]]; then
        echo "  Estraggo $chr..."
        samtools faidx "$GENOME" "$chr" > "$out_fa"
    else
        echo "  $chr già presente, skip"
    fi
done < "${GENOME}.fai"
echo "Split completato."
echo

# --- Step 2: run cas-offinder in parallelo ---
echo "=== Cas-OFFinder run CPU (parallelizzato, MAX_JOBS=$MAX_JOBS) ==="

job_count=0

for input_file in "$INPUT_DIR"/*.txt; do
    name=$(basename "$input_file" .txt)
    out_file="$OUTPUT_DIR/${name}.tsv"
    log_file="$LOG_DIR/${name}.log"

    echo "Avvio $name..."
    "$CASOFFINDER" "$input_file" C "$out_file" > "$log_file" 2>&1 &

    job_count=$((job_count + 1))
    if (( job_count >= MAX_JOBS )); then
        wait -n 2>/dev/null || wait
        job_count=$((job_count - 1))
    fi
done

wait
echo
echo "=== COMPLETATO ==="