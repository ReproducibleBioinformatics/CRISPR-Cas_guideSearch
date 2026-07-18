#!/bin/bash
set -euo pipefail

BASE_DIR="/home/jovyan/work/shared/FullProjectFolder"
CASOFFINDER="/home/jovyan/work/shared/cas-offinder/cas-offinder"
INPUT_DIR="$BASE_DIR/negativeControl/casoffinder_inputs"
OUTPUT_DIR="$BASE_DIR/negativeControl/casoffinder_outputs"
LOG_DIR="$BASE_DIR/negativeControl/casoffinder_logs"
MAX_JOBS=$(nproc)

mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

echo "=== Cas-OFFinder negative controls ==="
echo "Input:  $INPUT_DIR"
echo "Output: $OUTPUT_DIR"
echo "Jobs:   $MAX_JOBS"
echo

job_count=0

for input_file in "$INPUT_DIR"/neg_*.txt; do
    name=$(basename "$input_file" .txt)
    out_file="$OUTPUT_DIR/${name}.tsv"
    log_file="$LOG_DIR/${name}.log"

    if [[ -f "$out_file" ]]; then
        echo "SKIP: $name"
        continue
    fi

    echo "Avvio: $name"
    "$CASOFFINDER" "$input_file" C "$out_file" > "$log_file" 2>&1 &

    job_count=$((job_count + 1))
    if (( job_count >= MAX_JOBS )); then
        wait -n 2>/dev/null || wait
        job_count=$((job_count - 1))
    fi
done

wait
echo "=== COMPLETATO ==="