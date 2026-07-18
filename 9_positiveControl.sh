#!/bin/bash
set -euo pipefail

INPUT_FASTA="/home/jovyan/work/shared/FullProjectFolder/positiveControl/positiveControl.fasta"
OUT_DIR="/home/jovyan/work/shared/FullProjectFolder/positiveControl/output"
CAS13_DIR="/home/jovyan/work/shared/cas13/Cas13design"
SCRIPT_PATH="$CAS13_DIR/scripts/RfxCas13d_GuideScoring.R"
MODEL_INPUT="$CAS13_DIR/data/Cas13designGuidePredictorInput.csv"
MIN_LEN=80

SINGLE_DIR="$OUT_DIR/single_fasta"
RESULTS_DIR="$OUT_DIR/results"
LOG_DIR="$OUT_DIR/logs"

mkdir -p "$SINGLE_DIR" "$RESULTS_DIR" "$LOG_DIR"

DONE_LOG="$LOG_DIR/done.txt"
FAILED_LOG="$LOG_DIR/failed.txt"
SHORT_LOG="$LOG_DIR/too_short.txt"
: > "$DONE_LOG"; : > "$FAILED_LOG"; : > "$SHORT_LOG"

echo "=== Split FASTA ==="
awk -v dir="$SINGLE_DIR" '
/^>/{
    name = substr($1, 2)
    sub(/\.[0-9]+$/, "", name)
    fname = dir "/" name ".fasta"
    print > fname
    next
}
{ print > fname }
' "$INPUT_FASTA"

n=$(ls "$SINGLE_DIR"/*.fasta | wc -l)
echo "Sequenze trovate: $n"
echo

echo "=== Cas13design ==="
for fasta in "$SINGLE_DIR"/*.fasta; do
    name=$(basename "$fasta" .fasta)
    sample_out="$RESULTS_DIR/$name"
    out_csv="$sample_out/${name}_CasRxguides.csv"
    mkdir -p "$sample_out"

    if [[ -f "$out_csv" ]]; then
        echo "SKIP: $name"
        echo "$name" >> "$DONE_LOG"
        continue
    fi

    seq_len=$(tail -n +2 "$fasta" | tr -d '\n' | wc -c)
    if [[ "$seq_len" -lt "$MIN_LEN" ]]; then
        echo "SKIP troppo corto ($seq_len nt): $name"
        echo -e "$name\t$seq_len" >> "$SHORT_LOG"
        continue
    fi

    echo "Processing: $name ($seq_len nt)"
    (
        cd "$CAS13_DIR" || exit 1
        Rscript "$SCRIPT_PATH" "$fasta" "$MODEL_INPUT" true
    ) > "$LOG_DIR/${name}.log" 2>&1

    status=$?
    for ext in csv fa pdf; do
        src="$CAS13_DIR/${name}_CasRxguides.$ext"
        [[ -f "$src" ]] && mv "$src" "$sample_out/"
    done

    if [[ $status -eq 0 && -f "$out_csv" ]]; then
        echo "  → OK"
        echo "$name" >> "$DONE_LOG"
    else
        echo "  → FAILED"
        echo "$name" >> "$FAILED_LOG"
    fi
done

echo
echo "=== COMPLETATO ==="
echo "Done:    $(wc -l < "$DONE_LOG")"
echo "Failed:  $(wc -l < "$FAILED_LOG")"
echo "Short:   $(wc -l < "$SHORT_LOG")"