#!/bin/bash
set -u

############################################################
# PATH
############################################################

BASE_DIR="/home/jovyan/work/shared/FullProjectFolder"

CAS13_DIR="/home/jovyan/work/shared/cas13/Cas13design"
SCRIPT_PATH="$CAS13_DIR/scripts/RfxCas13d_GuideScoring.R"
MODEL_INPUT="$CAS13_DIR/data/Cas13designGuidePredictorInput.csv"

RAW_FASTA_DIR="$BASE_DIR/fasta_all/single_fasta"
CLEAN_FASTA_DIR="$BASE_DIR/cas13design_run/fasta_single_clean"
RESULTS_DIR="$BASE_DIR/cas13design_run/results"
LOG_DIR="$BASE_DIR/cas13design_run/logs"

mkdir -p "$CLEAN_FASTA_DIR"
mkdir -p "$RESULTS_DIR"
mkdir -p "$LOG_DIR"

FAILED_LOG="$LOG_DIR/failed_targets.txt"
SHORT_LOG="$LOG_DIR/too_short_targets.txt"
DONE_LOG="$LOG_DIR/completed_targets.txt"

: > "$FAILED_LOG"
: > "$SHORT_LOG"
: > "$DONE_LOG"

############################################################
# 1. CREA FASTA PULITI
############################################################

for fasta in "$RAW_FASTA_DIR"/*.fasta; do
    [ -e "$fasta" ] || continue

    name=$(basename "$fasta" .fasta)
    out="$CLEAN_FASTA_DIR/$name.fasta"

    {
        echo ">$name"
        tail -n +2 "$fasta"
    } > "$out"
done

############################################################
# 2. RUN CAS13DESIGN
############################################################

for fasta in "$CLEAN_FASTA_DIR"/*.fasta; do
    [ -e "$fasta" ] || continue

    name=$(basename "$fasta" .fasta)
    sample_out="$RESULTS_DIR/$name"
    out_csv="$sample_out/${name}_CasRxguides.csv"

    mkdir -p "$sample_out"

    # se gia completato, salta
    if [ -f "$out_csv" ]; then
        echo "SKIP gia completato: $name"
        echo "$name" >> "$DONE_LOG"
        continue
    fi

    # controllo lunghezza sequenza
    seq_len=$(tail -n +2 "$fasta" | tr -d '\n' | wc -c)

    if [ "$seq_len" -lt 80 ]; then
        echo "SKIP troppo corto ($seq_len nt): $name"
        echo -e "$name\t$seq_len" >> "$SHORT_LOG"
        continue
    fi

    echo "Processing: $name"

    (
        cd "$CAS13_DIR" || exit 1
        Rscript "$SCRIPT_PATH" "$fasta" "$MODEL_INPUT" true
    )

    status=$?

    if [ "$status" -ne 0 ]; then
        echo "FAILED: $name"
        echo "$name" >> "$FAILED_LOG"
        continue
    fi

    mv "$CAS13_DIR/${name}_CasRxguides.csv" "$sample_out/" 2>/dev/null
    mv "$CAS13_DIR/${name}_CasRxguides.fa"  "$sample_out/" 2>/dev/null
    mv "$CAS13_DIR/${name}_CasRxguides.pdf" "$sample_out/" 2>/dev/null

    if [ -f "$out_csv" ]; then
        echo "$name" >> "$DONE_LOG"
    else
        echo "FAILED_NO_OUTPUT: $name"
        echo "$name" >> "$FAILED_LOG"
    fi
done

echo "Completato."
echo "Done log:   $DONE_LOG"
echo "Short log:  $SHORT_LOG"
echo "Failed log: $FAILED_LOG"