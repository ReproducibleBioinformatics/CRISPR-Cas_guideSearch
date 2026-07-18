#!/bin/bash
set -euo pipefail

BASE_DIR="/home/jovyan/work/shared/FullProjectFolder"

IN_DIR="$BASE_DIR/fasta_all/single_fasta"
OUT_DIR="$BASE_DIR/cas13design_run/fasta_single_clean"

mkdir -p "$OUT_DIR"

for fasta in "$IN_DIR"/*.fasta; do
    [ -e "$fasta" ] || continue

    name=$(basename "$fasta" .fasta)
    out="$OUT_DIR/$name.fasta"

    {
        echo ">$name"
        tail -n +2 "$fasta"
    } > "$out"
done

echo "FASTA puliti creati in: $OUT_DIR"