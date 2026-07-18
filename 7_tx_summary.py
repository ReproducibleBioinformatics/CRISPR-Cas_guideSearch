import polars as pl
import os
import glob

# ============================================================
# CONFIG
# ============================================================
base_dir    = "/home/jovyan/work/shared/FullProjectFolder"
tx_dir      = os.path.join(base_dir, "offtarget/casoffinder/outputs_cpu")
uid_map     = os.path.join(base_dir, "offtarget/casoffinder/guide_uid_map.tsv")
master_file = os.path.join(base_dir, "final_library/guide_master_table.tsv")
out_summary = os.path.join(base_dir, "offtarget/casoffinder/offtarget_tx_summary.tsv")
out_long    = os.path.join(base_dir, "offtarget/casoffinder/offtarget_tx_long.tsv")

col_names = ["guide_uid", "bulge_type", "crRNA", "DNA",
             "transcript_id", "location", "direction",
             "mismatches", "bulge_size"]

# ============================================================
# LEGGI MAP E MASTER
# ============================================================
print("Leggo uid map...")
map_df = pl.read_csv(uid_map, separator="\t")
print(f"Guide in map: {len(map_df)}")

print("Leggo master table...")
master = pl.read_csv(master_file, separator="\t", infer_schema_length=10000, null_values=["", "NA"])

# Per ogni guide_sequence, raccogli TUTTI i transcript target (senza versione)
master_lookup = (
    master.select(["guide_sequence", "gtf_transcript_id"])
    .with_columns(
        pl.col("gtf_transcript_id").str.split(".").list.first().alias("gtf_transcript_id_clean")
    )
    .filter(pl.col("gtf_transcript_id_clean").is_not_null())
    .group_by("guide_sequence")
    .agg(pl.col("gtf_transcript_id_clean").alias("target_transcripts"))
)
print(f"Lookup guide->transcripts: {len(master_lookup)} righe")

# Lookup guide_uid -> guide_sequence
uid_to_seq = map_df.select(["guide_uid", "guide_sequence"])

# Precomputa guide_uid -> lista transcript target
uid_lookup = (
    uid_to_seq
    .join(master_lookup, on="guide_sequence", how="left")
    .select(["guide_uid", "target_transcripts"])
)
print(f"Lookup uid->transcripts: {len(uid_lookup)} righe")

# ============================================================
# PROCESSA CHUNK
# ============================================================
tx_files = sorted(glob.glob(os.path.join(tx_dir, "transcriptome_len23_chunk*.tsv")))
print(f"Trovati {len(tx_files)} chunk\n")

counts_acc = None
long_first = True

for f in tx_files:
    print(f"  Processo: {os.path.basename(f)}")

    dt = pl.read_csv(
        f,
        separator="\t",
        skip_rows=2,
        has_header=False,
        new_columns=col_names,
        infer_schema_length=10000
    )

    # Estrai transcript_clean senza versione
    dt = (
        dt
        .with_columns(
            pl.col("transcript_id").str.split("|").list.first()
            .str.split(".").list.first()
            .alias("transcript_clean")
        )
        .join(uid_lookup, on="guide_uid", how="left")
    )

    # Rimuovi match esatti dove transcript_clean è uno dei transcript target
    dt = dt.filter(
        ~(
            (pl.col("mismatches") == 0) &
            (pl.col("target_transcripts").is_not_null()) &
            (pl.col("transcript_clean").is_in(pl.col("target_transcripts")))
        )
    )

    # Accumula counts per guida e mismatch
    chunk_counts = (
        dt.group_by(["guide_uid", "mismatches"])
        .agg(pl.len().alias("N"))
    )

    if counts_acc is None:
        counts_acc = chunk_counts
    else:
        counts_acc = (
            pl.concat([counts_acc, chunk_counts])
            .group_by(["guide_uid", "mismatches"])
            .agg(pl.col("N").sum())
        )

    # Long format — solo mm 0 e 1
    dt_long = (
        dt.filter(pl.col("mismatches") <= 1)
        .join(uid_to_seq, on="guide_uid", how="left")
        .select([
            "guide_uid", "guide_sequence", "mismatches",
            "transcript_id", "transcript_clean", "location", "direction"
        ])
    )

    if len(dt_long) > 0:
        if long_first:
            dt_long.write_csv(out_long, separator="\t")
            long_first = False
        else:
            with open(out_long, "ab") as f_out:
                f_out.write(dt_long.write_csv(separator="\t", include_header=False).encode())

    del dt, dt_long, chunk_counts

print("\nCounts accumulati, creo summary...")

# ============================================================
# PIVOT E SUMMARY
# ============================================================
wide = counts_acc.pivot(
    values="N",
    index="guide_uid",
    on="mismatches",
    aggregate_function="sum"
).fill_null(0)

mm_cols = [c for c in wide.columns if c != "guide_uid"]
wide = wide.rename({c: f"tx_mm{c}" for c in mm_cols})

tx_mm_cols = [c for c in wide.columns if c.startswith("tx_mm")]
wide = wide.with_columns(
    pl.sum_horizontal([pl.col(c) for c in tx_mm_cols]).alias("tx_total")
)

result = map_df.join(wide, on="guide_uid", how="left").fill_null(0)
result = result.sort("tx_total")

result.write_csv(out_summary, separator="\t")

print("\n=== COMPLETATO ===")
print(f"Summary: {out_summary}")
print(f"Long:    {out_long}")
print(f"Righe summary: {len(result)}")