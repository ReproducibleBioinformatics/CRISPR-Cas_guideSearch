import polars as pl
import os
import glob

base_dir    = "/home/jovyan/work/shared/FullProjectFolder"
genome_dir  = os.path.join(base_dir, "offtarget/casoffinder/outputs_cpu")
uid_map     = os.path.join(base_dir, "offtarget/casoffinder/guide_uid_map.tsv")
master_file = os.path.join(base_dir, "final_library/guide_master_table.tsv")
out_summary = os.path.join(base_dir, "offtarget/casoffinder/offtarget_genome_summary.tsv")
out_long    = os.path.join(base_dir, "offtarget/casoffinder/offtarget_genome_long.tsv")

col_names = ["guide_uid", "bulge_type", "crRNA", "DNA",
             "chr", "location", "direction",
             "mismatches", "bulge_size"]

print("Leggo uid map...")
map_df = pl.read_csv(uid_map, separator="\t")
print(f"Guide in map: {len(map_df)}")

print("Leggo master table...")
master = pl.read_csv(master_file, separator="\t", infer_schema_length=10000, null_values=["", "NA"])

uid_to_seq = map_df.select(["guide_uid", "guide_sequence"])

# Per ogni guide_uid -> TUTTI i range genomici target (uno per snoRNA)
all_target_ranges = (
    uid_to_seq
    .join(
        master.select(["guide_sequence", "chr", "start", "end"])
        .filter(pl.col("chr").is_not_null())
        .unique(),
        on="guide_sequence",
        how="left"
    )
    .rename({"chr": "target_chr", "start": "target_start", "end": "target_end"})
    .filter(pl.col("target_chr").is_not_null())
)
print(f"Range target totali: {len(all_target_ranges)}")

genome_files = sorted(glob.glob(os.path.join(genome_dir, "genome_len23_chr*.tsv")))
print(f"Trovati {len(genome_files)} file genomici\n")

counts_acc = None
long_first = True

for f in genome_files:
    print(f"  Processo: {os.path.basename(f)}")

    dt = pl.read_csv(
        f,
        separator="\t",
        skip_rows=2,
        has_header=False,
        new_columns=col_names,
        infer_schema_length=10000
    )

    if len(dt) == 0:
        continue

    # Join con TUTTI i range target
    dt_joined = dt.join(all_target_ranges, on="guide_uid", how="left")

    # Marca le righe da rimuovere
    dt_joined = dt_joined.with_columns(
        (
            (pl.col("mismatches") == 0) &
            (pl.col("target_chr").is_not_null()) &
            (pl.col("chr") == pl.col("target_chr")) &
            (pl.col("location") >= pl.col("target_start")) &
            (pl.col("location") <= pl.col("target_end"))
        ).alias("is_self_match")
    )

    # Per ogni hit originale, rimuovi se almeno uno dei range lo copre
    self_match_uids_locs = (
        dt_joined.filter(pl.col("is_self_match"))
        .select(["guide_uid", "chr", "location", "direction"])
        .unique()
    )

    # Anti-join — tieni solo gli hit che NON sono self-match
    dt_clean = dt.join(
        self_match_uids_locs,
        on=["guide_uid", "chr", "location", "direction"],
        how="anti"
    )

    chunk_counts = (
        dt_clean.group_by(["guide_uid", "mismatches"])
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

    dt_long = (
        dt_clean.filter(pl.col("mismatches") <= 1)
        .join(uid_to_seq, on="guide_uid", how="left")
        .select([
            "guide_uid", "guide_sequence", "mismatches",
            "chr", "location", "direction"
        ])
    )

    if len(dt_long) > 0:
        if long_first:
            dt_long.write_csv(out_long, separator="\t")
            long_first = False
        else:
            with open(out_long, "ab") as f_out:
                f_out.write(dt_long.write_csv(separator="\t", include_header=False).encode())

    del dt, dt_joined, dt_clean, dt_long, chunk_counts, self_match_uids_locs

print("\nCounts accumulati, creo summary...")

wide = counts_acc.pivot(
    values="N",
    index="guide_uid",
    on="mismatches",
    aggregate_function="sum"
).fill_null(0)

mm_cols = [c for c in wide.columns if c != "guide_uid"]
wide = wide.rename({c: f"genome_mm{c}" for c in mm_cols})
genome_mm_cols = [c for c in wide.columns if c.startswith("genome_mm")]
wide = wide.with_columns(
    pl.sum_horizontal([pl.col(c) for c in genome_mm_cols]).alias("genome_total")
)

result = map_df.join(wide, on="guide_uid", how="left").fill_null(0)
result = result.sort("genome_total")
result.write_csv(out_summary, separator="\t")

print("\n=== COMPLETATO ===")
print(f"Summary: {out_summary}")
print(f"Long:    {out_long}")
print(f"Righe summary: {len(result)}")