# CasRx snoRNA Library Pipeline

Pipeline for the design and off-target analysis of a genome-wide CasRx guide RNA library targeting human snoRNAs (small nucleolar RNAs) in OCI-AML3 cells.

## Overview

This pipeline generates CasRx guide RNAs for all annotated human snoRNAs, evaluates their transcriptomic and genomic off-target profiles using Cas-OFFinder, and produces a filtered library ready for synthesis. It also handles positive and negative control guides.

**Final library:** 10,112 guides total
- 7,234 snoRNA guides (1,476 snoRNAs, filter: tx_mm0==0, tx_mm1≤1, top 5 per snoRNA)
- 2,300 guides for 460 excluded snoRNAs (greedy selection to maximize off-target diversity)
- 45 positive control guides (9 targets, top 5 per target)
- 533 negative control guides (validated, zero off-targets)

---

## Requirements

- [Docker](https://docs.docker.com/get-docker/)
- ~50GB free disk space
- Input data archive from Zenodo (see below)

---

## Quick Start

### 1. Download files

Download the following files from Zenodo: https://zenodo.org/records/21426907?preview=1&token=eyJhbGciOiJIUzUxMiJ9.eyJpZCI6IjUwZjNmYWEwLWM2MWQtNDM5MC04NTI0LTg0MzNhMDc1MWU4OCIsImRhdGEiOnt9LCJyYW5kb20iOiIwZTMxZTVmODllZGMwODYwMDZkMDRmZWY2YTkwODEzMyJ9.bGUoR1dIVKwDjMRUji9YMAUezry4dh0v9GxfXlpnRigqbPuK7xzrPT7mZcLFoviy1H11MJ7Ta7crt0AEnK6EbA

Place them all in the **same folder**:

| File | Description |
|------|-------------|
| `crispr13.tar.gz` | Docker image |
| `cas-offinder.tar.gz` | Cas-OFFinder CPU binary (POCL/OpenCL) |
| `input_data.tar.gz` | Reference genome, transcriptome, GTF, snoRNA FASTAs, expression data |
| `script.sh` | Launch script |

### 2. Run

```bash
bash script.sh
```

This will:
1. Load the Docker image (only on first run)
2. Extract `cas-offinder` (only if not already present)
3. Extract `input_data` into `FullProjectFolder/` (only if not already present)
4. Start JupyterLab at [http://localhost:8888](http://localhost:8888)

---

## Pipeline Steps

All notebooks and scripts are in `FullProjectFolder/`. Run them in order:

### Step 1 — Generate snoRNA FASTAs
**`1_GenerateFasta.ipynb`** (R)

Fetches snoRNA sequences from snoDB and generates individual FASTA files for each snoRNA.

Output: `fasta_all/single_fasta/`

---

### Step 2 — Clean FASTAs
**`2_cleanFasta.sh`** (bash)

Standardizes FASTA headers to use only the snoDB ID.

```bash
bash 2_cleanFasta.sh
```

Output: `cas13design_run/fasta_single_clean/`

---

### Step 3 — Run Cas13design
**`3_run_cas13design.sh`** (bash)

Runs RfxCas13d guide scoring (Cas13design R package) on all snoRNA FASTAs. Generates guide sequences with scores and quartiles.

```bash
bash 3_run_cas13design.sh
```

Output: `cas13design_run/results/<snoDB_id>/<snoDB_id>_CasRxguides.csv`

⚠️ This step is computationally intensive and may take several hours depending on the number of snoRNAs and CPU cores available.

---

### Step 4 — Expression annotation
**`4_expression.ipynb`** (R)

Merges snoRNA annotation with RNA-seq expression data from OCI-AML3 cells (Ctrl and TGS1 knockdown conditions).

Output: `expression/snoRNA_all_with_expression.tsv`

---

### Step 5 — Build master guide table
**`5_masterTableGen.ipynb`** (R)

Consolidates all Cas13design CSV outputs into a single master table. Annotates duplicate guides (guides targeting multiple snoRNAs).

Output: `final_library/guide_master_table.tsv` (207,507 rows, 177,263 unique guides)

---

### Step 6 — Prepare Cas-OFFinder inputs
**`6_cas-OffFinder_prepareData.ipynb`** (R)

Generates Cas-OFFinder input files for:
- Genome (GRCh38): one file per chromosome (194 total)
- Transcriptome (Gencode v49): one file per chunk of 10,000 transcripts (54 chunks)

Output: `offtarget/casoffinder/inputs/` and `offtarget/casoffinder/guide_uid_map.tsv`

---

### Step 6.2 — Run Cas-OFFinder (genome + transcriptome)
**`6.2_cas-offFinderCPU.sh`** (bash)

Runs Cas-OFFinder in parallel (one job per CPU core) on all input files. Uses CPU mode (POCL/OpenCL).

```bash
bash 6.2_cas-offFinderCPU.sh
```

Output: `offtarget/casoffinder/outputs_cpu/`

⚠️ This is the most computationally intensive step. On a 96-core server it took ~90 hours for chr1 alone. Plan accordingly.

---

### Step 7 — Transcriptomic off-target summary
**`7_tx_summary.py`** (Python)

Post-processes Cas-OFFinder transcriptomic outputs. Removes self-matches (guide vs its own snoRNA target transcript), counts off-targets by mismatch level (mm0, mm1, mm2).

```bash
python3 7_tx_summary.py
```

Output: `offtarget/casoffinder/offtarget_tx_summary.tsv` and `offtarget_tx_long.tsv`

---

### Step 7.1 — Genomic off-target summary
**`7.1_genome_summary.py`** (Python)

Same as above but for genomic off-targets. Removes self-matches using genomic coordinates (chr:start-end). Handles guides targeting multiple snoRNAs.

```bash
python3 7.1_genome_summary.py
```

Output: `offtarget/casoffinder/offtarget_genome_summary.tsv` and `offtarget_genome_long.tsv`

---

### Step 8 — Build final complete table
**`8_jointFullMatrix.ipynb`** / **`8.1_jointFullMatrix.ipynb`** (Python)

Merges the master guide table with transcriptomic and genomic off-target summaries. Runs validation tests (self-match removal, count consistency).

Output: `final_library/guide_FINAL_complete.tsv` (207,507 rows, 44 columns)

---

### Step 9 — Positive controls: Cas13design
**`9_positiveControl.sh`** (bash)

Runs Cas13design on 9 positive control targets: 7SK, 45S rRNA, 5S rRNA, MALAT1, NEAT1, PCNA, EEF2, POLR2A, chr8 genomic region.

```bash
bash 9_positiveControl.sh
```

Output: `positiveControl/output/results/`

---

### Step 10 — Positive controls: Cas-OFFinder inputs + post-processing
**`10_positiveControlBigMatrix.ipynb`** (Python)

Generates Cas-OFFinder inputs for positive control guides, then (after running step 11) post-processes the outputs.

---

### Step 11 — Positive controls: run Cas-OFFinder
**`11_pos_casoffinder.sh`** (bash)

```bash
bash 11_pos_casoffinder.sh
```

Output: `positiveControl/casoffinder_outputs/`

---

### Step 12 — Positive controls: final table
**`12_positiveControlBigMatrixJoin.ipynb`** (Python)

Builds the final positive control table with off-target annotation.

Output: `positiveControl/pos_guide_final_table.tsv`

---

### Step 13 — Negative controls: Cas-OFFinder
**`13_1_neg_casoffinder.sh`** (bash) + **`14_negativeControl.ipynb`** (R)

Validates 533 non-targeting guides from the original CasRx paper against GRCh38 + Gencode v49 with 2 mismatches.

Output: `negativeControl/casoffinder_outputs/` (all files empty — zero hits confirmed)

---

### Step 15-16 — Final library filtering
**`15_finalCheck.ipynb`** / **`16_filtering.ipynb`** (Python)

Applies filters and produces the final library files:

| Filter | Guides | snoRNAs |
|--------|--------|---------|
| Stringent (mm0==0, mm1==0, top5) | 7,089 | 1,449 |
| Medium (mm0==0, mm1≤1, top5) | 7,234 | 1,476 |
| Relaxed (mm0≤1, mm1≤2, top5) | 8,217 | 1,673 |

**Chosen filter:** medium (mm0==0, mm1≤1, top5 by score)

For the 460 excluded snoRNAs, a greedy algorithm selects 5 guides maximizing off-target diversity across transcripts.

Output files in `final_library/`:
- `library_FINAL_ALL.tsv` — 7,234 snoRNA guides (use this for synthesis)
- `library_FINAL_SNORA.tsv` — H/ACA box snoRNAs only
- `library_FINAL_SNORD.tsv` — C/D box snoRNAs only
- `library_FINAL_scaRNA.tsv` — scaRNAs only
- `snoRNA_esclusi_top5_greedy.tsv` — 2,300 guides for 460 excluded snoRNAs
- `snoRNA_esclusi_1tx_impossibile.tsv` — 91 snoRNAs where off-target diversification is impossible
- `guide_FINAL_complete.tsv` — full unfiltered table (all 207,507 rows)
- `pos_guide_top5.tsv` — 45 positive control guides

---

## Output File Format

All output files are TSV (tab-separated). Key columns in `guide_FINAL_complete.tsv`:

| Column | Description |
|--------|-------------|
| `snodb_id` | snoDB identifier |
| `snodb_symbol` | snoRNA gene symbol |
| `snodb_box_type` | H/ACA, C/D, or scaRNA |
| `guide_sequence` | 23nt guide RNA sequence |
| `score` | Cas13design guide score |
| `quartile` | Score quartile (1-4) |
| `tx_mm0` | Off-targets with exact match on transcriptome |
| `tx_mm1` | Off-targets with 1 mismatch on transcriptome |
| `tx_mm2` | Off-targets with 2 mismatches on transcriptome |
| `tx_total` | Total transcriptomic off-targets |
| `genome_mm0` | Off-targets with exact match on genome |
| `genome_mm1` | Off-targets with 1 mismatch on genome |
| `genome_mm2` | Off-targets with 2 mismatches on genome |
| `genome_total` | Total genomic off-targets |
| `Ctrl_Input_mean` | Mean expression in control condition |
| `logFC` | Log fold-change TGS1 KD vs control |

---

## Reference Data

| File | Source |
|------|--------|
| GRCh38.primary_assembly.genome.fa | [GENCODE](https://www.gencodegenes.org/) |
| gencode.v49.annotation.gtf | GENCODE v49 |
| gencode.v49.transcripts.fa | GENCODE v49 |
| snoRNA sequences | [snoDB](https://snodb.iro.umontreal.ca/) |

---

## Software

| Tool | Version | Reference |
|------|---------|-----------|
| Cas13design | — | Wessels et al., 2020 |
| Cas-OFFinder | 3.0.0 | Bae et al., 2014 |
| R | 4.5.1 | — |
| Python | 3.11 | — |
| Polars | — | — |
| POCL (OpenCL CPU) | 3.1 | — |

---

## Citation

If you use this pipeline, please cite:

> [Paper citation — to be added]

---

## Contact

Luca Alessandri — l.alessandri@unito.it  
Molecular Biotechnology Center, University of Turin
