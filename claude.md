# Selection-By-Lysis NGS Pipeline — Project Instructions

## Experiment Overview

This project analyses NGS data from a **Selection-By-Lysis (SBL)** experiment on cyclic peptide libraries screened against **oxacillin**. Libraries of cyclic peptides were transformed into *E. coli* cells that expressed an oxacillin gene constitutively. Cells expressing peptides that suppress oxacillin resistance lyse and their plasmids end up in the supernatat fraction. While inactive peptides don't have an effect and the dna ends up in the pellet fraction. Enrichment of peptide sequences in the supernatant vs. the input library or pellet indicates a sensitization effect.

A detailed experimental description is in `ngs_processing_oxacillin.docx` (same folder).

## Two Library Systems

| Library | Intein | Expression | Front barcodes | Back barcodes |
|---------|--------|------------|----------------|---------------|
| **Npu** | Npu intein | Cytoplasmic | 1336, 1534, 1535 | 1536, 1537, 1538 |
| **Ssp** | Ssp intein | Periplasmic | 1337, 1539, 1540 | 1541, 1542, 1543 |

## Sample Layout

Samples are identified by a **dual-barcode** system (front barcode × back barcode). The mapping is defined in `reference_sequences/library_run_info.csv`. Key samples:

**Npu library:**
- `1336_1536` → npu_initial_lib (input)
- `1336_1537` → npu_pellet_1 | `1336_1538` → npu_pellet_2 | `1534_1536` → npu_pellet_3
- `1534_1537` → npu_supernatant_1 | `1534_1538` → npu_supernatant_2 | `1535_1536` → npu_supernatant_3

**Ssp library:**
- `1337_1541` → ssp_initial_lib_1 | `1337_1542` → ssp_initial_lib_2
- `1337_1543` → ssp_initial_super_1 (control)
- `1539_1541..1543` → ssp_pellet_1..3
- `1540_1541..1543` → ssp_supernatant_1..3

DESeq2 metadata for each library is in `reference_sequences/deseq_metadata_npu.csv` and `deseq_metadata_ssp.csv`.

## Sequencing Data

- Single multiplexed Illumina run, paired-end 143 bp reads
- Raw files: `90-957741147/SBL-NGS-OXA_R1_001.fastq.gz` (R1) and `_R2_001.fastq.gz` (R2), ~36 GB total
- All samples are pooled in a single FASTQ pair; separation is done computationally via barcodes

## Barcode and Sequence Structure

Each read contains:
1. **Front barcode region:** 4 nt barcode + conserved signature `GGGCTAACAGGAGGA`
2. **Primer region** (library-specific, see `reference_sequences/cutadapt_*.fa`)
3. **Variable peptide-encoding region:** 18 nt (encodes 6 amino acids of the cyclic peptide)
4. **Back barcode region:** conserved signature `TCCTCCTGTTAGCCC` + 4 nt barcode

Peptide extraction uses flanking sequences:
- Front flank: `TGGCTTCATTGCGAGCAAT`
- Back flank: `TGTCTGTCTTACGACA`

Library-specific primers:
- Ssp: fw `GGAGACTGGAGTCGAAGAGGTT`, rv `TCCTGTGCTCGCCAAGC`
- Npu: fw `AAAACGTCTACGACATCGGTG`, rv `ATCGGCAGAATGCCATATTCA`

## Goal: Redesigned Pipeline

Design and implement a bioinformatics pipeline that replaces the existing `oxa_processing.qmd` and `peptides_functions.R`. The new pipeline need not be written in R — use whichever language or combination of languages is most appropriate for each step. Proper documentation must be created alongside the pipeline. The new pipeline should be faster and more maintainable. It must perform the following steps:

### 1. Quality Filtering
- Filter paired-end reads (truncate to 115 bp, remove reads with ambiguous bases, Phred < 10, expected errors > 3/5 for R1/R2)
- Output filtered FASTQ files and a filtering summary
- Tool options: dada2 `filterAndTrim()`, cutadapt, fastp, or equivalent

### 2. Read Merging
- Merge overlapping paired-end reads
- Keep FLASH (compiled C, fast) or use another performant merger
- Output merged FASTQ and merge statistics

### 3. Library Separation
- Separate merged reads into Npu and Ssp libraries based on primer/signature sequences
- cutadapt is well-suited here and is already a dependency

### 4. Barcode Demultiplexing
- Assign each read to a sample using the dual-barcode system (front × back)
- Match barcodes allowing for the conserved flanking signatures
- Reads with unrecognized barcodes go to an "unknown" bin
- Output per-sample sequence lists

### 5. Peptide Extraction and Counting
- Extract the 18 nt variable region between the front flank (`TGGCTTCATTGCGAGCAAT`) and back flank (`TGTCTGTCTTACGACA`)
- Translate to 6-amino-acid peptide sequences
- Handle cyclic peptide standardization (canonical rotation so the same cyclic sequence always has the same string representation)
- Remove sequences containing stop codons
- Count unique peptide sequences per sample

### 6. Count Matrix Assembly
- Consolidate per-sample peptide counts into a single count matrix (peptide × sample)
- This is the natural boundary between upstream processing and downstream statistics

### 7. Enrichment Analysis
- Compute enrichment ratios: supernatant/input and pellet/input (log2 fold-change)
- Run DESeq2 differential analysis using the metadata files (DESeq2 is R/Bioconductor only — this step must use R)
- Npu and Ssp libraries are analysed separately
- Filter peptides with fewer than 10 total reads
- Output enrichment ratio tables and statistical summaries

### 8. Reporting
- Generate coverage statistics per sample
- Produce QC plots (quality profiles, filtering summaries)
- Produce volcano plots from DESeq2 results

## Recommended Architecture: Hybrid Python + R

The pipeline has a natural split: **upstream processing** (steps 1–6) is I/O-heavy and string-heavy, while **downstream analysis** (steps 7–8) requires R-specific statistical packages. The recommended approach:

### Upstream (Python)
Steps 1–6 should be implemented in Python. Rationale:
- **The existing R pipeline's bottlenecks are all upstream** — peptide counting, barcode matching, CSV I/O, count matrix assembly. The original project already resorted to Python helper scripts to work around R's slowness here.
- **FASTQ parsing:** Use `dnaio` (cutadapt's underlying library) — fast, paired-end-aware, already a dependency.
- **Barcode demux and peptide extraction:** Python with dictionary-based counting handles millions of string lookups efficiently.
- **Count matrix assembly:** Use `polars` (fast DataFrame library) instead of R's tidyverse or data.table. Polars supports lazy evaluation, parallel scanning, and Parquet I/O natively.
- **Intermediate file format:** Use **Parquet** instead of CSV everywhere. Parquet is compressed, columnar, and 5–10× faster to read/write than CSV. This alone is the single highest-impact performance improvement.
- **External tools:** Keep FLASH and cutadapt as subprocess calls. Both are mature, optimized tools — reimplementing them would be slower and less reliable.

### Downstream (R)
Steps 7–8 stay in R. Rationale:
- **DESeq2 has no reliable Python equivalent.** PyDESeq2 exists but does not replicate all dispersion estimation edge cases and is less validated in the literature. For publishable results, DESeq2 in R is the right choice.
- **Plotting:** R/ggplot2 excels at publication-quality statistical plots. The existing plotting code can be largely reused.
- The R portion reads the count matrix from Parquet (via the `arrow` R package) or TSV. This is the only interface between the two languages — a file on disk. No rpy2, no reticulate, no shared memory.

### Expected Performance Impact

| Bottleneck | Current approach | Recommended fix | Expected speedup |
|---|---|---|---|
| Peptide counting | Slow R loops / Python workaround | Python with dict counting | 5–20× |
| Count matrix assembly | Many large CSV reads in R | Polars reading Parquet | 10–50× |
| CSV I/O generally | `read.csv` / readr | Parquet format throughout | 5–10× |
| FASTQ parsing | ShortRead (R) | dnaio (Python) | 2–3× |
| DESeq2 analysis | Already optimized | No change needed | 1× (not a bottleneck) |

### Why Not R-Only?
The specific bottlenecks (peptide counting, CSV I/O, count matrix assembly) are exactly the tasks where Python with polars outperforms R most dramatically. The project already discovered this empirically when Python scripts had to be written to work around R speed issues. Optimizing R for these tasks (Rcpp, data.table, arrow) is possible but amounts to fighting the language.

### Why Not Python-Only?
DESeq2 is not replaceable without scientific risk. The downstream analysis is not a performance bottleneck, so there is no reason to rewrite it.

### On Workflow Managers (Snakemake)
If the pipeline will be run repeatedly with different datasets or parameters, consider adding Snakemake as an orchestration layer after the core rewrite. Snakemake provides dependency tracking, automatic re-running of changed steps, and parallelism. It works on Windows natively (unlike Nextflow, which requires JVM/Linux). But this is optional — a well-structured Python script calling subprocess for external tools is sufficient for a single-dataset pipeline.

### Windows Compatibility
Everything recommended works natively on Windows: polars, dnaio, cutadapt, FLASH (Windows binaries available), the arrow R package, DESeq2, and Quarto.

## Existing Code Reference

The current implementation lives in `scripts/2023-OXA-NGS/`:
- `peptides_functions.R` — all custom R functions (729 lines)
- `oxa_processing.qmd` — main analysis notebook (1258 lines)
- `oxa_pipeline_gpt.qmd` — a shorter refactored version (170 lines)
- `python_scripts/count_peptides.py` — Python peptide counter (used as a workaround for R speed issues)
- `python_scripts/pickle_to_csv.py` — converts Python pickle outputs to CSV for R

## Key Directories

| Path | Contents |
|------|----------|
| `90-957741147/` | Raw and processed data (116 GB) |
| `90-957741147/filtered/` | Quality-filtered FASTQ |
| `90-957741147/merged/` | Merged reads |
| `90-957741147/separated/` | Library-separated reads |
| `90-957741147/demultiplex/` | Barcode-demultiplexed reads |
| `90-957741147/npu_pep_count_csv/` | Npu peptide count CSVs |
| `90-957741147/ssp_pep_count_csv/` | Ssp peptide count CSVs |
| `90-957741147/stat_output/` | Final statistical output |
| `reference_sequences/` | Primers, barcodes, metadata |
| `scripts/2023-OXA-NGS/` | All analysis code |
