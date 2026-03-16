"""
SBL-NGS-OXA Upstream Pipeline (Steps 1–6)

Performs quality filtering, read merging, library separation,
barcode demultiplexing, peptide extraction/counting, and count matrix assembly.

Usage:
    python upstream.py                  # run full pipeline
    python upstream.py --step filter    # run only quality filtering
    python upstream.py --step merge     # run only read merging
    python upstream.py --step separate  # run only library separation
    python upstream.py --step demux     # run only barcode demultiplexing
    python upstream.py --step peptides  # run only peptide extraction + counting
    python upstream.py --step matrix    # run only count matrix assembly
"""

import argparse
import gzip
import json
import math
import re
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import dnaio
import polars as pl

import config as cfg


# ═══════════════════════════════════════════════════════════════════════════════
# Utility helpers
# ═══════════════════════════════════════════════════════════════════════════════

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate_dna(seq: str) -> str | None:
    """Translate a DNA sequence to amino acids. Returns None if length not divisible by 3."""
    if len(seq) % 3 != 0:
        return None
    aa = []
    for i in range(0, len(seq), 3):
        codon = seq[i:i+3].upper()
        aa.append(CODON_TABLE.get(codon, "X"))
    return "".join(aa)


def canonical_rotation(peptide: str) -> str:
    """
    Canonical rotation for cyclic peptides.
    All rotations of the same cyclic sequence produce the same canonical string
    (the lexicographically largest rotation starting with the first amino acid).

    For peptides with only one occurrence of the first AA, the sequence is already canonical.
    For peptides with multiple occurrences, we generate all rotations starting with that AA
    and pick the lexicographic maximum.
    """
    if not peptide:
        return peptide
    start_aa = peptide[0]
    positions = [i for i, c in enumerate(peptide) if c == start_aa]
    if len(positions) == 1:
        return peptide
    rotations = [peptide[i:] + peptide[:i] for i in positions]
    return max(rotations)


def expected_errors(qualities: str) -> float:
    """Calculate expected errors from a Phred+33 quality string."""
    return sum(10 ** (-(ord(c) - 33) / 10) for c in qualities)


def min_quality(qualities: str) -> int:
    """Return the minimum Phred quality score from a quality string."""
    return min(ord(c) - 33 for c in qualities) if qualities else 0


def has_ambiguous_bases(seq: str) -> bool:
    """Check if sequence contains any non-ACGT characters."""
    return bool(re.search(r"[^ACGTacgt]", seq))


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    comp = {"A": "T", "T": "A", "C": "G", "G": "C",
            "a": "t", "t": "a", "c": "g", "g": "c", "N": "N", "n": "n"}
    return "".join(comp.get(b, "N") for b in reversed(seq))


def log(msg: str):
    """Print a timestamped log message."""
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def ensure_dir(path: Path):
    """Create directory if it doesn't exist."""
    path.mkdir(parents=True, exist_ok=True)


# ── Step completion tracking ──────────────────────────────────────────────────
# Each step writes a .done marker on success. This lets us distinguish a
# completed step from one that was interrupted (e.g. killed mid-stream).

def _done_marker(step_name: str) -> Path:
    return cfg.OUT_DIR / f".{step_name}.done"


def step_is_done(step_name: str) -> bool:
    return _done_marker(step_name).exists()


def mark_done(step_name: str):
    marker = _done_marker(step_name)
    marker.write_text(time.strftime("%Y-%m-%d %H:%M:%S"))


def require_step(step_name: str):
    """Exit with a clear message if a prerequisite step hasn't completed."""
    if not step_is_done(step_name):
        log(f"  ERROR: Step '{step_name}' has not completed successfully.")
        log(f"         Run:  python upstream.py --step {step_name}")
        sys.exit(1)


# ═══════════════════════════════════════════════════════════════════════════════
# Step 1: Quality Filtering
# ═══════════════════════════════════════════════════════════════════════════════

def step_filter():
    """
    Filter paired-end reads:
    - Truncate to TRUNC_LEN bp
    - Remove reads with ambiguous bases (N)
    - Remove reads with min Phred < MIN_PHRED
    - Remove R1 reads with expected errors > MAX_EE_R1
    - Remove R2 reads with expected errors > MAX_EE_R2
    """
    log("Step 1: Quality Filtering")

    if step_is_done("filter"):
        log("  Already completed — skipping. Delete .filter.done to force rerun.")
        return

    out_dir = cfg.OUT_DIR / "filtered"
    ensure_dir(out_dir)

    out_r1 = out_dir / "filtered_R1.fastq.gz"
    out_r2 = out_dir / "filtered_R2.fastq.gz"

    # Clean up any partial output from an interrupted run
    for f in [out_r1, out_r2]:
        if f.exists():
            log(f"  Removing incomplete file from previous run: {f.name}")
            f.unlink()

    stats = {
        "total_pairs": 0,
        "passed_pairs": 0,
        "failed_too_short": 0,
        "failed_ambiguous": 0,
        "failed_low_quality": 0,
        "failed_expected_errors": 0,
    }

    log(f"  Reading: {cfg.RAW_R1.name} + {cfg.RAW_R2.name}")
    log(f"  Truncate length: {cfg.TRUNC_LEN}")

    with (
        dnaio.open(str(cfg.RAW_R1), str(cfg.RAW_R2), mode="r") as reader,
        dnaio.open(str(out_r1), str(out_r2), mode="w") as writer,
    ):
        for r1, r2 in reader:
            stats["total_pairs"] += 1

            if stats["total_pairs"] % 5_000_000 == 0:
                log(f"  Processed {stats['total_pairs']:,} pairs...")

            # Truncate
            seq1 = r1.sequence[:cfg.TRUNC_LEN]
            qual1 = r1.qualities[:cfg.TRUNC_LEN]
            seq2 = r2.sequence[:cfg.TRUNC_LEN]
            qual2 = r2.qualities[:cfg.TRUNC_LEN]

            # Check length after truncation (skip if original was shorter)
            if len(seq1) < cfg.TRUNC_LEN or len(seq2) < cfg.TRUNC_LEN:
                stats["failed_too_short"] += 1
                continue

            # Ambiguous bases
            if has_ambiguous_bases(seq1) or has_ambiguous_bases(seq2):
                stats["failed_ambiguous"] += 1
                continue

            # Min quality check
            if min_quality(qual1) < cfg.MIN_PHRED or min_quality(qual2) < cfg.MIN_PHRED:
                stats["failed_low_quality"] += 1
                continue

            # Expected errors
            ee1 = expected_errors(qual1)
            ee2 = expected_errors(qual2)
            if ee1 > cfg.MAX_EE_R1 or ee2 > cfg.MAX_EE_R2:
                stats["failed_expected_errors"] += 1
                continue

            # Write passing reads (truncated)
            r1_out = dnaio.Sequence(r1.name, seq1, qual1)
            r2_out = dnaio.Sequence(r2.name, seq2, qual2)
            writer.write(r1_out, r2_out)
            stats["passed_pairs"] += 1

    # Write summary
    stats_file = out_dir / "filtering_stats.json"
    stats["pass_rate"] = f"{stats['passed_pairs']/max(stats['total_pairs'],1)*100:.1f}%"
    with open(stats_file, "w") as f:
        json.dump(stats, f, indent=2)

    log(f"  Total pairs:    {stats['total_pairs']:>12,}")
    log(f"  Passed:         {stats['passed_pairs']:>12,} ({stats['pass_rate']})")
    log(f"  Failed short:   {stats['failed_too_short']:>12,}")
    log(f"  Failed N bases: {stats['failed_ambiguous']:>12,}")
    log(f"  Failed quality: {stats['failed_low_quality']:>12,}")
    log(f"  Failed EE:      {stats['failed_expected_errors']:>12,}")
    log(f"  Output: {out_dir}")

    mark_done("filter")
    log("  Step 1 DONE.")
    return stats


# ═══════════════════════════════════════════════════════════════════════════════
# Step 2: Read Merging (FLASH)
# ═══════════════════════════════════════════════════════════════════════════════

def step_merge():
    """Merge overlapping paired-end reads using FLASH."""
    log("Step 2: Read Merging (FLASH)")

    if step_is_done("merge"):
        log("  Already completed — skipping. Delete .merge.done to force rerun.")
        return

    require_step("filter")

    filtered_dir = cfg.OUT_DIR / "filtered"
    in_r1 = filtered_dir / "filtered_R1.fastq.gz"
    in_r2 = filtered_dir / "filtered_R2.fastq.gz"

    out_dir = cfg.OUT_DIR / "merged"
    ensure_dir(out_dir)

    cmd = [
        cfg.FLASH_EXE,
        "-z",                      # compress output
        "-m", str(cfg.FLASH_MIN_OVERLAP),
        "-M", str(cfg.FLASH_MAX_OVERLAP),
        "-x", str(cfg.FLASH_MAX_MISMATCH_DENSITY),
        "-d", str(out_dir),
        "-o", "merged",
        str(in_r1),
        str(in_r2),
    ]

    log(f"  Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        log(f"  FLASH STDERR:\n{result.stderr}")
        sys.exit(1)

    # Parse FLASH output for stats
    stats = {"flash_stdout": result.stdout}
    for line in result.stdout.splitlines():
        if "Combined pairs" in line:
            stats["combined_pairs"] = line.strip()
        elif "Uncombined pairs" in line:
            stats["uncombined_pairs"] = line.strip()
        elif "Percent combined" in line:
            stats["percent_combined"] = line.strip()

    stats_file = out_dir / "merge_stats.json"
    with open(stats_file, "w") as f:
        json.dump(stats, f, indent=2)

    log(f"  {stats.get('combined_pairs', 'N/A')}")
    log(f"  {stats.get('percent_combined', 'N/A')}")
    log(f"  Output: {out_dir}")

    mark_done("merge")
    log("  Step 2 DONE.")
    return stats


# ═══════════════════════════════════════════════════════════════════════════════
# Step 3: Library Separation + Orientation Correction
# ═══════════════════════════════════════════════════════════════════════════════

def step_separate():
    """
    Separate merged reads into Npu and Ssp libraries.

    For each read:
    1. Check orientation using the conserved front/back signatures
    2. Reverse-complement reads in reverse orientation
    3. Identify library by matching library-specific primer sequences
    4. Write to library-specific output files
    """
    log("Step 3: Library Separation + Orientation Correction")

    if step_is_done("separate"):
        log("  Already completed — skipping. Delete .separate.done to force rerun.")
        return

    require_step("merge")

    merged_file = cfg.OUT_DIR / "merged" / "merged.extendedFrags.fastq.gz"

    out_dir = cfg.OUT_DIR / "separated"
    ensure_dir(out_dir)

    front_sig = cfg.FRONT_SIGNATURE
    back_sig = cfg.BACK_SIGNATURE

    # Build primer patterns for library identification
    # After orientation correction, the read should have front_signature near the start
    # Then library-specific primer follows
    npu_fw = cfg.PRIMERS["npu"]["fw"]
    ssp_fw = cfg.PRIMERS["ssp"]["fw"]

    stats = {
        "total_reads": 0,
        "forward_reads": 0,
        "reverse_reads": 0,
        "unoriented": 0,
        "npu_reads": 0,
        "ssp_reads": 0,
        "unassigned_library": 0,
    }

    npu_out = str(out_dir / "npu_reads.fastq.gz")
    ssp_out = str(out_dir / "ssp_reads.fastq.gz")

    with (
        dnaio.open(str(merged_file), mode="r") as reader,
        dnaio.open(npu_out, mode="w") as npu_writer,
        dnaio.open(ssp_out, mode="w") as ssp_writer,
    ):
        for record in reader:
            stats["total_reads"] += 1

            if stats["total_reads"] % 5_000_000 == 0:
                log(f"  Processed {stats['total_reads']:,} reads...")

            seq = record.sequence.upper()

            # Check orientation
            if front_sig in seq:
                stats["forward_reads"] += 1
                oriented_seq = seq
                oriented_qual = record.qualities
            elif back_sig in seq:
                stats["reverse_reads"] += 1
                oriented_seq = reverse_complement(seq)
                # Reverse the quality string for reverse-complemented reads
                oriented_qual = record.qualities[::-1] if record.qualities else None
            else:
                stats["unoriented"] += 1
                continue

            # Create oriented record
            rec = dnaio.Sequence(record.name, oriented_seq, oriented_qual)

            # Identify library by primer sequence
            if npu_fw in oriented_seq:
                npu_writer.write(rec)
                stats["npu_reads"] += 1
            elif ssp_fw in oriented_seq:
                ssp_writer.write(rec)
                stats["ssp_reads"] += 1
            else:
                stats["unassigned_library"] += 1

    stats_file = out_dir / "separation_stats.json"
    with open(stats_file, "w") as f:
        json.dump(stats, f, indent=2)

    log(f"  Total reads:      {stats['total_reads']:>12,}")
    log(f"  Forward orient:   {stats['forward_reads']:>12,}")
    log(f"  Reverse orient:   {stats['reverse_reads']:>12,}")
    log(f"  Unoriented:       {stats['unoriented']:>12,}")
    log(f"  Npu library:      {stats['npu_reads']:>12,}")
    log(f"  Ssp library:      {stats['ssp_reads']:>12,}")
    log(f"  Unassigned lib:   {stats['unassigned_library']:>12,}")
    log(f"  Output: {out_dir}")

    mark_done("separate")
    log("  Step 3 DONE.")
    return stats


# ═══════════════════════════════════════════════════════════════════════════════
# Step 4: Barcode Demultiplexing
# ═══════════════════════════════════════════════════════════════════════════════

def _build_barcode_lookup(library: str):
    """
    Build lookup dictionaries for front and back barcodes.
    Returns (front_seq_to_id, back_seq_to_id).
    """
    front = {seq: bc_id for bc_id, seq in cfg.FRONT_BARCODES[library].items()}
    back = {seq: bc_id for bc_id, seq in cfg.BACK_BARCODES[library].items()}
    return front, back


def _demux_library(library: str):
    """Demultiplex a single library's reads into per-sample bins."""
    log(f"  Demultiplexing {library.upper()} library...")

    in_file = cfg.OUT_DIR / "separated" / f"{library}_reads.fastq.gz"
    if not in_file.exists():
        log(f"  ERROR: {in_file} not found. Run step 'separate' first.")
        return {}

    out_dir = cfg.OUT_DIR / "demultiplexed" / library
    ensure_dir(out_dir)

    front_lookup, back_lookup = _build_barcode_lookup(library)
    front_sig = cfg.FRONT_SIGNATURE
    back_sig = cfg.BACK_SIGNATURE

    # Regex patterns to extract barcodes
    # Front: 4nt barcode immediately before the front signature
    front_pattern = re.compile(r"([ACGT]{4})" + front_sig)
    # Back: 4nt barcode immediately after the back signature
    back_pattern = re.compile(back_sig + r"([ACGT]{4})")

    sample_map = cfg.SAMPLE_MAP[library]

    # Collect sequences per sample
    sample_seqs: dict[str, list] = defaultdict(list)
    stats = {"total": 0, "assigned": 0, "unknown_barcode": 0}

    with dnaio.open(str(in_file), mode="r") as reader:
        for record in reader:
            stats["total"] += 1
            seq = record.sequence.upper()

            # Extract front barcode
            m_front = front_pattern.search(seq)
            if not m_front:
                stats["unknown_barcode"] += 1
                sample_seqs["unknown"].append(record)
                continue
            front_bc = m_front.group(1)
            front_id = front_lookup.get(front_bc)

            # Extract back barcode
            m_back = back_pattern.search(seq)
            if not m_back:
                stats["unknown_barcode"] += 1
                sample_seqs["unknown"].append(record)
                continue
            back_bc = m_back.group(1)
            back_id = back_lookup.get(back_bc)

            if front_id and back_id:
                sample_name = sample_map.get((front_id, back_id), f"{front_id}_{back_id}")
                stats["assigned"] += 1
            else:
                sample_name = "unknown"
                stats["unknown_barcode"] += 1

            sample_seqs[sample_name].append(record)

            if stats["total"] % 5_000_000 == 0:
                log(f"    Processed {stats['total']:,} reads...")

    # Write per-sample FASTQ files
    sample_counts = {}
    for sample_name, records in sample_seqs.items():
        out_file = out_dir / f"{sample_name}.fastq.gz"
        with dnaio.open(str(out_file), mode="w") as writer:
            for rec in records:
                writer.write(rec)
        sample_counts[sample_name] = len(records)
        log(f"    {sample_name}: {len(records):,} reads")

    stats["sample_counts"] = sample_counts
    return stats


def step_demux():
    """Demultiplex both libraries using dual-barcode system."""
    log("Step 4: Barcode Demultiplexing")

    if step_is_done("demux"):
        log("  Already completed — skipping. Delete .demux.done to force rerun.")
        return

    require_step("separate")

    all_stats = {}
    for library in ["npu", "ssp"]:
        all_stats[library] = _demux_library(library)

    stats_file = cfg.OUT_DIR / "demultiplexed" / "demux_stats.json"
    with open(stats_file, "w") as f:
        json.dump(all_stats, f, indent=2)

    log(f"  Output: {cfg.OUT_DIR / 'demultiplexed'}")

    mark_done("demux")
    log("  Step 4 DONE.")
    return all_stats


# ═══════════════════════════════════════════════════════════════════════════════
# Step 5: Peptide Extraction and Counting
# ═══════════════════════════════════════════════════════════════════════════════

def _extract_and_count_sample(fastq_path: Path, sample_name: str):
    """
    For a single sample FASTQ:
    1. Extract the 18-nt variable region between front and back flanks
    2. Translate to 6-AA peptide
    3. Canonicalize cyclic rotation
    4. Remove sequences with stop codons
    5. Count unique peptides

    Returns (peptide_counts: Counter, stats: dict)
    """
    front_flank = cfg.PEPTIDE_FRONT_FLANK
    back_flank = cfg.PEPTIDE_BACK_FLANK

    peptide_counts: Counter = Counter()
    stats = {
        "total_reads": 0,
        "no_front_flank": 0,
        "no_back_flank": 0,
        "wrong_length": 0,
        "stop_codon": 0,
        "counted": 0,
    }

    with dnaio.open(str(fastq_path), mode="r") as reader:
        for record in reader:
            stats["total_reads"] += 1
            seq = record.sequence.upper()

            # Find front flank position
            front_pos = seq.find(front_flank)
            if front_pos == -1:
                stats["no_front_flank"] += 1
                continue

            # Find back flank position
            back_pos = seq.find(back_flank, front_pos + len(front_flank))
            if back_pos == -1:
                stats["no_back_flank"] += 1
                continue

            # Extract variable region between flanks
            var_start = front_pos + len(front_flank)
            var_end = back_pos
            variable_region = seq[var_start:var_end]

            # Check length
            if len(variable_region) != cfg.PEPTIDE_NT_LENGTH:
                stats["wrong_length"] += 1
                continue

            # Translate
            peptide = translate_dna(variable_region)
            if peptide is None:
                stats["wrong_length"] += 1
                continue

            # Check for stop codons
            if "*" in peptide:
                stats["stop_codon"] += 1
                continue

            # Canonical rotation for cyclic peptides
            canonical = canonical_rotation(peptide)

            peptide_counts[canonical] += 1
            stats["counted"] += 1

    return peptide_counts, stats


def step_peptides():
    """Extract and count peptides from all demultiplexed samples."""
    log("Step 5: Peptide Extraction and Counting")

    if step_is_done("peptides"):
        log("  Already completed — skipping. Delete .peptides.done to force rerun.")
        return

    require_step("demux")

    demux_dir = cfg.OUT_DIR / "demultiplexed"

    out_dir = cfg.OUT_DIR / "peptide_counts"
    ensure_dir(out_dir)

    all_stats = {}

    for library in ["npu", "ssp"]:
        lib_dir = demux_dir / library
        if not lib_dir.exists():
            log(f"  WARNING: {lib_dir} not found, skipping.")
            continue

        log(f"  Processing {library.upper()} library samples...")
        lib_out_dir = out_dir / library
        ensure_dir(lib_out_dir)

        for fastq_file in sorted(lib_dir.glob("*.fastq.gz")):
            sample_name = fastq_file.stem.replace(".fastq", "")
            if sample_name == "unknown":
                continue

            log(f"    {sample_name}...")
            counts, stats = _extract_and_count_sample(fastq_file, sample_name)

            # Save counts as parquet
            if counts:
                df = pl.DataFrame({
                    "peptide": list(counts.keys()),
                    "count": list(counts.values()),
                })
                df.write_parquet(lib_out_dir / f"{sample_name}.parquet")

            all_stats[sample_name] = stats
            log(f"      reads={stats['total_reads']:,}  counted={stats['counted']:,}  "
                f"unique={len(counts):,}  stops={stats['stop_codon']:,}")

    stats_file = out_dir / "peptide_extraction_stats.json"
    with open(stats_file, "w") as f:
        json.dump(all_stats, f, indent=2)

    log(f"  Output: {out_dir}")

    mark_done("peptides")
    log("  Step 5 DONE.")
    return all_stats


# ═══════════════════════════════════════════════════════════════════════════════
# Step 6: Count Matrix Assembly
# ═══════════════════════════════════════════════════════════════════════════════

def _assemble_library_matrix(library: str):
    """
    Assemble count matrix for a single library.
    Reads all per-sample parquet files and joins them into a peptide × sample matrix.
    """
    counts_dir = cfg.OUT_DIR / "peptide_counts" / library
    if not counts_dir.exists():
        log(f"  WARNING: {counts_dir} not found, skipping {library}.")
        return None

    parquet_files = sorted(counts_dir.glob("*.parquet"))
    if not parquet_files:
        log(f"  WARNING: No parquet files found in {counts_dir}.")
        return None

    log(f"  Assembling {library.upper()} count matrix from {len(parquet_files)} samples...")

    # Read and join all sample dataframes
    matrix_df = None
    for pf in parquet_files:
        sample_name = pf.stem
        sample_df = pl.read_parquet(pf).rename({"count": sample_name})

        if matrix_df is None:
            matrix_df = sample_df
        else:
            matrix_df = matrix_df.join(sample_df, on="peptide", how="full", coalesce=True)

    # Fill nulls with 0
    matrix_df = matrix_df.fill_null(0)

    # Add total column
    sample_cols = [c for c in matrix_df.columns if c != "peptide"]
    matrix_df = matrix_df.with_columns(
        pl.sum_horizontal(sample_cols).alias("total_reads")
    )

    return matrix_df


def step_matrix():
    """Assemble count matrices for both libraries."""
    log("Step 6: Count Matrix Assembly")

    if step_is_done("matrix"):
        log("  Already completed — skipping. Delete .matrix.done to force rerun.")
        return

    require_step("peptides")

    out_dir = cfg.OUT_DIR / "count_matrices"
    ensure_dir(out_dir)

    for library in ["npu", "ssp"]:
        matrix_df = _assemble_library_matrix(library)
        if matrix_df is None:
            continue

        # Save as parquet (primary format)
        parquet_path = out_dir / f"{library}_count_matrix.parquet"
        matrix_df.write_parquet(parquet_path)

        # Also save as TSV for R compatibility
        tsv_path = out_dir / f"{library}_count_matrix.tsv"
        matrix_df.write_csv(tsv_path, separator="\t")

        n_peptides = matrix_df.height
        n_samples = len([c for c in matrix_df.columns if c not in ("peptide", "total_reads")])
        log(f"  {library.upper()}: {n_peptides:,} peptides × {n_samples} samples")
        log(f"    → {parquet_path}")
        log(f"    → {tsv_path}")

    log(f"  Output: {out_dir}")

    mark_done("matrix")
    log("  Step 6 DONE.")


# ═══════════════════════════════════════════════════════════════════════════════
# Main entry point
# ═══════════════════════════════════════════════════════════════════════════════

STEPS = {
    "filter":   step_filter,
    "merge":    step_merge,
    "separate": step_separate,
    "demux":    step_demux,
    "peptides": step_peptides,
    "matrix":   step_matrix,
}


def show_status():
    """Print completion status for every step."""
    log("Pipeline status:")
    for i, name in enumerate(STEPS, 1):
        marker = _done_marker(name)
        if marker.exists():
            when = marker.read_text().strip()
            log(f"  Step {i} ({name:>10}):  DONE  ({when})")
        else:
            log(f"  Step {i} ({name:>10}):  pending")


def main():
    parser = argparse.ArgumentParser(
        description="SBL-NGS-OXA Upstream Pipeline",
        epilog="Run steps one at a time:  python upstream.py --step filter",
    )
    parser.add_argument(
        "--step",
        choices=list(STEPS.keys()),
        help="Run a single step. If omitted, runs all steps in order.",
    )
    parser.add_argument(
        "--status",
        action="store_true",
        help="Show which steps have completed, then exit.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-run a step even if it already completed (clears its done marker).",
    )
    args = parser.parse_args()

    ensure_dir(cfg.OUT_DIR)

    if args.status:
        show_status()
        return

    # --force: clear the done marker for the requested step
    if args.force and args.step:
        marker = _done_marker(args.step)
        if marker.exists():
            marker.unlink()
            log(f"Cleared completion marker for '{args.step}'.")

    start = time.time()

    if args.step:
        STEPS[args.step]()
    else:
        log("=" * 60)
        log("SBL-NGS-OXA UPSTREAM PIPELINE")
        log("=" * 60)
        for step_name, step_fn in STEPS.items():
            log(f"\n{'─' * 60}")
            step_fn()

    elapsed = time.time() - start
    log(f"\nPipeline finished in {elapsed/60:.1f} minutes.")


if __name__ == "__main__":
    main()
