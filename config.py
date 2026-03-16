"""
Pipeline configuration for SBL-NGS-OXA analysis.
All paths, barcode definitions, and sequence constants in one place.
"""

from pathlib import Path

# ── Root directories ──────────────────────────────────────────────────────────
PROJECT_ROOT = Path(r"C:\Users\worms\ngs_data\2023_OXA_NGS")
SEQ_DIR      = PROJECT_ROOT / "90-957741147"
REF_DIR      = PROJECT_ROOT / "reference_sequences"
OUT_DIR      = PROJECT_ROOT / "ClaudeCode" / "output"

# ── Raw input FASTQ ──────────────────────────────────────────────────────────
RAW_R1 = SEQ_DIR / "SBL-NGS-OXA_R1_001.fastq.gz"
RAW_R2 = SEQ_DIR / "SBL-NGS-OXA_R2_001.fastq.gz"

# ── External tools ────────────────────────────────────────────────────────────
FLASH_EXE   = r"C:\Program Files (x86)\FLASH\flash.exe"
CUTADAPT_EXE = r"C:\Program Files (x86)\cutadapt\cutadapt.exe"

# ── Quality filtering parameters ─────────────────────────────────────────────
TRUNC_LEN    = 115        # truncate reads to this length
MIN_PHRED    = 10         # drop reads with any base below this
MAX_EE_R1    = 3.0        # max expected errors for R1
MAX_EE_R2    = 5.0        # max expected errors for R2
MAX_N        = 0          # max ambiguous bases allowed

# ── FLASH merge parameters ───────────────────────────────────────────────────
FLASH_MIN_OVERLAP = 10
FLASH_MAX_OVERLAP = 250
FLASH_MAX_MISMATCH_DENSITY = 0.25

# ── Conserved flanking signatures ─────────────────────────────────────────────
FRONT_SIGNATURE = "GGGCTAACAGGAGGA"
BACK_SIGNATURE  = "TCCTCCTGTTAGCCC"

# ── Peptide extraction flanks ─────────────────────────────────────────────────
PEPTIDE_FRONT_FLANK = "TGGCTTCATTGCGAGCAAT"
PEPTIDE_BACK_FLANK  = "TGTCTGTCTTACGACA"
PEPTIDE_NT_LENGTH   = 18   # 6 amino acids × 3 nt/codon

# ── Library-specific primers ─────────────────────────────────────────────────
PRIMERS = {
    "npu": {
        "fw": "AAAACGTCTACGACATCGGTG",
        "rv": "ATCGGCAGAATGCCATATTCA",
    },
    "ssp": {
        "fw": "GGAGACTGGAGTCGAAGAGGTT",
        "rv": "TCCTGTGCTCGCCAAGC",
    },
}

# ── Barcode definitions ──────────────────────────────────────────────────────
# Front barcodes: 4 nt at the 5' end, before the conserved signature
FRONT_BARCODES = {
    "npu": {"1336": "TGCA", "1534": "AATA", "1535": "AACT"},
    "ssp": {"1337": "TGCA", "1539": "ATCG", "1540": "ATGT"},
}

# Back barcodes: 4 nt at the 3' end, after the conserved signature
BACK_BARCODES = {
    "npu": {"1536": "AAGC", "1537": "ATAA", "1538": "ATTC"},
    "ssp": {"1541": "ACAT", "1542": "ACTG", "1543": "ACCA"},
}

# ── Sample mapping: (front_barcode_id, back_barcode_id) → sample name ────────
SAMPLE_MAP = {
    "npu": {
        ("1336", "1536"): "npu_initial_lib",
        ("1336", "1537"): "npu_pellet_1",
        ("1336", "1538"): "npu_pellet_2",
        ("1534", "1536"): "npu_pellet_3",
        ("1534", "1537"): "npu_supernatant_1",
        ("1534", "1538"): "npu_supernatant_2",
        ("1535", "1536"): "npu_supernatant_3",
    },
    "ssp": {
        ("1337", "1541"): "ssp_initial_lib_1",
        ("1337", "1542"): "ssp_initial_lib_2",
        ("1337", "1543"): "ssp_initial_super_1",
        ("1539", "1541"): "ssp_pellet_1",
        ("1539", "1542"): "ssp_pellet_2",
        ("1539", "1543"): "ssp_pellet_3",
        ("1540", "1541"): "ssp_supernatant_1",
        ("1540", "1542"): "ssp_supernatant_2",
        ("1540", "1543"): "ssp_supernatant_3",
    },
}

# ── DESeq2 metadata files ────────────────────────────────────────────────────
DESEQ_METADATA = {
    "npu": REF_DIR / "deseq_metadata_npu.csv",
    "ssp": REF_DIR / "deseq_metadata_ssp.csv",
}

# ── Minimum read count filter for enrichment analysis ────────────────────────
MIN_TOTAL_READS = 10
