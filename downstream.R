#!/usr/bin/env Rscript
# ============================================================================
# SBL-NGS-OXA Downstream Pipeline (Steps 7–8)
#
# Reads count matrices from the upstream Python pipeline and performs:
#   Step 7: DESeq2 enrichment analysis (per library)
#   Step 8: QC reporting and volcano plots
#
# Usage:
#   Rscript downstream.R                 # run full downstream
#   Rscript downstream.R --step deseq    # enrichment analysis only
#   Rscript downstream.R --step report   # reporting only
# ============================================================================

# ── Package loading ──────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(arrow)      # for reading parquet
})

# ── Configuration ────────────────────────────────────────────────────────────

PROJECT_ROOT    <- "C:/Users/worms/ngs_data/2023_OXA_NGS"
REF_DIR         <- file.path(PROJECT_ROOT, "reference_sequences")
PIPELINE_OUT    <- file.path(PROJECT_ROOT, "ClaudeCode", "output")
MATRIX_DIR      <- file.path(PIPELINE_OUT, "count_matrices")
DESEQ_OUT       <- file.path(PIPELINE_OUT, "deseq_results")
REPORT_OUT      <- file.path(PIPELINE_OUT, "reports")

MIN_TOTAL_READS <- 10

LIBRARIES <- c("npu", "ssp")

METADATA_FILES <- list(
  npu = file.path(REF_DIR, "deseq_metadata_npu.csv"),
  ssp = file.path(REF_DIR, "deseq_metadata_ssp.csv")
)

# ── Helpers ──────────────────────────────────────────────────────────────────

log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), paste0(...)))
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE)
}


# ============================================================================
# Step 7: DESeq2 Enrichment Analysis
# ============================================================================

run_deseq_library <- function(library) {
  log_msg("Running DESeq2 for ", toupper(library), " library...")

  # Read count matrix (try parquet first, fall back to TSV)
  parquet_path <- file.path(MATRIX_DIR, paste0(library, "_count_matrix.parquet"))
  tsv_path     <- file.path(MATRIX_DIR, paste0(library, "_count_matrix.tsv"))

  if (file.exists(parquet_path)) {
    log_msg("  Reading count matrix from parquet...")
    count_df <- as.data.frame(read_parquet(parquet_path))
  } else if (file.exists(tsv_path)) {
    log_msg("  Reading count matrix from TSV...")
    count_df <- read.delim(tsv_path, stringsAsFactors = FALSE)
  } else {
    log_msg("  ERROR: No count matrix found for ", library)
    return(NULL)
  }

  # Read metadata
  meta_path <- METADATA_FILES[[library]]
  if (!file.exists(meta_path)) {
    log_msg("  ERROR: Metadata file not found: ", meta_path)
    return(NULL)
  }
  metadata <- read.csv(meta_path, stringsAsFactors = FALSE)

  # Set up count matrix: peptides as rows, samples as columns
  rownames(count_df) <- count_df$peptide
  # Drop non-sample columns
  drop_cols <- c("peptide", "total_reads")
  sample_cols <- setdiff(colnames(count_df), drop_cols)

  # Keep only samples that are in the metadata
  shared_samples <- intersect(sample_cols, metadata$sample_id)
  if (length(shared_samples) == 0) {
    log_msg("  ERROR: No matching samples between count matrix and metadata.")
    log_msg("  Count matrix columns: ", paste(sample_cols, collapse = ", "))
    log_msg("  Metadata sample_ids: ", paste(metadata$sample_id, collapse = ", "))
    return(NULL)
  }

  count_mat <- as.matrix(count_df[, shared_samples, drop = FALSE])
  storage.mode(count_mat) <- "integer"

  # Set up column data
  col_data <- metadata[match(shared_samples, metadata$sample_id), , drop = FALSE]
  rownames(col_data) <- col_data$sample_id
  col_data$condition <- factor(col_data$condition)

  # Filter low-count peptides
  keep <- rowSums(count_mat) >= MIN_TOTAL_READS
  count_mat <- count_mat[keep, , drop = FALSE]
  log_msg("  Retained ", nrow(count_mat), " peptides (>= ", MIN_TOTAL_READS, " total reads)")

  # Check we have enough samples and conditions
  if (ncol(count_mat) < 2 || nlevels(col_data$condition) < 2) {
    log_msg("  ERROR: Need at least 2 samples and 2 conditions for DESeq2.")
    return(NULL)
  }

  # Create DESeqDataSet
  dds <- DESeqDataSetFromMatrix(
    countData = count_mat,
    colData   = col_data,
    design    = ~ condition
  )

  # Run DESeq2
  dds <- DESeq(dds)

  # Extract results for each contrast of interest
  results_list <- list()

  # Supernatant vs Input
  if ("super" %in% levels(col_data$condition) && "input" %in% levels(col_data$condition)) {
    res_super <- results(dds, contrast = c("condition", "super", "input"))
    results_list[["super_vs_input"]] <- as.data.frame(res_super)
    results_list[["super_vs_input"]]$peptide <- rownames(res_super)
    log_msg("  super vs input: ", sum(res_super$padj < 0.05, na.rm = TRUE), " significant peptides (padj < 0.05)")
  }

  # Pellet vs Input
  if ("pellet" %in% levels(col_data$condition) && "input" %in% levels(col_data$condition)) {
    res_pellet <- results(dds, contrast = c("condition", "pellet", "input"))
    results_list[["pellet_vs_input"]] <- as.data.frame(res_pellet)
    results_list[["pellet_vs_input"]]$peptide <- rownames(res_pellet)
    log_msg("  pellet vs input: ", sum(res_pellet$padj < 0.05, na.rm = TRUE), " significant peptides (padj < 0.05)")
  }

  # Supernatant vs Pellet
  if ("super" %in% levels(col_data$condition) && "pellet" %in% levels(col_data$condition)) {
    res_sp <- results(dds, contrast = c("condition", "super", "pellet"))
    results_list[["super_vs_pellet"]] <- as.data.frame(res_sp)
    results_list[["super_vs_pellet"]]$peptide <- rownames(res_sp)
    log_msg("  super vs pellet: ", sum(res_sp$padj < 0.05, na.rm = TRUE), " significant peptides (padj < 0.05)")
  }

  # Save results
  lib_out <- file.path(DESEQ_OUT, library)
  ensure_dir(lib_out)

  for (contrast_name in names(results_list)) {
    out_file <- file.path(lib_out, paste0(contrast_name, ".tsv"))
    write.table(results_list[[contrast_name]], file = out_file,
                sep = "\t", row.names = FALSE, quote = FALSE)
    log_msg("  Saved: ", out_file)
  }

  # Also save the dds object for further analysis
  saveRDS(dds, file.path(lib_out, "dds_object.rds"))

  return(results_list)
}


step_deseq <- function() {
  log_msg("Step 7: DESeq2 Enrichment Analysis")
  ensure_dir(DESEQ_OUT)

  all_results <- list()
  for (lib in LIBRARIES) {
    all_results[[lib]] <- run_deseq_library(lib)
  }

  log_msg("DESeq2 analysis complete.")
  return(all_results)
}


# ============================================================================
# Step 8: Reporting and QC Plots
# ============================================================================

generate_volcano_plot <- function(results_df, title, output_path) {
  df <- results_df[!is.na(results_df$padj), ]

  df$significance <- ifelse(df$padj < 0.05 & abs(df$log2FoldChange) > 1,
                            "Significant", "Not significant")

  p <- ggplot(df, aes(x = log2FoldChange, y = -log10(padj), color = significance)) +
    geom_point(alpha = 0.4, size = 1) +
    scale_color_manual(values = c("Significant" = "red", "Not significant" = "grey60")) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue", linewidth = 0.5) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "blue", linewidth = 0.5) +
    labs(
      title    = title,
      x        = expression(log[2]~fold~change),
      y        = expression(-log[10]~adjusted~p-value),
      color    = NULL
    ) +
    theme_minimal(base_size = 12) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5, face = "bold")
    )

  ggsave(output_path, plot = p, width = 7, height = 6, dpi = 300)
  log_msg("  Saved plot: ", output_path)
}


generate_coverage_summary <- function() {
  log_msg("  Generating coverage summary...")

  # Read pipeline stats files
  stats_files <- list(
    filtering = file.path(PIPELINE_OUT, "filtered", "filtering_stats.json"),
    merge     = file.path(PIPELINE_OUT, "merged", "merge_stats.json"),
    separation = file.path(PIPELINE_OUT, "separated", "separation_stats.json"),
    demux     = file.path(PIPELINE_OUT, "demultiplexed", "demux_stats.json"),
    peptides  = file.path(PIPELINE_OUT, "peptide_counts", "peptide_extraction_stats.json")
  )

  summary_lines <- c("# SBL-NGS-OXA Pipeline Summary",
                      paste0("Generated: ", Sys.time()),
                      "")

  for (step_name in names(stats_files)) {
    path <- stats_files[[step_name]]
    if (file.exists(path)) {
      stats <- jsonlite::fromJSON(path)
      summary_lines <- c(summary_lines,
                         paste0("## ", toupper(step_name)),
                         capture.output(str(stats)),
                         "")
    }
  }

  summary_path <- file.path(REPORT_OUT, "pipeline_summary.txt")
  writeLines(summary_lines, summary_path)
  log_msg("  Pipeline summary: ", summary_path)
}


generate_sample_barplot <- function() {
  log_msg("  Generating per-sample read count barplot...")

  for (lib in LIBRARIES) {
    parquet_path <- file.path(MATRIX_DIR, paste0(lib, "_count_matrix.parquet"))
    tsv_path     <- file.path(MATRIX_DIR, paste0(lib, "_count_matrix.tsv"))

    if (file.exists(parquet_path)) {
      count_df <- as.data.frame(read_parquet(parquet_path))
    } else if (file.exists(tsv_path)) {
      count_df <- read.delim(tsv_path, stringsAsFactors = FALSE)
    } else {
      next
    }

    drop_cols <- c("peptide", "total_reads")
    sample_cols <- setdiff(colnames(count_df), drop_cols)

    if (length(sample_cols) == 0) next

    totals <- colSums(count_df[, sample_cols, drop = FALSE], na.rm = TRUE)
    bar_df <- data.frame(sample = names(totals), reads = as.numeric(totals))

    p <- ggplot(bar_df, aes(x = reorder(sample, -reads), y = reads)) +
      geom_col(fill = "steelblue") +
      labs(
        title = paste0(toupper(lib), " Library — Reads per Sample"),
        x = "Sample", y = "Total Peptide Reads"
      ) +
      theme_minimal(base_size = 12) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5, face = "bold")
      )

    out_path <- file.path(REPORT_OUT, paste0(lib, "_sample_reads.png"))
    ggsave(out_path, plot = p, width = 8, height = 5, dpi = 300)
    log_msg("  Saved plot: ", out_path)
  }
}


step_report <- function() {
  log_msg("Step 8: Reporting and QC Plots")
  ensure_dir(REPORT_OUT)

  # Volcano plots from DESeq2 results
  for (lib in LIBRARIES) {
    lib_deseq_dir <- file.path(DESEQ_OUT, lib)
    if (!dir.exists(lib_deseq_dir)) next

    tsv_files <- list.files(lib_deseq_dir, pattern = "\\.tsv$", full.names = TRUE)
    for (tsv_file in tsv_files) {
      contrast <- tools::file_path_sans_ext(basename(tsv_file))
      res_df <- read.delim(tsv_file, stringsAsFactors = FALSE)

      if (!"padj" %in% colnames(res_df) || !"log2FoldChange" %in% colnames(res_df)) next

      plot_title <- paste0(toupper(lib), ": ", gsub("_", " ", contrast))
      plot_path  <- file.path(REPORT_OUT, paste0(lib, "_volcano_", contrast, ".png"))
      generate_volcano_plot(res_df, plot_title, plot_path)
    }
  }

  # Sample barplots
  generate_sample_barplot()

  # Pipeline summary
  tryCatch(
    generate_coverage_summary(),
    error = function(e) {
      log_msg("  Note: Could not generate coverage summary (jsonlite may not be installed). ",
              "Install with: install.packages('jsonlite')")
    }
  )

  log_msg("Reporting complete.")
}


# ============================================================================
# Main
# ============================================================================

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)

  step <- NULL
  if ("--step" %in% args) {
    idx <- which(args == "--step")
    if (idx < length(args)) {
      step <- args[idx + 1]
    }
  }

  start_time <- Sys.time()

  if (is.null(step)) {
    log_msg(strrep("=", 60))
    log_msg("SBL-NGS-OXA DOWNSTREAM PIPELINE")
    log_msg(strrep("=", 60))
    step_deseq()
    step_report()
  } else if (step == "deseq") {
    step_deseq()
  } else if (step == "report") {
    step_report()
  } else {
    cat("Unknown step:", step, "\nValid steps: deseq, report\n")
    quit(status = 1)
  }

  elapsed <- difftime(Sys.time(), start_time, units = "mins")
  log_msg(sprintf("Downstream pipeline finished in %.1f minutes.", as.numeric(elapsed)))
}

main()
