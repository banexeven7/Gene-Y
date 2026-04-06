# =============================================================================
#  run_example.R  —  LOCAL run script (RStudio / Mac)
#  Press Cmd+Shift+S to source (run all lines automatically).
#  You can minimise RStudio and do other things while it runs.
# =============================================================================

# ── Fix working directory so R finds your files ───────────────────────────────
setwd(dirname(rstudioapi::getSourceEditorContext()$path))
cat(sprintf("[Setup] Working directory: %s\n", getwd()))

# ── RAM guard: warns early if memory is already low ──────────────────────────
mem_gb <- as.numeric(system("sysctl -n hw.memsize", intern=TRUE)) / 1e9
free_approx <- mem_gb - sum(gc()[,2]) / 1e3   # rough estimate
cat(sprintf("[Setup] System RAM: %.0f GB\n", mem_gb))
if (mem_gb <= 8) {
  cat("[Setup] 8 GB system detected — using memory-safe settings.\n")
  cat("        Do NOT have other heavy apps open (Chrome tabs, Zoom, etc.)\n")
}

source("dual_ko_model.R")
source("visualization.R")


# =============================================================================
# STEP 1 — ADD YOUR DATASET PATHS HERE
# =============================================================================
#
#  Simplest: put all CSV files in the SAME FOLDER as these .R scripts.
#  Then just list the filename. No folder path needed.
#
#  If files are elsewhere, use the full path:
#    "~/Downloads/CRISPRGeneEffect.csv"
#
#  Download from: https://depmap.org/portal/download/all/  (e.g. 24Q4)
#
#    CRISPRGeneEffect.csv                               CRISPR scores    REQUIRED
#    OmicsExpressionProteinCodingGenesTPMLogp1.csv      RNA expression   recommended
#    sample_info.csv                                    cell line info   recommended
#    OmicsCNGene.csv                                    copy number      optional
#    OmicsRNAiGeneEffect.csv                            RNAi             optional
#
#  To add more datasets: add another line inside the c(...),
#  one file per line, each in quotes, separated by commas.

DATA_FILES <- c(
  "CRISPRGeneEffect.csv",                           # ← line 41: required
  "OmicsExpressionTPMLogp1HumanProteinCodingGenesStranded.csv",   # ← line 42: recommended
  "OmicsCNGeneWGS.csv",                              # ← remove # to add copy number
 "Demeter_2_combined_gene_dep_scores.csv"           # ← remove # to add RNAi
)

# sample_info.csv goes here (metadata, not gene data — kept separate)
METADATA_FILE <- "Gene.csv"    # ← line 47: or NULL if you don't have it

# Where outputs get saved (folder is created automatically)
OUTPUT_DIR <- "results"


# =============================================================================
# STEP 2 — SETTINGS
# ⚠ max_genes is set LOW (800) to prevent crashes on 8 GB RAM.
#   Only raise it if the pipeline finishes successfully at 800 first.
# =============================================================================

config <- list(
  max_genes             = 800L,   # ⚠ safe for 8 GB — raise to 1000 only after success
  latent_dim            = 32L,    # ⚠ kept small to save RAM during training
  hidden_dims           = c(256L, 128L),   # ⚠ smaller network = less RAM
  epochs                = 50L,    # lower = faster; raise to 80 once working
  batch_size            = 32L,    # ⚠ smaller batch = less RAM during training
  corr_threshold        = 0.35,
  bc_filter             = TRUE,
  bc_weight             = 2.0,
  bc_boost              = 2.0,
  top_pairs_to_simulate = 20L,
  perturbation_scale    = 2.5
)


# =============================================================================
# STEP 3 — RUNS AUTOMATICALLY (nothing to edit below)
# =============================================================================

# ── Validate files ────────────────────────────────────────────────────────────
missing <- DATA_FILES[!file.exists(DATA_FILES)]
if (length(missing) > 0) {
  stop(
    "\nCannot find these file(s):\n",
    paste("  -", missing, collapse = "\n"),
    "\n\nTo fix:\n",
    "  1. File must be in: ", getwd(), "\n",
    "  2. Or use full path: \"~/Downloads/", basename(missing[1]), "\"\n",
    "  3. Check filename matches exactly (it's case-sensitive)\n"
  )
}
cat(sprintf("[Setup] Found %d dataset file(s):\n", length(DATA_FILES)))
for (f in DATA_FILES)
  cat(sprintf("  %-60s  %.0f MB\n", basename(f), file.info(f)$size / 1e6))

metadata_arg <- if (!is.null(METADATA_FILE) && file.exists(METADATA_FILE)) {
  cat(sprintf("[Setup] Metadata: %s\n", METADATA_FILE))
  METADATA_FILE
} else {
  if (!is.null(METADATA_FILE))
    cat("[Setup] sample_info.csv not found — using cell line name matching.\n")
  NULL
}

# ── Free up RAM before the heavy work starts ──────────────────────────────────
gc(); gc()

# ── Option A: auto-discover top BC gene pairs ─────────────────────────────────
results <- run_dual_ko_pipeline(
  paths         = DATA_FILES,
  out_dir       = OUTPUT_DIR,
  metadata_path = metadata_arg,
  config        = config
)

# ── Option B: specific pair — uncomment ONE and comment out Option A above
# results <- run_dual_ko_pipeline(paths=DATA_FILES, gene_A="BRCA1", gene_B="PARP1",
#   out_dir=OUTPUT_DIR, metadata_path=metadata_arg, config=config)

# ── Plots ─────────────────────────────────────────────────────────────────────
run_all_plots(results, out_dir = OUTPUT_DIR)

# ── Summary ───────────────────────────────────────────────────────────────────
cat("\n================================================================\n")
cat("  PIPELINE COMPLETE\n")
cat("================================================================\n")
results_path <- normalizePath(OUTPUT_DIR)
cat(sprintf("  Results saved to: %s\n\n", results_path))
for (f in sort(list.files(OUTPUT_DIR, full.names = TRUE)))
  cat(sprintf("  %-50s  %s KB\n", basename(f), round(file.info(f)$size/1024, 1)))
if (!is.null(results$summary)) {
  cat("\n  Top 10 BC Dual-KO Pairs:\n\n")
  cols <- intersect(c("gene_A","gene_B","bc_gene_A","bc_gene_B","synergy_score",
                       "mean_delta_dual","top_upregulated","top_downregulated"),
                    colnames(results$summary))
  print(head(results$summary[, cols], 10), row.names = FALSE)
}
system(paste("open", shQuote(results_path)))   # opens results in Finder


