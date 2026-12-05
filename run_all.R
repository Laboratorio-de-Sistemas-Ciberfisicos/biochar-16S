# run_all.R
# Reproduces the full analysis in order. Heavy steps are skipped when their checkpoints exist.
# Without the raw FASTQ (any computer other than the original), it rebuilds the phyloseq
# object, tables and figures from data/processed/ (included in this repository).

source(here::here("config", "config.R"))
has_raw  <- dir.exists(RAW_RUN_DIR)
has_prev <- file.exists(PREV_RDATA)

steps <- c(if (has_raw) c("src/00_inventory.R", "validation/01_source_inspection.R",
                          "src/01_filter.R", "src/02_denoise.R", "src/03_taxonomy.R"),
           if (has_prev) "validation/02_compare_previous.R",
           "src/04_phyloseq.R", "src/05_tables.R", "src/06_figures.R", "src/99_environment.R")

cat("Raw FASTQ available:", has_raw, "| Previous run available:", has_prev, "\n")
for (s in steps) {
  cat("\n########", s, "########\n")
  t0 <- Sys.time()
  source(here::here(s))
  cat(sprintf("[%s finished in %.1f min]\n", s, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}