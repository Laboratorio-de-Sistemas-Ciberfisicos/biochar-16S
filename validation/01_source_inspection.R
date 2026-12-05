# validation/01_source_inspection.R
# Phase 1: inspection of first/middle/last samples, run quality, reference values from the
# previous analysis, package versions and citations.
# Input : data/metadata/samples.csv ; RAW_RUN_DIR ; PREV_RDATA
# Output: validation/01_source_inspection.txt ; validation/verification_table.csv ;
#         docs/packages.bib ; docs/sessionInfo.txt

source(here::here("config", "config.R"))
source(here::here("src", "utils.R"))
suppressPackageStartupMessages({ library(ShortRead); library(Biostrings); library(phyloseq) })

start_validation(file.path(DIR$val, "01_source_inspection.txt"))
samples <- read.csv(file.path(DIR$meta, "samples.csv"), stringsAsFactors = FALSE)
r1 <- file.path(RAW_RUN_DIR, samples$r1_file); r2 <- file.path(RAW_RUN_DIR, samples$r2_file)
MANUAL <- c(1, 10, 20)   # first, middle, last
log_line("Manual-check samples: ", paste(samples$sample_id[MANUAL], collapse = ", "))

# ---- 1.3 Instrument and read length ----
step("1.3 Instrument and read length", {
  # Threshold 0.85: exact degenerate match; ~10% of reads carry 5'-end errors/primer variants.
  # trimLeft removes primer positions regardless, so these reads are not lost.
  for (i in MANUAL) {
    con <- gzfile(r1[i]); h <- readLines(con, n = 2); close(con)
    log_line(samples$sample_id[i], " | header: ", h[1], " | length: ", nchar(h[2]))
  }
  log_line("Instrument code in header: @M... = MiSeq ; @FS... = iSeq 100 ; @MN... = MiniSeq")
  fs <- FastqSampler(r1[1], n = 5000); w <- width(sread(yield(fs))); close(fs)
  log_line("Read-length distribution (R1, 5000 reads), top values:")
  log_print(head(sort(table(w), decreasing = TRUE), 5))
  check("read length compatible with 'iSeq 100' stated in Methods (max 2x150)", max(w), "<= 151",
        max(w) <= 151)
})

# ---- 1.5 Primer position ----
step("1.5 Primer position", {
  FWD <- DNAString(PRIMER_F); REV <- DNAString(PRIMER_R)
  frac <- function(f, p) {
    fs <- FastqSampler(f, n = 2000); r <- sread(yield(fs)); close(fs)
    r <- r[width(r) >= 25]
    c(at_start = mean(vcountPattern(p, subseq(r, 1, length(p)), fixed = FALSE) > 0),
      anywhere = mean(vcountPattern(p, r, fixed = FALSE) > 0))
  }
  for (i in MANUAL) {
    tab <- round(rbind(R1_fwd = frac(r1[i], FWD), R2_rev = frac(r2[i], REV),
                       R1_rev = frac(r1[i], REV)), 3)
    log_line(samples$sample_id[i]); log_print(tab)
    check(paste(samples$sample_id[i], "forward primer at start of R1"), tab["R1_fwd", "at_start"],
          ">= 0.85", tab["R1_fwd", "at_start"] >= 0.85)
    check(paste(samples$sample_id[i], "reverse primer at start of R2"), tab["R2_rev", "at_start"],
          ">= 0.85", tab["R2_rev", "at_start"] >= 0.85)
    check(paste(samples$sample_id[i], "no spacer (at_start ~ anywhere)"),
          tab["R1_fwd", "anywhere"] - tab["R1_fwd", "at_start"], "< 0.05",
          tab["R1_fwd", "anywhere"] - tab["R1_fwd", "at_start"] < 0.05)
    check(paste(samples$sample_id[i], "no mixed orientation (REV in R1)"), tab["R1_rev", "anywhere"],
          "< 0.05", tab["R1_rev", "anywhere"] < 0.05)
  }
})

# ---- 1.6 Run quality (Quality_Metrics.csv) ----
step("1.6 Quality_Metrics", {
  qf <- list.files(RAW_RUN_DIR, "^Quality_Metrics\\.csv$", recursive = TRUE, full.names = TRUE)
  q  <- read.csv(qf[1], check.names = FALSE, stringsAsFactors = FALSE)
  log_line("Columns: ", paste(names(q), collapse = " | "))
  col_s   <- grep("SampleID|Sample_ID", names(q), value = TRUE)[1]
  col_q30 <- grep("Q30", names(q), value = TRUE)
  col_q30 <- col_q30[grepl("%|pct|Percent", col_q30)][1]
  q30 <- tapply(q[[col_q30]], q[[col_s]], mean)
  samples$q30 <- round(as.numeric(q30[samples$bs_id]), 3)
  thr <- if (max(samples$q30, na.rm = TRUE) <= 1) 0.75 else 75
  log_print(samples[, c("sample_id", "q30")])
  check("all samples >= 75% bases Q30", samples$sample_id[samples$q30 < thr], "none",
        all(samples$q30 >= thr))
})

# ---- 1.8 Reference values from the previous run ----
step("1.8 Previous run (reference values)", {
  e <- new.env(); load(PREV_RDATA, envir = e)
  tt <- as.data.frame(as(tax_table(e$ps), "matrix"))
  log_line("ntaxa(ps) = ", ntaxa(e$ps), " | ntaxa(ps.arq) = ", ntaxa(e$ps.arq),
           " | depth = ", min(sample_sums(e$ps)), " - ", max(sample_sums(e$ps)))
  log_line("\nArchaea ASVs (taxonomy and total reads):")
  log_print(cbind(as(tax_table(e$ps.arq), "matrix")[, c("Phylum", "Order", "Genus", "Species")],
                  reads = taxa_sums(e$ps.arq)))
  log_line("\nGenera in heatmap (Fig. 5):"); log_print(rownames(e$mat))
  log_line("\nLNR A2-18 lineage:"); log_print(unique(tt[grepl("LNR", tt$Genus), 1:6]))
  log_line("\nCoprothermobacter species assignment:")
  log_print(table(tt$Species[tt$Genus %in% "Coprothermobacter"], useNA = "ifany"))
  log_line("\nArchaea per sample (Fig. 4):")
  log_print(data.frame(reads = sample_sums(e$ps.arq), total = sample_sums(e$ps),
                       pct = round(sample_sums(e$ps.arq) / sample_sums(e$ps) * 100, 3)))
})

# ---- Verification table (manual column filled in Excel) ----
step("Verification table", {
  out <- file.path(DIR$val, "verification_table.csv")
  vt <- data.frame(samples[, c("sample_id", "clg_id", "bs_id", "i7", "i5", "index_i7", "index_i5",
                               "reads_R1", "reads_R2", "cycles_R1")],
                   q30 = if ("q30" %in% names(samples)) samples$q30 else NA,
                   manual_check = seq_len(nrow(samples)) %in% MANUAL,
                   matches_lab_sheet = "", notes = "")
  if (!file.exists(out)) write.csv(vt, out, row.names = FALSE, fileEncoding = "UTF-8")
  log_line(if (file.exists(out)) "verification_table.csv ready (not overwritten if it existed)")
})

# ---- Package versions and citations ----
step("Versions and citations", {
  pk <- c("dada2", "phyloseq", "Biostrings", "ShortRead", "vegan", "ggplot2", "gplots",
          "RColorBrewer", "dplyr", "tidyr", "DECIPHER", "phangorn", "digest", "here", "pbapply")
  v <- sapply(pk, function(p) tryCatch(as.character(packageVersion(p)), error = function(e) NA))
  log_print(v); log_line(R.version.string)
  bib <- c(as.character(toBibtex(citation())),
           unlist(lapply(pk, function(p) tryCatch(as.character(toBibtex(citation(p))),
                                                  error = function(e) NULL))))
  writeLines(bib, file.path(DIR$docs, "packages.bib"))
  writeLines(capture.output(sessionInfo()), file.path(DIR$docs, "sessionInfo.txt"))
})

end_validation()