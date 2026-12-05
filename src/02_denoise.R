# src/02_denoise.R
# Error model, denoising (ASV inference), read merging, length filter and chimera removal.
# Input : data/metadata/samples.csv ; data/processed/reads_filter.csv ; filtered FASTQ
# Output: data/intermediate/02_errors.rds, 03_dada.rds, 04_seqtab_nochim.rds ;
#         data/processed/reads_tracking.csv ; figures/supplementary/error_model_R1/R2.png ;
#         validation/03_denoise.txt

source(here::here("config", "config.R"))
source(here::here("src", "utils.R"))
suppressPackageStartupMessages({ library(dada2); library(ggplot2) })

start_validation(file.path(DIR$val, "03_denoise.txt"))
T_START <- Sys.time()

samples  <- read.csv(file.path(DIR$meta, "samples.csv"), stringsAsFactors = FALSE)
filt     <- read.csv(file.path(DIR$proc, "reads_filter.csv"), stringsAsFactors = FALSE)
filt     <- filt[match(samples$sample_id, filt$sample_id), ]
FILT_DIR <- file.path(DIR$inter, "filtered")
f1 <- file.path(FILT_DIR, paste0(samples$sample_id, "_R1_filt.fastq.gz"))
f2 <- file.path(FILT_DIR, paste0(samples$sample_id, "_R2_filt.fastq.gz"))
names(f1) <- names(f2) <- samples$sample_id
ckpt     <- function(name) file.path(DIR$inter, name)
use_ckpt <- function(name) file.exists(ckpt(name)) && !FORCE_RERUN
log_line("Threads: ", N_THREADS)

# ---- 1. Error model ----
step("1. Error model (learnErrors)", {
  if (use_ckpt("02_errors.rds")) {
    log_line("Checkpoint found -> skipping")
    tmp <- readRDS(ckpt("02_errors.rds")); errF <- tmp$errF; errR <- tmp$errR
  } else {
    set.seed(SEED); errF <- learnErrors(f1, multithread = N_THREADS, randomize = TRUE)
    set.seed(SEED); errR <- learnErrors(f2, multithread = N_THREADS, randomize = TRUE)
    saveRDS(list(errF = errF, errR = errR), ckpt("02_errors.rds"))
  }
  ggsave(file.path(DIR$fig_supp, "error_model_R1.png"), plotErrors(errF, nominalQ = TRUE),
         width = 9, height = 7, dpi = 300)
  ggsave(file.path(DIR$fig_supp, "error_model_R2.png"), plotErrors(errR, nominalQ = TRUE),
         width = 9, height = 7, dpi = 300)
  check("error models available (R1, R2)", c(!is.null(errF), !is.null(errR)), "TRUE, TRUE",
        !is.null(errF) && !is.null(errR))
})


# ---- 1b. Monotonic error model (binned quality scores, MiSeq i100) ----
# Binned quality scores make the loess fit dip at intermediate Q and rise at the top bin.
# Error rates cannot increase with quality: each substitution curve is made non-increasing
# (raised to the highest value at any higher Q); self-transitions = 1 - sum of errors.
step("1b. Monotonic error model", {
  mono_errfun <- function(trans) {
    err <- loessErrfun(trans)
    nuc <- c("A", "C", "G", "T")
    for (n in nuc) {
      sub <- paste0(n, "2", setdiff(nuc, n))
      for (r in sub) err[r, ] <- rev(cummax(rev(err[r, ])))
      err[paste0(n, "2", n), ] <- 1 - colSums(err[sub, , drop = FALSE])
    }
    err
  }
  errF$err_out <- mono_errfun(errF$trans)
  errR$err_out <- mono_errfun(errR$trans)
  ggsave(file.path(DIR$fig_supp, "error_model_R1_monotonic.png"), plotErrors(errF, nominalQ = TRUE),
         width = 9, height = 7, dpi = 300)
  ggsave(file.path(DIR$fig_supp, "error_model_R2_monotonic.png"), plotErrors(errR, nominalQ = TRUE),
         width = 9, height = 7, dpi = 300)
  n_up <- function(e) {
    m <- getErrors(e)
    m <- m[!rownames(m) %in% c("A2A", "C2C", "G2G", "T2T"), ]
    sum(apply(m, 1, function(x) any(diff(x) > 1e-12)))
  }
  check("no error curve increases with quality (R1, R2)", c(n_up(errF), n_up(errR)), "0, 0",
        n_up(errF) == 0 && n_up(errR) == 0)
})


# Original version
# ---- 2. Denoising ----
# step("2. Denoising (dada, pool = 'pseudo')", {
#   if (use_ckpt("03_dada.rds")) {
#     log_line("Checkpoint found -> skipping")
#     tmp <- readRDS(ckpt("03_dada.rds")); dadaF <- tmp$dadaF; dadaR <- tmp$dadaR
#   } else {
#     dadaF <- dada(f1, err = errF, pool = "pseudo", multithread = N_THREADS)
#     dadaR <- dada(f2, err = errR, pool = "pseudo", multithread = N_THREADS)
#     saveRDS(list(dadaF = dadaF, dadaR = dadaR), ckpt("03_dada.rds"))
#   }
#   names(dadaF) <- names(dadaR) <- samples$sample_id
#   nF <- sapply(dadaF, function(x) length(x$sequence))
#   nR <- sapply(dadaR, function(x) length(x$sequence))
#   log_line("Variants per sample: R1 ", min(nF), "-", max(nF), " | R2 ", min(nR), "-", max(nR))
#   check("every sample has inferred variants", names(nF)[nF == 0 | nR == 0], "none", all(nF > 0 & nR > 0))
# })

# ---- 2. Denoising: pseudo-pooling run in parallel by sample (Windows-safe) ----
# Same method as dada(pool = "pseudo"): pass 1 = each sample independently; variants found in
# >= 2 samples become priors; pass 2 = each sample again using those priors.
step("2. Denoising (pseudo-pooling, parallel by sample)", {
  if (use_ckpt("03_dada.rds")) {
    log_line("Checkpoint found -> skipping")
    tmp <- readRDS(ckpt("03_dada.rds")); dadaF <- tmp$dadaF; dadaR <- tmp$dadaR
  } else {
    n_cl <- min(16, N_SAMPLES)
    log_line("Denoising on ", n_cl, " cores (one sample per core) ...")
    cl <- parallel::makeCluster(n_cl)
    pbapply::pboptions(type = "timer")
    den <- function(f, err, priors)
      dada2::dada(f, err = err, priors = priors, multithread = FALSE, verbose = FALSE)
    pseudo <- function(files, err, label) {
      log_line(label, " pass 1/2 ...")
      p1   <- pbapply::pblapply(files, den, err = err, priors = character(0), cl = cl)
      prev <- table(unlist(lapply(p1, function(x) unique(x$sequence))))
      pri  <- names(prev)[prev >= 2]
      log_line(label, ": ", length(pri), " variants found in >= 2 samples used as priors")
      log_line(label, " pass 2/2 ...")
      p2 <- pbapply::pblapply(files, den, err = err, priors = pri, cl = cl)
      names(p2) <- names(files)
      p2
    }
    res <- tryCatch(list(F = pseudo(f1, errF, "R1"), R = pseudo(f2, errR, "R2")),
                    finally = parallel::stopCluster(cl))
    dadaF <- res$F; dadaR <- res$R
    saveRDS(list(dadaF = dadaF, dadaR = dadaR), ckpt("03_dada.rds"))
  }
  names(dadaF) <- names(dadaR) <- samples$sample_id
  nF <- sapply(dadaF, function(x) length(x$sequence))
  nR <- sapply(dadaR, function(x) length(x$sequence))
  log_line("Variants per sample: R1 ", min(nF), "-", max(nF), " | R2 ", min(nR), "-", max(nR))
  check("every sample has inferred variants", names(nF)[nF == 0 | nR == 0], "none", all(nF > 0 & nR > 0))
})

# ---- 3. Merge pairs, sequence table, length filter ----
step("3. Merge pairs and length filter", {
  mergers <- mergePairs(dadaF, f1, dadaR, f2, minOverlap = MIN_OVERLAP, maxMismatch = 0)
  seqtab  <- makeSequenceTable(mergers)
  rownames(seqtab) <- samples$sample_id
  len  <- nchar(getSequences(seqtab))
  keep <- len >= SEQ_LEN[1] & len <= SEQ_LEN[2]
  share <- sum(seqtab[, keep]) / sum(seqtab)
  log_line("ASVs after merging: ", ncol(seqtab))
  log_line("Top merged lengths (% of reads):")
  log_print(round(head(sort(tapply(colSums(seqtab), len, sum) / sum(seqtab) * 100,
                            decreasing = TRUE), 5), 2))
  check("reads within expected amplicon length", round(share * 100, 2), ">= 95%", share >= 0.95)
  seqtab <- seqtab[, keep]
})

# ---- 4. Chimera removal ----
step("4. Chimera removal (consensus)", {
  if (use_ckpt("04_seqtab_nochim.rds")) {
    log_line("Checkpoint found -> skipping")
    seqtab_nochim <- readRDS(ckpt("04_seqtab_nochim.rds"))
  } else {
    seqtab_nochim <- removeBimeraDenovo(seqtab, method = "consensus",
                                        multithread = FALSE, verbose = TRUE)
    # seqtab_nochim <- removeBimeraDenovo(seqtab, method = "consensus",
    #                                     multithread = N_THREADS, verbose = TRUE)
    # Change multithread = FALSE
    saveRDS(seqtab_nochim, ckpt("04_seqtab_nochim.rds"))
  }
  kept <- sum(seqtab_nochim) / sum(seqtab)
  log_line("ASVs: ", ncol(seqtab), " -> ", ncol(seqtab_nochim),
           "   (previous run: 14,244 -> 3,386)")
  check("reads kept after chimera removal", round(kept * 100, 1), ">= 80%", kept >= 0.80)
})

# ---- 5. Read tracking ----
step("5. Read tracking", {
  getN  <- function(x) sum(getUniques(x))
  track <- data.frame(sample_id = samples$sample_id,
                      input     = filt$reads.in,
                      filtered  = filt$reads.out,
                      denoisedF = sapply(dadaF, getN),
                      denoisedR = sapply(dadaR, getN),
                      merged    = sapply(mergers, getN),
                      nonchim   = as.numeric(rowSums(seqtab_nochim)[samples$sample_id]))
  track$pct_merged <- round(track$merged / track$denoisedF * 100, 1)
  track$pct_final  <- round(track$nonchim / track$input * 100, 1)
  rownames(track) <- NULL
  log_print(track)
  write.csv(track, file.path(DIR$proc, "reads_tracking.csv"), row.names = FALSE)
  check("merge rate >= 70% of denoised reads", track$sample_id[track$pct_merged < 70], "none",
        all(track$pct_merged >= 70))
  check("final retention >= 40% of input", track$sample_id[track$pct_final < 40], "none",
        all(track$pct_final >= 40))
  log_line(sprintf("Final reads per sample: min %s | median %s | max %s   (previous run: 102,125 - 204,791)",
                   format(min(track$nonchim), big.mark = ","),
                   format(median(track$nonchim), big.mark = ","),
                   format(max(track$nonchim), big.mark = ",")))
})

log_line(sprintf("\nTotal time: %.1f min", as.numeric(difftime(Sys.time(), T_START, units = "mins"))))
end_validation()