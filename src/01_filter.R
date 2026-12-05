# src/01_filter.R
# Quality filtering and primer trimming (DADA2 filterAndTrim), parallel by sample.
# Input : data/metadata/samples.csv ; raw FASTQ (read-only)
# Output: data/intermediate/filtered/*.fastq.gz ; data/intermediate/01_filter.rds ;
#         data/processed/reads_filter.csv ; validation/02_filter.txt

source(here::here("config", "config.R"))
source(here::here("src", "utils.R"))
suppressPackageStartupMessages({ library(dada2); library(ShortRead) })

start_validation(file.path(DIR$val, "02_filter.txt"))
T_START <- Sys.time()

samples  <- read.csv(file.path(DIR$meta, "samples.csv"), stringsAsFactors = FALSE)
r1 <- file.path(RAW_RUN_DIR, samples$r1_file)
r2 <- file.path(RAW_RUN_DIR, samples$r2_file)
FILT_DIR <- file.path(DIR$inter, "filtered")
dir.create(FILT_DIR, showWarnings = FALSE)
f1 <- file.path(FILT_DIR, paste0(samples$sample_id, "_R1_filt.fastq.gz"))
f2 <- file.path(FILT_DIR, paste0(samples$sample_id, "_R2_filt.fastq.gz"))
CKPT <- file.path(DIR$inter, "01_filter.rds")

# ---- 1. Parameter checks ----
step("1. Parameter checks", {
  ov <- (TRUNC_LEN[1] - TRIM_LEFT[1]) + (TRUNC_LEN[2] - TRIM_LEFT[2]) - AMPLICON_LEN
  check("expected overlap after trimming (bp)", ov, ">= 20", ov >= 20)
  frac_long <- function(f, L) {
    fs <- FastqSampler(f, n = 5000); w <- width(sread(yield(fs))); close(fs); mean(w >= L)
  }
  for (i in c(1, 10, 20)) {
    a <- frac_long(r1[i], TRUNC_LEN[1]); b <- frac_long(r2[i], TRUNC_LEN[2])
    check(paste(samples$sample_id[i], "R1 reads >= truncLen"), round(a, 4), ">= 0.99", a >= 0.99)
    check(paste(samples$sample_id[i], "R2 reads >= truncLen"), round(b, 4), ">= 0.99", b >= 0.99)
  }
})

# ---- 2. filterAndTrim (one sample per core; Windows-safe) ----
step("2. filterAndTrim", {
  if (file.exists(CKPT) && all(file.exists(f1, f2)) && !FORCE_RERUN) {
    log_line("Checkpoint found -> skipping filtering (set FORCE_RERUN <- TRUE to recompute)")
    out <- readRDS(CKPT)
  } else {
    n_cl <- min(N_THREADS, N_SAMPLES)
    log_line("Filtering ", N_SAMPLES, " samples on ", n_cl, " cores ...")
    cl <- parallel::makeCluster(n_cl)
    parallel::clusterExport(cl, c("r1", "r2", "f1", "f2", "TRUNC_LEN", "TRIM_LEFT", "MAX_EE", "TRUNC_Q"))
    pbapply::pboptions(type = "timer")
    res <- tryCatch(
      pbapply::pblapply(seq_along(r1), function(i)
        dada2::filterAndTrim(r1[i], f1[i], r2[i], f2[i],
                             truncLen = TRUNC_LEN, trimLeft = TRIM_LEFT, maxN = 0,
                             maxEE = MAX_EE, truncQ = TRUNC_Q, rm.phix = TRUE,
                             compress = TRUE, multithread = FALSE), cl = cl),
      finally = parallel::stopCluster(cl))
    out <- do.call(rbind, res)
    saveRDS(out, CKPT)
  }
  out <- as.data.frame(out)
  out$sample_id    <- samples$sample_id
  out$pct_retained <- round(out$reads.out / out$reads.in * 100, 1)
  log_print(out[, c("sample_id", "reads.in", "reads.out", "pct_retained")])
  check("reads.in equals inventory count", out$sample_id[out$reads.in != samples$reads_R1], "none",
        all(out$reads.in == samples$reads_R1))
  check("filtered files exist for all samples", sum(!file.exists(f1, f2)), "0", all(file.exists(f1, f2)))
  check("retention >= 50% in every sample", out$sample_id[out$pct_retained < 50], "none",
        all(out$pct_retained >= 50))
  log_line(sprintf("Retention: min %.1f%% | median %.1f%% | max %.1f%%   (previous run: ~52%% median)",
                   min(out$pct_retained), median(out$pct_retained), max(out$pct_retained)))
  write.csv(out[, c("sample_id", "reads.in", "reads.out", "pct_retained")],
            file.path(DIR$proc, "reads_filter.csv"), row.names = FALSE)
})

log_line(sprintf("\nTotal time: %.1f min", as.numeric(difftime(Sys.time(), T_START, units = "mins"))))
end_validation()