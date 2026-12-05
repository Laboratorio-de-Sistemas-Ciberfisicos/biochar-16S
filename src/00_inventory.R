# src/00_inventory.R
# Locate raw FASTQ pairs, build sample metadata with provenance, count reads,
# compute SHA256 fingerprints and cross-check against BCLConvert reports.
# Input : config/samples_design.csv ; RAW_RUN_DIR (read-only)
# Output: data/metadata/samples.csv ; data/sources.csv ; validation/00_inventory.txt

source(here::here("config", "config.R"))
source(here::here("src", "utils.R"))
suppressPackageStartupMessages({ library(ShortRead); library(Biostrings); library(digest) })

start_validation(file.path(DIR$val, "00_inventory.txt"))
T_START <- Sys.time()

# ---- 1. Design table ----
step("1. Design table", {
  design <- read.csv(here("config", "samples_design.csv"), stringsAsFactors = FALSE)
  check("rows in design", nrow(design), N_SAMPLES, nrow(design) == N_SAMPLES)
  check("duplicated sample_id", design$sample_id[duplicated(design$sample_id)], "none",
        !anyDuplicated(design$sample_id))
  check("duplicated clg_id", design$clg_id[duplicated(design$clg_id)], "none",
        !anyDuplicated(design$clg_id))
  check("i7/i5 names known", setdiff(c(design$i7, design$i5), c(names(I7_SEQ), names(I5_SEQ))),
        "none", all(design$i7 %in% names(I7_SEQ)) && all(design$i5 %in% names(I5_SEQ)))
  
  m  <- regmatches(design$sample_id, regexec("^([TM])t([f0])BCH([0-9]+)$", design$sample_id))
  ok <- lengths(m) == 4
  check("sample_id follows [T|M]t[0|f]BCH<dose>", design$sample_id[!ok], "none", all(ok))
  m <- do.call(rbind, lapply(m, `[`, 2:4))
  design$temperature   <- ifelse(m[, 1] == "T", "Thermophilic", "Mesophilic")
  design$temperature_C <- unname(TEMP_C[m[, 1]])
  design$time          <- ifelse(m[, 2] == "0", "Initial", "Final")
  design$biochar_pct   <- as.integer(m[, 3])
  design$group         <- paste0(m[, 1], "_", design$time)
  design$bs_id         <- paste0(SAMPLE_PREFIX, design$clg_id)
  tab <- table(design$temperature, design$time)
  check("2x2 design balanced", as.vector(tab), "5 per cell", all(tab == 5))
  check("biochar doses", sort(unique(design$biochar_pct)), "0, 1, 5, 10, 15",
        identical(sort(unique(design$biochar_pct)), c(0L, 1L, 5L, 10L, 15L)))
})

# ---- 2. Locate FASTQ pairs ----
step("2. Locate FASTQ pairs", {
  all_fq <- list.files(RAW_RUN_DIR, pattern = "\\.fastq\\.gz$", recursive = TRUE, full.names = TRUE)
  log_line("FASTQ files in run folder: ", length(all_fq))
  pat    <- function(b, r) paste0("/", b, "_S[0-9]+_L001_", r, "_001\\.fastq\\.gz$")
  hitsR1 <- lapply(design$bs_id, function(b) grep(pat(b, "R1"), all_fq, value = TRUE))
  hitsR2 <- lapply(design$bs_id, function(b) grep(pat(b, "R2"), all_fq, value = TRUE))
  check("exactly one R1 per sample", design$sample_id[lengths(hitsR1) != 1], "none",
        all(lengths(hitsR1) == 1))
  check("exactly one R2 per sample", design$sample_id[lengths(hitsR2) != 1], "none",
        all(lengths(hitsR2) == 1))
  design$r1_path  <- vapply(hitsR1, function(h) if (length(h) == 1) h else NA_character_, "")
  design$r2_path  <- vapply(hitsR2, function(h) if (length(h) == 1) h else NA_character_, "")
  design$s_number <- as.integer(sub(".*_S([0-9]+)_L001_.*", "\\1", design$r1_path))
  check("S number equals CLG id", design$sample_id[design$s_number != design$clg_id], "none",
        all(design$s_number == design$clg_id))
  extra <- setdiff(all_fq, c(design$r1_path, design$r2_path))
  log_line("FASTQ not assigned to any sample: ",
           if (length(extra)) paste(basename(extra), collapse = ", ") else "none")
})

# ---- 3. Read counts and SHA256 (parallel, with progress bar) ----
step("3. Read counts and SHA256", {
  files <- c(design$r1_path, design$r2_path)
  n_cl  <- min(N_THREADS, 6)                       # cap: each worker holds ~1 GB while counting
  log_line("Processing ", length(files), " files on ", n_cl, " cores ...")
  pbapply::pboptions(type = "timer")               # progress bar with elapsed/remaining time
  cl  <- parallel::makeCluster(n_cl)
  res <- tryCatch(
    pbapply::pblapply(files, function(f) c(
      reads  = ShortRead::countFastq(f)$records,
      sha256 = digest::digest(file = f, algo = "sha256")), cl = cl),
    finally = parallel::stopCluster(cl))
  res <- do.call(rbind, res)
  n   <- nrow(design); i1 <- seq_len(n); i2 <- n + i1
  design$reads_R1  <- as.numeric(res[i1, "reads"]);  design$reads_R2  <- as.numeric(res[i2, "reads"])
  design$sha256_R1 <- res[i1, "sha256"];             design$sha256_R2 <- res[i2, "sha256"]
  design$mb_R1 <- round(file.size(design$r1_path) / 1e6, 1)
  design$mb_R2 <- round(file.size(design$r2_path) / 1e6, 1)
  check("R1 reads == R2 reads", design$sample_id[design$reads_R1 != design$reads_R2], "none",
        all(design$reads_R1 == design$reads_R2))
  check("no empty files", design$sample_id[design$reads_R1 == 0], "none", all(design$reads_R1 > 0))
  check("no duplicated SHA256 (no copied files)",
        sum(duplicated(c(design$sha256_R1, design$sha256_R2))), "0",
        !anyDuplicated(c(design$sha256_R1, design$sha256_R2)))
  log_line(sprintf("Read pairs per sample: min %s | median %s | max %s | total %s",
                   format(min(design$reads_R1), big.mark = ","),
                   format(median(design$reads_R1), big.mark = ","),
                   format(max(design$reads_R1), big.mark = ","),
                   format(sum(design$reads_R1), big.mark = ",")))
})

# ---- 4. Cross-check with BCLConvert (Adapter_Metrics.csv) ----
# This BCLConvert version reports one row per sample x read (ReadNumber 1/2) and no read counts.
# Check used instead: (AdapterBases + SampleBases) / reads = cycles per read, identical for all samples.
step("4. Cross-check with Adapter_Metrics.csv", {
  am_file <- list.files(RAW_RUN_DIR, "^Adapter_Metrics\\.csv$", recursive = TRUE, full.names = TRUE)
  check("Adapter_Metrics.csv found", length(am_file), "1", length(am_file) == 1)
  am <- read.csv(am_file[1], check.names = FALSE, stringsAsFactors = FALSE)
  log_line("Columns: ", paste(names(am), collapse = " | "))
  am$total_bases <- as.numeric(am$AdapterBases) + as.numeric(am$SampleBases)
  
  am1 <- am[am$ReadNumber == 1 & am$Sample_ID %in% design$bs_id, ]
  am2 <- am[am$ReadNumber == 2 & am$Sample_ID %in% design$bs_id, ]
  check("one R1 row and one R2 row per sample", c(nrow(am1), nrow(am2)), "20, 20",
        nrow(am1) == N_SAMPLES && nrow(am2) == N_SAMPLES)
  
  design$cycles_R1 <- am1$total_bases[match(design$bs_id, am1$Sample_ID)] / design$reads_R1
  design$cycles_R2 <- am2$total_bases[match(design$bs_id, am2$Sample_ID)] / design$reads_R2
  is_one_int <- function(x) length(unique(round(x, 6))) == 1 && all(abs(x - round(x)) < 1e-6)
  check("bases / reads = same integer for all samples (R1)", unique(round(design$cycles_R1, 3)),
        "one integer value", is_one_int(design$cycles_R1))
  check("bases / reads = same integer for all samples (R2)", unique(round(design$cycles_R2, 3)),
        "one integer value", is_one_int(design$cycles_R2))
  log_line("Mean % adapter bases: R1 = ", round(mean(am1[["% Adapter Bases"]]), 3),
           " | R2 = ", round(mean(am2[["% Adapter Bases"]]), 3))
  
  und <- am[am$ReadNumber == 1 & !am$Sample_ID %in% design$bs_id, ]
  cyc <- median(design$cycles_R1)
  log_line("Rows not in design (e.g. Undetermined): ",
           if (nrow(und)) paste(unique(und$Sample_ID), collapse = ", ") else "none",
           " | estimated read pairs: ", format(round(sum(und$total_bases) / cyc), big.mark = ","))
  log_line("Estimated total read pairs in run: ",
           format(round(sum(am$total_bases[am$ReadNumber == 1]) / cyc), big.mark = ","))
  
  idx <- am1[, c("Sample_ID", "index", "index2")]
  design$index_i7 <- idx$index [match(design$bs_id, idx$Sample_ID)]
  design$index_i5 <- idx$index2[match(design$bs_id, idx$Sample_ID)]
  rc   <- function(s) as.character(reverseComplement(DNAStringSet(s)))
  ok7  <- design$index_i7 == I7_SEQ[design$i7]
  ok5f <- design$index_i5 == I5_SEQ[design$i5]
  ok5r <- design$index_i5 == rc(I5_SEQ[design$i5])
  check("i7 index matches design", design$sample_id[!ok7], "none", all(ok7))
  check("i5 index matches design (either orientation)", design$sample_id[!(ok5f | ok5r)], "none",
        all(ok5f | ok5r))
  log_line("i5 orientation: forward = ", sum(ok5f), " | reverse-complement = ", sum(ok5r),
           "  (forward -> MiSeq-type; reverse-complement -> iSeq/NextSeq-type)")
})

# ---- 5. Write metadata and source manifest ----
step("5. Write samples.csv and sources.csv", {
  rel <- function(p) sub(paste0(RAW_RUN_DIR, "/"), "", p, fixed = TRUE)   # no personal paths in repo
  s <- design[order(design$temperature, design$time != "Initial", design$biochar_pct), ]
  s$r1_file <- rel(s$r1_path); s$r2_file <- rel(s$r2_path)
  keep <- c("sample_id", "clg_id", "bs_id", "s_number", "temperature", "temperature_C", "time",
            "biochar_pct", "group", "i7", "i5", "index_i7", "index_i5", "r1_file", "r2_file",
            "reads_R1", "reads_R2", "cycles_R1", "cycles_R2", "mb_R1", "mb_R2")
  write.csv(s[, keep], file.path(DIR$meta, "samples.csv"), row.names = FALSE)
  
  src <- rbind(
    data.frame(sample_id = s$sample_id, read = "R1", file = s$r1_file,
               bytes = file.size(s$r1_path), reads = s$reads_R1, sha256 = s$sha256_R1),
    data.frame(sample_id = s$sample_id, read = "R2", file = s$r2_file,
               bytes = file.size(s$r2_path), reads = s$reads_R2, sha256 = s$sha256_R2))
  for (f in c(SILVA_TRAIN, SILVA_SPECIES)) if (file.exists(f))
    src <- rbind(src, data.frame(sample_id = NA, read = "reference_db", file = basename(f),
                                 bytes = file.size(f), reads = NA,
                                 sha256 = digest(file = f, algo = "sha256")))
  write.csv(src, here("data", "sources.csv"), row.names = FALSE)
  check("samples.csv rows", nrow(s), N_SAMPLES, nrow(s) == N_SAMPLES)
  check("sources.csv FASTQ rows", sum(src$read %in% c("R1", "R2")), 2 * N_SAMPLES,
        sum(src$read %in% c("R1", "R2")) == 2 * N_SAMPLES)
  check("SILVA files fingerprinted", sum(src$read == "reference_db"), "2",
        sum(src$read == "reference_db") == 2)
})

log_line(sprintf("\nTotal time: %.1f min", as.numeric(difftime(Sys.time(), T_START, units = "mins"))))
end_validation()