# src/03_taxonomy.R
# Taxonomic assignment with SILVA 138.2 (naive Bayesian classifier), species by exact matching,
# stable ASV identifiers and export of ASV tables.
# Input : data/intermediate/04_seqtab_nochim.rds ; SILVA_TRAIN ; SILVA_SPECIES
# Output: data/intermediate/05_taxa.rds ; data/processed/asv_taxonomy.csv ; asv_counts.csv ;
#         asv_sequences.fasta ; validation/04_taxonomy.txt

source(here::here("config", "config.R"))
source(here::here("src", "utils.R"))
suppressPackageStartupMessages({ library(dada2); library(Biostrings); library(digest) })

start_validation(file.path(DIR$val, "04_taxonomy.txt"))
T_START <- Sys.time()
seqtab <- readRDS(file.path(DIR$inter, "04_seqtab_nochim.rds"))
CKPT   <- file.path(DIR$inter, "05_taxa.rds")

# ---- 1. Reference database integrity ----
step("1. Reference database integrity", {
  src <- read.csv(here("data", "sources.csv"), stringsAsFactors = FALSE)
  for (f in c(SILVA_TRAIN, SILVA_SPECIES)) {
    h <- digest(file = f, algo = "sha256")
    check(paste("SHA256 matches inventory:", basename(f)), substr(h, 1, 12), "same as sources.csv",
          h %in% src$sha256)
  }
})

# ---- 2. Taxonomy (parallel by chunks of ASVs) ----
step("2. Assign taxonomy", {
  if (file.exists(CKPT) && !FORCE_RERUN) {
    log_line("Checkpoint found -> skipping"); taxa <- readRDS(CKPT)
  } else {
    seqs   <- getSequences(seqtab)
    n_cl   <- 4                                   # each worker loads SILVA (~2-3 GB RAM)
    chunks <- split(seqs, cut(seq_along(seqs), n_cl, labels = FALSE))
    log_line("Classifying ", length(seqs), " ASVs on ", n_cl, " cores ...")
    cl <- parallel::makeCluster(n_cl)
    parallel::clusterSetRNGStream(cl, SEED)       # reproducible bootstrap
    pbapply::pboptions(type = "timer")
    res <- tryCatch(
      pbapply::pblapply(chunks, function(s, ref)
        dada2::assignTaxonomy(s, ref, tryRC = TRUE, multithread = FALSE),
        ref = SILVA_TRAIN, cl = cl),
      finally = parallel::stopCluster(cl))
    taxa <- do.call(rbind, res)[seqs, ]
    log_line("Adding species by exact matching ...")
    taxa <- addSpecies(taxa, SILVA_SPECIES)
    saveRDS(taxa, CKPT)
  }
  check("one taxonomy row per ASV, same order", nrow(taxa), ncol(seqtab),
        nrow(taxa) == ncol(seqtab) && all(rownames(taxa) == colnames(seqtab)))
})

# ---- 3. Stable ASV identifiers, exports and summary ----
step("3. ASV identifiers, exports and summary", {
  reads  <- colSums(seqtab)
  ord    <- order(reads, decreasing = TRUE)
  asv_id <- paste0("ASV", sprintf("%04d", seq_along(ord)))     # ASV0001 = most abundant
  tax <- data.frame(asv_id, sequence = colnames(seqtab)[ord],
                    length = nchar(colnames(seqtab)[ord]), total_reads = as.numeric(reads[ord]),
                    taxa[ord, , drop = FALSE], row.names = NULL, stringsAsFactors = FALSE)
  counts <- seqtab[, ord]; colnames(counts) <- asv_id
  write.csv(tax, file.path(DIR$proc, "asv_taxonomy.csv"), row.names = FALSE)
  write.csv(data.frame(sample_id = rownames(counts), counts, check.names = FALSE),
            file.path(DIR$proc, "asv_counts.csv"), row.names = FALSE)
  writeXStringSet(setNames(DNAStringSet(tax$sequence), tax$asv_id),
                  file.path(DIR$proc, "asv_sequences.fasta"))
  
  tot <- sum(tax$total_reads)
  log_line("ASVs by kingdom:"); log_print(table(tax$Kingdom, useNA = "ifany"))
  log_line("Reads by kingdom (%):")
  log_print(round(tapply(tax$total_reads, addNA(tax$Kingdom), sum) / tot * 100, 2))
  na_k <- sum(tax$total_reads[is.na(tax$Kingdom)]) / tot * 100
  check("reads unclassified at kingdom", round(na_k, 3), "< 1%", na_k < 1)
  arch <- tax$Kingdom %in% "Archaea"
  arch_pct <- sum(tax$total_reads[arch]) / tot * 100
  check("Archaea detected (382-387 bp reads now kept)", round(arch_pct, 2), "> 1% of reads", arch_pct > 1)
  log_line("Top archaeal genera (reads):")
  log_print(head(sort(tapply(tax$total_reads[arch], tax$Genus[arch], sum), decreasing = TRUE), 10))
  cm <- tax$Order %in% "Chloroplast" | tax$Family %in% "Mitochondria"
  log_line("Chloroplast/mitochondria ASVs: ", sum(cm), " (",
           round(sum(tax$total_reads[cm]) / tot * 100, 3), "% of reads) -> removed in next step")
  sp <- sum(!is.na(tax$Species))
  log_line("ASVs with exact species match: ", sp, " of ", nrow(tax))
})

log_line(sprintf("\nTotal time: %.1f min", as.numeric(difftime(Sys.time(), T_START, units = "mins"))))
end_validation()