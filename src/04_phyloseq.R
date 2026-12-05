# src/04_phyloseq.R
# Build the phyloseq object from the processed tables (runs without FASTQ or heavy
# intermediates) and remove non-target lineages.
# Input : data/metadata/samples.csv ; data/processed/asv_counts.csv, asv_taxonomy.csv,
#         asv_sequences.fasta
# Output: data/intermediate/06_phyloseq.rds ; data/processed/filtering_summary.csv ;
#         validation/05_phyloseq.txt

source(here::here("config", "config.R"))
source(here::here("src", "utils.R"))
suppressPackageStartupMessages({ library(phyloseq); library(Biostrings) })

start_validation(file.path(DIR$val, "05_phyloseq.txt"))

# ---- 1. Load and match tables ----
step("1. Load and match tables", {
  samples <- read.csv(file.path(DIR$meta, "samples.csv"), stringsAsFactors = FALSE)
  counts  <- read.csv(file.path(DIR$proc, "asv_counts.csv"), check.names = FALSE,
                      stringsAsFactors = FALSE)
  tax     <- read.csv(file.path(DIR$proc, "asv_taxonomy.csv"), stringsAsFactors = FALSE)
  seqs    <- readDNAStringSet(file.path(DIR$proc, "asv_sequences.fasta"))
  asv_cols <- setdiff(names(counts), "sample_id")
  check("samples in counts but not in metadata", setdiff(counts$sample_id, samples$sample_id),
        "none", length(setdiff(counts$sample_id, samples$sample_id)) == 0)
  check("samples in metadata but not in counts", setdiff(samples$sample_id, counts$sample_id),
        "none", length(setdiff(samples$sample_id, counts$sample_id)) == 0)
  check("ASV ids identical in counts, taxonomy and FASTA",
        c(length(asv_cols), nrow(tax), length(seqs)), "same ids in same order",
        identical(asv_cols, tax$asv_id) && identical(names(seqs), tax$asv_id))
})

# ---- 2. Build phyloseq object ----
step("2. Build phyloseq object", {
  m  <- as.matrix(counts[, asv_cols]); rownames(m) <- counts$sample_id
  sd <- samples; rownames(sd) <- sd$sample_id
  sd$temperature <- factor(sd$temperature, levels = c("Mesophilic", "Thermophilic"))
  sd$time        <- factor(sd$time, levels = c("Initial", "Final"))
  sd$group       <- factor(sd$group, levels = c("M_Initial", "M_Final", "T_Initial", "T_Final"))
  ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  tt <- as.matrix(tax[, ranks]); rownames(tt) <- tax$asv_id
  ps_raw <- phyloseq(otu_table(m, taxa_are_rows = FALSE), sample_data(sd), tax_table(tt), seqs)
  check("phyloseq dimensions (samples, ASVs)", c(nsamples(ps_raw), ntaxa(ps_raw)),
        paste(N_SAMPLES, nrow(tax), sep = ", "),
        nsamples(ps_raw) == N_SAMPLES && ntaxa(ps_raw) == nrow(tax))
})

# ---- 3. Remove non-target lineages ----
step("3. Remove non-target lineages", {
  tx <- as.data.frame(as(tax_table(ps_raw), "matrix"), stringsAsFactors = FALSE)
  rules <- list(eukaryota         = tx$Kingdom %in% "Eukaryota",
                unassigned_phylum = is.na(tx$Phylum),
                chloroplast       = tx$Order %in% "Chloroplast",
                mitochondria      = tx$Family %in% "Mitochondria")
  tot  <- sum(taxa_sums(ps_raw))
  summ <- data.frame(rule  = names(rules),
                     asvs  = sapply(rules, sum),
                     reads = sapply(rules, function(r) sum(taxa_sums(ps_raw)[r])),
                     row.names = NULL)
  summ$pct_reads <- round(summ$reads / tot * 100, 4)
  log_print(summ)
  write.csv(summ, file.path(DIR$proc, "filtering_summary.csv"), row.names = FALSE)
  drop <- Reduce(`|`, rules)
  ps   <- prune_taxa(!drop, ps_raw)
  removed <- 1 - sum(taxa_sums(ps)) / tot
  log_line("ASVs: ", ntaxa(ps_raw), " -> ", ntaxa(ps))
  check("reads removed by lineage filters", round(removed * 100, 3), "< 2%", removed < 0.02)
  check("no empty samples", sample_names(ps)[sample_sums(ps) == 0], "none", all(sample_sums(ps) > 0))
  log_line("Reads per sample after filtering: ", min(sample_sums(ps)), " - ", max(sample_sums(ps)))
  saveRDS(ps, file.path(DIR$inter, "06_phyloseq.rds"))
})

# ---- 4. Archaea per sample (new values for Fig. 4) ----
step("4. Archaea per sample", {
  arch <- subset_taxa(ps, Kingdom == "Archaea")
  df <- data.frame(sample_id     = sample_names(ps),
                   archaea_reads = as.numeric(sample_sums(arch)[sample_names(ps)]),
                   total_reads   = as.numeric(sample_sums(ps)), row.names = NULL)
  df$pct_archaea <- round(df$archaea_reads / df$total_reads * 100, 2)
  log_print(df)
  check("Archaea detected in every sample", df$sample_id[df$archaea_reads == 0], "none",
        all(df$archaea_reads > 0))
})

end_validation()