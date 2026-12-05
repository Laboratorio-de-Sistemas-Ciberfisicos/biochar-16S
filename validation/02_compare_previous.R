# validation/02_compare_previous.R
# Documents why results differ from the previous analysis (single-script run, analisis_16S):
# (a) phylum composition old vs new by group; (b) taxon-specific read loss predicted by the
# old settings: BCLConvert trimmed 1-4 nt matching the Nextera adapter start at read ends,
# and truncLen = 250 discarded every trimmed read; plus the old 395-435 bp length filter.
# Input : PREV_RDATA ; data/processed/asv_taxonomy.csv ; data/processed/tables/phylum_by_group.csv
# Output: validation/07_compare_previous.txt ; validation/compare_previous_phylum.csv ;
#         validation/old_settings_loss_by_phylum.csv

source(here::here("config", "config.R"))
source(here::here("src", "utils.R"))
suppressPackageStartupMessages({ library(phyloseq); library(Biostrings) })
start_validation(file.path(DIR$val, "07_compare_previous.txt"))

step("a. Phylum composition: previous vs current", {
  e   <- new.env(); load(PREV_RDATA, envir = e)
  old <- psmelt(tax_glom(e$ps.rel, "Phylum"))
  old$group <- paste0(substr(old$Temperatura, 1, 1), "_",
                      ifelse(old$Tiempo == "Inicial", "Initial", "Final"))
  o   <- aggregate(Abundance ~ Phylum + group, data = old, FUN = mean)
  new <- read.csv(file.path(DIR$proc, "tables", "phylum_by_group.csv"), stringsAsFactors = FALSE)
  cmp <- merge(o, new, by.x = c("Phylum", "group"), by.y = c("taxon", "group"), all = TRUE)
  cmp <- cmp[order(cmp$group, -cmp$mean_pct), c("group", "Phylum", "Abundance", "mean_pct")]
  names(cmp)[3:4] <- c("previous_pct", "current_pct")
  write.csv(cmp, file.path(DIR$val, "compare_previous_phylum.csv"), row.names = FALSE)
  log_print(do.call(rbind, lapply(split(cmp, cmp$group), head, 8)))
})

step("b. Read loss predicted by previous settings", {
  tax <- read.csv(file.path(DIR$proc, "asv_taxonomy.csv"), stringsAsFactors = FALSE)
  ad  <- "CTGTCTCTTATACACATCT"
  ends_in_adapter <- function(s) Reduce(`|`, lapply(1:4, function(k)
    substring(s, nchar(s) - k + 1, nchar(s)) == substr(ad, 1, k)))
  r1 <- substr(tax$sequence, 1, 233)
  r2 <- substr(as.character(reverseComplement(DNAStringSet(tax$sequence))), 1, 229)
  tax$lost_trunc  <- ends_in_adapter(r1) | ends_in_adapter(r2)
  tax$lost_length <- tax$length < 395
  tax$lost_any    <- tax$lost_trunc | tax$lost_length
  tot <- sum(tax$total_reads)
  ret <- 100 * sum(tax$total_reads[!tax$lost_trunc]) / tot
  log_line("Predicted retention with truncLen = 250: ", round(ret, 1), "% (observed previously: ~52% median)")
  check("prediction consistent with previous retention", round(ret, 1), "45-65%", ret >= 45 && ret <= 65)
  p  <- aggregate(total_reads ~ Phylum, data = tax, FUN = sum)
  f  <- function(flag) { a <- tapply(tax$total_reads[flag], tax$Phylum[flag], sum)
  x <- a[p$Phylum]; x[is.na(x)] <- 0; round(100 * x / p$total_reads, 1) }
  out <- data.frame(Phylum = p$Phylum, total_reads = p$total_reads,
                    pct_lost_truncLen = f(tax$lost_trunc), pct_lost_length = f(tax$lost_length),
                    pct_lost_any = f(tax$lost_any), row.names = NULL)
  out <- out[order(-out$total_reads), ]
  write.csv(out, file.path(DIR$val, "old_settings_loss_by_phylum.csv"), row.names = FALSE)
  log_print(head(out, 12))
  chl <- out$pct_lost_any[out$Phylum == "Chloroflexota"]
  check("Chloroflexota almost entirely removed by previous settings", chl, ">= 90%", chl >= 90)
})

end_validation()