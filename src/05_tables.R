# src/05_tables.R
# Derived tables with exact values for the manuscript: relative abundance (phylum, genus),
# archaea by genus, alpha diversity, beta diversity (PERMANOVA, dispersion) and baseline
# variability between initial samples.
# Input : data/intermediate/06_phyloseq.rds
# Output: data/processed/tables/*.csv ; validation/06_tables.txt

source(here::here("config", "config.R"))
source(here::here("src", "utils.R"))
suppressPackageStartupMessages({ library(phyloseq); library(vegan) })

start_validation(file.path(DIR$val, "06_tables.txt"))
TAB_DIR <- file.path(DIR$proc, "tables"); dir.create(TAB_DIR, showWarnings = FALSE)
ps   <- readRDS(file.path(DIR$inter, "06_phyloseq.rds"))
meta <- as(sample_data(ps), "data.frame")
KEYS <- c("sample_id", "temperature", "time", "biochar_pct", "group")

# Relative abundance at one rank; denominator = whole community of each sample.
rel_table <- function(rank, keep = rep(TRUE, ntaxa(ps))) {
  m <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) m <- t(m)
  denom <- rowSums(m)
  lab <- as.character(tax_table(ps)[, rank]); lab[is.na(lab)] <- paste("Unassigned", tolower(rank))
  agg <- t(rowsum(t(m[, keep, drop = FALSE]), lab[keep]))
  pct <- agg / denom * 100
  long <- data.frame(sample_id = rep(rownames(pct), ncol(pct)),
                     taxon     = rep(colnames(pct), each = nrow(pct)),
                     reads     = as.vector(agg), pct = round(as.vector(pct), 3))
  long <- merge(meta[, KEYS], long, by = "sample_id")
  long[order(long$temperature, long$time, long$biochar_pct, -long$pct), ]
}
by_group <- function(long) {
  s <- do.call(rbind, lapply(split(long, list(long$taxon, long$group), drop = TRUE), function(d)
    data.frame(taxon = d$taxon[1], group = d$group[1], mean_pct = round(mean(d$pct), 2),
               min_pct = round(min(d$pct), 2), max_pct = round(max(d$pct), 2))))
  s[order(s$group, -s$mean_pct), ]
}

# ---- 1. Phylum ----
step("1. Phylum tables", {
  ph <- rel_table("Phylum")
  write.csv(ph, file.path(TAB_DIR, "phylum_long.csv"), row.names = FALSE)
  wide <- reshape(ph[, c("sample_id", "taxon", "pct")], idvar = "taxon", timevar = "sample_id",
                  direction = "wide")
  names(wide) <- sub("^pct\\.", "", names(wide))
  write.csv(wide, file.path(TAB_DIR, "phylum_wide.csv"), row.names = FALSE)
  pg <- by_group(ph)
  write.csv(pg, file.path(TAB_DIR, "phylum_by_group.csv"), row.names = FALSE)
  sums <- tapply(ph$pct, ph$sample_id, sum)
  check("phylum % sums to 100 in every sample", names(sums)[abs(sums - 100) > 0.05], "none",
        all(abs(sums - 100) <= 0.05))
  log_line("Top 5 phyla per group (mean %):")
  log_print(do.call(rbind, lapply(split(pg, pg$group), head, 5))[, c("group", "taxon", "mean_pct", "min_pct", "max_pct")])
})

# ---- 2. Genus ----
step("2. Genus tables", {
  ge <- rel_table("Genus")
  write.csv(ge, file.path(TAB_DIR, "genus_long.csv"), row.names = FALSE)
  write.csv(by_group(ge), file.path(TAB_DIR, "genus_by_group.csv"), row.names = FALSE)
  sums <- tapply(ge$pct, ge$sample_id, sum)
  check("genus % sums to 100 in every sample", names(sums)[abs(sums - 100) > 0.05], "none",
        all(abs(sums - 100) <= 0.05))
  log_line("Genera: ", length(unique(ge$taxon)))
})

# ---- 3. Archaea by genus (% of whole community) ----
step("3. Archaea by genus", {
  is_arch <- as.character(tax_table(ps)[, "Kingdom"]) %in% "Archaea"
  ar <- rel_table("Genus", keep = is_arch)
  write.csv(ar, file.path(TAB_DIR, "archaea_genus.csv"), row.names = FALSE)
  ag <- by_group(ar)
  write.csv(ag, file.path(TAB_DIR, "archaea_genus_by_group.csv"), row.names = FALSE)
  tot_arch <- tapply(ar$pct, ar$sample_id, sum)
  log_line("Total Archaea per sample (%):"); log_print(round(tot_arch[meta$sample_id], 2))
  log_line("Top archaeal genera per group (mean % of community):")
  log_print(do.call(rbind, lapply(split(ag, ag$group), head, 4))[, c("group", "taxon", "mean_pct", "min_pct", "max_pct")])
  check("Archaea total between 1% and 30% in every sample", round(range(tot_arch), 2), "1-30%",
        all(tot_arch > 1 & tot_arch < 30))
})

# ---- 4. Alpha diversity (rarefied to the smallest library) ----
step("4. Alpha diversity", {
  depth <- min(sample_sums(ps))
  ps_r  <- rarefy_even_depth(ps, sample.size = depth, rngseed = SEED, replace = FALSE, verbose = FALSE)
  a <- estimate_richness(ps_r, measures = c("Observed", "Shannon", "Simpson"))
  a$Pielou    <- a$Shannon / log(a$Observed)
  a$sample_id <- sample_names(ps_r)
  a <- merge(meta[, KEYS], a, by = "sample_id")
  a <- a[order(a$temperature, a$time, a$biochar_pct), ]
  write.csv(a, file.path(TAB_DIR, "alpha_diversity.csv"), row.names = FALSE)
  log_line("Rarefaction depth: ", depth, " reads per sample (seed ", SEED, "); Chao1 not computed (DADA2 removes singletons)")
  log_print(aggregate(cbind(Observed, Shannon, Pielou) ~ group, data = a, FUN = function(x) round(mean(x), 3)))
  check("alpha indices complete", sum(is.na(a[, c("Observed", "Shannon", "Simpson", "Pielou")])), "0",
        !anyNA(a[, c("Observed", "Shannon", "Simpson", "Pielou")]))
})

# ---- 5. Beta diversity: PERMANOVA and dispersion ----
step("5. PERMANOVA (Bray-Curtis)", {
  rel <- transform_sample_counts(ps, function(x) x / sum(x))
  bc  <- phyloseq::distance(rel, method = "bray")
  check("distance labels match metadata order", 0, "identical", identical(labels(bc), meta$sample_id))
  set.seed(SEED); p1 <- adonis2(bc ~ temperature * time, data = meta, permutations = 9999, by = "terms")
  set.seed(SEED); p2 <- adonis2(bc ~ temperature + time + biochar_pct, data = meta,
                                permutations = 9999, by = "margin")
  tidy <- function(x, model) data.frame(model = model, term = rownames(x), as.data.frame(x),
                                        row.names = NULL, check.names = FALSE)
  pm <- rbind(tidy(p1, "temperature * time (by terms)"), tidy(p2, "temperature + time + biochar_pct (by margin)"))
  write.csv(pm, file.path(TAB_DIR, "permanova.csv"), row.names = FALSE)
  log_print(pm)
  set.seed(SEED)
  bd <- permutest(betadisper(bc, meta$group), permutations = 9999)
  bdt <- data.frame(term = rownames(bd$tab), bd$tab, row.names = NULL, check.names = FALSE)
  write.csv(bdt, file.path(TAB_DIR, "betadisper.csv"), row.names = FALSE)
  log_line("Dispersion test (betadisper, groups):"); log_print(bdt)
  assign("bc", bc, envir = .GlobalEnv)
})

# ---- 6. Baseline variability vs. change initial -> final ----
step("6. Bray-Curtis baseline vs. change", {
  bcm <- as.matrix(bc)
  pairs_within <- function(ids) { x <- bcm[ids, ids]; x[upper.tri(x)] }
  ids <- function(g) meta$sample_id[meta$group == g]
  change <- function(temp) {
    sapply(sort(unique(meta$biochar_pct)), function(d) {
      i <- meta$sample_id[meta$temperature == temp & meta$time == "Initial" & meta$biochar_pct == d]
      f <- meta$sample_id[meta$temperature == temp & meta$time == "Final"   & meta$biochar_pct == d]
      bcm[i, f]
    })
  }
  summ <- function(label, x) data.frame(comparison = label, n = length(x), median = round(median(x), 3),
                                        min = round(min(x), 3), max = round(max(x), 3))
  out <- rbind(summ("within Mesophilic Initial (baseline)",   pairs_within(ids("M_Initial"))),
               summ("within Thermophilic Initial (baseline)", pairs_within(ids("T_Initial"))),
               summ("Mesophilic Initial -> Final, same dose",   change("Mesophilic")),
               summ("Thermophilic Initial -> Final, same dose", change("Thermophilic")),
               summ("within Mesophilic Final",   pairs_within(ids("M_Final"))),
               summ("within Thermophilic Final", pairs_within(ids("T_Final"))))
  write.csv(out, file.path(TAB_DIR, "bray_curtis_baseline.csv"), row.names = FALSE)
  log_print(out)
})

end_validation()