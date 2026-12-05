# src/06_figures.R
# Manuscript and supplementary figures, built from the derived tables (data/processed/tables).
# Each figure is saved as PDF (vector, LaTeX) and PNG (300 dpi).
# Input : data/processed/tables/*.csv ; data/intermediate/06_phyloseq.rds
# Output: figures/main/fig3-5.* ; figures/supplementary/figS1-S2.* ; validation/08_figures.txt

source(here::here("config", "config.R"))
source(here::here("src", "utils.R"))
suppressPackageStartupMessages({ library(phyloseq); library(ggplot2); library(vegan); library(gplots) })

start_validation(file.path(DIR$val, "08_figures.txt"))
TAB  <- file.path(DIR$proc, "tables")
ps   <- readRDS(file.path(DIR$inter, "06_phyloseq.rds"))
meta <- as(sample_data(ps), "data.frame")

# ---- Shared style ----
PAL8 <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
GREY <- "#bdbdbd"                                     # "Other" always grey, always last
GROUP_COL <- setNames(PAL8[1:4], c("M_Initial", "M_Final", "T_Initial", "T_Final"))
PDF_DEV <- if (capabilities("cairo")) cairo_pdf else "pdf"
# Italicise single Latin names only (not "Other ...", "Syner-01", "LNR A2-18", "Candidatus ...")
ital <- function(x) as.expression(lapply(x, function(s)
  if (grepl("^[A-Z][a-z]+$", s)) bquote(italic(.(s))) else bquote(.(s))))
theme_pub <- theme_bw(base_size = 9) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = "grey70"),
        legend.position = "bottom", legend.key.size = unit(3.5, "mm"))
save_fig <- function(p, dir, name, w, h) {
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = PDF_DEV)
  ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 300)
  check(paste("files written:", name), name, "pdf + png",
        all(file.exists(file.path(dir, paste0(name, c(".pdf", ".png"))))))
}
add_panel <- function(d) {
  d$temperature <- factor(d$temperature, levels = c("Mesophilic", "Thermophilic"))
  d$time  <- factor(d$time, levels = c("Initial", "Final"))
  tc  <- unname(TEMP_C[substr(as.character(d$temperature), 1, 1)])
  lab <- paste0(d$temperature, " (", tc, " \u00B0C) \u2013 ", d$time)
  d$panel <- factor(lab, levels = unique(lab[order(d$temperature, d$time)]))
  d$dose  <- factor(d$biochar_pct, levels = sort(unique(d$biochar_pct)))
  d
}
stack_data <- function(long, n_top, other_label) {
  rk  <- sort(tapply(long$pct, long$taxon, mean), decreasing = TRUE)
  top <- head(names(rk)[!grepl("^Unassigned", names(rk))], n_top)
  long$taxon2 <- ifelse(long$taxon %in% top, long$taxon, other_label)
  agg <- aggregate(pct ~ sample_id + temperature + time + biochar_pct + taxon2, data = long, FUN = sum)
  agg$taxon2 <- factor(agg$taxon2, levels = c(top, other_label))
  add_panel(agg)
}
plot_stack <- function(d, ylab, legend_title) {
  lv <- levels(d$taxon2)
  ggplot(d, aes(dose, pct, fill = taxon2)) +
    geom_col(width = 0.75, colour = "white", linewidth = 0.25) +
    facet_grid(. ~ panel) +
    scale_fill_manual(values = c(PAL8[seq_len(length(lv) - 1)], GREY), labels = ital(lv),
                      name = legend_title) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.03))) +
    labs(x = "Biochar dose (% TS)", y = ylab) + theme_pub +
    guides(fill = guide_legend(nrow = 2))
}

# ---- Fig. 3: phylum composition ----
step("Fig. 3 Phylum composition", {
  ph <- read.csv(file.path(TAB, "phylum_long.csv"), stringsAsFactors = FALSE)
  d  <- stack_data(ph, 8, "Other phyla")
  s  <- tapply(d$pct, d$sample_id, sum)
  check("bars sum to 100%", round(range(s), 2), "100, 100", all(abs(s - 100) < 0.05))
  log_line("Phyla shown: ", paste(levels(d$taxon2), collapse = ", "))
  save_fig(plot_stack(d, "Relative abundance (%)", "Phylum"), DIR$fig_main, "fig3_phylum", 180, 110)
})

# ---- Fig. 4: archaea by genus (% of whole community) ----
step("Fig. 4 Archaea by genus", {
  ar <- read.csv(file.path(TAB, "archaea_genus.csv"), stringsAsFactors = FALSE)
  d  <- stack_data(ar, 7, "Other Archaea")
  s  <- tapply(d$pct, d$sample_id, sum)
  t0 <- tapply(ar$pct, ar$sample_id, sum)
  check("bar heights equal total Archaea per sample", round(max(abs(s - t0[names(s)])), 4), "0",
        all(abs(s - t0[names(s)]) < 1e-6))
  log_line("Genera shown: ", paste(levels(d$taxon2), collapse = ", "))
  save_fig(plot_stack(d, "Relative abundance (% of total community)", "Archaeal genus"),
           DIR$fig_main, "fig4_archaea", 180, 110)
})

# ---- Fig. 5: genus heatmap ----
step("Fig. 5 Genus heatmap", {
  ge <- read.csv(file.path(TAB, "genus_long.csv"), stringsAsFactors = FALSE)
  ge <- ge[!grepl("^Unassigned", ge$taxon), ]
  w  <- tapply(ge$pct, list(ge$taxon, ge$sample_id), sum); w[is.na(w)] <- 0
  w  <- w[, meta$sample_id]
  m  <- log10(w[rowMeans(w) >= 0.5, , drop = FALSE] + 0.01)
  m  <- m[apply(m, 1, sd) > 0, , drop = FALSE]
  z  <- t(scale(t(m)))
  bc <- phyloseq::distance(transform_sample_counts(ps, function(x) x / sum(x)), method = "bray")
  check("dendrogram labels match heatmap columns", 0, "identical", identical(labels(bc), colnames(z)))
  colv <- as.dendrogram(hclust(bc, method = "average"))           # samples: Bray-Curtis
  rowv <- as.dendrogram(hclust(dist(z), method = "average"))      # genera: Euclidean on z
  lim  <- ceiling(max(abs(z)) * 10) / 10
  brk  <- seq(-lim, lim, length.out = 102)
  pal  <- colorRampPalette(c("#1b64be", "#efefef", "#ec4647"))(101)
  draw <- function() {
    heatmap.2(z, Rowv = rowv, Colv = colv, dendrogram = "both", scale = "none",
              col = pal, breaks = brk, trace = "none", density.info = "histogram",
              denscol = "black", key.title = "Color key", key.xlab = "Row z-score of log10(%)",
              ColSideColors = unname(GROUP_COL[as.character(meta$group)]),
              labRow = ital(rownames(z)), margins = c(7, 12), cexRow = 0.8, cexCol = 0.8)
    legend("topright", legend = names(GROUP_COL), fill = GROUP_COL, border = NA, bty = "n",
           cex = 0.7, xpd = NA)
  }
  f <- file.path(DIR$fig_main, "fig5_heatmap_genus")
  if (identical(PDF_DEV, "pdf")) pdf(paste0(f, ".pdf"), width = 7.09, height = 7.9) else
    cairo_pdf(paste0(f, ".pdf"), width = 7.09, height = 7.9)
  draw(); dev.off()
  png(paste0(f, ".png"), width = 180, height = 200, units = "mm", res = 300); draw(); dev.off()
  log_line("Genera in heatmap (", nrow(z), "): ", paste(rownames(z), collapse = ", "))
  check("files written: fig5_heatmap_genus", "fig5", "pdf + png",
        all(file.exists(paste0(f, c(".pdf", ".png")))))
})

# ---- Fig. S1: PCoA ----
step("Fig. S1 PCoA", {
  rel <- transform_sample_counts(ps, function(x) x / sum(x))
  bc  <- phyloseq::distance(rel, method = "bray")
  ord <- ordinate(rel, method = "PCoA", distance = bc)
  ev  <- ord$values$Relative_eig
  df  <- data.frame(meta, PC1 = ord$vectors[, 1], PC2 = ord$vectors[, 2])
  p <- ggplot(df, aes(PC1, PC2, colour = group, shape = temperature)) +
    geom_point(size = 3) +
    geom_text(aes(label = biochar_pct), vjust = -1.1, size = 2.6, colour = "grey20", show.legend = FALSE) +
    scale_colour_manual(values = GROUP_COL, name = "Group") +
    scale_shape_manual(values = c(Mesophilic = 16, Thermophilic = 17), name = "Temperature") +
    labs(x = sprintf("PCoA 1 (%.1f%%)", ev[1] * 100), y = sprintf("PCoA 2 (%.1f%%)", ev[2] * 100)) +
    theme_pub + theme(panel.grid.major.x = element_line(colour = "grey92"))
  log_line(sprintf("Variance explained: PCoA1 %.1f%% | PCoA2 %.1f%%", ev[1] * 100, ev[2] * 100))
  save_fig(p, DIR$fig_supp, "figS1_pcoa", 140, 120)
})

# ---- Fig. S2: alpha diversity ----
step("Fig. S2 Alpha diversity", {
  a  <- read.csv(file.path(TAB, "alpha_diversity.csv"), stringsAsFactors = FALSE)
  al <- reshape(a[, c("sample_id", "group", "biochar_pct", "Observed", "Shannon", "Pielou")],
                direction = "long", varying = c("Observed", "Shannon", "Pielou"),
                v.names = "value", timevar = "index", times = c("Observed", "Shannon", "Pielou"))
  al$index <- factor(al$index, levels = c("Observed", "Shannon", "Pielou"),
                     labels = c("Observed ASVs (rarefied)", "Shannon", "Pielou evenness"))
  al$group <- factor(al$group, levels = names(GROUP_COL))
  p <- ggplot(al, aes(biochar_pct, value, colour = group, group = group)) +
    geom_line(linewidth = 0.6) + geom_point(size = 2.2) +
    facet_wrap(~ index, scales = "free_y") +
    scale_colour_manual(values = GROUP_COL, name = "Group") +
    scale_x_continuous(breaks = c(0, 1, 5, 10, 15)) +
    labs(x = "Biochar dose (% TS)", y = NULL) + theme_pub
  save_fig(p, DIR$fig_supp, "figS2_alpha", 180, 80)
})

end_validation()