#!/usr/bin/env Rscript
# 11_intron_supplement.R -- 原始 Ensembl 63 GTF 口径的 intron 补充分层图
# 用法：Rscript 11_intron_supplement.R <datadir> <outdir>
# datadir 需含 intron_supplement_stats.tsv 与 intron_supplement_plot_data.tsv.gz

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
datadir <- if (length(args) >= 1) args[1] else "out/conservation/intron_supplement"
outdir  <- if (length(args) >= 2) args[2] else file.path(datadir, "figs")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

FONT <- "Times New Roman"
theme_intron <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(
      panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.25),
      axis.text.x = element_text(angle = 25, hjust = 1, colour = "black", family = FONT),
      axis.text.y = element_text(colour = "black", family = FONT),
      axis.title = element_text(face = "bold", colour = "black", family = FONT),
      plot.title = element_text(face = "bold", size = 10.5, family = FONT),
      strip.background = element_rect(fill = "grey95", colour = "black", linewidth = 0.4),
      strip.text = element_text(face = "bold", family = FONT, size = 9),
      legend.position = "top", legend.title = element_blank(),
      legend.text = element_text(family = FONT, size = 8.5),
      plot.margin = margin(6, 6, 6, 6, unit = "pt")
    )
}
save_one <- function(p, name, w = 115, h = 85) {
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h,
         units = "mm", dpi = 400, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".svg")), p, width = w, height = h,
         units = "mm", device = svglite::svglite, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, width = w, height = h,
         units = "mm", device = cairo_pdf, bg = "white")
  cat("  [ok]", name, "\n")
}

st <- read_tsv(file.path(datadir, "intron_supplement_stats.tsv"), show_col_types = FALSE)
pd <- read_tsv(file.path(datadir, "intron_supplement_plot_data.tsv.gz"), show_col_types = FALSE)

SP <- c(Ath = "A. thaliana", Oryza = "O. sativa")
COL <- c(background = "#92c5de", eccDNA = "#b2182b")
specs <- list(
  phylop = list(frac = c("frac_gt_0", "Fraction of bases with PhyloP > 0", "PhyloP"),
                mean = c("mean_phylop", "Mean PhyloP", "PhyloP")),
  phastcons = list(frac = c("frac_ge_0.8", "Fraction of bases with phastCons \u2265 0.8", "phastCons"),
                   mean = c("mean_phastcons", "Mean phastCons", "phastCons")),
  gerp = list(frac = c("frac_gt_0", "Fraction of bases with GERP > 0", "GERP"),
              mean = c("mean_gerp", "Mean GERP", "GERP"))
)
p_fmt <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < 2.2e-16, "<2.2e-16", formatC(p, format = "e", digits = 2)))
}

for (sc in names(specs)) {
  for (kind in c("frac", "mean")) {
    m <- specs[[sc]][[kind]][1]
    ylab <- specs[[sc]][[kind]][2]
    title <- paste0("Intron (Ensembl 63 GTF): ", specs[[sc]][[kind]][3])
    d <- pd %>% filter(score == sc, metric == m)
    if (!nrow(d)) next
    d <- d %>% mutate(group = factor(group, levels = c("background", "eccDNA")),
                      species = unname(SP[species]))
    s <- st %>% filter(score == sc, metric == m) %>%
      mutate(group = factor("eccDNA", levels = levels(d$group)),
             species = unname(SP[species]),
             p_label = p_fmt(p))
    rng <- d %>% group_by(species) %>%
      summarise(ymax = max(value, na.rm = TRUE), ymin = min(value, na.rm = TRUE),
                .groups = "drop")
    s <- s %>% left_join(rng, by = "species") %>%
      mutate(y = ymax + 0.10 * pmax(ymax - ymin, 1e-6))
    br <- s %>% mutate(x = 1, xend = 2, yend = y)
    p <- ggplot(d, aes(group, value, fill = group)) +
      geom_violin(scale = "width", trim = TRUE, linewidth = 0.25, colour = "grey30") +
      geom_boxplot(width = 0.16, fill = "white", colour = "black",
                   outlier.shape = NA, linewidth = 0.3) +
      geom_segment(data = br, aes(x = x, xend = xend, y = yend, yend = yend),
                   inherit.aes = FALSE, linewidth = 0.35) +
      geom_segment(data = br, aes(x = x, xend = x, y = yend, yend = ymax),
                   inherit.aes = FALSE, linewidth = 0.35) +
      geom_segment(data = br, aes(x = xend, xend = xend, y = yend, yend = ymax),
                   inherit.aes = FALSE, linewidth = 0.35) +
      geom_text(data = s, aes(x = 1.5, y = y, label = p_label), inherit.aes = FALSE,
                vjust = -0.35, size = 2.7, family = FONT) +
      facet_wrap(~species, scales = "free_y") +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.22))) +
      scale_fill_manual(values = COL) +
      labs(x = NULL, y = ylab, title = title) +
      theme_intron()
    sc_name <- c(phylop = "PhyloP", phastcons = "PhastCons", gerp = "GERP")[[sc]]
    save_one(p, paste0("Intron_", sc_name, "_", m))
  }
}
cat("[done] intron supplement figs ->", outdir, "\n")
