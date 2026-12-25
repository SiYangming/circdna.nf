#!/usr/bin/env Rscript
# 12_wholegenome_phylop_box.R -- 全基因组 PhyloP 箱线图（每图一个文件）
# 用法：
#   Rscript scripts/12_wholegenome_phylop_box.R <dir> <prefix> <outdir> <label> <species_tag>

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(forcats)
  library(stringr)
  library(scales)
})

# ---- 路径：输入数据留在 02 萃取/eccEvolution，图件输出到 03 整合草稿/eccEvolution ----
.evo_roots <- function(start) {
  find_dir <- function(pred) {
    d <- normalizePath(start, mustWork = FALSE)
    for (i in seq_len(10)) {
      if (pred(d)) return(d)
      if (dirname(d) == d) break
      d <- dirname(d)
    }
    NA_character_
  }
  proj <- find_dir(function(d) dir.exists(file.path(d, "03 整合草稿")) && file.exists(file.path(d, "00_theme.R")))
  if (is.na(proj)) proj <- find_dir(function(d) file.exists(file.path(d, "00_theme.R")))
  if (is.na(proj)) proj <- normalizePath(start, mustWork = FALSE)
  in_default <- file.path(proj, "02 萃取", "eccEvolution")
  if (!dir.exists(in_default) && dir.exists("/home/siyangming/PlanteccDNADB/eccEvolution"))
    in_default <- "/home/siyangming/PlanteccDNADB/eccEvolution"
  in_root <- Sys.getenv("ECCEVO_ROOT", unset = in_default)
  out_default <- file.path(proj, "03 整合草稿", "eccEvolution")
  if (!dir.exists(out_default)) out_default <- in_root
  out_root <- Sys.getenv("ECCEVO_OUT_ROOT", unset = out_default)
  list(proj = proj, in_root = in_root, out_root = out_root)
}
EROOTS <- .evo_roots(local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}))
PROJ_ROOT <- EROOTS$proj
IN_ROOT   <- EROOTS$in_root
OUT_ROOT  <- EROOTS$out_root
IN_CONS   <- file.path(IN_ROOT, "out", "conservation")
OUT_CONS  <- file.path(OUT_ROOT, "figures", "conservation")

args <- commandArgs(trailingOnly = TRUE)
dir    <- if (length(args) >= 1) args[1] else file.path(OUT_CONS, "full_Ath")
prefix <- if (length(args) >= 2) args[2] else "Ath_allchr_phyloP"
label  <- if (length(args) >= 4) args[4] else "Arabidopsis all chromosomes, <=1 Mb"
tag    <- if (length(args) >= 5) args[5] else "Ath"
score_type <- if (length(args) >= 6) args[6] else "phylop"
if (score_type == "phastcons") {
  frac_col <- "frac_ge_0.8"; mean_col <- "mean_phastcons"
  frac_lab <- "Fraction of bases with phastCons \u2265 0.8"; mean_lab <- "Mean phastCons"
  score_tag <- "phastCons"; frac_ylim <- c(0, 1)
} else if (score_type == "gerp") {
  frac_col <- "frac_gt_0"; mean_col <- "mean_gerp"
  frac_lab <- "Fraction of bases with GERP > 0"; mean_lab <- "Mean GERP"
  score_tag <- "gerp"
} else {
  frac_col <- "frac_gt_0"; mean_col <- "mean_phylop"
  frac_lab <- "Fraction of bases with PhyloP > 0"; mean_lab <- "Mean PhyloP"
  score_tag <- "phylop"
}
outdir <- if (length(args) >= 3) args[3] else file.path(OUT_CONS, "wholegenome_box", tag)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

FONT <- "Times New Roman"

theme_wg <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(
      panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.25),
      axis.line = element_line(colour = "black", linewidth = 0.35),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      legend.text = element_text(size = 8, face = "bold", family = FONT, colour = "black"),
      legend.title = element_blank(),
      legend.key = element_blank(),
      legend.background = element_blank(),
      axis.title = element_text(size = 9.5, face = "bold", family = FONT, colour = "black"),
      axis.text = element_text(size = 8, face = "bold", family = FONT, colour = "black"),
      plot.title = element_text(size = 10, face = "bold", family = FONT, colour = "black", hjust = 0.5),
      plot.subtitle = element_text(size = 7.5, family = FONT, colour = "grey25", hjust = 0.5),
      plot.margin = margin(6, 6, 8, 6, unit = "pt")
    )
}

save_one <- function(p, name, w = 90, h = 75) {
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h,
         units = "mm", dpi = 400, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".svg")), p, width = w, height = h,
         units = "mm", device = svglite::svglite, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, width = w, height = h,
         units = "mm", device = cairo_pdf, bg = "white")
  cat("  [ok]", name, "\n")
}

read_two <- function(f) {
  read_tsv(f, show_col_types = FALSE,
           col_select = c(any_of(c("source_type", frac_col, mean_col))))
}

obs <- read_two(file.path(dir, paste0(prefix, "_locus_scores.tsv.gz")))
bg  <- read_two(file.path(dir, paste0(prefix, "_background.tsv.gz")))
stats <- read_tsv(file.path(dir, paste0(prefix, "_wilcoxon.tsv")),
                  show_col_types = FALSE)

fmt_p <- function(p) ifelse(p < 2.2e-16, "<2.2e-16", format.pval(p, digits = 3, eps = 2.2e-16))

plot_two_group <- function(metric_name, ylab, fname, ylim = NULL) {
  d <- bind_rows(
    obs %>% transmute(group = "eccDNA", value = .data[[metric_name]]),
    bg  %>% transmute(group = "Background", value = .data[[metric_name]])
  ) %>% filter(!is.na(value)) %>%
    mutate(group = factor(group, levels = c("Background", "eccDNA")))
  if (is.null(ylim)) {
    yr <- quantile(d$value, c(0.002, 0.995), na.rm = TRUE)
    ylim <- c(yr[1] - 0.05 * diff(yr), yr[2] + 0.22 * diff(yr))
  }
  st <- stats %>% filter(metric == .env$metric_name, comparison == "overall")
  sub <- sprintf("Wilcoxon p %s | Cliff's delta %+.2f | n = %s vs %s",
                 fmt_p(st$p_value), st$delta_cliff,
                 comma(st$n_case), comma(st$n_bg))
  p <- ggplot(d, aes(group, value, fill = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.55, linewidth = 0.35) +
    scale_fill_manual(values = c(Background = "#92c5de", eccDNA = "#b2182b")) +
    coord_cartesian(ylim = ylim) +
    labs(x = NULL, y = ylab, title = label, subtitle = sub) +
    theme_wg() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 0, hjust = 0.5))
  save_one(p, fname, 90, 80)
}

plot_by_source <- function(metric_name, ylab, fname, ylim = NULL) {
  src_n <- obs %>% count(source_type, sort = TRUE) %>% filter(n >= 50)
  keep <- src_n$source_type
  d <- bind_rows(
    obs %>% filter(source_type %in% keep) %>% transmute(group = source_type, value = .data[[metric_name]]),
    bg %>% transmute(group = "background", value = .data[[metric_name]])
  ) %>% filter(!is.na(value))
  d$group <- factor(d$group, levels = c("background", keep))
  if (is.null(ylim)) {
    yr <- quantile(d$value, c(0.002, 0.995), na.rm = TRUE)
    ylim <- c(yr[1] - 0.05 * diff(yr), yr[2] + 0.50 * diff(yr))
  }
  st <- stats %>% filter(metric == .env$metric_name, comparison != "overall")
  st$group <- factor(st$comparison, levels = levels(d$group))
  st <- st %>% filter(!is.na(group))
  top <- d %>% group_by(group) %>%
    summarise(y = quantile(value, 0.99, na.rm = TRUE), .groups = "drop")
  st <- st %>% left_join(top, by = "group") %>%
    mutate(y = y + 0.03 * diff(ylim),
           lab = paste0("p ", fmt_p(p_value), "\nd ", sprintf("%+.2f", delta_cliff)))
  p <- ggplot(d, aes(group, value, fill = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.35) +
    geom_text(data = st, aes(group, y, label = lab), inherit.aes = FALSE,
              size = 1.8, lineheight = 0.9, vjust = 0) +
    scale_fill_manual(values = c(background = "#92c5de",
                                 CIRCexplorer2 = "#b2182b",
                                 CircleFinder = "#ef8a62",
                                 find_circ = "#67a9cf",
                                 OnesegJunction = "#5e81ac",
                                 Flye = "#a6dba0",
                                 Flye_multi = "#c2a5cf",
                                 MulsegFullJunction = "#8c96c6")) +
    coord_cartesian(ylim = ylim, clip = "off") +
    labs(x = NULL, y = ylab, title = label) +
    theme_wg() +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 25, hjust = 1))
  save_one(p, fname, 105, 80)
}

plot_two_group(frac_col, frac_lab,
               paste0("WholeGenome_", tag, "_", score_tag, "_frac_box"), c(0, 1))
plot_two_group(mean_col, mean_lab,
               paste0("WholeGenome_", tag, "_", score_tag, "_mean_box"))
plot_by_source(frac_col, frac_lab,
               paste0("WholeGenome_", tag, "_", score_tag, "_frac_by_source_box"), c(0, 1.5))
plot_by_source(mean_col, mean_lab,
               paste0("WholeGenome_", tag, "_", score_tag, "_mean_by_source_box"))

cat("[done] ->", outdir, "\n")
