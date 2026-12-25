#!/usr/bin/env Rscript
# 10c_wilcoxon_box.R -- eccDNA vs 背景的 Wilcoxon 检验 + 带显著性标注的箱线图
# 每张图单独一个文件（png/svg/pdf）。
#
# 用法：
#   Rscript scripts/10c_wilcoxon_box.R <dir> <prefix> <outdir> <label>
# 例：
#   Rscript scripts/10c_wilcoxon_box.R \
#     out/conservation/pilot_Ath_Chr1_le1Mb \
#     Ath_Chr1_phyloP_le1Mb \
#     out/conservation/pilot_Ath_Chr1_le1Mb/figures \
#     "Arabidopsis Chr1, <=1 Mb"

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
dir    <- if (length(args) >= 1) args[1] else file.path(IN_CONS, "pilot_Ath_Chr1_le1Mb")
prefix <- if (length(args) >= 2) args[2] else "Ath_Chr1_phyloP_le1Mb"
outdir <- if (length(args) >= 3) args[3] else file.path(OUT_CONS, "pilot_Ath_Chr1_le1Mb")
label  <- if (length(args) >= 4) args[4] else "Arabidopsis Chr1, <=1 Mb"
score_type <- if (length(args) >= 5) args[5] else "phylop"
if (score_type == "phastcons") {
  frac_col <- "frac_ge_0.8"; mean_col <- "mean_phastcons"
  frac_lab <- "Fraction of bases with phastCons \u2265 0.8"; mean_lab <- "Mean phastCons"
} else if (score_type == "gerp") {
  frac_col <- "frac_gt_0"; mean_col <- "mean_gerp"
  frac_lab <- "Fraction of bases with GERP > 0"; mean_lab <- "Mean GERP"
} else {
  frac_col <- "frac_gt_0"; mean_col <- "mean_phylop"
  frac_lab <- "Fraction of bases with PhyloP > 0"; mean_lab <- "Mean PhyloP"
}
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

FONT <- "Times New Roman"

theme_pilot <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = FONT) +
    theme(
      panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.25),
      axis.line = element_line(colour = "black", linewidth = 0.35),
      axis.ticks = element_line(colour = "black", linewidth = 0.3),
      legend.text = element_text(size = 9, face = "bold", family = FONT, colour = "black"),
      legend.title = element_text(size = 9.5, face = "bold", family = FONT, colour = "black"),
      legend.key = element_blank(),
      legend.background = element_blank(),
      axis.title = element_text(size = 10, face = "bold", family = FONT, colour = "black"),
      axis.text = element_text(size = 9, face = "bold", family = FONT, colour = "black"),
      plot.title = element_text(size = 10, face = "bold", family = FONT, colour = "black", hjust = 0.5),
      plot.subtitle = element_text(size = 7.5, family = FONT, colour = "grey25"),
      plot.caption = element_text(size = 7.5, family = FONT, colour = "grey25"),
      legend.box.margin = margin(0, 0, 0, 6, unit = "mm"),
      plot.margin = margin(6, 6, 8, 6, unit = "pt")
    )
}

save_one <- function(p, name, w = 100, h = 75) {
  ggsave(file.path(outdir, paste0(name, ".png")), p, width = w, height = h,
         units = "mm", dpi = 400, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".svg")), p, width = w, height = h,
         units = "mm", device = svglite::svglite, bg = "white")
  ggsave(file.path(outdir, paste0(name, ".pdf")), p, width = w, height = h,
         units = "mm", device = cairo_pdf, bg = "white")
  cat("  [ok]", name, "\n")
}

read_one <- function(f) read_tsv(f, show_col_types = FALSE)

obs <- read_one(file.path(dir, paste0(prefix, "_locus_scores.tsv.gz")))
bg  <- read_one(file.path(dir, paste0(prefix, "_background.tsv.gz")))

# 只保留样本量 >= 50 的引擎，避免 find_circ 这类极小样本把图挤乱
src_n <- obs %>% count(source_type, sort = TRUE) %>% filter(n >= 50)
src_keep <- src_n$source_type

# Wilcoxon + Cliff's delta
test_one <- function(x, y) {
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  if (length(x) < 3 || length(y) < 3) {
    return(tibble(n_case = length(x), n_bg = length(y),
                  median_case = median(x), median_bg = median(y),
                  delta_cliff = NA_real_, p_value = NA_real_))
  }
  wt <- suppressWarnings(wilcox.test(x, y, alternative = "two.sided", exact = FALSE))
  n1 <- as.numeric(length(x)); n2 <- as.numeric(length(y))
  tibble(
    n_case = length(x), n_bg = length(y),
    median_case = median(x), median_bg = median(y),
    delta_cliff = 2 * unname(wt$statistic) / (n1 * n2) - 1,
    p_value = wt$p.value
  )
}

obs_frac <- obs[[frac_col]]; bg_frac <- bg[[frac_col]]
obs_mean <- obs[[mean_col]]; bg_mean <- bg[[mean_col]]
stats_frac <- bind_rows(
  test_one(obs_frac, bg_frac) %>% mutate(comparison = "overall"),
  lapply(src_keep, function(s) {
    test_one(obs_frac[obs$source_type == s], bg_frac) %>%
      mutate(comparison = s)
  }) %>% bind_rows()
) %>% mutate(metric = frac_col, .before = 1)

stats_mean <- bind_rows(
  test_one(obs_mean, bg_mean) %>% mutate(comparison = "overall"),
  lapply(src_keep, function(s) {
    test_one(obs_mean[obs$source_type == s], bg_mean) %>%
      mutate(comparison = s)
  }) %>% bind_rows()
) %>% mutate(metric = mean_col, .before = 1)

stats <- bind_rows(stats_frac, stats_mean) %>%
  mutate(p_label = ifelse(is.na(p_value), "NA",
                          ifelse(p_value < 2.2e-16, "<2.2e-16",
                                 format.pval(p_value, digits = 3, eps = 2.2e-16))))
write_tsv(stats, file.path(outdir, paste0(prefix, "_wilcoxon.tsv")))

# 背景 vs ecc 区域的分布曲线（带 Wilcoxon p 与 Cliff's delta 标注）
plot_density <- function(metric_name, xlab, fname, xlim = NULL) {
  d <- bind_rows(
    obs %>% transmute(group = "eccDNA loci", value = .data[[metric_name]]),
    bg %>% transmute(group = "Length-matched background", value = .data[[metric_name]])
  ) %>% filter(!is.na(value)) %>%
    mutate(group = factor(group, levels = c("Length-matched background", "eccDNA loci")))
  st <- stats %>% filter(metric == metric_name, comparison == "overall")
  med <- d %>% group_by(group) %>% summarise(m = median(value), .groups = "drop")
  p <- ggplot(d, aes(value, colour = group, fill = group)) +
    geom_density(alpha = 0.22, linewidth = 0.45, adjust = 1.2) +
    geom_vline(data = med, aes(xintercept = m, colour = group),
               linetype = "dashed", linewidth = 0.35, show.legend = FALSE) +
    scale_colour_manual(values = c(`Length-matched background` = "#92c5de",
                                   `eccDNA loci` = "#b2182b"), name = NULL) +
    scale_fill_manual(values = c(`Length-matched background` = "#92c5de",
                                 `eccDNA loci` = "#b2182b"), name = NULL) +
    labs(x = xlab, y = "Density", title = gsub("_", " ", label),
         caption = "Dashed vertical lines = group medians.") +
    geom_text(data = data.frame(x = Inf, y = Inf,
                                lab = sprintf("Wilcoxon p %s\nCliff's delta %+.2f\nn = %s vs %s",
                                              st$p_label, st$delta_cliff,
                                              scales::comma(st$n_case),
                                              scales::comma(st$n_bg))),
              aes(x = x, y = y, label = lab), inherit.aes = FALSE,
              hjust = 1.05, vjust = 1.15, size = 2.4, family = FONT,
              colour = "grey25", lineheight = 1.05) +
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.5))) +
    theme_pilot() +
    theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
          legend.background = element_blank(),
          legend.key.size = unit(3, "mm"))
  if (!is.null(xlim)) p <- p + coord_cartesian(xlim = xlim, clip = "off")
  save_one(p, fname, 105, 80)
}

plot_density(frac_col, frac_lab,
             paste0(prefix, "_frac_density"), xlim = c(0, 1))
plot_density(mean_col, mean_lab,
             paste0(prefix, "_mean_density"))

cat("[done] stats ->", file.path(outdir, paste0(prefix, "_wilcoxon.tsv")), "\n")
