# 图 L05：CNV 耦合 vs CNV 独立位点（只读 02/eccDiff/results/layers）
.get_here <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  dirname(normalizePath(f))
}
source(local({
  .ec_theme <- c(file.path(.get_here(), "..", "..", "..", "00_theme.R"),
                 file.path(Sys.getenv("ECCDIFF_CODE_ROOT", "/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff"), "00_theme.R"))
  .ec_theme <- .ec_theme[file.exists(.ec_theme)]
  if (!length(.ec_theme)) stop("00_theme.R not found")
  .ec_theme[1]
}))
L <- file.path(RES, "layers")

d  <- fread(file.path(L, "cnv_coupling.tsv"))
st <- fread(file.path(L, "cnv_stats.tsv"))
kw <- fread(file.path(L, "cnv_class_kw.tsv"))
pw <- fread(file.path(L, "cnv_class_pairwise.tsv"))
sp_rho <- st[test == "Spearman CPM vs CNV log2R", statistic]
sp_p   <- st[test == "Spearman CPM vs CNV log2R", p]

# 图：CPM vs log2R
p <- ggplot(d[sample(.N, min(.N, 60000))], aes(mean_log2r, log10(cpm_mean + 1e-3), colour = class)) +
  geom_point(size = 1.6, alpha = 0.18, stroke = 0) +
  scale_colour_manual(values = c(CNV_coupled = COL$treat, CNV_independent = COL$ctrl, other = COL$ns),
                      name = NULL) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", linewidth = 0.25, colour = "grey50") +
  labs(x = "CNV log2R (1 kb weighted)", y = "eccDNA CPM (log10)",
       subtitle = sprintf("Spearman rho = %.3f, P = %.2e", sp_rho, sp_p)) +
  theme_d(legend_pos = "bottom")
save3(p, "cnv_scatter", "integration", w = 105, h = 95)

# 图：分类间分布箱线图 + 检验（KW 总体 + 两两 Wilcoxon）
bx <- rbind(
  d[, .(class, metric = "eccDNA CPM (log10)", value = log10(cpm_mean + 1e-3))],
  d[, .(class, metric = "CNV |log2R|", value = abs(mean_log2r))])
bx <- bx[is.finite(value)]
bx[, metric := factor(metric, levels = c("eccDNA CPM (log10)", "CNV |log2R|"))]

fmt_p <- function(p) ifelse(p < 1e-300, "P < 1e-300", sprintf("P = %s", formatC(p, format = "e", digits = 1)))
ann <- kw[, .(metric, lab = paste("Kruskal-Wallis", fmt_p(p)))]
pw_all_sig <- all(pw$p < 1e-16)
bxp <- ggplot(bx, aes(class, value, fill = class)) +
  geom_boxplot(outlier.size = 0.15, linewidth = 0.3, width = 0.6) +
  facet_wrap(~ metric, scales = "free_y", nrow = 1) +
  geom_text(data = ann, aes(x = 2, y = Inf, label = lab), vjust = 1.4,
            size = 1.9, family = FONT, inherit.aes = FALSE) +
  scale_fill_manual(values = c(CNV_coupled = COL$treat, CNV_independent = COL$ctrl, other = COL$ns),
                    guide = "none") +
  labs(x = NULL, y = "Value",
       subtitle = sprintf("n = %s loci | pairwise Wilcoxon %s (see data/layers/cnv_class_pairwise.tsv)",
                          format(nrow(d), big.mark = ","),
                          if (pw_all_sig) "all P < 1e-16" else "see table")) +
  theme_d() + theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 6),
                    plot.margin = margin(b = 6, r = 3))
save3(bxp, "cnv_class", "integration", w = 140, h = 112)
