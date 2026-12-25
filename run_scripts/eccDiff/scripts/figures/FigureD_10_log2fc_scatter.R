# 图 10：旧 CircleMap 与 新 eccDatabase 的 DESeq2 log2FC 对比（映射位点，Leaf）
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

d <- read_tab(RES, "summary", "deseq2_log2fc_oldCM_vs_CMregCE2_Leaf.tsv")
d <- d[is.finite(log2FC_old) & is.finite(log2FC_new)]
rho <- cor(d$log2FC_old, d$log2FC_new, method = "spearman")
lab <- sprintf("n = %d\nSpearman rho = %.3f", nrow(d), rho)

p <- ggplot(d, aes(log2FC_old, log2FC_new)) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, linetype = "dashed",
              colour = "grey50") +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey75") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey75") +
  geom_point(aes(colour = padj_new < 0.05), size = 1.1, alpha = 0.75, stroke = 0) +
  scale_colour_manual(values = c(`FALSE` = COL$ns, `TRUE` = COL$up),
                      labels = c("padj >= 0.05","padj < 0.05"), name = "CMregCE2") +
  annotate("text", x = Inf, y = -Inf, label = lab, hjust = 1.05, vjust = -0.4,
           size = 2.1, family = FONT) +
  labs(x = "Old CircleMap DESeq2 log2FC (Leaf DT4 vs CT)",
       y = "CIRCexplorer2 support DESeq2 log2FC (same 881 loci)") +
  theme_d(legend_pos = c(0.02, 0.98))

save3(p, "compare_log2fc_scatter", "comparison", w = 100, h = 90)
