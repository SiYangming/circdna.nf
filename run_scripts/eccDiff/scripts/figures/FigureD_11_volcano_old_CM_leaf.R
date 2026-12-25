# 图 11：旧 CircleMap（881 区域）DESeq2 火山图，Leaf DT4 vs CT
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

d <- read_tab(DATA, "old", "DESeq2", "CircleMap_DESeq2_Leaf_drought.tsv")
n_sig <- nrow(d[!is.na(padj) & padj < 0.05])
n_up <- nrow(d[!is.na(padj) & padj < 0.05 & log2FoldChange > 0])
n_dn <- nrow(d[!is.na(padj) & padj < 0.05 & log2FoldChange < 0])

p <- volcano_plot(d,
                  xlab = "log2 fold change (Leaf DT4 vs CT)",
                  ylab = "-log10 P",
                  pt = 1.6, alpha = 0.8) +
  labs(subtitle = sprintf("old CircleMap | n = %d loci | padj<0.05: %d (up %d, down %d)",
                          nrow(d), n_sig, n_up, n_dn))

save3(p, "diff_volcano_old_CM_leaf", "old/differential", w = 95, h = 90)
