# 附图：find_circ（57 位点）DESeq2 火山图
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
d <- read_tab(RES, "differential", "deseq2_new", "FC_Leaf_drought.tsv")
n_sig <- nrow(d[!is.na(padj) & padj < 0.05])
p <- volcano_plot(d, xlab = "log2 fold change (Leaf DT4 vs CT)", ylab = "-log10 P",
                  pt = 1.8, alpha = 0.85) +
  labs(subtitle = sprintf("find_circ | n = %d loci | padj<0.05: %d", nrow(d), n_sig))
save3(p, "FigD_diff_volcano_new_find_circ_leaf", "differential", w = 92, h = 88)
