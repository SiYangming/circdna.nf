# 主图：CNV / RdDM / TE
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
S <- c("core","Leaf_Induced","Leaf_Lost","Leaf_Shared","Root_Induced","Root_Lost","Root_Shared")
d <- read_tab(RES, "layers", "cnv_rddm_te.tsv")[set %in% S]
d[, set := factor(set, levels = S)]
d[!is.finite(rddm_OR), rddm_OR := 1e4]
mk <- function(y, lab, fill, out, logy = FALSE) {
  p <- ggplot(d, aes(set, .data[[y]], fill = .data[[fill]])) +
    geom_col(width = 0.6) + geom_hline(yintercept = if (y == "cnv_delta") 0 else 1,
                                       linetype = "dashed", linewidth = 0.25) +
    scale_fill_manual(values = c(`FALSE` = COL$ns, `TRUE` = COL$acc), name = "FDR<0.05") +
    labs(x = NULL, y = lab) + theme_d(x_angle = 35)
  if (logy) p <- p + scale_y_log10()
  save3(p, out, "layers", w = 100, h = 82)
}
d[, cnv_sig := cnv_FDR < 0.05]; d[, rddm_sig := rddm_FDR < 0.05]; d[, te_sig := te_FDR < 0.05]
mk("cnv_delta", "CNV log2R delta", "cnv_sig", "cnv")
mk("rddm_OR", "CHH DMR x 24nt odds ratio (log10)", "rddm_sig", "rddm", logy = TRUE)
mk("te_OR", "TE overlap odds ratio", "te_sig", "te")
