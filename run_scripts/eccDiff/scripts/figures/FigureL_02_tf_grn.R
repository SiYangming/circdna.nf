# 主图：TF 靶标与 GRN 连通性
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
d <- read_tab(RES, "layers", "tf_grn.tsv")[set %in% S]
d[, set := factor(set, levels = S)]
p1 <- ggplot(d, aes(set, tf_OR, fill = tf_FDR < 0.05)) +
  geom_col(width = 0.6) + geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.25) +
  scale_fill_manual(values = c(`FALSE` = COL$ns, `TRUE` = COL$up), name = "FDR<0.05") +
  labs(x = NULL, y = "TF-target odds ratio") + theme_d(x_angle = 35)
save3(p1, "tf", "layers", w = 100, h = 82)
p2 <- ggplot(d, aes(set, grn_delta, fill = grn_FDR < 0.05)) +
  geom_col(width = 0.6) + geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25) +
  scale_fill_manual(values = c(`FALSE` = COL$ns, `TRUE` = COL$down), name = "FDR<0.05") +
  labs(x = NULL, y = "GRN degree delta (query - background)") + theme_d(x_angle = 35)
save3(p2, "grn", "layers", w = 105, h = 82)
