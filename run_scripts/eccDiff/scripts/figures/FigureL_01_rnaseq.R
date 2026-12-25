# 附图/主图：RNA-seq 表达关联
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
d <- read_tab(RES, "layers", "rnaseq_assoc.tsv")
d <- d[set %in% S]
d[, set := factor(set, levels = S)]
d[, contrast := factor(contrast, levels = c("HZ_Y","HZ_R","206_Y","206_R"))]
p <- ggplot(d, aes(contrast, set, fill = log2(pmax(OR, 0.01)))) +
  geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(FDR < 0.05, "*", "")), size = 3, vjust = 0.8) +
  scale_fill_gradient2(low = COL$down, mid = "white", high = COL$up, midpoint = 0, name = "log2 OR") +
  labs(x = NULL, y = NULL) +
  theme_d(x_angle = 0)
save3(p, "rnaseq", "layers", w = 105, h = 80)
