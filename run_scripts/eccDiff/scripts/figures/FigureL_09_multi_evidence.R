# 图 L09：多证据位点热图（top 100，只读 02/eccDiff/results/layers）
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

d <- fread(file.path(L, "multi_evidence_loci.tsv"))
ev <- c("diff_flag","cnv_flag","te_flag","si_flag","chh_flag","deg","hub")
top <- d[order(-score, -cpm_mean)][1:100, c("locus_id", ev, "score"), with = FALSE]
long <- melt(top, id.vars = c("locus_id","score"), variable.name = "layer", value.name = "v")
long[, locus_id := factor(locus_id, levels = rev(top$locus_id))]
p <- ggplot(long, aes(layer, locus_id, fill = factor(v))) +
  geom_tile(colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = c(`0` = "#F2F2F2", `1` = COL$up), name = "evidence") +
  labs(x = NULL, y = "Top 100 loci (by evidence score)") +
  theme_d(x_angle = 35) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
save3(p, "multi_evidence", "integration", w = 105, h = 120)
