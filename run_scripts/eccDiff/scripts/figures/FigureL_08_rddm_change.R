# 图 L08：24 nt siRNA 变化 × CHH/CHG/CpG DMR 变化（只读 02/eccDiff/results/layers）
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

res <- fread(file.path(L, "rddm_change.tsv"))
sm  <- fread(file.path(L, "rddm_summary.tsv"))

d <- res[context == "CHH" & is.finite(lfc) & is.finite(dmr_diff)]
d <- d[sample(.N, min(.N, 60000))]
p <- ggplot(d, aes(dmr_diff, lfc, colour = quadrant)) +
  geom_point(size = 0.35, alpha = 0.25, stroke = 0) +
  geom_hline(yintercept = 0, linewidth = 0.2) + geom_vline(xintercept = 0, linewidth = 0.2) +
  facet_wrap(~ key, nrow = 2) +
  scale_colour_manual(values = c(siRNA_up_DMR_hypo = COL$up,
                                 siRNA_down_DMR_hyper = COL$down, other = COL$ns), name = NULL) +
  labs(x = "CHH DMR mean diff (con - DT4)", y = "24 nt siRNA log2FC (DT4/con)") +
  theme_d(legend_pos = "bottom") + theme(strip.text = element_text(size = 6))
save3(p, "rddm_change", "integration", w = 115, h = 100)

q <- sm[context == "CHH"]
p2 <- ggplot(q, aes(key, pct_si_up_hypo, fill = TE)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62) +
  scale_fill_manual(values = c(`TE+` = COL$treat, `TE-` = COL$ctrl), name = NULL) +
  labs(x = NULL, y = "siRNA up + CHH hypo (%)") +
  theme_d(x_angle = 35, legend_pos = "bottom")
save3(p2, "rddm_te_strat", "integration", w = 100, h = 85)
