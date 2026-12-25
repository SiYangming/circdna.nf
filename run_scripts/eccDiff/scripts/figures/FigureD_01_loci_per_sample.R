# 图 1：逐样本检出位点数（新 / 旧各一张，不混画）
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

d <- read_tab(RES, "summary", "locus_counts_by_sample.tsv")
d[, sample := factor(sample, levels = SAMPLES)]

mk <- function(src, engines, labels) {
  x <- d[source == src & engine %in% engines]
  x[, engine := factor(engine, levels = engines, labels = labels)]
  ggplot(x, aes(sample, n_loci, colour = engine)) +
    geom_point(size = 2.1, stroke = 0) +
    geom_vline(xintercept = c(2.5, 4.5, 6.5), linewidth = 0.25,
               linetype = "dashed", colour = "grey65") +
    scale_y_log10(labels = label_number(scale_cut = cut_short_scale())) +
    scale_colour_manual(values = setNames(unname(ENG_COL[engines]), labels),
                        name = "engine") +
    labs(x = NULL, y = "Detected loci per sample (log10)") +
    theme_d(x_angle = 35)
}

save3(mk("new", c("CE2","CF","FC","DB"),
         c("CIRCexplorer2","CircleFinder","find_circ","eccDatabase")),
      "summary_loci_per_sample", "summary", w = 118, h = 88)
save3(mk("old", c("CM","CIRCexplorer2","CircleFinder"),
         c("CircleMap","CIRCexplorer2","CircleFinder")),
      "summary_loci_per_sample", "old/summary", w = 118, h = 88)
