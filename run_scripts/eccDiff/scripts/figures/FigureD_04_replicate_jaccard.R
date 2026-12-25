# 图 4：重复一致性 Jaccard（新 / 旧各一张）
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

d <- read_tab(RES, "summary", "replicate_concordance.tsv")
d[, group := factor(group, levels = GROUP_ORDER)]

mk <- function(src, engines, labels) {
  x <- d[source == src & engine %in% engines]
  x[, engine := factor(engine, levels = engines, labels = labels)]
  ggplot(x, aes(engine, jaccard, colour = group)) +
    geom_point(size = 2.1, stroke = 0,
               position = position_dodge(width = 0.55)) +
    scale_colour_manual(values = GROUP_COL, name = "group") +
    labs(x = NULL, y = "Replicate Jaccard (same group)") +
    theme_d(x_angle = 35)
}

save3(mk("new", c("CE2","CF","FC","DB"),
         c("CIRCexplorer2","CircleFinder","find_circ","eccDatabase")),
      "summary_replicate_jaccard", "summary", w = 100, h = 88)
save3(mk("old", c("CircleMap","CIRCexplorer2","CircleFinder"),
         c("CircleMap","CIRCexplorer2","CircleFinder")),
      "summary_replicate_jaccard", "old/summary", w = 112, h = 88)
