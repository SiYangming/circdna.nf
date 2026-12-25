# 图 9：DESeq2 显著位点数（新：eccDatabase 合并去重位点；旧：CircleMap）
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

d <- read_tab(RES, "summary", "de_counts.tsv")

mk <- function(src, engines, labels) {
  x <- d[source %in% src & engine %in% engines]
  x[, engine := factor(engine, levels = engines, labels = labels)]
  l <- melt(x, id.vars = c("engine","tissue","n_tested"),
            measure.vars = c("up","down"), variable.name = "direction", value.name = "n")
  l[, direction := factor(direction, levels = c("up","down"),
                          labels = c("up (Drought > Control)","down (Drought < Control)"))]
  l[, grp := ifelse(as.character(engine) == "", as.character(tissue),
                    paste(tissue, engine, sep = "\n"))]
  l[, grp := factor(grp, levels = unique(grp))]
  ggplot(l, aes(grp, n, fill = direction)) +
    geom_col(width = 0.6, position = position_dodge(width = 0.72)) +
    geom_text(aes(label = ifelse(n > 0, n, "")),
              position = position_dodge(width = 0.72),
              vjust = -0.35, size = 1.8, family = FONT) +
    scale_fill_manual(values = c(COL$up, COL$down), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(x = NULL, y = "DESeq2 significant loci (padj < 0.05)") +
    theme_d(x_angle = 0) +
    guides(fill = guide_legend(ncol = 1))
}

save3(mk("new", "DB", ""), "diff_de_counts", "differential", w = 92, h = 88)
