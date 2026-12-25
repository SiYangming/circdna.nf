# 图 19：两个组织上调/下调 eccDNA 位点的 UpSet（DB 去重位点，padj<0.05）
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
suppressPackageStartupMessages(library(patchwork))

sets <- list()
for (tissue in c("Leaf", "Root")) {
  d <- read_tab(RES, "differential", "deseq2_new", sprintf("DB_%s_drought.tsv", tissue))
  s <- d[!is.na(padj) & padj < 0.05]
  sets[[paste0(tissue, "_up")]]   <- s[log2FoldChange > 0, region_id]
  sets[[paste0(tissue, "_down")]] <- s[log2FoldChange < 0, region_id]
}
all_ids <- unique(unlist(sets))
m <- data.table(region_id = all_ids)
for (nm in names(sets)) m[, (nm) := region_id %in% sets[[nm]]]
m[, pattern := do.call(paste, c(.SD, sep = "|")), .SDcols = names(sets)]
cnt <- m[, .N, by = pattern][order(-N)]
cnt[, x := .I]
lab_levels <- rev(names(sets))

# 点阵
dots <- cnt[, .(pattern, x, N)][, .(set = names(sets)), by = .(pattern, x, N)]
dots[, in_set := mapply(function(pat, s) strsplit(pat, "\\|")[[1]][match(s, names(sets))] == "TRUE",
                        pattern, set)]
dots[, set := factor(set, levels = lab_levels)]
dots[, x := factor(x, levels = cnt$x)]

bars <- cnt[, .(x = factor(x, levels = cnt$x), N = N, pattern = pattern)]

p_top <- ggplot(bars, aes(x, N)) +
  geom_col(width = 0.65, fill = COL$ctrl) +
  geom_text(aes(label = N), vjust = -0.25, size = 1.9, family = FONT) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = NULL, y = "Intersection size", title = "eccDNA loci (DB merged, padj<0.05)") +
  theme_d() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                    plot.title = element_text(size = 7.5, family = FONT))

p_bot <- ggplot(dots, aes(x, set)) +
  geom_point(aes(shape = in_set, colour = in_set), size = 1.5, stroke = 0.5) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
  scale_colour_manual(values = c(`TRUE` = COL$treat, `FALSE` = "grey75"), guide = "none") +
  labs(x = NULL, y = NULL) +
  theme_d() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

pw <- p_top / p_bot + plot_layout(heights = c(2.2, 1))
save3(pw, "upset_db_de", "differential", w = 150, h = 115)
message("UpSet intersections: ", nrow(cnt), " total loci: ", length(all_ids))
