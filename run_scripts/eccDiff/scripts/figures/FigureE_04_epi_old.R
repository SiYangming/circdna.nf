# 04：旧位点表观特征概览（ATAC OCR / 显著 DMR / 24 nt cluster）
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

ann <- read_tab(RES, "epigenome", "old", "CircleMap_regions_epigenome.tsv")
ann <- ann[, !c("chrom","start","end","size"), with = FALSE]
setnames(ann, 1, "region_id")
lf <- read_tab(DATA, "old", "differential", "CircleMap_Leaf_drought.tsv")
rf <- read_tab(DATA, "old", "differential", "CircleMap_Root_drought.tsv")

sets <- list(
  All = ann$region_id,
  Leaf_Induced = lf[status == "Induced", region_id],
  Leaf_Lost    = lf[status == "Lost", region_id],
  Root_Induced = rf[status == "Induced", region_id],
  Root_Lost    = rf[status == "Lost", region_id])

dmr_cols <- grep("_sig_n$", names(ann), value = TRUE)
row <- rbindlist(lapply(names(sets), function(s) {
  ids <- intersect(sets[[s]], ann$region_id)
  x <- ann[region_id %in% ids]
  z <- function(v) { v[is.na(v)] <- 0; v }
  data.table(set = s, n = length(ids),
             ATAC_OCR = 100 * mean(z(x$atac_ocr_any) > 0),
             WGBS_DMR = 100 * mean(rowSums(as.matrix(x[, ..dmr_cols]) |> apply(2, z)) > 0),
             siRNA_24nt = 100 * mean(z(x$si_n_cluster) > 0))
}))
long <- melt(row, id.vars = c("set","n"), variable.name = "feature", value.name = "pct")
long[, set := factor(set, levels = names(sets))]
long[, feature := factor(feature, levels = c("ATAC_OCR","WGBS_DMR","siRNA_24nt"))]

p <- ggplot(long, aes(set, pct, fill = feature)) +
  geom_col(width = 0.62, position = position_dodge(width = 0.72)) +
  scale_fill_manual(values = c(COL$ctrl, COL$treat, COL$acc), name = NULL) +
  labs(x = NULL, y = "Loci with feature (%)") +
  theme_d(x_angle = 30)
save3(p, "epi_overview", "old/epigenome", w = 110, h = 88)
