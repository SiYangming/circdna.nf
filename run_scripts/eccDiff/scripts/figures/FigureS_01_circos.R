# 01_circos.R —— 12 条染色体的 eccDNA / CNV / DMR / siRNA 多层圈图
suppressPackageStartupMessages({ library(data.table); library(circlize) })
args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
source(local({
  .ec_theme <- c(file.path(HERE, "..", "..", "..", "00_theme.R"),
                 file.path(Sys.getenv("ECCDIFF_CODE_ROOT", "/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff"), "00_theme.R"))
  .ec_theme <- .ec_theme[file.exists(.ec_theme)]
  if (!length(.ec_theme)) stop("00_theme.R not found")
  .ec_theme[1]
}))
L <- file.path(RES, "layers"); EPI <- file.path(RES, "epigenome")
OUT <- file.path(ROOT, "figures", "integration"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

rt <- fread(file.path(DATA, "new/DB/region_table.tsv"), select = c("region_id","chrom","start","end"))
rt[, chrom := paste0("chr", chrom)]
sizes <- rt[, .(end = max(end)), by = chrom][order(as.integer(sub("chr","",chrom)))]
sizes <- sizes[chrom %in% paste0("chr", 1:12)]
bin <- 1e6
binner <- function(dt, value, fun = sum) {
  dt[, bin := floor(start / bin) * bin]
  dt[, .(value = fun(get(value))), by = .(chrom, start = bin)][, end := start + bin][]
}
ecc <- binner(rt[, .(chrom, start)], "start", length)
cnv <- merge(fread(file.path(L, "cnv_locus.tsv")), rt[, .(locus_id = region_id, chrom, start)], by = "locus_id")
cnv <- binner(cnv, "mean_log2r", function(x) mean(x, na.rm = TRUE))
dmr <- fread(cmd = paste("gzip -dc", shQuote(file.path(EPI, "epi_dmr.tsv.gz"))), select = c(1,2,4))
setnames(dmr, c("feature","locus_id","sig_n")); dmr <- dmr[, .(sig_n = sum(sig_n)), by = locus_id]
dmr <- merge(dmr, rt[, .(locus_id = region_id, chrom, start)], by = "locus_id"); dmr <- binner(dmr, "sig_n", sum)
sir <- fread(cmd = paste("gzip -dc", shQuote(file.path(EPI, "epi_sirna.tsv.gz"))), select = 1:3)
setnames(sir, c("feature","locus_id","n_cluster"))
sir <- merge(sir, rt[, .(locus_id = region_id, chrom, start)], by = "locus_id"); sir <- binner(sir, "n_cluster", sum)

DB <- if (dir.exists(file.path(PROJ, "02 萃取", "eccDatabase", "in"))) normalizePath(file.path(PROJ, "02 萃取", "eccDatabase", "in")) else normalizePath(file.path(Sys.getenv("ECCDB_ROOT", "/home/siyangming/PlanteccDNADB/eccDatabase"), "in"), mustWork = FALSE)
eng_files <- c("CIRCexplorer2/CIRCexplorer2.tsv.gz","CircleFinder/CircleFinder.tsv.gz","find_circ/find_circ.tsv.gz",
               "CircleSeeker/CircleSeeker.tsv.gz","FLEd/FLEd.tsv.gz","Flye/Flye.tsv.gz")
all_loci <- rbindlist(lapply(eng_files, function(f) {
  fp <- file.path(DB, f); if (!file.exists(fp)) return(NULL)
  d <- fread(cmd = paste("gzip -dc", shQuote(fp)),
             select = c("species","sample","chrom","start","end"))
  d[species == "Oryza sativa" & grepl("^ecc-(ct|dt4)-", sample)]
}), fill = TRUE)
all_loci[, chrom := paste0("chr", gsub("^(chr|Chr)", "", chrom))]
all_loci <- all_loci[chrom %in% paste0("chr", 1:12)]
all_loci <- unique(all_loci[, .(chrom, start, end)])
all_loci[, bin := floor(as.numeric(start) / bin) * bin]
counts <- all_loci[, .(value = .N), by = .(chrom, start = bin)][, end := start + bin][]

draw <- function() {
  circos.clear(); circos.par("start.degree" = 90, gap.degree = 1, track.height = 0.055)
  circos.genomicInitialize(sizes[, .(chrom, start = 0, end)], plotType = c("axis","labels"), labels.cex = 0.55)
  vmax <- max(counts$value)
  col_fun <- colorRamp2(c(0, vmax), c("white", "#DC0000"))
  circos.genomicTrack(counts[, .(chrom, start, end, value)], numeric.column = 4, ylim = c(0, 1),
    panel.fun = function(region, value, ...) {
      circos.rect(region$start, 0, region$end, 1, col = col_fun(value$value), border = NA)
    })
  circos.genomicTrack(ecc[, .(chrom, start, end, value)], numeric.column = 4, ylim = c(0, 10),
    panel.fun = function(region, value, ...) circos.genomicLines(region, log1p(value), col = "#DC0000", lwd = 0.7))
  circos.genomicTrack(cnv[, .(chrom, start, end, value)], numeric.column = 4, ylim = c(-1, 1),
    panel.fun = function(region, value, ...) circos.genomicLines(region, value, col = "#3C5488", lwd = 0.6))
  circos.genomicTrack(dmr[, .(chrom, start, end, value)], numeric.column = 4, ylim = c(0, 8),
    panel.fun = function(region, value, ...) circos.genomicLines(region, log1p(value), col = "#00A087", lwd = 0.6))
  circos.genomicTrack(sir[, .(chrom, start, end, value)], numeric.column = 4, ylim = c(0, 8),
    panel.fun = function(region, value, ...) circos.genomicLines(region, log1p(value), col = "#E64B35", lwd = 0.6))
  circos.clear()
}
png(file.path(OUT, "circos.png"), width = 160, height = 160, units = "mm", res = 400); draw(); dev.off()
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(file.path(OUT, "circos.svg"), width = 160/25.4, height = 160/25.4); draw(); dev.off()
}
cairo_pdf(file.path(OUT, "circos.pdf"), width = 160/25.4, height = 160/25.4); draw(); dev.off()
cat("[ok] circos (png/svg/pdf)\n")
