# =============================================================================
# 07_cm_region_support.R
# 把 eccDatabase 的 CE2 / CF support 汇总到旧 CircleMap 的 881 个区域上，
# 得到与旧分析同坐标、同区域的 support 矩阵，供公平的 DESeq2 对比。
# 输出: data/diff/cm_region/{CMregCE2,CMregCF}/{support_matrix,region_table}.tsv
# =============================================================================
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
SAMPLES <- c("ct_L1","ct_L2","ct_R1","ct_R2","dt4_L1","dt4_L2","dt4_R1","dt4_R2")

old <- fread(file.path(DATA, "old/differential/CircleMap_Leaf_drought.tsv"))
regions <- fread(file.path(DATA, "old/matrices/CircleMap/region_table.tsv"))
regions <- regions[region_id %in% old$region_id]
regions <- regions[organelle == "nuclear" & size <= 1e6]
setkey(regions, chrom, start, end)

agg <- function(engine) {
  x <- fread(file.path(DATA, "raw", paste0(engine, ".tsv")))
  map <- c("ecc-ct-L1"="ct_L1","ecc-ct-L2"="ct_L2","ecc-ct-R1"="ct_R1","ecc-ct-R2"="ct_R2",
           "ecc-dt4-L1"="dt4_L1","ecc-dt4-L2"="dt4_L2","ecc-dt4-R1"="dt4_R1","ecc-dt4-R2"="dt4_R2")
  x[, sample := map[sample]]
  x <- x[!is.na(sample) & end > start]
  setkey(x, chrom, start, end)
  z <- foverlaps(x, regions, by.x = c("chrom","start","end"),
                 type = "any", nomatch = 0L)
  z[, .(support = sum(support, na.rm = TRUE)),
    by = .(region_id, sample)]
}

for (eng in c("CE2","CF")) {
  a <- agg(eng)
  m <- dcast(a, region_id ~ sample, value.var = "support", fill = 0)
  m <- merge(regions[, .(region_id)], m, by = "region_id", all.x = TRUE)
  for (s in SAMPLES) {
    if (!s %in% names(m)) m[, (s) := 0]
    m[is.na(get(s)), (s) := 0]
  }
  setcolorder(m, c("region_id", SAMPLES))
  od <- file.path(RES, "differential/cm_region", paste0("CMreg", eng))
  dir.create(od, showWarnings = FALSE, recursive = TRUE)
  y <- as.data.frame(m); rownames(y) <- y$region_id; y$region_id <- NULL
  write.table(y, file.path(od, "support_matrix.tsv"), sep = "\t", quote = FALSE, col.names = NA)
  fwrite(regions[, .(region_id, chrom, start, end, size, organelle)],
         file.path(od, "region_table.tsv"), sep = "\t")
  cat(sprintf("[07] %s regions=%d cells>0=%d\n", eng, nrow(m), sum(m[, -1] > 0)))
}
