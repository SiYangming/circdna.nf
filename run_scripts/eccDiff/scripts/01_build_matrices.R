# =============================================================================
# 01_build_matrices.R
# 用与旧 eccDNADiff 相同的锚点聚类（D = 200 bp，单条记录 ≤ 1 Mb）
# 从本地 eccDatabase 三张引擎表为 8 个自测样本重建位点矩阵。
# 输入 : data/raw/{CE2,CF,FC}.tsv
# 输出 : data/new/{CE2,CF,FC,DB}/{count,support,presence}_matrix.tsv + region_table.tsv
# =============================================================================
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
RAW  <- file.path(DATA, "raw")
OUT  <- file.path(DATA, "new")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

D        <- 200
MAX_SIZE <- 1e6
SAMPLES  <- c("ct_L1", "ct_L2", "ct_R1", "ct_R2",
              "dt4_L1", "dt4_L2", "dt4_R1", "dt4_R2")
SAMPLE_MAP <- c(
  "ecc-ct-L1" = "ct_L1",  "ecc-ct-L2" = "ct_L2",
  "ecc-ct-R1" = "ct_R1",  "ecc-ct-R2" = "ct_R2",
  "ecc-dt4-L1" = "dt4_L1", "ecc-dt4-L2" = "dt4_L2",
  "ecc-dt4-R1" = "dt4_R1", "ecc-dt4-R2" = "dt4_R2"
)
ENGINES <- c("CE2", "CF", "FC")

read_engine <- function(engine) {
  dt <- fread(file.path(RAW, paste0(engine, ".tsv")), sep = "\t",
              colClasses = list(character = c("chrom", "sample")))
  dt[, sample := SAMPLE_MAP[sample]]
  dt <- dt[!is.na(sample)]
  dt[, `:=`(start = as.integer(start), end = as.integer(end),
            support = as.numeric(support))]
  dt <- dt[!is.na(start) & !is.na(end) & end > start]
  dt <- dt[(end - start) <= MAX_SIZE]
  if (!"strand" %in% names(dt)) dt[, strand := "."]
  unique(dt, by = c("chrom", "start", "end", "sample"))
}

add_anchor <- function(dt, d = D) {
  dt[, `:=`(b1 = as.integer(round(start / d)),
            b2 = as.integer(round(end / d)))]
  dt[, anchor_key := paste(chrom, b1, b2, sep = ":")]
  dt
}

cluster_per_sample <- function(dt) {
  dt[, .(start = as.integer(median(start)),
         end   = max(as.integer(median(end)), as.integer(median(start)) + 1L),
         n = .N,
         support = sum(support, na.rm = TRUE)),
     by = .(sample, chrom, anchor_key)]
}

write_mat <- function(dt, path) {
  y <- as.data.frame(dt)
  rownames(y) <- y$region_id
  y$region_id <- NULL
  write.table(y, path, sep = "\t", quote = FALSE, col.names = NA)
}

build_engine <- function(engine, dt) {
  cat(sprintf("[01] %-3s raw=%d\n", engine, nrow(dt)))
  dt  <- add_anchor(dt)
  per <- cluster_per_sample(dt)

  # 与旧 01_prepare_matrices.py 一致：代表坐标取簇内全部原始记录的中位数
  master <- dt[, .(start = as.integer(median(start)),
                   end   = max(as.integer(median(end)), as.integer(median(start)) + 1L),
                   n_raw = .N),
               by = .(chrom, anchor_key)]
  setorder(master, chrom, start, end)
  master[, `:=`(size = end - start,
                region_id = paste0(chrom, ":", start, "-", end))]
  master <- master[!duplicated(region_id)]

  per <- merge(per, master[, .(anchor_key, region_id)], by = "anchor_key")
  per <- per[, .(n = sum(n), support = sum(support)), by = .(region_id, sample)]

  cnt <- dcast(per, region_id ~ sample, value.var = "n", fill = 0L)
  sup <- dcast(per, region_id ~ sample, value.var = "support", fill = 0)
  for (s in SAMPLES) {
    if (!s %in% names(cnt)) cnt[, (s) := 0L]
    if (!s %in% names(sup)) sup[, (s) := 0]
  }
  setcolorder(cnt, c("region_id", SAMPLES))
  setcolorder(sup, c("region_id", SAMPLES))

  pres <- copy(cnt)
  pres[, (SAMPLES) := lapply(.SD, function(x) as.integer(x > 0)), .SDcols = SAMPLES]

  rt <- master[, .(region_id, chrom, start, end, size)]
  rt <- merge(rt,
              pres[, .(n_samples = rowSums(.SD),
                       n_CT   = rowSums(.SD[, c("ct_L1","ct_L2","ct_R1","ct_R2"), with = FALSE]),
                       n_DT4  = rowSums(.SD[, c("dt4_L1","dt4_L2","dt4_R1","dt4_R2"), with = FALSE]),
                       n_Leaf = rowSums(.SD[, c("ct_L1","ct_L2","dt4_L1","dt4_L2"), with = FALSE]),
                       n_Root = rowSums(.SD[, c("ct_R1","ct_R2","dt4_R1","dt4_R2"), with = FALSE])),
                   by = region_id],
              by = "region_id")
  rt[, organelle := fifelse(chrom %in% c("Mt", "Pt"), "organelle", "nuclear")]
  rt[, mean_support := rowMeans(sup[, SAMPLES, with = FALSE])]

  od <- file.path(OUT, engine)
  dir.create(od, showWarnings = FALSE, recursive = TRUE)
  write_mat(cnt, file.path(od, "count_matrix.tsv"))
  write_mat(sup, file.path(od, "support_matrix.tsv"))
  write_mat(pres, file.path(od, "presence_matrix.tsv"))
  fwrite(rt, file.path(od, "region_table.tsv"), sep = "\t")

  cat(sprintf("      loci=%d nuclear=%d organelle=%d\n",
              nrow(rt), sum(rt$organelle == "nuclear"),
              sum(rt$organelle == "organelle")))
  invisible(list(master = master, per = per, count = cnt,
                 support = sup, presence = pres, region = rt))
}

raws <- lapply(ENGINES, read_engine)
names(raws) <- ENGINES
res  <- lapply(ENGINES, function(e) build_engine(e, raws[[e]]))

# ---- 合并位点集 -------------------------------------------------------------
all_dt <- rbindlist(lapply(ENGINES, function(e) {
  x <- copy(raws[[e]]); x[, engine := e]; x
}), use.names = TRUE, fill = TRUE)
cat(sprintf("[01] DB  raw=%d\n", nrow(all_dt)))

all_dt <- add_anchor(all_dt)
per_all <- cluster_per_sample(all_dt)
master_db <- all_dt[, .(start = as.integer(median(start)),
                        end   = max(as.integer(median(end)), as.integer(median(start)) + 1L),
                        n_raw = .N),
                    by = .(chrom, anchor_key)]
setorder(master_db, chrom, start, end)
master_db[, `:=`(size = end - start,
                 region_id = paste0(chrom, ":", start, "-", end))]
master_db <- master_db[!duplicated(region_id)]

# 逐引擎 × 样本的 support / 检出
per_all <- merge(per_all, master_db[, .(anchor_key, region_id)], by = "anchor_key")
sup_tot <- dcast(per_all, region_id ~ sample, value.var = "support", fill = 0)
eng_locus <- unique(merge(all_dt[, .(anchor_key, sample, engine)],
                          master_db[, .(anchor_key, region_id)],
                          by = "anchor_key"))
n_eng   <- dcast(unique(eng_locus[, .(region_id, sample, flag = 1L)]),
                 region_id ~ sample, value.var = "flag",
                 fun.aggregate = max, fill = 0L)
for (s in SAMPLES) {
  if (!s %in% names(sup_tot)) sup_tot[, (s) := 0]
  if (!s %in% names(n_eng))   n_eng[, (s) := 0L]
}
setcolorder(n_eng, c("region_id", SAMPLES))

cnt_db <- dcast(per_all[, .(n = sum(n)), by = .(region_id, sample)],
                region_id ~ sample, value.var = "n", fill = 0L)
for (s in SAMPLES) if (!s %in% names(cnt_db)) cnt_db[, (s) := 0L]
setcolorder(cnt_db, c("region_id", SAMPLES))
setcolorder(sup_tot, c("region_id", SAMPLES))
setcolorder(n_eng, c("region_id", SAMPLES))
pres_db <- copy(cnt_db)
pres_db[, (SAMPLES) := lapply(.SD, function(x) as.integer(x > 0)), .SDcols = SAMPLES]

eng_flag <- dcast(unique(eng_locus[, .(region_id, engine, flag = 1L)]),
                  region_id ~ engine, value.var = "flag", fill = 0L)
for (e in ENGINES) if (!e %in% names(eng_flag)) eng_flag[, (e) := 0L]
eng_flag[, n_engines := rowSums(.SD), .SDcols = ENGINES]
eng_flag[, engines := {
  m <- as.matrix(.SD)
  apply(m, 1, function(z) paste(ENGINES[z > 0], collapse = ";"))
}, .SDcols = ENGINES]

rt_db <- master_db[, .(region_id, chrom, start, end, size)]
rt_db <- merge(rt_db,
  pres_db[, .(n_samples = rowSums(.SD),
              n_CT   = rowSums(.SD[, c("ct_L1","ct_L2","ct_R1","ct_R2"), with = FALSE]),
              n_DT4  = rowSums(.SD[, c("dt4_L1","dt4_L2","dt4_R1","dt4_R2"), with = FALSE]),
              n_Leaf = rowSums(.SD[, c("ct_L1","ct_L2","dt4_L1","dt4_L2"), with = FALSE]),
              n_Root = rowSums(.SD[, c("ct_R1","ct_R2","dt4_R1","dt4_R2"), with = FALSE])),
          by = region_id], by = "region_id")
rt_db[, organelle := fifelse(chrom %in% c("Mt", "Pt"), "organelle", "nuclear")]
rt_db[, mean_support := rowMeans(sup_tot[, SAMPLES, with = FALSE])]
rt_db <- merge(rt_db, eng_flag[, .(region_id, n_engines, engines)],
               by = "region_id", all.x = TRUE)

od <- file.path(OUT, "DB")
dir.create(od, showWarnings = FALSE, recursive = TRUE)
write_mat(cnt_db,  file.path(od, "count_matrix.tsv"))
write_mat(sup_tot, file.path(od, "support_matrix.tsv"))
write_mat(pres_db, file.path(od, "presence_matrix.tsv"))
write_mat(n_eng,   file.path(od, "n_engine_matrix.tsv"))
fwrite(rt_db, file.path(od, "region_table.tsv"), sep = "\t")
cat(sprintf("[01] DB  loci=%d nuclear=%d organelle=%d\n",
            nrow(rt_db), sum(rt_db$organelle == "nuclear"),
            sum(rt_db$organelle == "organelle")))
cat("[01] DONE\n")
