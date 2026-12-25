# =============================================================================
# 05_compare.R
# 旧 eccDNADiff（CircleMap / CIRCexplorer2 / CircleFinder）与新 eccDatabase
# 重建结果（CE2 / CF / DB）的逐项对比，输出 data/compare/*.tsv 供绘图。
# =============================================================================
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
NEWD <- file.path(DATA, "new")
DIFF <- file.path(RES, "differential")
OLD  <- file.path(DATA, "old")
OUT  <- file.path(RES, "summary")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

SAMPLES <- c("ct_L1","ct_L2","ct_R1","ct_R2","dt4_L1","dt4_L2","dt4_R1","dt4_R2")
GROUPS <- list(Leaf_CT = c("ct_L1","ct_L2"), Leaf_DT4 = c("dt4_L1","dt4_L2"),
               Root_CT = c("ct_R1","ct_R2"), Root_DT4 = c("dt4_R1","dt4_R2"))

read_mat <- function(f) { x <- fread(f); setnames(x, 1, "region_id"); x }
old_rt <- function(e) fread(file.path(OLD, "matrices", e, "region_table.tsv"))
new_rt <- function(e) fread(file.path(NEWD, e, "region_table.tsv"))

# ---- 1. 位点数量（逐样本） --------------------------------------------------
rows <- list()
for (e in c("CE2","CF","FC","DB")) {
  p <- read_mat(file.path(NEWD, e, "presence_matrix.tsv"))
  for (s in SAMPLES) rows[[length(rows)+1]] <- data.table(
    source = "new", engine = e, sample = s, n_loci = sum(p[[s]] > 0))
}
for (e in c("CircleMap","CIRCexplorer2","CircleFinder")) {
  p <- read_mat(file.path(OLD, "matrices", e, "presence_matrix.tsv"))
  ee <- c(CircleMap = "CM", CIRCexplorer2 = "CE2", CircleFinder = "CF")[[e]]
  for (s in SAMPLES) rows[[length(rows)+1]] <- data.table(
    source = "old", engine = ee, sample = s, n_loci = sum(p[[s]] > 0))
}
locus_counts <- rbindlist(rows)
fwrite(locus_counts, file.path(OUT, "locus_counts_by_sample.tsv"), sep = "\t")

# ---- 2. support 汇总 --------------------------------------------------------
sup_rows <- list()
for (pair in list(c("CIRCexplorer2","CE2"), c("CircleFinder","CF"))) {
  for (src in c("old","new")) {
    e <- if (src == "old") pair[1] else pair[2]
    f <- if (src == "old") file.path(OLD,"matrices",e,"support_matrix.tsv")
         else file.path(NEWD,e,"support_matrix.tsv")
    m <- read_mat(f)
    for (s in SAMPLES) sup_rows[[length(sup_rows)+1]] <- data.table(
      source = src, engine = pair[2], sample = s,
      sum_support = sum(m[[s]], na.rm = TRUE),
      median_support = median(m[[s]][m[[s]] > 0], na.rm = TRUE))
  }
}
fwrite(rbindlist(sup_rows), file.path(OUT, "support_by_sample.tsv"), sep = "\t")

# ---- 3. support 逐位点一致性（CF 同源；CE2 旧为 0） -------------------------
cf_o <- read_mat(file.path(OLD, "matrices", "CircleFinder", "support_matrix.tsv"))
cf_n <- read_mat(file.path(NEWD, "CF", "support_matrix.tsv"))
m <- merge(cf_o, cf_n, by = "region_id", suffixes = c(".old", ".new"))
conc <- rbindlist(lapply(SAMPLES, function(s) {
  x <- m[[paste0(s, ".old")]]; y <- m[[paste0(s, ".new")]]
  data.table(engine = "CF", sample = s,
             n = length(x), identical_cells = sum(x == y),
             spearman = suppressWarnings(cor(x, y, method = "spearman")))
}))
ce2_o <- read_mat(file.path(OLD, "matrices", "CIRCexplorer2", "support_matrix.tsv"))
ce2_n <- read_mat(file.path(NEWD, "CE2", "support_matrix.tsv"))
conc <- rbind(conc, rbindlist(lapply(SAMPLES, function(s) {
  data.table(engine = "CE2", sample = s, n = nrow(ce2_n),
             identical_cells = sum(ce2_o[[s]] == ce2_n[[s]]),
             spearman = suppressWarnings(cor(ce2_o[[s]], ce2_n[[s]], method = "spearman")))
})))
fwrite(conc, file.path(OUT, "support_concordance.tsv"), sep = "\t")

# ---- 4. 位点集合重叠 --------------------------------------------------------
ov <- rbindlist(lapply(list(c("CIRCexplorer2","CE2"), c("CircleFinder","CF")), function(p) {
  o <- old_rt(p[1])$region_id; n <- new_rt(p[2])$region_id
  data.table(engine = p[2], old_n = length(o), new_n = length(n),
             shared = length(intersect(o, n)),
             old_only = length(setdiff(o, n)), new_only = length(setdiff(n, o)))
}))
fwrite(ov, file.path(OUT, "region_overlap.tsv"), sep = "\t")

# ---- 5. 重复一致性（Jaccard） ----------------------------------------------
jacc <- function(p, a, b) {
  x <- p[[a]] > 0; y <- p[[b]] > 0
  sum(x & y) / max(sum(x | y), 1)
}
rep_rows <- list()
for (src in c("old","new")) {
  for (e in if (src == "old") c("CircleMap","CIRCexplorer2","CircleFinder") else c("CE2","CF","FC","DB")) {
    f <- if (src == "old") file.path(OLD,"matrices",e,"presence_matrix.tsv")
         else file.path(NEWD,e,"presence_matrix.tsv")
    p <- read_mat(f)
    for (g in names(GROUPS)) {
      ids <- GROUPS[[g]]
      rep_rows[[length(rep_rows)+1]] <- data.table(
        source = src, engine = e, group = g,
        jaccard = jacc(p, ids[1], ids[2]))
    }
  }
}
fwrite(rbindlist(rep_rows), file.path(OUT, "replicate_concordance.tsv"), sep = "\t")

# ---- 6. 状态构成（旧 CM 881 vs 新 DB 映射位点） -----------------------------
cm_diff <- fread(file.path(OLD, "differential", "CircleMap_Leaf_drought.tsv"))
cm_root <- fread(file.path(OLD, "differential", "CircleMap_Root_drought.tsv"))
db_diff <- fread(file.path(DIFF, "new_DB_Leaf_drought.tsv"))
db_root <- fread(file.path(DIFF, "new_DB_Root_drought.tsv"))

# 旧 CM 区域 -> 新 DB 位点：端点各 ±200 bp 内最近者
db_rt <- new_rt("DB")
db_rt[, `:=`(s1 = start - 200, s2 = end + 200)]
old_cm <- old_rt("CircleMap")[region_id %in% cm_diff$region_id,
                             .(region_id, chrom, start, end)]
setkey(db_rt, chrom, s1, s2)
cand <- foverlaps(old_cm, db_rt, by.x = c("chrom","start","end"),
                  type = "any", nomatch = 0L)
cand[, dist := pmax(0, pmax(start, i.start) - pmin(end, i.end))]
cand[, db_size := end - start]
cand[, ov_bp := pmax(0, pmin(end, i.end) - pmax(start, i.start))]
old_size <- cand$i.end - cand$i.start
cand[, ov_frac := ov_bp / pmax(1, pmin(db_size, old_size))]
best <- cand[order(old_region = i.region_id, -ov_frac, -ov_bp, dist)][, .SD[1],
             by = .(old_region = i.region_id)]
cm_map <- best[, .(old_region_id = old_region, locus_id = region_id,
                   db_chrom = chrom, db_start = start, db_end = end,
                   dist_bp = dist, ov_frac = ov_frac, n_engines)]
fwrite(cm_map, file.path(OUT, "cm881_to_db_map.tsv"), sep = "\t")

cm_map2 <- copy(cm_map)
setnames(cm_map2, "old_region_id", "region_id")
cm_leaf <- merge(cm_map2[, .(region_id, locus_id, dist_bp, n_engines)],
                 cm_diff[, .(region_id, status_old = status, log2FC_old = log2FC,
                             fisher_p_old = fisher_p)],
                 by = "region_id")
cm_leaf <- merge(cm_leaf, db_diff[, .(locus_id = region_id, status_new = status,
                                      log2FC_new = log2FC, fisher_p_new = fisher_p)],
                 by = "locus_id", all.x = TRUE)
cm_root <- merge(cm_map2[, .(region_id, locus_id)],
                 cm_root[, .(region_id, status_old = status, log2FC_old = log2FC)],
                 by = "region_id")
cm_root <- merge(cm_root, db_root[, .(locus_id = region_id, status_new = status,
                                      log2FC_new = log2FC)],
                 by = "locus_id", all.x = TRUE)
fwrite(cm_leaf, file.path(OUT, "cm881_leaf_vs_db.tsv"), sep = "\t")
fwrite(cm_root, file.path(OUT, "cm881_root_vs_db.tsv"), sep = "\t")

# 状态构成
stat_rows <- list()
for (obj in list(list("old_CM","Leaf",cm_leaf$status_old), list("new_DB","Leaf",cm_leaf$status_new),
                 list("old_CM","Root",cm_root$status_old), list("new_DB","Root",cm_root$status_new))) {
  tb <- table(obj[[3]])
  stat_rows[[length(stat_rows)+1]] <- data.table(
    source = obj[[1]], tissue = obj[[2]], status = names(tb), n = as.integer(tb))
}
fwrite(rbindlist(stat_rows), file.path(OUT, "cm_vs_db_status_composition.tsv"), sep = "\t")

# ---- 7. DESeq2 对比 ---------------------------------------------------------
deseq_files <- list.files(file.path(DIFF, "deseq2_new"), pattern = "_Leaf_drought.tsv$|_Root_drought.tsv$",
                          full.names = TRUE)
de_rows <- list()
old_de <- list(
  Leaf = fread(file.path(OLD, "DESeq2", "CircleMap_DESeq2_Leaf_drought.tsv")),
  Root = fread(file.path(OLD, "DESeq2", "CircleMap_DESeq2_Root_drought.tsv")))
for (tissue in c("Leaf","Root")) {
  o <- old_de[[tissue]]
  de_rows[[length(de_rows)+1]] <- data.table(
    source = "old", engine = "CM", tissue = tissue,
    up = sum(o$padj < 0.05 & o$log2FoldChange > 0, na.rm = TRUE),
    down = sum(o$padj < 0.05 & o$log2FoldChange < 0, na.rm = TRUE),
    n_tested = nrow(o))
  for (eng in c("CE2","CF","FC","DB")) {
    f <- file.path(DIFF, "deseq2_new", sprintf("%s_%s_drought.tsv", eng, tissue))
    if (!file.exists(f)) next
    r <- fread(f)
    de_rows[[length(de_rows)+1]] <- data.table(
      source = "new", engine = eng, tissue = tissue,
      up = sum(r$padj < 0.05 & r$log2FoldChange > 0, na.rm = TRUE),
      down = sum(r$padj < 0.05 & r$log2FoldChange < 0, na.rm = TRUE),
      n_tested = nrow(r))
  }
  for (eng in c("CMregCE2","CMregCF")) {
    f <- file.path(DIFF, "deseq2_cmreg", sprintf("%s_%s_drought.tsv", eng, tissue))
    if (!file.exists(f)) next
    r <- fread(f)
    de_rows[[length(de_rows)+1]] <- data.table(
      source = "new (same 881 regions)", engine = eng, tissue = tissue,
      up = sum(r$padj < 0.05 & r$log2FoldChange > 0, na.rm = TRUE),
      down = sum(r$padj < 0.05 & r$log2FoldChange < 0, na.rm = TRUE),
      n_tested = nrow(r))
  }
}
fwrite(rbindlist(de_rows), file.path(OUT, "de_counts.tsv"), sep = "\t")

# log2FC 对比（旧 CM vs 新 DB，映射位点；旧 CM vs 新 CE2 同坐标）
fc_rows <- list()
for (tissue in c("Leaf","Root")) {
  o <- old_de[[tissue]]
  names(o)[names(o) == "region_id"] <- "old_region_id"
  mm <- merge(cm_map, o[, .(old_region_id, log2FC_old = log2FoldChange,
                            padj_old = padj)], by = "old_region_id")
  for (eng in c("CE2","CF","FC","DB")) {
    f <- file.path(DIFF, "deseq2_new", sprintf("%s_%s_drought.tsv", eng, tissue))
    if (!file.exists(f)) next
    r <- fread(f)[, .(locus_id = region_id, log2FC_new = log2FoldChange, padj_new = padj)]
    z <- merge(mm, r, by = "locus_id")
    z <- z[is.finite(log2FC_old) & is.finite(log2FC_new)]
    fc_rows[[length(fc_rows)+1]] <- data.table(
      tissue = tissue, engine = eng, n = nrow(z),
      spearman = cor(z$log2FC_old, z$log2FC_new, method = "spearman"),
      pearson = cor(z$log2FC_old, z$log2FC_new, method = "pearson"),
      both_sig = sum(z$padj_old < 0.05 & z$padj_new < 0.05, na.rm = TRUE))
    if (eng == "DB") fwrite(z, file.path(OUT, sprintf("deseq2_log2fc_oldCM_vs_newDB_%s.tsv", tissue)), sep = "\t")
  }
  for (eng in c("CMregCE2","CMregCF")) {
    f <- file.path(DIFF, "deseq2_cmreg", sprintf("%s_%s_drought.tsv", eng, tissue))
    if (!file.exists(f)) next
    r <- fread(f)[, .(region_id, log2FC_new = log2FoldChange, padj_new = padj)]
    z <- merge(o[, .(region_id = old_region_id, log2FC_old = log2FoldChange,
                   padj_old = padj)],
               r, by = "region_id")
    z <- z[is.finite(log2FC_old) & is.finite(log2FC_new)]
    fc_rows[[length(fc_rows)+1]] <- data.table(
      tissue = tissue, engine = eng, n = nrow(z),
      spearman = cor(z$log2FC_old, z$log2FC_new, method = "spearman"),
      pearson = cor(z$log2FC_old, z$log2FC_new, method = "pearson"),
      both_sig = sum(z$padj_old < 0.05 & z$padj_new < 0.05, na.rm = TRUE))
    fwrite(z, file.path(OUT, sprintf("deseq2_log2fc_oldCM_vs_%s_%s.tsv", eng, tissue)), sep = "\t")
  }
}
fwrite(rbindlist(fc_rows), file.path(OUT, "deseq2_log2fc_concordance.tsv"), sep = "\t")

cat("[05] DONE ->", OUT, "\n")
