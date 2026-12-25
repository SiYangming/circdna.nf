# =============================================================================
# 02_presence_fisher.R
# 完全复刻旧 eccDNADiff 的 04_differential.py：
#   - 状态 Shared / Induced / Lost / Absent（两重复任一检出）
#   - status_strict2（两重复均检出）
#   - 2x2 Fisher（重复检出数 0–2） + BH FDR
#   - mean_support_a/b 与 log2FC = log2((mean_a+1)/(mean_b+1))
# 输入 : data/new/<ENG>/{presence,support}_matrix.tsv + region_table.tsv
# 输出 : data/diff/new_<ENG>_<contrast>.tsv、new_<ENG>_interaction_tissue_drought.tsv
# =============================================================================
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
NEW  <- file.path(DATA, "new")
DIFF <- file.path(RES, "differential")
dir.create(DIFF, showWarnings = FALSE, recursive = TRUE)

read_mat <- function(f) {
  x <- fread(f)
  setnames(x, 1, "region_id")
  x
}

ENGINES <- c("CE2", "CF", "FC", "DB")
SAMP <- list(
  Leaf_CT  = c("ct_L1", "ct_L2"),
  Leaf_DT4 = c("dt4_L1", "dt4_L2"),
  Root_CT  = c("ct_R1", "ct_R2"),
  Root_DT4 = c("dt4_R1", "dt4_R2")
)

bh_fdr <- function(p) {
  n <- length(p); o <- order(p); q <- p[o] * n / seq_len(n)
  q <- rev(cummin(rev(q))); q <- pmin(q, 1)
  out <- numeric(n); out[o] <- q; out
}

fisher_lookup <- local({
  m <- matrix(NA_real_, 3, 3, dimnames = list(0:2, 0:2))
  for (a in 0:2) for (b in 0:2)
    m[as.character(a), as.character(b)] <-
      fisher.test(matrix(c(a, 2 - a, b, 2 - b), nrow = 2), alternative = "two.sided")$p.value
  m
})

classify <- function(na, nb) {
  ifelse(na > 0 & nb > 0, "Shared",
         ifelse(na > 0 & nb == 0, "Induced",
                ifelse(na == 0 & nb > 0, "Lost", "Absent")))
}

run_contrast <- function(eng, pres, sup, name, a_ids, b_ids) {
  na <- as.integer(rowSums(pres[, a_ids, with = FALSE] > 0))
  nb <- as.integer(rowSums(pres[, b_ids, with = FALSE] > 0))
  both_a <- as.integer(rowSums(pres[, a_ids, with = FALSE] > 0) == length(a_ids))
  both_b <- as.integer(rowSums(pres[, b_ids, with = FALSE] > 0) == length(b_ids))

  dt <- data.table(
    region_id = pres$region_id,
    status = classify(na, nb),
    status_strict2 = classify(both_a, both_b),
    n_a = na, n_b = nb,
    fisher_p = fisher_lookup[cbind(as.character(na), as.character(nb))]
  )
  dt[, FDR := bh_fdr(fisher_p)]

  if (nrow(sup) > 0 && sum(sup[, c(a_ids, b_ids), with = FALSE]) > 0) {
    ma <- rowMeans(sup[, a_ids, with = FALSE])
    mb <- rowMeans(sup[, b_ids, with = FALSE])
    dt[, `:=`(mean_support_a = ma, mean_support_b = mb,
              log2FC = log2((ma + 1) / (mb + 1)))]
  } else {
    dt[, `:=`(mean_support_a = NA_real_, mean_support_b = NA_real_, log2FC = NA_real_)]
  }
  fwrite(dt, file.path(DIFF, sprintf("new_%s_%s.tsv", eng, name)), sep = "\t")
  cat(sprintf("    [%s %-16s] %s | FDR<0.05: %d\n", eng, name,
              paste(names(table(dt$status)), table(dt$status), sep = "=", collapse = " "),
              sum(dt$FDR < 0.05, na.rm = TRUE)))
  invisible(dt)
}

for (eng in ENGINES) {
  d <- file.path(NEW, eng)
  pres <- read_mat(file.path(d, "presence_matrix.tsv"))
  sup  <- read_mat(file.path(d, "support_matrix.tsv"))
  rt   <- fread(file.path(d, "region_table.tsv"), colClasses = list(character = "chrom"))
  nuc  <- rt[organelle == "nuclear", region_id]
  pres <- pres[region_id %in% nuc]
  sup  <- sup[region_id %in% nuc]
  cat(sprintf("[02] %s nuclear loci=%d\n", eng, nrow(pres)))

  run_contrast(eng, pres, sup, "Leaf_drought",  SAMP$Leaf_DT4, SAMP$Leaf_CT)
  run_contrast(eng, pres, sup, "Root_drought",  SAMP$Root_DT4, SAMP$Root_CT)
  run_contrast(eng, pres, sup, "CT_Leaf_vs_Root",  SAMP$Leaf_CT,  SAMP$Root_CT)
  run_contrast(eng, pres, sup, "DT4_Leaf_vs_Root", SAMP$Leaf_DT4, SAMP$Root_DT4)

  # 交互：组织特异性干湿响应
  lf <- classify(as.integer(rowSums(pres[, SAMP$Leaf_DT4, with = FALSE] > 0)),
                 as.integer(rowSums(pres[, SAMP$Leaf_CT,  with = FALSE] > 0)))
  rf <- classify(as.integer(rowSums(pres[, SAMP$Root_DT4, with = FALSE] > 0)),
                 as.integer(rowSums(pres[, SAMP$Root_CT,  with = FALSE] > 0)))
  inter <- data.table(region_id = pres$region_id, Leaf_status = lf, Root_status = rf)
  inter[, class := "other"]
  inter[Leaf_status == "Induced" & Root_status != "Induced", class := "Leaf_specific_induced"]
  inter[Root_status == "Induced" & Leaf_status != "Induced", class := "Root_specific_induced"]
  inter[Leaf_status == "Induced" & Root_status == "Induced", class := "Both_induced"]
  inter[Leaf_status == "Lost" & Root_status != "Lost", class := "Leaf_specific_lost"]
  inter[Root_status == "Lost" & Leaf_status != "Lost", class := "Root_specific_lost"]
  inter[Leaf_status == "Lost" & Root_status == "Lost", class := "Both_lost"]
  fwrite(inter, file.path(DIFF, sprintf("new_%s_interaction_tissue_drought.tsv", eng)), sep = "\t")
  fwrite(dcast(inter, Leaf_status ~ Root_status, value.var = "region_id",
               fun.aggregate = length, fill = 0L),
         file.path(DIFF, sprintf("new_%s_status_crosstab.tsv", eng)), sep = "\t")
  cat(sprintf("    [%s interaction] %s\n", eng,
              paste(names(table(inter$class)), table(inter$class), sep = "=", collapse = " ")))
}

cat("[02] DONE\n")
