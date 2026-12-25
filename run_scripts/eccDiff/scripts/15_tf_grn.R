# 15_tf_grn.R
# 新位点基因集 × TF 靶标 / GRN 连通性
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = FALSE)
farg <- sub("^--file=", "", args[grep("^--file=", args)])
HERE <- if (length(farg)) dirname(normalizePath(farg)) else getwd()
ROOT <- normalizePath(file.path(HERE, ".."), mustWork = FALSE)
PROJ_ROOT <- { .p <- normalizePath(file.path(HERE, "..", "..", ".."), mustWork = FALSE); if (dir.exists(file.path(.p, "02 萃取", "eccDiff"))) .p else Sys.getenv("ECCDIFF_ROOT", "/home/siyangming/PlanteccDNADB/eccDiff") }
DATA <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "work", "data") else file.path(PROJ_ROOT, "work", "data")
RES <- if (dir.exists(file.path(PROJ_ROOT, "02 萃取", "eccDiff"))) file.path(PROJ_ROOT, "02 萃取", "eccDiff", "out", "results") else file.path(PROJ_ROOT, "out", "results")
L <- file.path(RES, "layers")
OUT <- file.path(L, "tf_grn.tsv")

gs <- fread(file.path(RES, "enrichment/gene_sets.tsv"))
bg <- fread(file.path(RES, "enrichment/background_genes.tsv"))$gene
sets <- split(gs$gene_id, gs$set); sets <- sets[names(sets) != "all"]

# OsHZ -> RAP（去版本号）
om <- fread(file.path(L, "OsHZ_to_RAP_mapping_clean.txt"), header = FALSE)
setnames(om, c("oshz", "rap"))
om[, oshz2 := sub("\\..*$", "", oshz)]
o2r <- setNames(om$rap, om$oshz2)

# TF 靶标
edges <- rbind(
  fread(file.path(L, "cPWM_target_osa_converted.txt"), header = FALSE)[, .(tf = V1, target = V2)],
  rbindlist(lapply(c("ath2huazhan_DAPseq_TF_target_filtered.csv",
                     "gma2huazhan_DAPseq_TF_target_filtered.csv",
                     "zm2huazhan_DAPseq_TF_target_filtered.csv"), function(f)
    fread(file.path(L, f), header = FALSE)[, .(tf = V1, target = V2)])))
edges[, `:=`(tf = o2r[sub("\\..*$", "", tf)], target = o2r[sub("\\..*$", "", target)])]
edges <- edges[!is.na(tf) & !is.na(target)]
tf_targets <- unique(edges$target)

# GRN
mm <- fread(file.path(L, "rap_msu_mapping.tsv"))
m2r <- setNames(mm$rap, toupper(mm$msu))
grn <- fread(cmd = paste("gzip -dc", shQuote(file.path(L, "rice_coexp_pairs.tsv.gz"))))
grn[, `:=`(tf = m2r[toupper(tf_loc)], target = m2r[toupper(target_loc)])]
grn <- grn[!is.na(tf) & !is.na(target)]
deg <- rbind(grn[, .(gene = tf)], grn[, .(gene = target)])[, .N, by = gene]
degv <- setNames(deg$N, deg$gene)

res <- rbindlist(lapply(names(sets), function(s) {
  q <- intersect(sets[[s]], bg); M <- length(q); N <- length(bg)
  a <- sum(q %in% tf_targets); K <- length(intersect(bg, tf_targets))
  ft <- fisher.test(matrix(c(a, M - a, K - a, N - K - (M - a)), 2))
  dq <- degv[q]; dq[is.na(dq)] <- 0
  db <- degv[setdiff(bg, q)]; db[is.na(db)] <- 0
  w <- wilcox.test(dq, db)
  data.table(set = s, n_genes = M,
             tf_target_pct = 100 * a / M, tf_OR = unname(ft$estimate), tf_p = ft$p.value,
             grn_mean_deg = mean(dq), grn_mean_bg = mean(db),
             grn_delta = mean(dq) - mean(db), grn_p = w$p.value)
}))
res[, `:=`(tf_FDR = p.adjust(tf_p, "BH"), grn_FDR = p.adjust(grn_p, "BH"))]
fwrite(res, OUT, sep = "\t")
print(res[order(tf_p)][1:6, .(set, n_genes, tf_OR, tf_FDR, grn_delta, grn_FDR)])
cat("[15] ->", OUT, "\n")
