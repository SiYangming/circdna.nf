# 图 18：Leaf + Root 合并的显著位点 support 热图（pheatmap，行 z-score）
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
suppressPackageStartupMessages(library(pheatmap))
FIG <- file.path(ROOT, "figures")

N_TOP <- 19
SAMPLES <- c("ct_L1","ct_L2","dt4_L1","dt4_L2","ct_R1","ct_R2","dt4_R1","dt4_R2")
SAMP_LAB <- c(ct_L1 = "Leaf Control-1", ct_L2 = "Leaf Control-2", dt4_L1 = "Leaf Drought-1", dt4_L2 = "Leaf Drought-2",
              ct_R1 = "Root Control-1", ct_R2 = "Root Control-2", dt4_R1 = "Root Drought-1", dt4_R2 = "Root Drought-2")
TISSUE <- c(ct_L1 = "Leaf", ct_L2 = "Leaf", dt4_L1 = "Leaf", dt4_L2 = "Leaf",
            ct_R1 = "Root", ct_R2 = "Root", dt4_R1 = "Root", dt4_R2 = "Root")
COND <- c(ct_L1 = "Control", ct_L2 = "Control", dt4_L1 = "Drought", dt4_L2 = "Drought",
          ct_R1 = "Control", ct_R2 = "Control", dt4_R1 = "Drought", dt4_R2 = "Drought")

fmt_lab <- function(x) {
  pos <- suppressWarnings(as.numeric(sub("-.*$", "", sub("^[^:]*:", "", x))))
  ifelse(is.na(pos), x, paste0(sub(":.*$", "", x), ":", format(round(pos / 1000), big.mark = ","), " kb"))
}

sup <- fread(file.path(DATA, "new", "DB", "support_matrix.tsv"))
setnames(sup, 1, "region_id")
mat <- as.matrix(sup[, ..SAMPLES]); rownames(mat) <- sup$region_id
cpm <- mat / rep(colSums(mat), each = nrow(mat)) * 1e6
lc <- log2(cpm + 1)
rep_ok <- rownames(mat)[rowSums(mat > 0) >= 2]     # ≥2/8 样本检出

pick <- function(tissue) {
  d <- read_tab(RES, "differential", "deseq2_new", sprintf("DB_%s_drought.tsv", tissue))
  d <- d[region_id %in% rep_ok]
  sel <- d[!is.na(padj) & padj < 0.05][order(padj)]
  if (nrow(sel) < 5) sel <- d[!is.na(pvalue)][order(pvalue)]
  sel <- head(sel, N_TOP)
  sel[, tissue := factor(tissue, levels = c("Leaf", "Root"))]
  sel[, n_sig := nrow(d[!is.na(padj) & padj < 0.05])]
  sel
}
sel <- rbind(pick("Leaf"), pick("Root"))
sel <- sel[!duplicated(region_id)]

# 两个已验证 eccDNA（ecc757 / ecc11689）：按最大重叠匹配 DB 位点并强制加入热图
VAL <- data.table(locus = c("ecc757", "ecc11689"), chrom = c("2", "2"),
                  start = c(211791, 30787848), end = c(212547, 30799536),
                  tissue = c("Root", "Leaf"))
sup2 <- copy(sup)[, .(region_id)]
sup2[, c("chrom", "st", "en") := tstrsplit(region_id, "[:-]", keep = 1:3)]
sup2[, `:=`(st = as.numeric(st), en = as.numeric(en))]
val_map <- rbindlist(lapply(seq_len(nrow(VAL)), function(i) {
  v <- VAL[i]
  x <- sup2[chrom == v$chrom & st <= v$end & en >= v$start]
  x[, ov := pmin(en, v$end) - pmax(st, v$start)]
  x <- x[ov >= 0.5 * (v$end - v$start)][order(en - st)][1]   # 覆盖 ≥50% 且最小位点
  data.table(region_id = x$region_id, locus = v$locus, tissue = v$tissue)
}))
val_map <- val_map[region_id %in% rownames(mat)]
for (i in seq_len(nrow(val_map))) {
  if (!val_map$region_id[i] %in% sel$region_id) {
    sel <- rbindlist(list(sel, data.table(region_id = val_map$region_id[i],
                                tissue = factor(val_map$tissue[i], levels = c("Leaf", "Root")),
                                log2FoldChange = NA_real_, padj = NA_real_, n_sig = NA_integer_)),
                     fill = TRUE)
  }
}
sel[, ord := .I]
sel <- sel[order(tissue, ord)][, ord := NULL]
ids <- sel$region_id

z <- t(scale(t(lc[ids, , drop = FALSE])))
z[is.na(z)] <- 0
z <- pmax(pmin(z, 2), -2)

rl <- fmt_lab(ids)
hit <- match(ids, val_map$region_id)
rl[!is.na(hit)] <- paste0(val_map$locus[hit[!is.na(hit)]], " | ", rl[!is.na(hit)])
rownames(z) <- make.unique(rl)
colnames(z) <- SAMP_LAB[SAMPLES]

ann_col <- data.frame(Tissue = TISSUE[SAMPLES], Condition = COND[SAMPLES], row.names = SAMP_LAB[SAMPLES])

n_leaf <- sum(sel$tissue == "Leaf")
arg_list <- list(
  mat = z, cluster_rows = FALSE, cluster_cols = FALSE, gaps_row = n_leaf,
  annotation_col = ann_col,
  annotation_names_col = TRUE,
  annotation_colors = list(Tissue = c(Leaf = COL$acc, Root = COL$down),
                           Condition = c(Control = COL$ctrl, Drought = COL$treat)),
  color = grDevices::colorRampPalette(c(COL$down, "white", COL$treat))(101),  # NCS/NPG 配色
  breaks = seq(-2, 2, length.out = 102),
  border_color = NA, show_rownames = TRUE, show_colnames = FALSE,
  fontsize_row = 8.0, fontsize = 11,
  treeheight_row = 0, treeheight_col = 0,
  main = "Significant loci")

# 先生成 gtable，再把两个验证位点的行标签改为红色（逐标签 textGrob）
gt <- do.call(pheatmap::pheatmap, c(arg_list, list(silent = TRUE)))$gtable
i_rn <- which(gt$layout$name == "row_names")
if (length(i_rn)) {
  g <- gt$grobs[[i_rn[1]]]
  lab <- g$label
  xk <- if (length(g$x) == 1) rep(g$x, length(lab)) else g$x
  if (length(lab) == length(xk) && length(lab) == length(g$y)) {
    fs <- if (!is.null(g$gp$fontsize)) g$gp$fontsize else arg_list$fontsize_row
    ff <- if (!is.null(g$gp$fontfamily)) g$gp$fontfamily else ""
    kids <- lapply(seq_along(lab), function(k) {
      grid::textGrob(lab[k], x = xk[k], y = g$y[k],
                     hjust = if (is.null(g$hjust)) 0 else g$hjust,
                     rot = if (is.null(g$rot)) 0 else g$rot,
                     gp = grid::gpar(col = if (grepl("^ecc", lab[k])) COL$up else "black",
                                     fontsize = fs, fontfamily = ff, fontface = "bold"))
    })
    gt$grobs[[i_rn[1]]] <- grid::gTree(children = do.call(grid::gList, kids), vp = g$vp)
  }
}
draw_gt <- function() { grid::grid.newpage(); grid::grid.draw(gt) }

grDevices::png(file.path(FIG, "differential/diff_heatmap_new_eccDatabase.png"),
               width = 210, height = 150, units = "mm", res = 300)
draw_gt(); grDevices::dev.off()

grDevices::svg(file.path(FIG, "differential/diff_heatmap_new_eccDatabase.svg"),
               width = 210 / 25.4, height = 150 / 25.4)
draw_gt(); grDevices::dev.off()

grDevices::pdf(file.path(FIG, "differential/diff_heatmap_new_eccDatabase.pdf"),
               width = 210 / 25.4, height = 150 / 25.4)
draw_gt(); grDevices::dev.off()

message("rows: Leaf ", n_leaf, ", Root ", sum(sel$tissue == "Root"))
