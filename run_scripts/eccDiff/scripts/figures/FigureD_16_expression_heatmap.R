# 16：差异区域表达热图（24 样本，新位点状态集）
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

cnt <- fread(file.path(RES, "layers", "rnaseq_counts_24samples.tsv"))
setnames(cnt, 1, "gene")
cnt <- cnt[!duplicated(gene)]
cpm <- as.matrix(cnt[, -1]); rownames(cpm) <- cnt$gene
cpm <- cpm / matrix(colSums(cpm), nrow(cpm), ncol(cpm), byrow = TRUE) * 1e6
keep <- rowSums(cpm >= 1) >= 4
cpm <- cpm[keep, , drop = FALSE]
lc <- log2(cpm + 1)

gs <- fread(file.path(RES, "enrichment", "gene_sets.tsv"))
SETS <- c("Leaf_Induced","Leaf_Lost","Leaf_Shared","Root_Induced","Root_Lost","Root_Shared")

samp <- colnames(lc)
meta <- data.table(sample = samp,
                   treatment = sub("_.*$", "", samp),
                   genotype = sub("^[^_]+_([^_]+)_.*$", "\\1", samp),
                   tissue = sub(".*_([RY])[0-9]+$", "\\1", samp))
meta[, tissue := factor(tissue, levels = c("Y","R"), labels = c("Leaf","Root"))]
meta[, treatment := factor(treatment, levels = c("con","DT4"))]
meta[, genotype := factor(genotype, levels = c("206","HZ"))]
setorder(meta, tissue, treatment, genotype, sample)
lc <- lc[, meta$sample, drop = FALSE]

pick <- lapply(SETS, function(s) {
  g <- intersect(unique(gs[set == s, gene_id]), rownames(lc))
  if (length(g) < 10) return(NULL)
  v <- apply(lc[g, , drop = FALSE], 1, var)
  data.table(set = s, gene = names(sort(v, decreasing = TRUE))[seq_len(min(20, length(v)))])
})
pick <- rbindlist(pick)
z <- t(scale(t(lc[pick$gene, , drop = FALSE])))
z[is.na(z)] <- 0

long <- as.data.table(as.table(z))
setnames(long, c("gene", "sample", "z"))
long <- merge(long, pick, by = "gene", allow.cartesian = TRUE)
long[, sample := factor(sample, levels = meta$sample)]
long[, set := factor(set, levels = SETS)]
long[, key := paste(set, gene, sep = "|")]
lev <- unique(paste(pick$set, pick$gene, sep = "|"))
long[, y := as.integer(factor(key, levels = rev(lev)))]

p <- ggplot(long, aes(sample, y, fill = z)) +
  geom_tile() +
  facet_grid(set ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = COL$down, mid = "white", high = COL$up,
                       midpoint = 0, name = "z-score") +
  labs(x = NULL, y = NULL,
       subtitle = "Columns: Leaf (Y) / Root (R) | con / DT4 | 206 / HZ") +
  theme_d(x_angle = 90) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        strip.text.y.left = element_text(angle = 0, size = 6),
        panel.spacing.y = unit(1.2, "pt"))
save3(p, "diff_expression_heatmap", "differential", w = 150, h = 165)

for (s in SETS) {
  subd <- long[set == s]
  if (!nrow(subd)) next
  q <- ggplot(subd, aes(sample, key, fill = z)) +
    geom_tile() +
    scale_fill_gradient2(low = COL$down, mid = "white", high = COL$up,
                         midpoint = 0, name = "z-score") +
    labs(x = NULL, y = NULL, subtitle = s) +
    theme_d(x_angle = 90) +
    theme(axis.text.y = element_text(size = 4.5))
  save3(q, paste0("diff_expression_heatmap_supp_", s), "differential", w = 120, h = 80)
}
