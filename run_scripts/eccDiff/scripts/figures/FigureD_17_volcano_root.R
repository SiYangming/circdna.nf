# 图 17：各引擎 DESeq2 火山图，Root DT4 vs CT（与 Leaf 版一一对称）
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

# 仅 eccDatabase（去重位点，不区分软件）
engines <- list(
  list(f = "DB_Root_drought.tsv", eng = "",
       tag = "new_eccDatabase", pt = 1.6, alpha = 0.12, w = 95, h = 90)
)

for (e in engines) {
  d <- read_tab(RES, "differential", "deseq2_new", e$f)
  n_sig <- nrow(d[!is.na(padj) & padj < 0.05])
  n_up <- nrow(d[!is.na(padj) & padj < 0.05 & log2FoldChange > 0])
  n_dn <- nrow(d[!is.na(padj) & padj < 0.05 & log2FoldChange < 0])
  sub <- sprintf("n = %s loci | padj<0.05: %s (up %s, down %s)",
                 format(nrow(d), big.mark = ","), format(n_sig, big.mark = ","),
                 format(n_up, big.mark = ","), format(n_dn, big.mark = ","))
  p <- volcano_plot(d, xlab = "log2 fold change (Root Drought vs Control)", ylab = "-log10 P",
                    pt = e$pt, alpha = e$alpha) +
    labs(subtitle = sub)
  save3(p, paste0("diff_volcano_", e$tag, "_root"), "differential",
        w = e$w, h = e$h)
  message(e$tag, ": n=", nrow(d), " sig=", n_sig, " up=", n_up, " down=", n_dn)
}

# 旧 CircleMap 版本已随 figures/old 移除
