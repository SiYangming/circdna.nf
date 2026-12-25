# 附图：六层的按软件拆分 + RNA-seq 幅度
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
ENG <- c("CE2","CF","FC")

d <- read_tab(RES, "layers", "rnaseq_assoc.tsv")
d <- d[set %in% c("core","Leaf_Induced","Leaf_Lost","Root_Induced","Root_Lost")]
d[, set := factor(set, levels = c("core","Leaf_Induced","Leaf_Lost","Root_Induced","Root_Lost"))]
p <- ggplot(d, aes(set, delta_lfc, fill = contrast)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  geom_hline(yintercept = 0, linewidth = 0.25) +
  scale_fill_manual(values = ncs_pal(4, "npg"), name = "contrast") +
  labs(x = NULL, y = "median log2FC difference (query - bg)") + theme_d(x_angle = 35)
save3(p, "rnaseq_supp", "layers", w = 115, h = 82)

t <- read_tab(RES, "layers", "tf_grn.tsv")[set %in% ENG]
t[, set := factor(set, levels = ENG, labels = c("CIRCexplorer2","CircleFinder","find_circ"))]
p2 <- ggplot(t, aes(set, tf_OR, fill = tf_FDR < 0.05)) +
  geom_col(width = 0.6) + geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.25) +
  scale_fill_manual(values = c(`FALSE` = COL$ns, `TRUE` = COL$up), name = "FDR<0.05") +
  labs(x = NULL, y = "TF-target odds ratio") + theme_d()
save3(p2, "tf_supp", "layers", w = 90, h = 80)

c <- read_tab(RES, "layers", "cnv_rddm_te.tsv")[set %in% ENG]
c[, set := factor(set, levels = ENG, labels = c("CIRCexplorer2","CircleFinder","find_circ"))]
p3 <- ggplot(c, aes(set, te_OR, fill = te_FDR < 0.05)) +
  geom_col(width = 0.6) + geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.25) +
  scale_fill_manual(values = c(`FALSE` = COL$ns, `TRUE` = COL$acc), name = "FDR<0.05") +
  labs(x = NULL, y = "TE overlap odds ratio") + theme_d()
save3(p3, "te_supp", "layers", w = 90, h = 80)
