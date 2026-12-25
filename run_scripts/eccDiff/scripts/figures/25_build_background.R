# 25_build_background.R —— 构建“无 ecc”背景随机窗口（chrom × size 分层匹配）
# 输入 : 02 萃取/eccDiff/data/new/DB/region_table.tsv (164,867 个核位点)
# 输出 : 02 萃取/eccDiff/results/layers/background_random_regions.tsv
#        /tmp/ecc_bg_regions_upload.tsv (ecc + bg 合并，上传 lab65 s09)
#
# 口径：
#   - 核 ecc 位点并集占核基因组 87.9%（327.8 Mb / 373.0 Mb），无 ecc 区仅 45.4 Mb，
#     最长连续空档 180.6 kb；无法在空档内放下与全部 ecc 位点同样的大小分布
#     （ecc 平均 67.9 kb，20,000 窗口需 >1.3 Gb 空间）。
#   - 因此背景窗口大小从 ecc 位点 size ≤ 5 kb 的分布（占 ecc 位点 65.5%）抽样，
#     按染色体比例分配数量（chr 与 ecc 数量同比例），放置于“无任何 ecc 位点”的空档内，
#     窗口两端距 ecc 位点 ≥ 1 kb，窗口之间互不重叠。
#   - A1 主统计比较使用 size ≤ 5 kb 的 ecc 位点（同 size 分布）vs 背景；
#     全量 ecc 仅作描述（size 未匹配，不用于主结论）。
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

set.seed(20261217)
N_BG <- 20000L
SIZE_CAP <- 5000L
GAP <- 1000L

# 核染色体长度（IRGSP-1.0 fai：1..12）
CHROM_LEN <- c(`1`=43270923, `2`=35937250, `3`=36413819, `4`=35502694,
               `5`=29958434, `6`=31248787, `7`=29697621, `8`=28443022,
               `9`=23012720, `10`=23207287, `11`=29021106, `12`=27531856)
CHR_ORDER <- names(CHROM_LEN)

merge_iv <- function(s, e) {
  o <- order(s); s <- s[o]; e <- e[o]
  cm <- cummax(e)
  nb <- c(TRUE, s[-1] > cm[-length(cm)])
  bid <- cumsum(nb)
  ends <- cm[c(diff(bid) > 0, TRUE)]
  list(s = s[nb], e = ends)
}

rt <- read_tab(DATA, "new", "DB", "region_table.tsv")
ecc <- rt[organelle == "nuclear" & chrom %in% CHR_ORDER,
          .(region_id, chrom, start = as.integer(start), end = as.integer(end), size = as.integer(size))]
cat(sprintf("[25] nuclear ecc loci: %d\n", nrow(ecc)))

# ---- 1. 每个染色体的 ecc 并集 -> 可放置空档（距 ecc ≥1 kb） -------------------
gaps_list <- list()
for (cc in CHR_ORDER) {
  d <- ecc[chrom == cc]
  m <- merge_iv(d$start, d$end)
  ms <- m$s; me <- m$e
  L <- CHROM_LEN[[cc]]
  prev <- 0L
  gs <- integer(0); ge <- integer(0)
  for (i in seq_along(ms)) {
    if (ms[i] - prev > 2L * GAP) {
      gs <- c(gs, prev + GAP); ge <- c(ge, ms[i] - GAP)
    }
    if (me[i] > prev) prev <- me[i]
  }
  if (L - prev > 2L * GAP) {
    gs <- c(gs, prev + GAP); ge <- c(ge, L - GAP)
  }
  gaps_list[[cc]] <- data.table(chrom = cc, gs = gs, ge = ge, U = ge - gs)
}
gaps <- rbindlist(gaps_list)
gaps <- gaps[U > 0]
cat(sprintf("[25] usable no-ecc gaps: %d, total %.2f Mb\n", nrow(gaps), sum(gaps$U) / 1e6))

# ---- 2. 每个染色体目标窗口数 ∝ ecc 位点数 -----------------------------------
n_ecc_chr <- ecc[, .N, by = chrom]
setnames(n_ecc_chr, "N", "n_ecc")
setkey(n_ecc_chr, chrom)
n_ecc_chr[, nbg := as.integer(round(N_BG * n_ecc / sum(n_ecc)))]
diff_n <- N_BG - sum(n_ecc_chr$nbg)
if (diff_n != 0) {
  ord <- order(-n_ecc_chr$n_ecc)
  n_ecc_chr$nbg[ord[seq_len(abs(diff_n))]] <- n_ecc_chr$nbg[ord[seq_len(abs(diff_n))]] + sign(diff_n)
}
print(n_ecc_chr)

# ---- 3. 在空档内放置窗口 ----------------------------------------------------
size_strat <- function(s) {
  cut(s, breaks = c(0, 100, 500, 1000, 5000), labels = c("1-100", "101-500", "501-1000", "1001-5000"),
      include.lowest = TRUE)
}
bg_list <- list()
for (cc in CHR_ORDER) {
  n_c <- n_ecc_chr[chrom == cc, nbg]
  gp <- gaps[chrom == cc]
  if (nrow(gp) == 0 || n_c == 0) next
  pool <- ecc[chrom == cc & size <= SIZE_CAP, size]
  # 按空档可用长度比例分配窗口数
  frac <- gp$U / sum(gp$U)
  k <- floor(n_c * frac)
  rem <- n_c - sum(k)
  if (rem > 0) {
    o <- order(-(n_c * frac - k))
    k[o[seq_len(rem)]] <- k[o[seq_len(rem)]] + 1L
  }
  bs <- integer(0); be <- integer(0); bz <- integer(0)
  for (g in seq_len(nrow(gp))) {
    kg <- k[g]; U <- gp$U[g]
    if (kg <= 0) next
    sizes <- NULL
    for (try in 1:200) {
      s0 <- sample(pool, kg, replace = TRUE)
      if (sum(s0) <= U) { sizes <- s0; break }
    }
    if (is.null(sizes)) {
      pool2 <- pool[pool <= max(50, floor(U / kg))]
      if (length(pool2) == 0) next
      sizes <- sample(pool2, kg, replace = TRUE)
      if (sum(sizes) > U) sizes <- rep(min(pool2), kg)
      if (sum(sizes) > U) next
    }
    slack <- U - sum(sizes)
    sp <- rexp(kg + 1); sp <- sp / sum(sp) * slack
    pos <- gp$gs[g]
    for (i in seq_len(kg)) {
      pos <- pos + sp[i]
      st <- as.integer(floor(pos))
      en <- as.integer(st + sizes[i])
      if (st >= gp$ge[g] || en > gp$ge[g]) next
      bs <- c(bs, st); be <- c(be, en); bz <- c(bz, as.integer(en - st))
      pos <- en
    }
  }
  if (length(bs)) {
    bg_list[[cc]] <- data.table(chrom = cc, start = bs, end = be, size = bz)
  }
}

bg <- rbindlist(bg_list)
bg[, region_id := sprintf("bg_%s_%d-%d", chrom, start, end)]
bg[, size_stratum := size_strat(size)]
bg[, group := "bg"]
setcolorder(bg, c("region_id", "chrom", "start", "end", "size", "size_stratum", "group"))
cat(sprintf("[25] background windows: %d (target %d)\n", nrow(bg), N_BG))
print(bg[, .N, by = chrom][order(as.integer(chrom))])
print(bg[, .N, by = size_stratum])
cat("[25] size summary (bg):\n"); print(summary(bg$size))
cat("[25] size summary (ecc <=5kb):\n"); print(summary(ecc[size <= SIZE_CAP, size]))

OUT <- file.path(RES, "layers", "background_random_regions.tsv")
dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
fwrite(bg, OUT, sep = "\t")
cat("[25] ->", OUT, "\n")

# ---- 4. 上传用合并表（ecc + bg） --------------------------------------------
ecc_up <- ecc[, .(region_id, chrom, start, end, size, group = "ecc")]
bg_up <- bg[, .(region_id, chrom, start, end, size, group = "bg")]
up <- rbindlist(list(ecc_up, bg_up))
fwrite(up, "/tmp/ecc_bg_regions_upload.tsv", sep = "\t")
cat(sprintf("[25] upload table: %d rows -> /tmp/ecc_bg_regions_upload.tsv\n", nrow(up)))

# ---- 5. 校验：背景不与 ecc/彼此重叠，距 ecc ≥1 kb ---------------------------
ok <- TRUE
for (cc in CHR_ORDER) {
  b <- bg[chrom == cc][order(start)]
  if (nrow(b) < 2) next
  if (any(b$start[-1] < b$end[-nrow(b)])) { ok <- FALSE; cat("overlap bg-bg:", cc, "\n") }
  e <- ecc[chrom == cc]
  m <- merge_iv(e$start, e$end)
  UM <- data.table(s = m$s, e = m$e)
  # 每个 bg 左侧最近合并块的 e、右侧最近合并块的 s
  idx <- findInterval(b$start, UM$e)
  left_ok <- idx == 0 | (b$start - UM$e[pmax(idx, 1L)] >= GAP)
  nxt <- idx + 1L
  right_ok <- nxt > nrow(UM) | (UM$s[pmin(nxt, nrow(UM))] - b$end >= GAP)
  if (!all(left_ok & right_ok)) { ok <- FALSE; cat("gap violation:", cc, sum(!(left_ok & right_ok)), "\n") }
}
cat(sprintf("[25] validation (non-overlap & >=1kb gap): %s\n", ifelse(ok, "PASS", "FAIL")))
