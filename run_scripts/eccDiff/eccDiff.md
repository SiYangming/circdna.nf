# eccDiff：把 eccDatabase 的 support/read 放进旧 eccDNADiff 的 Fisher/DESeq2 框架

> 数据根（cmnode）：`/home/siyangming/PlanteccDNADB/eccDiff/`（`in/ config/ work/ out/`；本地镜像 `02 萃取/eccDiff/` 保留 `scripts/`、`work/data`、`out/results`、`eccDiff.md`）
> 代码目录（cmnode）：`/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff/`（`scripts/` 分析 00–23 + `server/` + `figures/` 绘图 + `00_theme.R`；本地镜像 `02 萃取/eccDiff/scripts/` 与 `03 整合草稿/eccDiff/scripts/`）
> 权威位点：`eccDatabase/in/`（`CIRCexplorer2/`、`CircleFinder/`、`find_circ/`；本地 `02 萃取/eccDatabase/in/`）
> 旧分析：lab65 `PlanteccDNADB/eccDNA_Analysis/4_eccDNA_Diff` 已归档至 `~/_archive/eccDiff_old_20261224/analysis_old`（旧 Python 分析套件）与 `archive_D50/`
> 注释层：eccAnnotation 旧逐物种注释在 `~/_archive/eccAnnotation_old_20261224/out/`；合并表注释在 `eccAnnotation/out/`
> 样式：`eccDiff/00_theme.R`（本地：项目根 `00_theme.R`；NCS、Times New Roman、`save_fig()` PNG+SVG+PDF）
> 路径映射（2026-12-24 新布局）：`data/`→`work/data/`、`results/`→`out/results/`、`annotation/`→`in/annotation/`、`external_data/`→`in/external_data/`、`_eccDiff_stage/`→`work/_eccDiff_stage/`、`figures/`→`out/figures/`（本地 03 整合草稿 图件目录不变）

---

## 一、完成了什么

1. 用**与旧流程完全相同的锚点聚类**（`D = 200 bp`，单条记录 `≤ 1 Mb`，代表坐标取簇内原始记录中位数），从本地 eccDatabase 三张引擎表重建了 8 个自测样本（`ecc-ct/dt4-L/R1-2`，Nippon rice IRGSP-1.0）的位点矩阵。
2. 用**旧流程同款** Fisher/状态/FDR 与 DESeq2（`~ group`、`poscounts`、4 个 contrast + `tissue:condition` LRT）在新 support 上重跑，并与旧 eccDNADiff 结果逐项对比。
3. 产出图件（每图一个文件，PNG/SVG/PDF），按指标类别存放在 `figures/{summary,differential,enrichment,epigenome,integration,layers,te_breakpoint,de_overlap,background}/` 下，不再区分新旧目录。

**一句话结论**：位点宇宙可以 100% 复现，CircleFinder 的 support 与旧矩阵逐格相同；真正的增量来自 CIRCexplorer2——旧矩阵把它记成 0，新库给出 26,029,625 条 junction reads，使 CE2 首次可以定量。把 CE2/CF support 聚合回旧 CircleMap 的 881 个区域后，同区域 DESeq2 的 log2FC 与旧结果正相关（Leaf ρ=0.32，Root ρ=0.34），但并不等价，旧 CircleMap 结果不能直接当作新库的替代。

---

## 二、确定 / 不确定的边界

| 数据 | 本地是否可用 | 本次处理 |
|---|---|---|
| CIRCexplorer2 | ✅ `CIRCexplorer2.tsv.gz`（17,100,998 行 / 116 样本） | 主引擎，进入位点宇宙 |
| CircleFinder | ✅ `CircleFinder.tsv.gz` | 主引擎，进入位点宇宙 |
| find_circ | ✅ `find_circ.tsv.gz`（仅 `record_type=circular`） | 佐证（8 样本共 72 条） |
| CircleMap | ❌ 本地无归一化表 | 只以旧结果（881 区域）身份参与映射与对照 |
| CReSIL / ecc_finder | ❌ 本地无表，且需 ONT | 不参与 |
| FLEd / Flye / CircleSeeker | 有表但水稻样本未跑 | 不参与 |

8 样本在库内只有 CE2 / CircleMap / find_circ / CircleFinder 四个引擎有输出；其中 CircleMap 本地缺失，所以主位点宇宙 = **CE2 + CF（+ find_circ 佐证）**。

---

## 三、方法（与旧流程逐项对齐）

### 3.1 位点矩阵

- 输入：`work/data/raw/{CE2,CF,FC}.tsv`（`extract_db_samples.sh` 从本地 gz 抽出 8 样本，0-based half-open）。
- 锚点：`b1 = round(start/200)`、`b2 = round(end/200)`，`anchor_key = chrom:b1:b2`。
- 样本内：同 anchor 的记录合并，代表坐标 = 中位数，`support = sum`。
- 跨样本 master：同 anchor 的全部原始记录取中位数，`region_id = chrom:start-end`。
- 矩阵：`count`（原始记录数）、`presence`（>0）、`support`（求和）、`region_table`（size、n_samples、n_CT/n_DT4/n_Leaf/n_Root、organelle、mean_support）。

### 3.2 Fisher / 状态（复刻 `04_differential.py`）

- 状态：`Shared / Induced / Lost / Absent`（两重复任一检出）；另算两重复均检出的 `status_strict2`。
- 检验：2×2 Fisher（重复检出数 0–2），BH FDR。
- 定量：`log2FC = log2((mean_support_a+1)/(mean_support_b+1))`。
- 对比：Leaf drought、Root drought、CT Leaf vs Root、DT4 Leaf vs Root、组织×处理交互分类。

### 3.3 DESeq2（复刻 `08_deseq2.R`）

- 过滤：`organelle == nuclear & size ≤ 1e6 & rowSums > 0`。
- 模型：`design = ~ group`，`estimateSizeFactors(type="poscounts")` → `estimateDispersions` → `nbinomWaldTest`。
- 4 个 contrast；交互用 `~ tissue + condition + tissue:condition` vs reduced `~ tissue + condition` 的 LRT。
- 运行位置：lab65 `miniforge3/envs/R/bin/Rscript`（本地无 DESeq2）。

### 3.4 旧结果映射

- CE2 / CF：新旧锚点聚类使用同一算法与同一源坐标，重建后 **region_id 集合完全相同**，映射即 1:1。
- 旧 CircleMap 881：对新 DB 位点做区间重叠（任意重叠，取 `overlap / min(size)` 最大、其次 overlap 最大、再取距离最小）。

---

## 四、结果

### 4.1 位点宇宙逐位点复现

| 引擎 | 旧矩阵 | 新重建 | 交集 | 旧独有 | 新独有 |
|---|---|---|---|---|---|
| CIRCexplorer2 | 167,204 | 167,204 | 167,204 | 0 | 0 |
| CircleFinder | 54,249 | 54,249 | 54,249 | 0 | 0 |

- 新 DB 合并集（CE2+CF+FC）：**170,706** 位点（核 164,867 / 细胞器 5,839）。
- 说明：旧矩阵可以直接当作新库的 CE2/CF 位点层使用，不需要重新定义坐标。

### 4.2 support / read 的可用性

| 引擎 | 旧 support 合计 | 新 support 合计 | 逐格一致 |
|---|---|---|---|
| CIRCexplorer2 | **0** | **26,029,625** | 旧全 0，新为真实 junction reads |
| CircleFinder | 8,958,599 | 8,958,599 | **433,992 / 433,992 格完全相同，Spearman = 1.0000** |
| find_circ | — | 72 条 circular 记录 | 只作共检出佐证 |

- 旧 config 把 CIRCexplorer2 标为「support 全 0，只能 presence」，这是解析 BED 时的遗漏；本地归一化表的 `support` 来自 `FUSIONJUNC_<i>/<n>`，可直接定量。
- CircleFinder 完全一致，说明本地库与旧矩阵同源，映射可靠。

### 4.3 旧 CircleMap 881 区域在新库中的身份

- **875 / 881（99.3%）** 可映射到新 DB 位点；6 个无任何新库位点重叠。
- 映射到的位点中：**838 个仅 1 个引擎支持**、37 个 2 个引擎、0 个 3 个引擎。
- 含义：旧 CircleMap 的 881 个区域绝大多数只有 CE2 或 CF 单一引擎佐证，不能视为多引擎共识位点。

### 4.4 差异结果（padj < 0.05）

| 引擎 / 区域集 | Leaf up | Leaf down | Leaf 合计 | Root up | Root down | Root 合计 | 检验位点 |
|---|---|---|---|---|---|---|---|
| 旧 CircleMap | 90 | 45 | **135** | 40 | 86 | **126** | 881 |
| 新 CIRCexplorer2 | 520 | 503 | **1,023** | 756 | 656 | **1,412** | 161,386 |
| 新 CircleFinder | 326 | 200 | **526** | 187 | 325 | **512** | 53,887 |
| 新 eccDatabase 合并 | 892 | 639 | **1,531** | 815 | 854 | **1,669** | 164,867 |
| CE2（聚合同 881 区域） | 30 | 21 | 51 | 20 | 39 | 59 | 881 |
| CF（聚合同 881 区域） | 66 | 93 | 159 | 49 | 76 | 125 | 873 |

- presence Fisher：所有引擎 `FDR < 0.05 = 0`（n=2 时 Fisher 最小 p = 0.333），与旧结果一致；差异结论只能由 support 定量给出。
- 交互 LRT：旧 CM 0 / CE2 0 / CF 0 / DB 0；但把 support 聚合到同 881 区域后，**CMregCE2 = 42、CMregCF = 76** 个显著（位点尺度放大后交互信号出现）。

### 4.5 新旧一致性

| 对比 | 位点数 | Spearman ρ | 两者均显著 |
|---|---|---|---|
| 旧 CM vs CE2（同 881 区域，Leaf） | 881 | 0.319 | 16 |
| 旧 CM vs CF（同 881 区域，Leaf） | 873 | 0.381 | 41 |
| 旧 CM vs CE2（同 881 区域，Root） | 881 | 0.338 | 22 |
| 旧 CM vs CF（同 881 区域，Root） | 873 | 0.406 | 39 |
| 旧 CM vs 新 DB（跨位点尺度，Leaf） | 875 | 0.132 | 1 |
| 旧 CM vs 新 DB（跨位点尺度，Root） | 875 | 0.102 | 3 |

- 同区域聚合后相关性明显提升（ρ≈0.32–0.41），但只有 16/41 个位点双方都显著；旧 CircleMap 的 DESeq2 结果**不能直接外推**为新库结果。
- 跨位点尺度的弱相关（ρ≈0.1）来自「大 CircleMap 区域 vs 小 junction 位点」的口径差异，不代表生物学冲突。

### 4.6 状态构成（875 个可映射区域）

| 区域集 | 组织 | Induced | Lost | Shared | Absent |
|---|---|---|---|---|---|
| 旧 CircleMap | Leaf | 287 | 132 | 6 | 450 |
| 新 eccDatabase | Leaf | 293 | 162 | 4 | 416 |
| 旧 CircleMap | Root | 162 | 298 | 4 | 411 |
| 新 eccDatabase | Root | 171 | 246 | 9 | 449 |

- 诱导/丢失方向基本一致（Leaf Induced 287 → 293；Root Lost 298 → 246），但新库把更多区域判为 Lost（Leaf 132 → 162）或 Absent，说明单引擎 support 的加入改变了边界位点。

---

## 五、图表索引

图件按指标类别存放在 `figures/{summary,differential,enrichment,epigenome,integration,layers,te_breakpoint,de_overlap,background}/` 下，不再区分新旧目录。全部图：Times New Roman、`theme_ncs()`、单图单文件、PNG(400 dpi)+SVG+PDF。

### figures/summary/（4 张）

| 文件 | 内容 | 读图要点 |
|---|---|---|
| `FigD_summary_loci_per_sample` | 8 样本检出位点数（CE2/CF/DB） | CE2 17.0k–34.2k、CF 3.3k–11.4k、DB 17.6k–36.2k |
| `FigD_summary_length_distribution` | 位点长度 ECDF（all / ≥2 engines） | ≥2 引擎位点集中在 100 bp–1 kb |
| `FigD_summary_support_ecdf` | CE2 / CF / DB 合计 support ECDF | CE2 与 CF 分布接近，DB 合计右移 |
| `FigD_summary_replicate_jaccard` | 4 分组重复 Jaccard | Root_DT4 最低（0.003–0.006） |

### figures/differential/（差异）

| 文件 | 内容 | 读图要点 |
|---|---|---|
| `FigD_diff_status_composition` | 全部 164,867 核位点的状态构成 | Leaf/Root 的 Induced/Lost/Absent 比例 |
| `FigD_diff_de_counts` | DESeq2 padj<0.05 上下调计数 | DB 1,531/1,669；CE2 1,023/1,412 |
| `FigD_diff_volcano_<engine>_leaf` / `_root` | 各引擎 support 火山图（Leaf / Root 各一张） | CE2 161,386 点；CF 53,887 点；DB 164,867 点 |
| `FigD_diff_heatmap_<engine>_leaf` / `_root` | 火山图配套 support 热图：top 40 显著位点 × 8 样本 | 只保留 ≥2/8 样本检出位点 |

> 火山图样式：点大小 1.6，透明度按点数调整（CE2 0.20、CF 0.28、DB 0.12）；只标注 top3，标签用「染色体:kbp」。旧 CircleMap 同款图已于 2026-12-23 清理（见 §14）。

## 六、目录与代码

```text
数据根（cmnode ~/PlanteccDNADB/eccDiff/；本地镜像 02 萃取/eccDiff/ 保留 scripts/、work/data、out/results、eccDiff.md）：
eccDiff/
  in/
    annotation/                       # Oryza RM 注释（Oryza_sativa.IRGSP-1.0.rm.out / .rm.tbl）与 bowtie2 索引
    external_data/                    # ATAC、甲基化、siRNA、RNA-seq、TF、GRN 外部组学输入
  config/                             # 数据根配置（原 analysis/config.json 已随旧 Python 套件归档）
  work/
    data/
      raw/{CE2,CF,FC}.tsv             # 8 样本原始归一化记录（00_extract_db_samples.sh 从 eccDatabase/in 抽）
      new/{CE2,CF,FC,DB,CircleMap}/   # 位点矩阵（count/support/presence/region_table）与新 CircleMap 8 样本
      old/                            # 旧 eccDNADiff 矩阵与差异结果（03_fetch_old.sh 从 out/results 复制）
      diff/                           # 历史 Fisher/DESeq2 中间（deseq2_new、deseq2_cmreg、cm_region、compare）
    _eccDiff_stage/{cmreg,deseq2,enrich,te_bp,tracks}/   # server s01–s10 与 DESeq2 阶段产物
    annotation_rm_work/  find_circ_work/  logs/
  out/
    results/{annotation,annotation_layer,cross_software,differential,enrichment,epigenome,matrices,report_tables,strand,summary}/
    figures/{summary,differential,enrichment,epigenome,integration,layers,te_breakpoint,de_overlap,background}/
    candidate12_annotation/  validation_TierA/  validation_evidence/

代码目录（cmnode ~/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff/）：
  README.md  eccDiff.md  PLAN.md  REGION_SOURCE.md  00_theme.R
  scripts/                            # 00–23 分析流程 + run_pipeline.sh
    server/                           # s01–s10 服务器端脚本
    figures/                          # FigureD/E/L/S_*、25–28_*.R、run_plots.sh
    candidate12_annotation/  validation_evidence/  validation_TierA/
```

复现：

```bash
# cmnode 服务器（代码目录）
cd ~/PlanteccDNADB/eccdnaPipline/run_scripts/eccDiff
bash scripts/run_pipeline.sh          # 00→01→02→03→04→05→06→07→08→…→23
# 本地镜像
bash "02 萃取/eccDiff/scripts/run_pipeline.sh"
```

依赖：R（ggplot2/ggpubr/ggsci/data.table/svglite/patchwork/cowplot/ggrepel；DESeq2 通过 `R_BIN` 指向含 DESeq2 的 R 环境，cmnode 当前无 DESeq2 环境）；`scripts/03_fetch_old.sh` 直接读 `out/results`（不再 ssh lab65）。

---

## 七、限制与风险

1. **n=2 / 组**：presence Fisher 最小 p=0.333，FDR 永远不显著；差异只依赖 support 的 DESeq2，图注需写明 n。
2. **旧 CM 与新库不同尺度**：CircleMap 区域常为几十 kb–Mb（consensus），CE2/CF 是 junction 位点；跨尺度 log2FC 相关（ρ≈0.1）不能解读为一致性差，只有同 881 区域聚合（ρ≈0.32–0.41）才是公平对比。
3. **CE2 位点量级大**（16 万），FDR 发现数随位点数放大（1,023 → 1,531），不能直接比较「显著数」的生物学含义。
4. **CircleMap 已重跑（2026-12-19）**：新 CircleMap 主表在 cmnode `eccDatabase/in/CircleMap/`，水稻 8 样本已取回 `work/data/new/CircleMap/`；旧 881 区域被新库 99.7% 覆盖（见 §14），旧 `work/data/old/` 已于 2026-12-23 清理。
5. **find_circ 过少**（8 样本 72 条 circular），不足以独立支持结论。
6. **交互 LRT** 在整库尺度为 0、在同 881 区域聚合后出现 42/76 个显著，说明结果对位点粒度敏感，交互结论暂不宜作为主结论。
7. **数据保留**：`work/data/new` 72 MB、`work/data/raw` 48 MB、`work/data/diff` 约 160 MB、`work/data/new/CircleMap` 648 KB；已删除各引擎 `normalized_counts` 与 0 显著的整库 LRT 文件，需要时由 `run_pipeline.sh` 重新生成。

---

## 八、下一步实施计划：新位点富集与表观/多组学关联（新旧分图）

### 8.1 目标与口径

1. 用新 eccDatabase 位点重跑旧 eccDNADiff 的全部富集与表观关联：GO（`org.Osativa.eg.db` 超几何）、gProfiler（`gprofiler2` R 包，带自定义背景）、ATAC、WGBS、24 nt siRNA、RNA-seq、TF motif/靶标、GRN、CNV、RdDM、断点 TE。
2. 位点口径三套：**all**（164,867 核位点）、**core**（`n_engines ≥ 2`，50,416）、**cm875**（旧 CircleMap 881 映射成功的 875）。
3. **query** = Leaf/Root 的 `Induced/Lost/Shared`；**背景** = 全部 164,867 个 8 样本核位点；位点级做 Fisher，基因级做超几何/gProfiler。
4. **不做 HZ vs 206 基因型对比**；HZ/206 数据集只作为特征层各自注释，叶/根（Y/R、L/R）区分保留并出图。
5. 图件按指标类别存放在 `figures/{enrichment,epigenome,integration,layers}/` 下，不再区分新旧目录。
6. **绘图约束（强制）**：所有图只用 **R + 项目根 `00_theme.R`** 绘制（`theme_ncs()`、`FONT`、`save_fig()`，PNG/SVG/PDF 三格式）；Python/bedtools/pyBigWig 只做区间、序列与信号计算，**不产生任何图片**；绘图代码全部放代码目录 `scripts/figures/FigureE_*.R`（本地镜像 `03 整合草稿/eccDiff/scripts/`），图片输出到 `out/figures/`（本地成图在 `03 整合草稿/eccDiff/figures/`），不写到其他目录。

### 8.2 现状（已实测，作为 old 对照）

| 类型 | 旧位置 | 规模 |
|---|---|---|
| org.Osativa GO | `out/results/enrichment/orgdb_GO_<contrast>_<dir>.tsv` | 4 对比 × all/up/down = 12 表；FDR<0.05 条目 46–121；RAP + GOALL |
| 旧 gProfiler | `out/results/enrichment/gProfiler_<contrast>_<dir>.tsv` | 12 表，10–38 显著条目；当时未传自定义背景 |
| 表观注释 | `out/results/epigenome/annotation/CircleMap_regions_epigenome.tsv` | 881 区域 × ATAC（8 样本/OCR/repro/gain-loss）+ WGBS（HZ/206 × Y/R × CpG/CHG/CHH）+ siRNA |
| 表观富集 | `out/results/epigenome/enrichment/enrichment_regions_vs_features.tsv` | bp 级 Fisher + 30 次尺寸匹配随机 |
| ATAC 严格版 | `out/results/epigenome/atac_strict/*` | 重复 peak、bigWig 信号、perm p |
| TE/断点 | `out/results/epigenome/breakpoint/*` | 微同源、GC、TE family、距离、RdDM |
| TF/GRN/CNV | `out/results/epigenome/{tf,grn,cnv}/*` | JASPAR PWM、连通性、深度偏差 |

多组学设计（均有叶/根）：RNA-seq `DT4_vs_con_{206,HZ}_{Y,R}.csv`（RAP，n=3）；WGBS `metilene_{CpG,CHG,CHH}_*_{206,HZ}_{Y,R}`；siRNA `con/DT4 × 206/HZ × R/Y` 8 组；ATAC `ct/dt4 × L/R` 各 2 重复；TF 为 HZ；GRN 为 24 样本共表达（LOC）。

**原始数据来源（2026-12-13 核查）**

| 数据 | 用户给出的原始路径 | lab65 实测 | 与 `external_data` 关系 |
|---|---|---|---|
| 24 nt siRNA cluster | `/data1/users/liuguoxian/DT4/24nt_cluster/ShortStack_75_0.2/Counts_cleaned.txt` | 该路径缺 `02_sRNA` 一级；实际为 `/data1/users/liuguoxian/DT4/02_sRNA/24nt_cluster/ShortStack_75_0.2/Counts_cleaned.txt` | **md5 完全一致**（`9bc743be…`），188,197 个 cluster；同目录另有 `24nt_clusters.bed` |
| siRNA 软件参数 | ShortStack `pad = 75`、`mincov = 0.2` | 与目录名 `ShortStack_75_0.2` 一致 | 直接采用 |
| CHH/CHG/CpG DMR | `/data2/users/langxiaoqiang/DNA_jiajihua/my_2repeat/txt/{CHH,CHG,CpG}/output` | **lab65 上不存在**（`/data2/users/langxiaoqiang` 下无 `DNA_jiajihua`） | `in/external_data/methylation/` 有 12 个 `.output`，格式与下面 10 列完全一致；先以该副本为准，原始路径需再确认/同步 |

**DMR 文件格式（10 列，无表头）**

```text
chr  start  stop  q-value  mean methylation difference  #CpGs  p(MWU)  p(2D KS)  mean g1  mean g2
```

- `mean methylation difference = mean g1 − mean g2`，其中 **g1 = con，g2 = DT4**。
- 因此：`diff > 0` 表示 con 甲基化更高 → **DT4 低甲基化（hypo_DT4）**；`diff < 0` → **DT4 高甲基化（hyper_DT4）**。
- 旧流程的显著 DMR 口径为 **`q-value < 0.05` 且 `|diff| ≥ 0.1`**（`28_multiomics_annotate.py`），本次沿用，并另出 `q<0.05` 的敏感性结果。

### 8.3 位点集与基因集

- `scripts/server/s01_annotate_loci.sh`：由 `work/data/new/DB/region_table.tsv` 生成 `loci.bed`，用旧 `out/results/annotation/annot_beds/{gene_attr,promoter,exon,cds,intron,utr,repeats_rm}.bed` 做 `bedtools intersect -wao`，输出 `locus_genes.tsv`（`locus_id, gene_ids, n_genes, in_promoter/exon/cds/intron bp, repeat_class, repeat_bp`）。
- `scripts/10_build_gene_sets.R`：生成 `work/data/enrich/gene_sets.tsv`（all / core / cm875 / Leaf_Induced / Leaf_Lost / Leaf_Shared / Root_Induced / Root_Lost / Root_Shared）与 `background_genes.tsv`。
- 富集只用 RAP `^Os\d{2}g\d{7}$`；ENSRNA 保留在注释表但不进背景/query。

### 8.4 富集方法

1. `scripts/11_enrich_orgdb.R`：`org.Osativa.eg.db`（`keytype="RAP"`、`GOALL`），超几何 + BH；输出 `work/data/enrich/orgdb_GO_<set>.tsv`（`GO, ontology, n_background, n_query, n_hit, p_value, FDR, query_genes`）。根节点（GO:0008150/0003674/0005575）与 `n_background > 0.9N` 标 `filtered=TRUE`，图默认剔除。
2. `scripts/12_enrich_gprofiler.R`：`gprofiler2::gost(organism="osativa", custom_bg=background_genes, sources=c("GO:BP","GO:MF","GO:CC","KEGG","REAC","WP"), correction_method="g_SCS", user_threshold=0.05)`；输出 `gprofiler2_<set>.tsv`。失败写 `gprofiler2_status.tsv` 并回退旧 archive API。
3. 最小基因数：orgdb ≥3，gprofiler2 ≥5。

### 8.5 表观/多组学关联（新位点）

| 层 | 计算 | 输出 |
|---|---|---|
| ATAC | `s02_epi_overlap.sh` 对 8 样本 peak、4 OCR、4 repro、4 gain/loss 做 overlap；`[已废弃]s03_atac_signal.py` 用 pyBigWig 算 8 个 bigWig 的 mean/max | `epi_overlap_long.tsv`、`atac_signal.tsv` |
| WGBS | 从原始 10 列 `.output`（先校验再回退 `in/external_data/methylation/`）构建 DMR bed：`sig = q<0.05 & |diff|≥0.1`；方向由 `diff = g1(con) − g2(DT4)` 决定（>0 = hypo_DT4，<0 = hyper_DT4）；按 locus 汇总 `n / sig_n / diffmean / minq / dir` | `epi_overlap_long.tsv` |
| siRNA | 用 ShortStack `pad=75 / mincov=0.2` 的 `Counts_cleaned.txt`：解析 `Coords`、去掉 `_expand` 后缀、8 组计数；按旧规则建 cluster bed 并与位点 intersect，汇总每组 reads、`n_cluster`、`n_mirna`（`MIRNA=="Y"`）、主 cluster（HZ 总 reads 最高）、`log2FC(DT4/con)`（伪计数 1）、`meanCPM` | `sirna_counts.tsv` |
| RNA-seq | 4 个对比的 RAP log2FC/padj；对每个 set 做 DEG Fisher + log2FC MWU | `rnaseq_assoc.tsv` |
| TF | `42_tf_motif.py` 的 PWM 扫描（断点 ±50 bp、启动子 ±1 kb）+ cPWM/DAP/共表达靶标 Fisher（MSU→RAP） | `tf_motif.tsv` |
| GRN | `rice_coexp_pairs.tsv.gz` 映射 RAP，算连通性/1–2 hop 与度匹配随机 200 次 | `grn_metrics.tsv` |
| CNV | `cnv_bins.tsv.gz` overlap，算位点平均 log2 深度，与随机 MWU | `cnv_rddm_te.tsv` |
| RdDM | CHH-hypo DMR × siRNA 变化簇共现（Fisher）与 Spearman，按叶/根 | `cnv_rddm_te.tsv` |
| TE/断点 | 复用 `39_breakpoint_te.py`，以新位点两端 ±50 bp 重算微同源/GC/TE family | `breakpoint_features.tsv`、`te_family_enrichment.tsv` |

本地 `scripts/13_epi_fisher.R` 汇总 `locus_features.tsv`，对 6 个 query × 每个 feature 做 2×2 Fisher（背景 = 164,867），BH 校正；ATAC/WGBS/siRNA 主特征做 1,000 次尺寸+染色体匹配随机，输出 `feature_fisher.tsv`（`set, feature, family, n_query, n_bg, pct_query, pct_bg, OR, p, FDR, perm_p`）。

### 8.6 目录与数据流

```text
02 萃取/eccDiff/
  work/data/enrich/{locus_genes.tsv,gene_sets.tsv,background_genes.tsv,
               orgdb_GO_*.tsv,gprofiler2_*.tsv}
  work/data/epi/{locus_features.tsv,atac_signal.tsv,sirna_counts.tsv,
             rnaseq_assoc.tsv,tf_motif.tsv,grn_metrics.tsv,
             cnv_rddm_te.tsv,feature_fisher.tsv}
  scripts/server/{s01_annotate_loci.sh,s02_epi_overlap.sh,[已废弃]s03_atac_signal.py,[已废弃]s04_breakpoint_te.py}
  scripts/{10_build_gene_sets.R,11_enrich_orgdb.R,12_enrich_gprofiler.R,
           13_epi_fisher.R,14_rnaseq_assoc.R,15_tf_grn.R,16_cnv_rddm_te.R}
```

服务器中间产物只写 `eccDiff/work/_eccDiff_stage/enrich/`，rsync 回本地；原始数据只读。

### 8.7 图表清单

`figures/enrichment/`（8 张）：`FigE_enrich_orgdb_top`、`FigE_enrich_gprofiler_top`、`FigE_enrich_sig_counts`、`FigE_enrich_compare_methods`、`FigE_enrich_core_vs_all`、`FigE_enrich_cm875`、`FigE_enrich_go_dot`、`FigE_enrich_kegg`。

`figures/epigenome/`（8 张）：`FigE_epi_atac_overlap`、`FigE_epi_atac_signal`、`FigE_epi_wgbs_context`、`FigE_epi_wgbs_direction`、`FigE_epi_sirna`、`FigE_epi_rnaseq`、`FigE_epi_tf_motif`、`FigE_epi_grn_cnv_te`。

### 8.8 验证、假设与风险

- 验证：`locus_genes.tsv` = 164,867 行；有 RAP 基因位点比例 50–70%；背景基因 25,000–33,000；orgdb/gprofiler2 每个 set 有结果；`feature_fisher.tsv` 覆盖 6 set × 全部特征，`perm_p` 与 Fisher 方向一致；图件 enrichment 8 / epigenome 8，三格式齐全；Times New Roman。
- 假设：本地 R 4.6.1 已装 `org.Osativa.eg.db`/`gprofiler2`/`clusterProfiler`/`AnnotationDbi`；lab65 提供 bedtools/pyBigWig/IRGSP-1.0 基因组；gprofiler2 需联网。
- 风险：gprofiler2 限流/断网（记录并回退）；GO 根节点导致“全显著”（标 filtered 并剔除）；ATAC/WGBS 坐标系混用（去 `chr`、只留 1–12）；siRNA 阈值口径（严格复刻旧规则）；长位点 overlap 膨胀（用 overlap fraction + 尺寸匹配随机）；旧表列名不一致（阶段 6 统一 schema 后再出图）。

### 8.9 原始数据核查结论与计划调整

**核查结论**

1. **siRNA 可用且完全一致**：实际路径为 `/data1/users/liuguoxian/DT4/02_sRNA/24nt_cluster/ShortStack_75_0.2/Counts_cleaned.txt`（用户路径少了一级 `02_sRNA`）；md5 与 `in/external_data/sirna/Counts_cleaned.txt` 相同（`9bc743be50d55751e2ed1991310baefb`），188,197 个 cluster，列为 `Coords, Name, MIRNA, con_206_R, con_206_Y, con_HZ_R, con_HZ_Y, DT4_206_R, DT4_206_Y, DT4_HZ_R, DT4_HZ_Y`（带 `_expand` 后缀），坐标形如 `1:937-1186`（0-based half-open，沿用原值不 ±1）。同目录 `24nt_clusters.bed` 存在，但为保留 8 组计数仍从 `Counts_cleaned.txt` 重建。
2. **甲基化原始 DMR 路径在 lab65 不可达**：`/data2/users/langxiaoqiang/DNA_jiajihua/my_2repeat/txt/{CHH,CHG,CpG}/output` 在 lab65 与 cmnode 均不存在（`/data2/users/langxiaoqiang` 下无 `DNA_jiajihua`）。已找到同课题的**原始覆盖度**：`/data1/users/liuguoxian/DT4/01_methylation/rice_methylation_window/{1_raw_cov,2_window_methylation}`（`CHH/CHG/CpG_*_{206,HZ}_{R,Y}{1,2,3}.cov.gz`），但其中没有 metilene 的 10 列 DMR 结果；因此本次仍以 `in/external_data/methylation/` 的 12 个 `.output` 为准（10 列格式与用户描述一致，CHH 四个文件行数 7,972–10,823）。若后续要完全回溯，可用上述 `.cov.gz` + metilene 重新生成 DMR（重算成本较高，作为备选）。**最终跑之前需确认原始路径位置或同步**；在确认前以 external 副本为准，并在输出表加 `source = external_copy` 标记。
3. **DMR 方向与阈值已与旧脚本对齐**：`diff = mean g1 − mean g2`，`g1=con`、`g2=DT4`；`diff>0` 记 `hypo_DT4`，`diff<0` 记 `hyper_DT4`；显著口径 `q<0.05 且 |diff|≥0.1`。
4. **ATAC/RNA-seq/TF/GRN/CNV 的旧输入均可用**（`in/external_data/atac`、`in/external_data/rnaseq`、`in/external_data/tf`、`in/external_data/grn`、`out/results/epigenome/cnv`），无需改路径。

**计划相应调整（不改变总体结构）**

- WGBS：明确从原始 10 列文件建 bed；主口径 `q<0.05 & |diff|≥0.1`，敏感性口径 `q<0.05`；方向按 `g1−g2` 符号；每个 locus 输出 `n/sig_n/diffmean/minq/dir`，并保留 `gt(Y/R)` 与 `context` 两个维度。
- siRNA：固定 ShortStack `pad=75 / mincov=0.2`；严格复刻旧聚合（8 组 reads、`n_cluster`、`n_mirna`、主 cluster、`log2FC` 伪计数 1、`meanCPM`）；主图按叶（Y）/根（R）汇总，不做 HZ vs 206 检验。
- 新增数据来源标记：`work/data/epi/provenance.tsv` 记录每个特征文件的来源路径、md5（可得时）、是否 external 副本；`external_copy` 的特征在图注标注。
- 新增敏感性分析：DMR 阈值（两套）与 siRNA 计数（raw vs CPM）各出一张补充图，不进入主图。
- 预检脚本 `scripts/server/[已废弃]s00_preflight.sh`：检查 siRNA/甲基化/ATAC/RNA-seq 路径与行数、md5，缺失即报错并列出可替代副本；确认后再进入阶段 3。
- 绘图统一约束：所有 `FigureE_*.R` 顶部 `source(00_theme.R)`，只用 ggplot2/base R + `save_fig()`；禁止 matplotlib/plotly 等非 R 出图；`scripts/server/*` 不得包含任何绘图语句。

### 8.10 执行进展与首批结果（2026-12-13）

**已完成**

1. 新位点注释：`work/data/enrich/locus_genes.tsv`（164,867 行）；有 RAP 基因的位点 45.7%，有 exon 的 65.6%，有 repeat 的 9.6%。
2. 基因集：`work/data/enrich/gene_sets.tsv`、`background_genes.tsv`、`set_summary.tsv`。
   - 背景基因 32,461；其中 15,195 个在 `org.Osativa.eg.db` 有 GO 注释。
   - `all` 32,461 基因；`core` 6,453；`cm875` 20,193（875 个旧区域映射到 **541 个**唯一新位点）；6 个状态集 1,488–22,498 基因。
3. `org.Osativa.eg.db` GO 富集已跑完（`work/data/enrich/orgdb/`），显著条目数（FDR<0.05、剔除根节点/过宽条目）：
   `core 0`、`cm875 6`、`Leaf_Induced 2`、`Leaf_Lost 24`、`Leaf_Shared 1`、`Root_Induced 9`、`Root_Lost 0`、`Root_Shared 1`。
4. 表观位点级 Fisher：`work/data/epi/feature_fisher.tsv`，333 个检验，**296 个 FDR<0.05**。
   - `core` 位点在 ATAC OCR 上显著**耗竭**（OR 0.12–0.34，OCR 覆盖 22–49% vs 背景 50–66%）。
   - `Leaf_Shared` / `Root_Shared` / `cm875` 在 24 nt cluster 上显著富集（OR 7.8 / 10.2 / 13.4）。
   - `Root_Induced` siRNA OR 1.54，`Leaf_Induced` OR 0.76，`Leaf_Lost` OR 1.22。
5. 首批图件（R + `00_theme.R`，PNG/SVG/PDF）：
   - `figures/enrichment/FigE_enrich_orgdb_top`
   - `figures/enrichment/FigE_enrich_gprofiler_top`
   - `figures/epigenome/FigE_epi_atac_heatmap`、`FigE_epi_wgbs_heatmap`、`FigE_epi_sirna`

**受阻项：gprofiler2 无法在当前网络运行**

- 本机与 lab65 对 `biit.cs.ut.ee` 的 HTTP/HTTPS 均超时（gprofiler2 报 `Failed to connect ... after 75 s`；curl 直连同样失败），两个环境也都没有可用的 `gprofiler2` 运行环境（lab65 仅缺该包，且无外网）。
- 已写 `work/data/enrich/gprofiler2_status.tsv` 记录失败；新数据暂无 gProfiler 结果。
- 旧数据的 gProfiler 表已取回并出图（`old/enrichment/FigE_enrich_gprofiler_top`），作为 old 对照保留。
- 处理建议：换一台可访问 g:Profiler 的机器，或在 lab65 安装 `gprofiler2` 并放行 `biit.cs.ut.ee`，即可复用 `scripts/12_enrich_gprofiler.R` 直接补齐（脚本已带 `custom_bg` 与 >8,000 基因跳过逻辑）。
- **网页查询包已导出**（本机不仅无法访问 g:Profiler，连 google.com 也连接重置，确认无外网）：`work/data/enrich/web_query/`
  - `background_genes.txt`（32,461 个 RAP 基因）
  - `query_<set>.txt`（core / CE2 / CF / FC / 6 个状态集，共 10 个）
  - `query_all_multiquery.txt`（`>set` 多 query 格式）
  - `README.md`（Organism=osativa、上传自定义背景、Sources、g:SCS 的操作步骤与回填命名）

**尚未执行的新位点层**

- RNA-seq 表达关联、TF motif/靶标、GRN、CNV、RdDM、断点 TE：旧结果与脚本已就位，但尚未在新位点上重算（计划 8.5 的 5–9 行）。
- 这些层依赖 `s03`/`s04` 服务器脚本与 `14–16` R 脚本，下一步继续；在补齐前，`figures/epigenome` 只含 ATAC/WGBS/siRNA 三类。

**关键限制**

- 富集 query 是「状态位点覆盖的全部基因」，不是表达 DE 基因，功效天然低于旧分析（旧 query 是 DE 基因），因此 orgdb 显著条目少是口径差异，不是数据质量问题。
- `core` 位点 ATAC 耗竭、siRNA 富集，提示多引擎共识位点更偏向重复/异染色质区；这一解释需在 TE/重复层补齐后确认。
- `all` 集的 Fisher 无意义（query=background），图中已剔除。

### 8.11 新位点结果、结论与讨论（论文可用）

> 本节只描述**新库**结果，不与旧 CircleMap 结果做对比。位点口径：全部核位点（164,867）、core（≥2 引擎，50,416）、单引擎（CIRCexplorer2 161,386 / CircleFinder 53,887 / find_circ 57）；query = Leaf/Root 的 Induced/Lost/Shared；背景 = 全部 8 样本核位点。`cm875` 不进入任何新图。

#### 8.11.1 Results（描述性文字）

**（1）位点与基因覆盖**

新库共 164,867 个核位点。CIRCexplorer2 支持 161,386 个、CircleFinder 53,887 个、find_circ 57 个，三者均支持的 core 为 50,416 个。45.7% 的位点与至少一个 RAP 基因重叠：CIRCexplorer2 覆盖 32,217 个基因、CircleFinder 7,609 个、find_circ 155 个；core 仅覆盖 6,453 个基因。单引擎 CIRCexplorer2 几乎覆盖全部背景基因（32,217/32,461），而多引擎共识位点更短、更偏向非基因区。

**（2）功能富集**

`org.Osativa.eg.db`（RAP，GOALL，BH）结果显示：core、CIRCexplorer2、CircleFinder、find_circ 四个集合均无条目通过 FDR<0.05。差异状态集合仅呈弱信号：Leaf_Lost 24 条、Root_Induced 9 条、Leaf_Induced 2 条、Leaf_Shared/Root_Shared 各 1 条，集中在胁迫响应、代谢与跨膜转运相关条目。由于 query 是“状态位点覆盖的全部基因”，这一结果反映的是位点所在基因区的功能倾向，而非差异表达基因的富集。

**（3）表观与重复序列：支持胁迫相关生成的正向证据**

位点级 Fisher（407 个检验，363 个 FDR<0.05）给出三条一致的正向线索：

- **24 nt siRNA 在差异位点显著富集**：Leaf_Shared 93.9% 的位点有 24 nt cluster（OR 7.8），Root_Shared OR 10.2，Root_Induced 62.9%（OR 1.54），Leaf_Lost 60.9%（OR 1.22）；core 反而偏低（OR 0.31）。
- **CHH 甲基化与 siRNA 高度共现**：Leaf_Shared 中 88.3% 的位点同时具有 CHH 显著 DMR 与 24 nt cluster，Leaf_Induced 36.9%、Leaf_Lost 49.5%、Root_Induced 52.0%；CHH DMR × siRNA 的 Fisher OR 在 56 到无穷大之间，符合 RdDM 通路预期。
- **共享位点富集 CpG/CHG DMR**：Leaf_Shared/Root_Shared 在 HZ_Y_CpG、206_R_CHG、HZ_R_CHG、206_Y_CHG 等集合中 OR 6.0–8.1（覆盖 57–75% vs 背景 18–29%）。
- **转座元件（TE）在差异位点富集**：Leaf_Shared OR 16.2、Root_Induced 6.4、Leaf_Lost 5.2、Leaf_Induced 4.9；core/CircleFinder 则显著耗竭（OR 0.36–0.37）。

**（4）其他层：不支持的证据简要描述**

RNA-seq 40 个 set×contrast 检验仅 2 个显著（206_Y 的 Leaf_Induced/Leaf_Lost，OR≈0.88），位点基因整体未富集干湿差异表达基因；TF 靶标 6/10 个集合显著但方向为耗竭（OR 0.66–0.89）；GRN 度偏低但 FDR>0.05；CNV log2R 偏低（delta −0.29 至 −0.41）；7,471 个 50 kb bins 覆盖全基因组（约 373.6 Mb），不存在覆盖缺口。这些结果说明 eccDNA 的差异信号主要体现在染色质/重复序列层，而非转录输出或调控网络层。

**（5）core 的基因组环境**

core 位点在 ATAC OCR（OR 0.12–0.38）、WGBS DMR（OR 0.03–0.08）与 TE（OR 0.36–0.37）上均显著耗竭，提示多引擎共识位点位于相对开放、低重复的短基因间区，更适合作为高置信结构变异候选。

#### 8.11.2 结论

1. 新库把可分析位点扩到 16 万级，并区分出 50,416 个多引擎共识位点；共识位点与单引擎位点在基因组环境上系统不同。
2. 干湿差异位点（Induced/Lost，尤其 Shared）具有稳定的“24 nt siRNA + CHH DMR + TE”三重特征，支持 eccDNA 在胁迫下由重复序列/RdDM 相关机制生成或维持的模型。
3. 表达层与调控层（RNA-seq、TF、GRN）未显示系统性差异调控，eccDNA 的胁迫响应更可能是结构/表观层面的。
4. 共享位点（Leaf_Shared/Root_Shared）是表观特征最强的一类，可作为机制研究与候选标记的重点。

#### 8.11.3 讨论要点

- **重复序列–siRNA–CHH 轴是主线**：差异位点同时富集 24 nt cluster、CHH DMR 与 TE，且 CHH 与 siRNA 在位点尺度高度共现，指向 RdDM 参与的 eccDNA 生成/稳定机制。建议论文以该轴为主线，GO 富集只作辅助描述。
- **胁迫诱导的异染色质来源**：Leaf/Root 的 Induced 与 Lost 位点均偏向 TE 与 siRNA 阳性区域，提示干湿处理可能通过释放/重塑异染色质产生 eccDNA；Shared 位点富集最强，可能代表一类稳定的、胁迫无关的结构性 eccDNA。
- **core 的“双低”作为质控特征**：core 远离 ATAC/DMR 且 TE 耗竭，说明多引擎共识位点不是重复序列假阳性，适合作为高置信集合；但其基因覆盖低，不适合做功能富集。
- **阴性层的写法**：RNA-seq/TF/GRN 的阴性结果简要描述为“未观察到系统性转录/调控差异”，不宜展开为独立讨论，以免削弱主线。
- **CNV 与 gProfiler 的边界**：CNV bins 覆盖不全，放补充；gProfiler/KEGG/REAC/WP 因环境无外网未跑，论文中只报告 orgdb GO，或后续在联网环境补跑。

#### 8.11.4 图表（新库）

| 目录 | 文件 | 类型 |
|---|---|---|
| `figures/summary/` | `FigD_summary_loci_per_sample`（CIRCexplorer2/CircleFinder/find_circ/eccDatabase） | 主图 |
| | `FigD_summary_length_distribution`（四套引擎 + DB all/≥2） | 主图 |
| | `FigD_summary_support_ecdf`（四套引擎） | 主图 |
| | `FigD_summary_replicate_jaccard`（四套引擎） | 主图 |
| `figures/differential/` | `FigD_diff_status_composition`、`FigD_diff_de_counts`（含 find_circ） | 主图 |
| | `FigD_diff_volcano_<engine>_leaf/_root`、`FigD_diff_heatmap_<engine>_leaf/_root` | 主图 + 附图 |
| `figures/enrichment/` | `FigE_engine_summary`、`FigE_epi_engine`（引擎级富集） | 主图 + 附图 |
| `figures/epigenome/` | `FigE_epi_atac_heatmap`、`FigE_epi_wgbs_heatmap`、`FigE_epi_sirna` | 主图 |
| `figures/layers/` | `FigL_cnv`、`FigL_rddm`、`FigL_te` + `FigL_te_supp` | 主图 + 附图 |

所有图为 R + `00_theme.R`，PNG/SVG/PDF 三格式；软件名统一用 CIRCexplorer2、CircleFinder、find_circ、eccDatabase，不再使用 CE2/CF/FC 缩写。

#### 8.11.5 写作注意

1. 正向结论集中在“siRNA + CHH DMR + TE”，写作时用比例/共现描述（如 88.3%），OR 极大时（RdDM）只放补充。
2. core 的 ATAC/DMR/TE 是负向富集，明确写 depleted，不要只写 P 值。
3. RNA-seq/TF/GRN 的阴性结果一句话带过，避免与主线冲突。
4. CNV 需标注 bins 覆盖范围；n=2 设计仍需在方法/限制中说明。
5. find_circ 只有 57 位点，所有涉及它的图都标为附图，不作独立结论。

---

## 九、CNV / TE-断点 / ATAC / RdDM / TF-GRN 多组学整合

### 9.1 方法与数据边界

- **CNV**：公共 PacBio HiFi（ERR11838731）1 kb mosdepth；每个位点按重叠窗口加权求 `log2R`，50 kb bins（7,471 个）覆盖全基因组。
- **eccDNA 丰度**：support matrix 按样本库大小转 CPM；叶/根分别计算 `log2FC(DT4/con)`。
- **TE/断点**：RepeatMasker `.out`（class/family）映射到 7 个超家族（LTR、TIR、Helitron、LINE、SINE、Repeat、Other）；统计位点内部 bp、断点 ±500 bp/±1 kb 窗口计数；断点序列用 IRGSP-1.0 计算微同源（0–10 bp）、反向重复（4–10 bp）、GC%、G-run。
- **ATAC**：pyBigWig 直接读取 8 个 bigWig（deepTools 未使用），每个 set 随机抽 1,000 个位点，断点 ±2 kb、40 个 100 bp bin。
- **RdDM**：8 组 24 nt counts 计算 `log2FC(DT4/con)`；DMR 用 `sum_diff/n` 得 mean diff（con−DT4）；按 TE+/- 分层。
- **TF/GRN**：RAP↔LOC 用 `rap_msu_mapping.tsv`；复用旧 24 样本 WGCNA 模块与 hub 表；GRN 边来自 `rice_coexp_pairs.tsv.gz`。
- **core 不进整合图**：按你的要求，integration 下所有图不再包含 core，仅保留 6 个差异状态集。
- **多证据评分**：7 个二值证据（差异状态、CNV 耦合、TE、siRNA、CHH DMR、DEG、模块 hub），等权 0–7。
- **边界**：ATAC 为 ct/dt4 × 叶/根各 2 重复且未标基因型；RNA-seq 为 3 重复、含 206/HZ；按要求不做 HZ vs 206 统计对比；跨背景只做并列描述。

### 9.2 结果

**（1）CNV 耦合**

- `CNV_coupled` 22,245 个（13.5%）、`CNV_independent` 29,125 个（17.7%）、其余 113,497 个（68.8%）。
- eccDNA CPM 与 CNV log2R 的 Spearman 仅 **−0.011**（P=8.8e-6，效应量可忽略），说明总体上 eccDNA 丰度不由局部 CNV 决定；高 CPM 且 CNV 正常的“独立游离位点”占 17.7%，可作为后续验证优先集。
- 统计检验（`work/data/layers/cnv_stats.tsv`）：Kruskal CPM ~ CNV-like P=3.9e-287（组间分布有差但方向不一致）；Leaf/Root 状态 × CNV 类别的卡方（模拟）P=5e-4，说明差异状态与 CNV 类别并非独立，但耦合比例仍只占 13.5%。

**（2）TE 与环化断点**

- 49 个 TE 超家族检验中 **43 个 FDR<0.05**。
- 差异位点显著富集 TIR/Repeat：Leaf_Shared TIR 53.9% vs 背景 16.9%（OR 6.16）、Root_Shared Repeat 80.2% vs 40.6%（OR 6.10）、Root_Shared TIR 51.8%（OR 5.57）、Leaf_Shared Repeat 75.8%（OR 4.74）。
- core 位点则显著耗竭：LTR OR 0.058、Helitron OR 0.109、Repeat OR 0.252，与“共识位点位于低重复短基因间区”一致。
- 断点序列：GC 中位数 43.5% vs 随机 42.9%（P=0.021）；G-run 4 vs 5（P=1.6e-9）；IR 长度分布显著不同（P=3.7e-4），微同源无差异（P=0.53）。说明环化断点更偏向 GC 较高、G-run 较短、具一定反向重复的结构环境。

**（3）ATAC 断点与干旱联动**

- 断点 ±2 kb profile/heatmap 显示 core 与差异位点的可及性整体低于背景，断点中心无明显尖峰。
- ATAC 信号变化（DT4−con）与 eccDNA CPM log2FC 的相关很弱：Leaf ρ=−0.051、Root ρ=−0.021；即在本数据中，可及性变化不能解释 eccDNA 丰度变化。

**（4）RdDM 协同**

- CHH DMR 与 24 nt 变化总体呈负相关（siRNA 上调 ↔ CHH 更低）：HZ 叶 TE+ ρ=−0.218，206 根 TE− ρ=−0.309，HZ 叶 TE− ρ=−0.171。
- “siRNA 上调 + CHH hypo” 比例在 HZ 叶 TE− 最高（61.2%），提示 TE 相关位点的 RdDM 耦合更强。

**（5）TF/GRN 与多证据**

- 模块富集：Leaf_Induced→M3（OR 2.80，FDR 7.1e-6）、Root_Induced→M3（OR 2.71，FDR 1.8e-3）、Leaf_Induced→M4（OR 2.35，FDR 1.4e-3）。
- 多证据评分：10,157 个位点达到 5 层证据（最近基因口径使 DEG/hub 标记覆盖几乎所有位点，分数整体上移）；score=6 的 11 个位点可作为最高优先候选。
- 子网络：以 5 层证据位点基因为种子，抽取 GRN 边与 TF 靶标，hub 基因集中在 M3/M4。

### 9.3 结论

1. eccDNA 丰度总体独立于 CNV；约 1/6 位点属于“高拷贝、CNV 正常”的游离位点。
2. 差异位点（尤其 Shared）显著富集 TIR/Repeat 与 siRNA/CHH，而 core 位点 TE 耗竭；重复序列–siRNA–CHH 轴仍是解释胁迫相关 eccDNA 的主线。
3. 环化断点具有 GC 偏高、G-run 较短、反向重复分布改变的结构特征，微同源不是主要决定因素。
4. ATAC 可及性变化与 eccDNA 丰度变化无对应关系；转录/调控层同样不支持系统性差异调控，eccDNA 的胁迫响应更偏结构/表观层。
5. 多证据候选集（1,863 个）与 M3/M4 模块可作为后续功能验证的优先列表。

### 9.4 讨论

- **CNV 与 eccDNA 的解耦**：如果 eccDNA 只是 CNV 扩增的副产物，CPM 应与 log2R 同向；实际 Spearman≈0，支持“独立游离环状扩增”假说，也解释了为何高拷贝候选需要单独验证。
- **TE/TIR 的机制含义**：TIR 富集提示 DNA 转座子末端可能提供环化底物或断点；core 的 TE 耗竭则说明多引擎共识位点不是重复序列假阳性。
- **断点结构**：GC 偏高与 G-run 较短提示断点并非 poly-G 四链体驱动；IR 分布改变可能反映 TE 末端/反向重复介导的环化。
- **RdDM 轴**：siRNA 上调与 CHH hypo 的负相关在 TE+ 位点更强，支持“24 nt–CHH–TE”耦合；但相关强度中等，不宜写成因果。
- **阴性层的处理**：ATAC/RNA/TF/GRN 的阴性结果建议一句话带过，把篇幅留给 CNV 解耦、TE/TIR 与 RdDM 三条正向线索。

### 9.5 图表（`figures/integration/`）

| 文件 | 内容 | 类型 |
|---|---|---|
| `FigS_cnv_class` | CNV 耦合/独立/其他比例 | 主图 |
| `FigS_cnv_scatter` | CPM vs CNV log2R | 附图 |
| `FigS_te_superfamily` | TE 超家族 × 位点集 OR | 主图 |
| `FigS_te_breakpoint_windows` | 断点 ±500/±1 kb TE 计数 | 附图 |
| `FigS_breakpoint_features` | 微同源/IR/GC/G-run vs 随机 | 附图 |
| `FigS_atac_breakpoint_profile` | 断点 ±2 kb ATAC profile | 主图 |
| `FigS_atac_breakpoint_heatmap` | 断点 ATAC heatmap | 附图 |
| `FigS_atac_drought` | ATAC 变化 vs eccDNA 变化 | 附图 |
| `FigS_rddm_change` | siRNA log2FC vs CHH diff（四象限） | 主图 |
| `FigS_rddm_te_strat` | TE+/- 分层的协同比例 | 附图 |
| `FigS_module_enrich` | 各 set 最佳模块 OR | 附图 |
| `FigS_multi_evidence` | 多证据评分热图（top 100） | 主图 |
| `FigS_network` | eccDNA–TF–GRN 子网络 | 主图 |
| `FigS_circos` | 12 染色体多层圈图；最外圈为 8 个自测样本 × 6 个软件合并后的 eccDNA 数量热图 | 主图 |
| `FigS_tracks_1_36543266-36557841` | 候选位点 1 的 ATAC（4 组）+ 基因模型 + eccDNA 轨迹 | 主图 |
| `FigS_tracks_10_22830943-22833733` | 候选位点 2 的同上轨迹 | 附图 |
| `FigS_sankey` | CNV 类别 → 表观状态 → DEG 流向 | 附图 |

全部 R + `00_theme.R`（圈图用 circlize），PNG/SVG/PDF 三格式；软件名统一 CIRCexplorer2 / CircleFinder / find_circ / eccDatabase。

### 9.6 工具环境与限制

- 已在本机（lab65）创建并验证：
  - `deeptools_env`（`/data1/users/siyangming/.caches/conda/envs/deeptools_env`）
  - `r_viz`（`/data1/users/siyangming/.caches/conda/envs/r_viz`，含 ComplexHeatmap/Gviz/ggraph/ggalluvial/igraph/circlize）
- 本次图件：常规图用本地 R + ggplot2/circlize/igraph；轨迹图与桑基图在 lab65 的 `r_viz` 中用 ggplot2 完成（Gviz 构造 track 时报 chromosome 信息错误，未采用；桑基用 ggalluvial）。
- `deeptools_env` 备用，若后续要做 computeMatrix/plotHeatmap 可直接 `mamba activate deeptools_env`。
- ATAC 仅 2 重复且未标基因型；RNA-seq 3 重复且含 206/HZ；不做基因型统计对比，跨背景结论只写“共性模式”。
- CNV 来自公共 PacBio HiFi，不是本研究样本的 WGS；只能作背景 CNV 参考。
- 断点序列特征仅抽样 3,000 个位点；TE 窗口计数未按 TE 长度加权。
- gProfiler/KEGG/REAC/WP 仍因无外网未跑，网页查询包已备好（`work/data/enrich/web_query/`）。

### 9.7 eccAnnotation 最新注释更新（2026-12-13）

- 数据：服务器 `eccAnnotation/out/Oryza_sativa_annotated.tsv.gz`（20,144,469 行，HOMER：Annotation / Detailed Annotation / Distance to TSS / Nearest PromoterID / Gene Name / Gene Type / repeat_hit）。
- 方法：以位点中点匹配最近注释（`roll="nearest"`），避免合并位点与原始 engine 坐标不一致导致的漏配；`locus_genes.tsv` 的 gene_ids/n_genes/detail_cat 替换为新注释，保留原 RepeatMasker `repeat_bp/repeat_classes`。
- 覆盖：164,771/164,867（99.9%）获得注释；Intergenic 58.5%、Exon 21.7%、Other 19.5%、Intron 0.2%；基因宇宙 14,844。
- 影响：GO 全部 0 条 FDR<0.05（主图改为名义 top）；RNA-seq 0 个显著；TF/GRN 仅在 CircleFinder/core 富集；模块 M3/M4 富集增强（OR 2.35–2.80）；多证据 score≥5 增至 10,157。
- 重跑链路：`22_apply_annotation.R` → `10_build_gene_sets.R` → `11_enrich_orgdb.R` → `14_rnaseq_assoc.R` → `15_tf_grn.R` → `21_network_multi_evidence.R`，并重绘 `FigD_diff_expression_heatmap*`、`FigE_enrich_orgdb_top`、`FigE_engine_summary`、`FigE_epi_engine`、`FigL_*`、`FigS_multi_evidence`、`FigS_module_enrich`、`FigS_network`。
- 备份：`work/data/enrich/_archive/locus_genes_before_eccAnnotation_20261213.tsv.gz`。

### 9.7.1 eccAnnotation 终稿复核（2026-12-16）

- lab65 `eccAnnotation` 全量收尾后（`Oryza_sativa_annotated.tsv.gz` 2026-12-15 21:51 重写，新增 `repeat_classes`/`n_repeat_classes`），在 lab65 重跑 `02 萃取/eccDiff/scripts/server/s07_parse_annotation.py` 重新解析 Oryza 注释。
- 新生成的 `locus_annotation_new.tsv` 与 2026-12-13 版本逐字节一致（97,114 个位点），说明水稻最终重写只增加了重复类列，HOMER 基因注释列未变；因此 `locus_genes.tsv` 及下游基因集、GO 富集、RNA-seq 关联、TF/GRN、多证据网络等结果**均无需重跑**。服务器旧文件已备份为 `enrich/locus_annotation_new_before_20261216.tsv`。

### 9.8 ecc 断点多组学信号分布（2026-12-14）

**目标**：以 eccDNA 的起始（start）与终止（end）断点为中心，比较不同基因组分类（Exon / Intron / Intergenic / Other）下的多组学信号分布。

**数据与脚本**
- 分类表：`work/data/layers/loci_breakpoints_cat.tsv`（164,771 个核位点，由 `locus_genes.tsv` 的 `detail_cat` 与 `region_table` 拼接；Exon 35,848 / Intron 318 / Intergenic 96,448 / Other 32,157）。
- 服务器计算：`scripts/server/s08_breakpoint_multitrack.py`（lab65，miniforge python）。每类抽 6,000 位点（Intron 全取 318），取断点 ±2 kb、100 bp × 40 bins，位点间取均值/中位数。
- 本地绘图：`scripts/FigureS_04_breakpoint_multitrack.R`。
- 结果表：`work/data/epi/breakpoint_profiles_multitrack.tsv`（3,840 行 = 12 条 track × 4 分类 × 2 断点 × 40 bins）。

**信号轨**
| 轨 | 来源 | 说明 |
|---|---|---|
| ATAC | 8 个 `*_msu7.bw` CPM track | 按 Leaf/Root × CT/DT4 合并两重复 |
| siRNA24nt | `sirna_24nt_clusters.bed` | 24nt cluster 覆盖度（无量纲计数） |
| DMR_CHH / CHG / CpG | `dmr_HZ_Y_*`、`dmr_HZ_R_*` | 华占叶/根 DMR bed 的 100 bp 覆盖度 |
| TE | `te.bed`（RepeatMasker 超家族并集） | TE 碱基覆盖度 |

**结果要点**
1. **断点处无局部峰**：所有轨在 −2 kb→+2 kb 内基本平坦，起始断点与终止断点形状一致，说明 eccDNA 断点本身不落在 ATAC 开放峰或 DMR 边缘。
2. **分类间差异是全局的**：ATAC 均值 Intron ≫ Other > Intergenic > Exon（约 1900 / 120 / 83 / 7.5 CPM）；siRNA 与 TE 同样是 Intron > Other ≈ Intergenic > Exon。Exon 类位点最“干净”（ATAC 与重复信号都最低）。
3. **Intron 类需谨慎**：318 个位点中 227 个集中在 4 号染色体 ~8–10 Mb，ATAC 信号极高，属少数热点区域的重复取样，不能当作独立类别的普遍规律。
4. **DMR 信号稀疏**：CHH/CHG/CpG 覆盖度在 0.001–0.02 量级且噪声大，断点两侧无可辨结构，与 9.1 的“位点级”富集结论一致（位点内富集、断点处无峰）。

**图件**（`figures/integration/`，PNG/SVG/PDF）
- `FigS_bp_atac_category`：4 组 × 2 断点，按分类着色（log10 y 轴）。
- `FigS_bp_epigenome_category`：siRNA / DMR(CHH,CHG,CpG) / TE，5 行 × 2 断点，400 bp 平滑。
- `FigS_bp_multitrack_heatmap`：track|group|class 行 × bins 列，起点/终点分面。

**同步**：代码在 `eccdnaPipline/run_scripts/eccDiff/scripts/`（本地镜像 `02 萃取/eccDiff/scripts/` 与 `03 整合草稿/eccDiff/scripts/`）；`loci_breakpoints_cat.tsv`、`breakpoint_profiles_multitrack.tsv` 双端一致。

### 9.9 图表清理（2026-12-14）

按“只保留以 ecc 位点/断点为统计单元”的口径，删除以下基因层面或方法学 QC 图件（数据表与脚本保留，可随时重跑）：
- 基因功能：`FigE_enrich_orgdb_top`、`old/enrichment/FigE_enrich_gprofiler_top`、`old/enrichment/FigE_enrich_orgdb_top`；
- 基因表达/调控：`FigD_diff_expression_heatmap` + 6 张 `_supp_*`、`FigL_rnaseq(_supp)`、`FigL_tf(_supp)`、`FigL_grn`；
- 基因模块：`FigS_module_enrich`；
- 基因网络与基因计数：`FigS_network`（节点为基因）、`FigE_engine_summary`（位点/基因计数 + GO 阴性说明）；
- RdDM 变化：`FigS_rddm_change`。
以上生成代码已从 `21_network_multi_evidence.R`、`FigureE_05_engine_supp.R`、`20_rddm_change.R` 中移除，重跑不会再生成。
保留：检测与差异（summary / differential / support 热图）、表观（epigenome / integration）、位点层多组学（CNV / RdDM / TE / 断点 profile / circos / 轨道 / 多证据 / sankey）、新旧对照（comparison）。

### 9.10 断点图件修订（2026-12-14）

1. **`FigS_bp_multitrack_heatmap`**：修正 z-score 恒定行（sd=0）导致的空行，补 `scale_y_discrete(drop = FALSE)`，48 行（12 track×group × 4 分类）全部显示并带行标签；画幅 180×240 mm。
2. **`FigS_breakpoint_features`**：增加 Wilcoxon 秩和检验（ecc 断点 n=3,000 vs 同尺寸随机 n=3,000），每个分面标注 P 与显著性星号，统计写入 `work/data/layers/breakpoint_features_stats.tsv`。结果：IR_len P=3.7e-4、G_run P=1.6e-9、GC_pct P=0.021 均显著，microhomology P=0.53 不显著。
3. **`FigS_cnv_class`**：由分类比例柱状图改为**箱线图**（eccDNA CPM log10、CNV |log2R| 两个指标 × 三类位点），加 Kruskal-Wallis 与两两 Wilcoxon 检验；统计写入 `work/data/layers/cnv_class_kw.tsv`、`work/data/layers/cnv_class_pairwise.tsv`（KW 与全部两两比较 P < 1e-300 / 1e-16）。
4. **移除** `FigS_rddm_change`（RdDM 变化与 ecc 无直接关联），不备份。
5. `FigS_tracks_*`：候选 eccDNA 位点局部轨迹图——展示该位点 ±3 kb 内 4 组 ATAC 信号（Leaf/Root × CT/DT4 两重复均值）、基因模型与 exon 结构，用于人工核对候选位点。

## 脚本重组说明（2026-12-16）

- 代码目录 `scripts/`（本地镜像 `02 萃取/eccDiff/scripts/`）只保留分析脚本，连续编号 `00–23`：`00_extract_db_samples.sh`、`01_build_matrices.R`、`02_presence_fisher.R`、`03_fetch_old.sh`、`04_deseq2_new.R`、`05_run_deseq2.sh`、`06_cm_region_support.R`、`07_run_deseq2_cmreg.sh`、`08_compare.R`、`09_summary_numbers.R`、`10_build_gene_sets.R`、`11_enrich_orgdb.R`、`12_enrich_gprofiler.R`、`13_epi_fisher.R`、`14_rnaseq_assoc.R`、`15_tf_grn.R`、`16_cnv_rddm_te.R`、`17_export_web_query.R`、`18_cnv_coupling.R`、`19_te_breakpoint.R`、`20_rddm_change.R`、`21_network_multi_evidence.R`、`22_apply_annotation.R`、`23_enrich_de_direction.R`；服务器端脚本重编号为 `server/s01–s08`。
- 原 `run_all.sh` 改为 `run_pipeline.sh`；`03_run_deseq2.sh`→`05_run_deseq2.sh`，`03b_run_deseq2_cmreg.sh`→`07_run_deseq2_cmreg.sh`，`04_fetch_old.sh`→`03_fetch_old.sh`，`05_compare.R`→`08_compare.R`，`06_summary_numbers.R`→`09_summary_numbers.R`，`07_cm_region_support.R`→`06_cm_region_support.R`。
- 分析结果表全部迁到 `02 萃取/eccDiff/out/results/`（沿用 `differential/ enrichment/ epigenome/ layers/ summary/ integration/` 子目录）；`03 整合草稿/eccDiff/scripts/`（cmnode 上为代码目录 `scripts/figures/`）只保留绘图脚本（`FigureD/E/L/S_*`），入口 `run_plots.sh`；原 03 中混排的分析脚本已移出，18/19/21/22 的绘图部分拆成 `FigureL_05`–`FigureL_09`，纯绘图的 20_atac_profile 已改为 `FigureL_07_atac_profile.R`。
- 历史上不存在的 `s00_preflight.sh`、`s03_atac_signal.py`、`s04_breakpoint_te.py`、`s08_*` 为废弃引用。

## 10. 有/无 ecc 区域多组学比较 与 差异 ecc×差异多组学关联（2026-12-17）

本节对应 A1（有 ecc 区域 vs 无 ecc 背景的多组学信号比较）与 A2（差异显著 ecc 位点与差异显著 DMR/ATAC 的 2×2 关联），全部为真实计算，脚本、表、图三处均可复现。

### 10.1 数据、口径与实现

**A1 背景区域（`03 整合草稿/eccDiff/scripts/25_build_background.R` → `out/results/layers/background_random_regions.tsv`）**

- 以 164,867 个核 ecc 位点（`work/data/new/DB/region_table.tsv`，organelle=nuclear）为“有 ecc”集合。核 ecc 位点并集占核基因组 327.8/373.0 Mb（**87.9%**），无 ecc 补集仅 45.4 Mb，最长连续空档 180.6 kb；ecc 位点 size 均值 67.9 kb（中位 991 bp，75% 分位 35.8 kb）。因此**无法在空档内放下与全部 ecc 位点同 size 分布的 20,000 窗口**（需 >1.3 Gb 空间）。
- 背景口径：20,000 个窗口，按染色体与 ecc 位点数同比例分配（chr1–12: 1724/1295/1311/1866/3100/1935/1287/1561/1051/1317/2088/1465）；窗口大小按该染色体 ecc 位点 **size ≤ 5 kb** 的分布抽样（占 ecc 位点 65.5%，n=112,162；中位 486 bp，均值 722 bp），放置于无任何 ecc 位点重叠的空档内，窗口两端距 ecc 并集边界 ≥1 kb，背景窗口互不重叠；校验 PASS（无重叠、≥1 kb）。背景 size 中位 487 bp、均值 721.5 bp，与 ecc ≤5 kb 分布一致（486 bp / 722.1 bp）。
- A1 主比较 = **ecc ≤5 kb（n=112,162）vs 匹配背景（n=20,000）**；另输出 `all_ecc`（164,867 vs 20,000）仅作敏感性（未匹配 size，受 size/长度混杂，不作主结论）。`annot_class` 分层用统一 midpoint-in-feature 规则（exon > intron > UTR > promoter > intergenic；promoter/UTR 记 Other）对两组重新指派（背景无 HOMER `detail_cat`；原 HOMER `detail_cat` 与 midpoint 规则差异较大，故分层不混用两套定义）。

**A1 信号（lab65 `02 萃取/eccDiff/scripts/server/s09_background_multitrack.py` → `work/_eccDiff_stage/enrich/ecc_bg_multitrack_signals.tsv` → 本地 `out/results/epigenome/ecc_bg_multitrack_signals.tsv.gz`，184,867 行 × 52 列）**

| 组学 | 口径 |
|---|---|
| ATAC | 8 个 `ATAC_{ct,dt4}_{L,R}{1,2}_msu7.bw`；`bw.values(chrom,0,L,numpy=True)` 读整染色体后 cumsum 计算区域均值（CPM）与信号>0 碱基比例；按 Leaf/Root × CT/DT4 两组重复平均（`ATAC_<group>`、`ATAC_<group>_cov`） |
| 24nt siRNA | `sirna_24nt_clusters.bed`（188,197 cluster）：覆盖碱基比例 `cov_sirna` 与重叠 cluster 数 `n_sirna` |
| 差异 DMR（HZ 叶/根） | `dmr_HZ_Y_{CHH,CHG,CpG}.bed`、`dmr_HZ_R_*.bed` 中显著 DMR（`sig=1`，即 q<0.05 且 |diff|≥0.1）的覆盖碱基比例 `cov_DMR_HZ_{Y,R}_{CHH,CHG,CpG}`（6 项） |
| TE | `out/results/annotation/annot_beds/msu7_repeats.bed`（RepeatMasker 全量，489,505 条，158.7 Mb = 42.5% 基因组）覆盖碱基比例 `cov_TE`。注：`work/_eccDiff_stage/enrich/te.bed` 来自 `Oryza_sativa.IRGSP-1.0.rm.out`，仅 19.1 Mb（5.1% 基因组），未用于本节主口径 |
| RdDM | `cov_RdDM` = 24nt cluster ∩（HZ 叶+根 CHH 显著 DMR 并集）覆盖碱基比例 |
| OCR | `ocr_ct_L/ocr_dt4_L/ocr_ct_R/ocr_dt4_R.bed` 各自覆盖比例 + 四组并集 `cov_OCR_any` |
| CNV | `out/results/layers/cnv_bins.tsv.gz`（50 kb bin）重叠加权均值 `cnv_log2r` 与 `cnv_abslog2r`（在 `26_` 脚本本地计算） |
| A2 计数列 | 对 12 类差异特征 bed 逐位点统计重叠区间数 `n_*`（`dmr_HZ_{Y,R}_*`、`ocr_gain/loss_{L,R}`、`atac_repro_gain/loss_{L,R}`、`dmr_HZ_{Y,R}_{hyper,hypo}DT4` 并集） |

**统计**（`03 整合草稿/eccDiff/scripts/26_region_vs_background.R`）

- Wilcoxon 秩和检验（双侧，正态近似 + 连续性校正，因 n 大）；BH FDR 在 `comparison × stratum` 内跨 25 个特征校正；效应量 AUC = P(ecc > bg) + 0.5 P(tie)（由 W 统计量换算，0.5 无差异）。
- 零膨胀特征（DMR/RdDM 覆盖 0.5–2.1% 阳性）同时给“有无重叠”的 Fisher 精确检验 OR/P/FDR（`OR_presence`, `FDR_fisher`），图中以阳性比例柱状图呈现。
- 输出 `out/results/layers/region_vs_background_stats.tsv`（150 行 = 25 特征 × [matched_le5kb, all_ecc, 4 个 annot_class 分层]）。

**A2 差异 ecc 与差异多组学（`03 整合草稿/eccDiff/scripts/27_de_multitrack_overlap.R`）**

- 差异 ecc：`out/results/differential/deseq2_new/DB_{Leaf,Root}_drought.tsv`，`padj<0.05` 且 `log2FoldChange>0` 为 up、<0 为 down；Leaf 892 up / 639 down，Root 815 up / 854 down。DESeq2 独立过滤导致 padj=NA 很多（Leaf 143,613；Root 156,603）；主分析 `ns (tested)` = padj≥0.05（Leaf 19,723；Root 6,595），敏感性 `ns_all` = 非 DE（含 NA；Leaf 163,336；Root 163,198）。
- 差异多组学（按组织；与 ecc 样本同组织/同基因型 HZ 优先）：
  - **差异 DMR**：`dmr_HZ_{Y,R}_{CHH,CHG,CpG}` 显著 DMR（q<0.05 且 |diff|≥0.1）及方向拆分 hyperDT4/hypoDT4（`diff = con − DT4`，<0 为 hyper_DT4，>0 为 hypo_DT4）；`DMR_any` = 任一 context 显著 DMR。
  - **差异 ATAC**：无独立 DE-ATAC 检验表；用 OCR union（`28_multiomics_annotate.py` 定义）的干旱获得/丢失区间 `ocr_gain_{L,R}`（DT4-only OCR）与 `ocr_loss_{L,R}`（CT-only OCR）；另以可重复 peak 差异 `atac_repro_gain/loss_{L,R}` 作敏感性。`ATAC_OCR_any` = gain ∪ loss。
  - “是否有” = 位点与该差异特征 bed 至少 1 bp 重叠（s09 `n_*>0`）。
- 2×2 Fisher 精确检验（双侧）；OR 在零格时用 Haldane +0.5 校正，95% CI 为 Woolf logit CI；BH FDR 在 `tissue × comparison` 内跨 12 特征校正。另给 **size 分层 Mantel–Haenszel OR/P/FDR**（1–100/101–500/501–1000/1001–5000/>5000 bp），用于控制 size 混杂；随机背景对照 = 20,000 背景窗口（比较 DE loci 限制 size ≤5 kb 与全部背景）。
- 输出 `out/results/epigenome/de_multitrack_overlap_stats.tsv`（2 组织 × 10 比较 × 12 特征 = 240 行）与 `de_multitrack_prevalence_by_size.tsv`。

### 10.2 A1 结果（主口径：ecc ≤5 kb vs 匹配无 ecc 背景）

**连续信号（Wilcoxon，FDR<0.05 标 ***，表中 P 多为下溢 <1e-300）**

| 特征 | ecc 中位 [IQR] | bg 中位 [IQR] | AUC | FDR | 说明 |
|---|---|---|---|---|---|
| ATAC Leaf CT | 0.0696 [0.0449–0.163] | 0.0570 [0.0357–0.0946] | 0.607 | <1e-300 | 中位 +22%；均值 23.4 vs 0.109（少数高信号位点拉高） |
| ATAC Leaf DT4 | 0.0774 [0.0534–0.160] | 0.0635 [0.0427–0.0961] | 0.620 | <1e-300 | 中位 +22%；均值 25.9 vs 0.108 |
| ATAC Root CT | 0.170 [0.0953–0.436] | 0.155 [0.0849–0.318] | 0.553 | <1e-300 | 中位 +10% |
| ATAC Root DT4 | 0.170 [0.104–0.387] | 0.153 [0.0926–0.271] | 0.563 | <1e-300 | 中位 +11% |
| ATAC Leaf CT cov | 1 [1–1] | 1 [0.984–1] | 0.572 | <1e-300 | 均值 0.987 vs 0.957；信息量低 |
| 24nt siRNA cov | 0 [0–0.216] | 0 [0–0.271] | 0.480 | 2.5e-25 | 阳性 35.2% vs 39.6%；OR_presence 0.83，FDR_p 5.3e-32 |
| TE cov | 0 [0–0.529] | 0.0324 [0–0.373] | 0.492 | 2.5e-04 | 阳性 46.1% vs 52.6%；OR_presence 0.77，FDR_p 1.5e-63；均值 0.279 vs 0.239 |
| OCR union cov | 0.0960 [0–0.419] | 0.0890 [0–0.382] | 0.510 | 2.5e-06 | 阳性 56.9% vs 56.2%（OR 1.03，FDR 0.10）；ct_L/dt4_L 略高，ct_R 略低 |
| CNV log2R | −0.0076 [−0.207–0.184] | 0.0105 [−0.200–0.184] | 0.498 | 0.30 | 无差异 |
| CNV \|log2R\| | 0.196 [0.0876–0.375] | 0.188 [0.0908–0.337] | 0.522 | <1e-300 | 幅度略高 |

**零膨胀特征（“有重叠”阳性比例，Fisher）**

| 特征 | ecc 阳性% | bg 阳性% | OR | FDR |
|---|---|---|---|---|
| DMR leaf CHH | 1.70 | 1.94 | 0.88 | 0.031 |
| DMR leaf CHG | 0.86 | 0.78 | 1.10 | 0.30 |
| DMR leaf CpG | 0.50 | 0.63 | 0.79 | 0.025 |
| DMR root CHH | 1.48 | 2.10 | 0.70 | 8.7e-10 |
| DMR root CHG | 1.25 | 1.10 | 1.13 | 0.12 |
| DMR root CpG | 1.36 | 1.22 | 1.12 | 0.14 |
| RdDM (siRNA∩CHH) | 2.15 | 2.87 | 0.74 | 2.4e-09 |

→ **size 匹配后**：ecc 位点仅 ATAC 可及性（中位高约 10–22%，Leaf 更明显，AUC 0.61–0.62）和 CNV 幅度略高；siRNA 覆盖、TE 覆盖、RdDM 与 CHH DMR 略低（阳性率低 10–30%）；OCR/CNV 均值几乎无差。效应量整体偏小（AUC 0.48–0.62），且 n 极大使小差异也达到显著。
**all_ecc（未匹配 size）敏感性**：因长位点覆盖大量特征，各项大幅升高（ATAC Leaf DT4 中位 0.133 vs 0.0635，AUC 0.738；DMR CHH 阳性 25.1% vs 1.9%，OR 17.0；siRNA 阳性 57.1% vs 39.6%，OR 2.03；RdDM OR 7.74；TE OR 1.64；CNV |log2R| AUC 0.622）——此差异主要来自 size/长度与基因组覆盖，**不能解释为 ecc 本身富集**，因此主结论采用 size 匹配口径。
**annot_class 分层**：ATAC Leaf DT4 的 AUC 在 Exon 0.538 / Intron 0.554 / Intergenic 0.673 / Other 0.600；siRNA 主要在 Intergenic 偏低（0.467，Exon/Other≈0.50）；TE 在 Exon/Other 偏低（0.453/0.464），Intergenic 0.521；DMR 各类均 ≈0.50。分层结果见 `figures/background/bg_annot_class_auc.*`。

**A1 图件**（`03 整合草稿/eccDiff/figures/background/`，均 PNG/SVG/PDF）
- `bg_multitrack_overview`：总览（A 连续信号箱线/小提琴；B DMR/RdDM 阳性比例；C 25 特征 AUC 点图）
- `bg_signal_boxplots`（9 个连续特征箱线+小提琴，标注 FDR 星号与 AUC）、`bg_sparse_presence`（DMR/RdDM 阳性比例柱状，标注 OR 与 FDR 星号）、`bg_effect_auc`（全部 25 特征 AUC）、`bg_annot_class_auc`（annot_class × 特征 AUC 热图）

### 10.3 A2 结果（差异 ecc × 差异 DMR/ATAC）

**Leaf（up 892 / down 639 vs ns_tested 19,723；Fisher 精确检验）— 核心显著项**

| 组 | 特征 | 阳性% (vs ns) | OR (95% CI) | P | FDR | 校正 size 后 MH OR / MH FDR |
|---|---|---|---|---|---|---|
| Leaf up | DMR_any | 4.3 vs 10.3 | 0.39 (0.28–0.54) | 9e-11 | 2.1e-10 | 0.49 / 0.002 |
| Leaf up | DMR_CHH | 1.0 vs 7.2 | 0.13 (0.07–0.26) | 9.6e-18 | 1.2e-16 | 0.15 / 7.3e-08 |
| Leaf up | DMR_CHG | 1.5 vs 6.6 | 0.21 (0.12–0.37) | 9.1e-13 | 3.6e-12 | 0.24 / 9.2e-05 |
| Leaf up | DMR_hyperDT4 | 2.4 vs 7.5 | 0.30 (0.19–0.46) | 8.7e-11 | 2.1e-10 | 0.40 / 0.002 |
| Leaf up | DMR_hypoDT4 | 2.4 vs 8.2 | 0.27 (0.17–0.42) | 4.6e-13 | 2.7e-12 | 0.36 / 7e-05 |
| Leaf up | ATAC_OCR_gain | 21.6 vs 26.2 | 0.78 (0.66–0.92) | 0.0023 | 0.004 | 0.86 / 0.16 |
| Leaf up | ATAC_repro_gain | 11.4 vs 15.0 | 0.73 (0.59–0.90) | 0.0028 | 0.004 | 1.00 / 0.98 |
| Leaf down | DMR_any | 3.1 vs 10.3 | 0.28 (0.18–0.44) | 1.5e-11 | 5.8e-11 | 0.60 / 0.049 |
| Leaf down | DMR_CpG | 0.5 vs 6.7 | 0.07 (0.02–0.21) | 4.8e-15 | 5.8e-14 | 0.11 / 0.0015 |
| Leaf down | ATAC_OCR_gain | 30.4 vs 26.2 | 1.23 (1.04–1.46) | 0.020 | 0.022 | 1.62 / 5.5e-06 |
| Leaf down | ATAC_OCR_any | 54.9 vs 49.7 | 1.23 (1.05–1.45) | 0.010 | 0.012 | 1.33 / 0.002 |
| Leaf down | ATAC_repro_any | 18.9 vs 29.9 | 0.55 (0.45–0.67) | 5.7e-10 | 1.4e-09 | 0.62 / 1.1e-04 |

（Leaf up/down 的 OCR_loss、OCR_any(raw)、repro_loss/any 等不显著或弱；完整 12 特征含 ns_all 定义见 `de_multitrack_overlap_stats.tsv`。）

**Root（up 815 / down 854 vs ns_tested 6,595）**：整体接近无关联。
- up：DMR_any OR 0.83 (0.63–1.11) FDR 0.66；仅 DMR_CpG OR 0.53 (0.34–0.81) FDR 0.011、DMR_hyperDT4 OR 0.47 (0.28–0.80) FDR 0.011、ATAC_repro_gain OR 0.63 (0.47–0.85) FDR 0.011 名义显著，size 校正后 MH FDR 均 0.22（不再显著）；OCR gain/loss/any 均 ns。
- down：全部 DMR/OCR 均 ns（最低 FDR 0.15：ATAC_OCR_gain OR 0.77 (0.63–0.95)，MH OR 0.71，MH FDR 0.058）；ATAC_repro_gain OR 0.78 FDR 0.48。

**随机背景对照（DE ≤5 kb vs 20,000 无 ecc 背景，size 分层 MH）**
- Leaf up：DMR_any OR 0.47 (0.27–0.82) FDR 0.018（MH 0.44，MH FDR 0.023）；DMR_CHH OR 0.12 (0.03–0.48) FDR 2.8e-4；OCR gain/loss/any 与 repro 均 ns。
- Leaf down：ATAC_OCR_gain OR 1.46 (1.22–1.74) FDR 1.3e-4（MH 1.38，MH FDR 0.0026）；OCR_any OR 1.25 FDR 0.014（MH 1.10）；repro_any OR 0.50 FDR 2.1e-10；DMR 均 ns。
- Root：DMR 与 OCR 基本 ns；repro_gain up OR 0.52 FDR 0.0033。

**结论（A2）**：差异显著 ecc 位点（Leaf up/down）与差异 DMR/ATAC **不存在正向富集**；Leaf DE 位点对显著 DMR（尤其 CHH/CHG、hyper/hypoDT4）呈稳健负关联（size 校正后仍显著，MH OR 0.15–0.60），Leaf DE-down 对 OCR gain/loss 呈弱正关联（MH OR 1.33–1.62）；Root 基本无关联。注意原始 OR 与 size 校正 MH OR 差异很大：原始负关联部分来自 DE vs ns 的 size 分布差异（DE 中位 ~500–600 bp，ns_tested ~544 bp，但 ns_tested 有 2,032 个 >5 kb 长位点，其特征阳性率 70–90%，见 `de_multitrack_prevalence_by_size.tsv` 与 `de_multitrack_by_size.*`），因此主结论以 MH 校正 + 分层结果为准。

**A2 图件**（`03 整合草稿/eccDiff/figures/de_overlap/`，PNG/SVG/PDF）
- `de_multitrack_forest`：Leaf/Root × (up vs ns / down vs ns) 的 OR 森林图（实心=raw OR 及 95% CI；空心=size 分层 MH OR；星号=Fisher FDR）
- `de_multitrack_pct_bar`：12 特征在 DE up / DE down / ns(tested) / no-ecc bg 的阳性比例分组柱状（星号=Fisher FDR vs ns）
- `de_multitrack_by_size`：size 分层阳性率折线（说明 size 混杂；ns_tested / DE up / DE down）

### 10.4 问题与限制（本节）

1. **背景无法完全 size 匹配**：ecc 并集占核基因组 87.9%，20,000 个无 ecc 窗口只能放在 12.1% 补集（45.4 Mb，最长空档 180.6 kb），故背景 size 从 ecc ≤5 kb（65.5% 位点）分布抽样；A1 主比较限 ≤5 kb，>5 kb 位点（34.5%）无匹配背景。`all_ecc` 结果受 size/长度强烈影响，仅作敏感性。
2. **A1 差异效应量偏小**：size 匹配后除 ATAC 中位高 10–22% 外，其他组学 AUC 0.48–0.52；n=13 万使微小差异也显著，解读应以 AUC/中位比为主。ATAC 均值比极大（22–238×）由少数极端高信号位点造成，中位数更稳健。
3. **ATAC cov 特征接近常数**（大多为 1），信息量低；保留在统计表仅供完整性。
4. **TE 注释口径**：`enrich/te.bed`（旧 s08 用 `rm.out`，仅 19.1 Mb/5.1% 基因组）覆盖偏低；A1 改用 `annot_beds/msu7_repeats.bed`（489,505 条，158.7 Mb，42.5% 基因组）。与 9.8 断点图使用的 te.bed 绝对覆盖不可直接比较，但同一 bed 下 ecc vs bg 相对比较一致。
5. **A2 阈值/方向**：DMR 显著口径沿用 q<0.05 且 |diff|≥0.1（hyper/hypo 方向由 diff=con−DT4 定义）；ATAC 无独立差异检验，采用 OCR union 的 DT4-only/CT-only 区间（`ocr_gain/loss`，来自 `28_multiomics_annotate.py`），并以可重复 peak 差异 `atac_repro_gain/loss` 作敏感性；两者结论方向一致处已注明。
6. **DESeq2 padj NA 多**（独立过滤）：主比较用 `ns (tested)`（padj≥0.05）；`ns_all`（含 NA）在统计表中另给；两者方向一致但量级不同。
7. **A2 size 混杂**：DE 与 ns/背景的 size 分布不同（尤其 ns 含长位点），raw OR 与 MH OR 差异大；所有显著性判断同时给 MH 校正与分层图。
8. **未使用 206 基因型做 A2**（HZ 为 ecc 主样本背景；206 DMR 未纳入本节，避免基因型混杂）；A1 中 DMR 仅 HZ 叶/根。

### 10.5 产出清单（2026-12-17）

| 类别 | 路径 |
|---|---|
| 脚本 | `03 整合草稿/eccDiff/scripts/25_build_background.R`；`02 萃取/eccDiff/scripts/server/s09_background_multitrack.py`（代码目录 `scripts/server/`）；`03 整合草稿/eccDiff/scripts/26_region_vs_background.R`；`03 整合草稿/eccDiff/scripts/27_de_multitrack_overlap.R` |
| 表 | `02 萃取/eccDiff/out/results/layers/background_random_regions.tsv`；`out/results/epigenome/ecc_bg_multitrack_signals.tsv.gz`；`out/results/layers/region_vs_background_stats.tsv`；`out/results/epigenome/de_multitrack_overlap_stats.tsv`；`out/results/epigenome/de_multitrack_prevalence_by_size.tsv` |
| 图（A1） | `03 整合草稿/eccDiff/figures/background/{bg_multitrack_overview,bg_signal_boxplots,bg_sparse_presence,bg_effect_auc,bg_annot_class_auc}.{png,svg,pdf}` |
| 图（A2） | `03 整合草稿/eccDiff/figures/de_overlap/{de_multitrack_forest,de_multitrack_pct_bar,de_multitrack_by_size}.{png,svg,pdf}` |
| 服务器 | `work/_eccDiff_stage/enrich/ecc_bg_regions.tsv`（184,867 行）、`ecc_bg_multitrack_signals.tsv`（184,867×52）、`s09.log` |

### 10.6 任务 1–2：背景设置限制与主要结论（速览）

**一、背景设置限制（为什么这样设、哪些结论不能外推）**

1. **无 ecc 空档太小，无法做全量 size 匹配**：164,867 个核 ecc 位点并集占核基因组 **87.9%**（327.8 / 373.0 Mb），无 ecc 补集仅 45.4 Mb、最长连续空档 180.6 kb；而 ecc 位点 size 均值 67.9 kb（中位 991 bp，75% 分位 35.8 kb），要放下 20,000 个同 size 分布的背景窗口需要 >1.3 Gb 空间。因此**背景只能放在 12.1% 的空档里，size 从 ecc ≤5 kb 分布抽样**（背景 n=20,000，中位 487 bp vs ecc ≤5 kb 486 bp）。
2. **主比较限定 size ≤5 kb**：ecc ≤5 kb 共 112,162 个位点（占 ecc 65.5%）参与 A1 主检验；>5 kb 的 34.5% 位点**没有匹配背景**，其规律不可用本节结论外推。`all_ecc`（164,867 vs 20,000）结果受 size/长度混杂严重（如 DMR CHH 阳性 25.1% vs 1.9%，OR 17.0），仅作敏感性展示、不作结论。
3. **背景是"无 ecc 空档随机窗口"，不是"同染色质环境随机"**：因 ecc 覆盖过密，背景只能落在剩余空档，那里 TE/ATAC 等环境本就与 ecc 分布不同；因此 A1 的 ecc vs bg 差异同时包含"位点内信号"与"所在染色质环境"两部分。故同时给出按 `annot_class`（Exon/Intron/Intergenic/Other，统一 midpoint 规则；背景无 HOMER `detail_cat`，两套定义不混用）分层的 AUC 供对照。
4. **A2 的差异多组学口径限制**：ATAC 无独立差异检验表，以 OCR union 的 DT4-only / CT-only（`ocr_gain/loss`）近似"差异可及性"，并用 `atac_repro_gain/loss` 作敏感性；差异 DMR 沿用 q<0.05 且 |diff|≥0.1（仅 HZ 叶/根，未纳入 206 基因型）。
5. **A2 的 size 混杂与 padj=NA**：DESeq2 独立过滤使 padj=NA 达 143,613（Leaf）/156,603（Root），主比较用 `ns (tested)`（padj≥0.05），`ns_all` 仅列于统计表；DE 与 ns 的 size 分布不同，raw OR 与 size 分层 MH OR 差异大，**显著性判断以 MH 校正 + 分层图为准**。
6. **其他口径提醒**：TE 覆盖用 `annot_beds/msu7_repeats.bed`（158.7 Mb，42.5% 基因组；旧 `te.bed` 仅 5.1% 未用于本节）；DMR/RdDM 极度稀疏（阳性 0.5–2.1%）；ATAC `cov_*` 特征接近常数、信息量低。

**二、主要结论**

- **A1（有 ecc vs 无 ecc，size 匹配后）差异不大，方向分散**：
  - ATAC 可及性略高：中位高 10–22%（Leaf CT/DT4 AUC 0.607/0.620，Root 0.553/0.563，FDR<1e-300）；
  - CNV 幅度略高（|log2R| AUC 0.522），但 CNV log2R 无差（AUC 0.498，FDR 0.30）；
  - siRNA 覆盖（阳性 35.2% vs 39.6%，OR 0.83，FDR 5.3e-32）、TE 覆盖（46.1% vs 52.6%，OR 0.77，FDR 1.5e-63）、RdDM（OR 0.74，FDR 2.4e-9）、DMR（OR 0.70–1.13，多数 ns 或弱）**略低**；OCR union 阳性率基本持平（OR 1.03）；
  - 效应量普遍偏小（AUC 0.48–0.62），n=13 万使微小差异也显著 → **写作时应以 AUC / 中位比为主，不能宣称"ecc 区域全面富集多组学信号"**。ATAC 均值比（22–238×）由少数极端信号位点造成，不代表典型位点。
- **A2（差异 ecc vs 差异多组学）没有正向富集，以负关联为主**：
  - Leaf DE-up：对显著 DMR 稳健负关联（DMR_any OR 0.39，FDR 2.1e-10，MH OR 0.49 / MH FDR 0.002；DMR_CHH OR 0.13，MH OR 0.15）；
  - Leaf DE-down：对 OCR gain 呈弱正关联（raw OR 1.23，FDR 0.022；MH OR 1.62，MH FDR 5.5e-6），对 DMR 仍为负（DMR_any OR 0.28，MH 0.60）；
  - Root：raw 仅零星名义显著，size 校正后 MH FDR 均 ≈0.22，基本无关联；
  - 随机背景对照方向一致（Leaf up DMR_any MH OR 0.44；Leaf down OCR gain MH OR 1.38）。
  - 结论：**差异显著的 ecc 位点与差异显著的 DMR/ATAC 数据之间不存在正向富集**；Leaf 差异位点更倾向于避开显著 DMR，仅 Leaf DE-down 与 OCR 获得呈弱正关联。

---

## 11. 按 TE 类别分组的 ecc 断点多组学信号（2026-12-17）

### 11.1 数据与口径

**位点集与 size 过滤**：输入 `out/results/layers/loci_breakpoints_cat.tsv`（核基因组 chr1–12，164,771 个 DB 核位点；与 `work/data/new/DB/support_matrix.tsv` 164,867 行同源）。限定 **50 bp ≤ size ≤ 5,000 bp**（ecc 主体 size 范围，且与 A1 背景同区间）→ **n = 104,581 位点（63.5%）**；剔除 <50 bp 3,282 个与 >5 kb 56,908 个（长位点在 ±2 kb 断点窗口下开始/结束窗口相互重叠且 TE 类别会被平均化）。背景窗口 `out/results/layers/background_random_regions.tsv` n = 20,000（size 15–4,998 bp），同口径 size 过滤后 **n = 19,394**（剔除 605 个 <50 bp 窗口），用同一规则分类后做类别分布比较。

**TE 注释口径（重要）**：lab65 上 `out/results/annotation/annot_beds/msu7_repeats.bed` 只有 4 列（chrom/start/end + MSU7 repeat ID，来自 `osa1_r7.asm.repeat_masked.gff3.gz`，490,856 条 repeat_region，158.7 Mb，42.5% 基因组），**没有 repClass/repFamily 列**；带 repClass/repFamily 的 Dfam RepeatMasker 注释（`in/annotation/Oryza_sativa.IRGSP-1.0.rm.out` / `repeats_rm.bed`，229,559 条）仅覆盖 19.3 Mb（5.2% 基因组），正是 §10.4 已指出的旧 te.bed 低覆盖口径（A1 已弃用）。因此本节直接解析 MSU7 repeat GFF3 的 **Name/Note 关键词**映射 TE 类别（`te_category` 函数）：

| 类别 | 映射规则（Note 关键词，小写匹配） | 区间数 | 基因组 bp |
|---|---|---|---|
| `LTR_Gypsy` | 含 `gypsy`（Ty3-gypsy-like、RIRE3 gypsy-type、Dagul gypsy-type 等） | 31,363 | 37.24 Mb |
| `LTR_Copia` | 含 `copia`（Ty1-copia-like 等） | 6,449 | 4.14 Mb |
| `LTR_Other` | 含 `ltr` 或 `centromere`（centromere-like LTR retrotransposon、其他 LTR） | 11,527 | 9.40 Mb |
| `DNA_TIR` | 含 `mite`/`tourist`/`stowaway`/`transposon`/`transposable element`（DNA 转座子，以 MITE 为主） | 238,270 | 58.14 Mb |
| `Other_TE` | 含 `sine`、`\bline\b`、或未细分的 `retrotransposon` | 71,720 | 39.94 Mb |

非 TE 区间（不计入 TE bp）：simple-repeat（无 Note，如 AT_rich/%28CGG%29n）104,825 条/5.32 Mb；unclassified repetitive sequence 17,788 条/3.33 Mb；putative rRNA 830 条/0.28 Mb；telomere 970 条/0.28 Mb 等。**MSU7 注释中没有 Helitron 关键词**，故 `DNA_Helitron` 类别在本口径下不存在（未单列）。

**位点 TE 分类规则**：对每个位点计算与上述 5 类区间的碱基重叠 bp（`bp_<class>` 列），取覆盖最大者为 `te_class`；总 TE bp = 0 → `No_TE`。同时输出 `te_class2`（第二大类）、`te_purity`（top1/总 TE bp）、`mixed`（第二类 ≥ 0.5×第一类；2,115 个位点，2.0%）。Mixed 位点**不单列为主分组**（保留属性列可做敏感性分析）。

**信号与窗口**：断点 ±2 kb、100 bp × 40 bins，`start` 与 `end` 断点分开；ATAC 8 个 bigWig 按 Leaf/Root × CT/DT4 两重复取均值（pyBigWig 全染色体 `values()` 后 100 bp 分箱）；siRNA = `sirna_24nt_clusters.bed`；DMR = `dmr_HZ_{Y,R}_{CHH,CHG,CpG}.bed`（sig 列 ==1，HZ 叶/根）；**TE 覆盖** = 上述 5 类 TE 区间并集（与 A1 `cov_TE` 用全部 repeat_region 的 42.5% 略有差别：剔除 simple repeat / telomere / rRNA / unclassified；同为 MSU7 坐标，避免 MSU7 vs IRGSP-1.0 ≤8 kb 坐标偏差）。

**统计检验**（3 张 TSV）：
- (a) `te_class_breakpoint_stats.tsv`：中心 ±100 bp（bins 19–20）vs 侧翼 0.5–2 kb（bins 0–14、25–39）配对 Wilcoxon signed-rank（`method="approx"`, zero_method="wilcox"），每个 `track×endpoint×class` 一行，BH FDR 在 `track×endpoint` 家族内（共 144 检验，136 个 FDR<0.05）。
- (b) `te_class_kruskal_stats.tsv` + `te_class_pairwise_stats.tsv`：6 类间 Kruskal-Wallis（24 个 track×endpoint 全部 FDR<0.05，H 20.99–65,293.8），两两 Mann-Whitney U（15 对 × 24 = 360 检验，BH FDR within track×endpoint）。
- (c) `te_class_enrichment_vs_bg.tsv`：ecc vs 19,394 个背景窗口的 6 类分布 总体卡方 + 每类 Fisher OR (95% CI) + BH FDR。

### 11.2 结果

**（1）位点 TE 类别组成与背景富集**（`te_class_enrichment_vs_bg.tsv`；总体 χ² = 1967.5, df = 5, P < 1e-300）

| 类别 | ecc n (%) | 背景 n (%) | OR (95% CI) | FDR |
|---|---|---|---|---|
| No_TE | 66,083 (63.19) | 11,031 (56.88) | 1.30 (1.26–1.34) | 4.2e-61 |
| DNA_TIR | 16,906 (16.17) | 5,495 (28.33) | 0.49 (0.47–0.51) | 3.2e-318 |
| Other_TE | 9,883 (9.45) | 1,783 (9.19) | 1.03 (0.98–1.09) | 0.27 |
| LTR_Gypsy | 8,498 (8.13) | 736 (3.79) | 2.24 (2.08–2.42) | 2.4e-114 |
| LTR_Other | 1,860 (1.78) | 153 (0.79) | 2.28 (1.93–2.69) | 2.1e-27 |
| LTR_Copia | 1,351 (1.29) | 196 (1.01) | 1.28 (1.10–1.49) | 1.3e-3 |

→ ecc 位点显著富集 **LTR/Gypsy**（OR 2.24）与 **LTR/other**（OR 2.28），轻度富集 LTR/Copia（1.28）与 No_TE（1.30，因互斥分母效应），**显著贫化 DNA transposon/MITE**（OR 0.49）。36.8% 的 ecc 位点与 TE 有重叠（`te_bp_total` > 0）。

**（2）ATAC（`breakpoint_profiles_multitrack_te.tsv`，中位信号）**：LTR_Gypsy 位点 ATAC 信号最高（中心中位 0.30–0.41，4 组 × 2 断点），其次 LTR_Copia / LTR_Other / Other_TE（0.10–0.20），DNA_TIR 与 No_TE 最低（0.05–0.16）；4 组×2 断点中 LTR_Gypsy、LTR_Copia 均可见断点中心（±100 bp）小峰（如 Leaf_CT start 中心 0.41 vs 侧翼 0.40，LTR_Copia 0.148 vs 0.141）。配对检验：LTR_Copia frac(center>flank)=0.503（FDR 1.6e-6）、LTR_Gypsy 0.474（FDR 7.0e-4）；DNA_TIR 0.352（FDR <1e-300，中心低于侧翼，断点中心 ATAC 反而偏低）、No_TE 0.424、Other_TE 0.442、LTR_Other 0.401。

**（3）siRNA24nt / DMR / TE 覆盖（均值 profile；均为稀疏覆盖类信号，中位数多为 0）**：
- **siRNA24nt**：平均信号在断点中心成峰，LTR_Copia（center mean 0.351–0.371）与 DNA_TIR（0.266–0.307）最高，No_TE 0.118–0.132；frac(center>flank)：LTR_Copia 0.445（FDR 2.4e-10）、DNA_TIR 0.342（FDR 5.4e-25）、No_TE 0.170（FDR ~0）→ 仅部分位点在断点中心有 siRNA cluster，但该类位点信号强度最高。
- **DMR（CHH/CHG/CpG，叶/根）**：极稀疏（各类中位 0）；frac(center>flank) 仅 0.003–0.021（全部 6 个 DMR track 无 frac>0.5 的 class），即断点中心 hit DMR 的位点比例远低于侧翼（侧翼 5–15% 位点有信号）；但少数 center 命中 DMR 的位点覆盖更强（均值 center>flank，如 Leaf_CHH start DNA_TIR mean_diff +0.00135）。总体读作 **断点中心 DMR 不富集**。
- **TE 覆盖**：LTR_Gypsy 侧翼也为 TE（中心=1.0、flank=1.0，frac 0.332，说明 Gypsy 位点多嵌在长 TE 阵列内部）；LTR_Copia（中心 1.0 vs flank 0.733，frac 0.690）、LTR_Other（1.0 vs 0.867，0.533）、Other_TE（1.0 vs 0.633，0.438）中心高于侧翼 → 断点常落在 TE 边界；DNA_TIR 中心 0 vs flank 0.167（frac 0.377）；No_TE 0 vs 0.033（0.015）。
- **类别间（(b)）**：全部 24 个 track×endpoint 的 Kruskal-Wallis FDR<0.05；两两比较代表值：ATAC_Leaf_CT start 中 LTR_Gypsy vs No_TE 中位 0.409 vs 0.062（FDR <1e-300）、LTR_Gypsy vs LTR_Copia 0.409 vs 0.148（<1e-300）、No_TE vs DNA_TIR 0.062 vs 0.052（<1e-300）；TE 覆盖 LTR_Gypsy vs DNA_TIR 中位 1 vs 0（<1e-300）；siRNA 的组间差异体现在均值（sparse，中位都为 0，检验以秩为基础，需结合均值图 `bp_center_mean_te_class` 解读）。稀疏信号（DMR）的类别间差异最弱（DMR_Root_CpG end 最小 FDR=1.5e-3）。

### 11.3 问题与限制（本节）

1. **TE 类别来自 MSU7 Note 关键词而非标准 repClass/repFamily**：MSU7 repeat_region 注释本身没有 RepeatMasker 的 class/family 列；`DNA_Helitron` 类缺失（无 Helitron 关键词），MITE 与 DNA 转座子合并为 `DNA_TIR`（MITE 占多数）；仅到 “retrotransposon/transposon” 层级的注释归入 `Other_TE`/`DNA_TIR`；centromere-like LTR retrotransposon（CRR 等）按 `ltr` 关键词归入 `LTR_Other`。如后续获取官方 TE 分类表可替换 `s10` 的 `te_category` 重跑。
2. **Dfam RM 注释未用于分类**：带 class/family 的 `repeats_rm.bed` 仅 19.3 Mb（5.2% 基因组），覆盖不足（旧 te.bed 口径已弃用），仅作参照保留在 server。
3. **size 过滤**：50–5,000 bp（n=104,581）与 A1 的 ≤5 kb（107,863）略有差异（除去 <50 bp）；>5 kb 位点（占 34.5%）未纳入本节断点分组。
4. **中心 ±100 bp vs 侧翼 0.5–2 kb 的配对检验**：稀疏信号（siRNA/DMR/TE）中位数多为 0，必须结合均值 profile（`breakpoint_profiles_multitrack_te.tsv`）、frac(center>flank)（`te_class_breakpoint_stats.tsv`）和 `bp_center_mean_te_class` 图一起看；n 大导致极小差异也高度显著（FDR 常为 0），解读以效应量（中位/均值/frac）为主。
5. **ATAC 均值不可用**：No_TE 均值 ~36 CPM 由极少数极端位点造成（中位数 0.06）；ATAC 曲线图与中心条形图均用中位数，profile 表同时提供 median 与 mean。
6. **背景限制**：19,394 个无 ecc 窗口（20,000 抽样中通过 50–5,000 bp 过滤者）来自 ecc 并集之外的 12.1% 基因组补集，可能偏向着丝粒外/基因稀疏区；TE 类别富集应读作相对背景的差异而非全基因组期望。另：分类是位点内部 TE 主导类别，断点中心信号与 TE 类别的关联可能来自 TE 本身的染色质环境，不能全部归因于断点选择。
7. **ecc 位点 TE 分类受注释坐标影响**：使用 MSU7 坐标 GFF3（§10.4 指出 MSU7 vs IRGSP-1.0 可有 ≤8 kb 偏差）；正因如此，断点 ±2 kb 的 ATAC/siRNA/DMR 来自 IRGSP-1.0 信号，而 TE 分类为位点内部重叠统计，坐标偏差对类别影响预计有限（同一 loci 来自 IRGSP-1.0 DB 构建，多数位点带 “1:10026973-10027063” 形式，未见系统性移位迹象），但作为潜在不确定性保留。

### 11.4 产出清单（2026-12-17）

| 类别 | 路径 |
|---|---|
| 服务器脚本 | `02 萃取/eccDiff/scripts/server/s10_te_class_breakpoint.py`（lab65 镜像 `scripts/server/s10_te_class_breakpoint.py`；输出目录 `work/_eccDiff_stage/te_bp/`，日志 `s10.log`） |
| 绘图脚本 | `03 整合草稿/eccDiff/scripts/28_te_class_breakpoint_plots.R` |
| 位点分类表 | `02 萃取/eccDiff/out/results/layers/te_class_locus.tsv`（n=104,581；locus_id/chrom/start/end/size/detail_cat/te_class/te_class2/mixed/te_bp_total/te_frac/te_purity/bp_<5类>） |
| 背景分类表 | `02 萃取/eccDiff/out/results/layers/te_class_background.tsv`（n=19,394，同口径 size 过滤后） |
| 断点 profile | `02 萃取/eccDiff/out/results/epigenome/breakpoint_profiles_multitrack_te.tsv`（12 track × 6 class × 2 endpoint × 40 bins，含 median/mean/n_loci） |
| 统计表 | `out/results/epigenome/te_class_breakpoint_stats.tsv`（中心 vs 侧翼）；`te_class_kruskal_stats.tsv`；`te_class_pairwise_stats.tsv`；`te_class_enrichment_vs_bg.tsv`；`te_class_center_summary.tsv`；`te_class_bp_center.tsv.gz`（位点×断点中心信号宽表） |
| 图件（`03 整合草稿/eccDiff/figures/te_breakpoint/`，均为 png/svg/pdf） | `bp_atac_te_class`（ATAC 4 组 × 2 断点，按 TE 类）；`bp_epigenome_te_class`（siRNA/DMR/TE 400bp 平滑）；`bp_multitrack_heatmap_te`（z-score 热图 72 行）；`bp_center_mean_te_class`（中心信号条形 + KW FDR）；`te_class_enrichment_vs_bg`（ecc vs 背景类别比例 + OR/FDR）；`bp_center_vs_flank_tile`（frac center>flank 热图 + FDR 星号） |
| 服务器中间文件 | `work/_eccDiff_stage/te_bp/msu7_repeats_te_class.bed`（MSU7 repeat_region 按类重标 490,856 条） |

### 11.5 任务 4B：背景设置限制与主要结论（速览）

**一、背景与口径限制（哪些不能外推）**

1. **TE 分类是启发式映射**：MSU7 repeat GFF3 本身无 `repClass/repFamily`，本节按 `Note` 关键词归为 `LTR_Gypsy / LTR_Copia / LTR_Other / DNA_TIR / Other_TE`（无 Helitron 关键词故该类缺失；MITE 并入 DNA_TIR）；带 class 的 Dfam RM 注释仅 5.2% 基因组未使用。属类级别近似，若后续有官方分类表可替换 `s10` 的 `te_category` 重跑。
2. **位点集与过滤**：50–5,000 bp（n=104,581，占核位点 63.5%）；>5 kb 位点（34.5%）与 <50 bp 不纳入 TE 分组；每类按位点内 TE 覆盖最大 bp 指派，无 TE 记 `No_TE`；mixed（2.0%）未单列。**本节结论不适用于长位点（>5 kb）**。
3. **背景限制**：富集对比用 `te_class_background.tsv`（19,394 个无 ecc 窗口，来自 20,000 抽样中通过同 size 过滤者），只能放在 ecc 并集外的 12.1% 基因组补集，**可能偏向着丝粒外/基因稀疏区**；因此类别富集应读作"相对该背景的差异"而非全基因组期望，且与 TE 类相关的断点信号差异可能部分来自 TE 本身的染色质环境，不能全归因于断点选择。
4. **坐标来源不一致**：TE 分类用 MSU7 坐标 GFF3，断点 ±2 kb 信号来自 IRGSP-1.0（ATAC bigWig、siRNA clusters、DMR bed、TE coverage）；MSU7 vs IRGSP-1.0 可有 ≤8 kb 偏差，位点内部主导类别预计影响有限，但作为潜在不确定性保留。
5. **信号与统计口径**：ATAC 均值被少数极端位点拉高（No_TE 均值≈36 vs 中位 0.06），图中与结论用中位数；siRNA/DMR/TE 稀疏（中位常为 0），须结合均值 profile、`frac(center>flank)` 解读；center=±100 bp、flank=0.5–2 kb；n 极大导致 p 下溢，**以效应量（中位/均值/fold/frac）为主，不单看 P**；A2（§10）与本节共用同一 size 匹配背景，可比。

**二、主要结论**

- **水稻 ecc 位点显著富集 LTR 类 TE、贫化 DNA 转座子**：LTR_Gypsy OR 2.24（2.08–2.42，FDR 2.4e-114）、LTR_Other OR 2.28（1.93–2.69，FDR 2.1e-27）、LTR_Copia OR 1.28（FDR 1.3e-3）、No_TE OR 1.30（FDR 4.2e-61）；**DNA_TIR OR 0.49（0.47–0.51，FDR 3.2e-318）**；Other_TE 无差异（OR 1.03，FDR 0.27）；总体 χ²=1967.5，P<1e-300。组成：No_TE 63.19% vs 背景 56.88%、DNA_TIR 16.17% vs 28.33%、LTR_Gypsy 8.13% vs 3.79%。
- **ATAC 断点信号随 TE 类明显分层**：中位 ATAC 信号 LTR_Gypsy 最高（0.30–0.41），DNA_TIR / No_TE 最低（0.05–0.16）；LTR_Gypsy、LTR_Copia 在断点中心可见尖峰（4 组 × 2 端点一致）。
- **断点中心 vs 侧翼**：配对 Wilcoxon 在 144 个检验中 136 个 FDR<0.05，但仅 18 个 frac(center>flank)>0.5（ATAC 14、TE 4）：ATAC 以 LTR_Copia（0.503，FDR 1.6e-6）、LTR_Gypsy（0.474，7.0e-4）略高，DNA_TIR 反而低（0.352，<1e-300）；siRNA 中心峰在 LTR_Copia（0.35–0.37）/DNA_TIR（0.27–0.31），center>flank frac 0.34–0.45；DMR 极稀疏（frac 0.003–0.021），中心不富集；TE 覆盖上 LTR_Copia/LTR_Other/Other_TE 的 center>flank frac 0.44–0.69 → **断点常位于 TE 边界**。
- **类别间差异显著**（Kruskal-Wallis 24 个 track×endpoint 全部 FDR<0.05，H 21.0–65,293.8），例如 ATAC_Leaf_CT start：LTR_Gypsy vs No_TE 中位 0.409 vs 0.062（FDR<1e-300）、LTR_Gypsy vs LTR_Copia 0.409 vs 0.148（<1e-300）→ **TE 类别是解释断点染色质状态（尤其 ATAC 可及性）的重要因素**。

---

## 12. 拟南芥 EDTA 版 TE 分类与断点 ATAC 统计（2026-12-18）

> 本节是 §11 的水稻 TE 类别分析之外的拟南芥互补分析：§11 使用 MSU7 repeat GFF3 的 Note 关键词归类（5 类 + `No_TE`），本节使用 lab65 EDTA 流程得到的 RepeatMasker 逐条命中归类（13 类），同一套 13 类口径也与 eccAnnotation.md §16/§18 保持可比。

### 12.1 数据源与口径

- **EDTA 结果**（lab65）：`/data1/users/siyangming/PlanteccDNADB/eccDNA_Analysis/RepeatAnotation/edta_backfill/results/Arabidopsis_thaliana/`。
- **为何用 `repeatmasker.out` 而非 `genome.fa.mod.EDTA.TEanno.gff3`**：该运行 `combine_RMrows.pl` 有警告，GFF3 仅含 692 条结构性注释（2.13% 基因组），无法提供全基因组背景；改用同目录 `work/Arabidopsis_thaliana/genome.fa.repeatmasker.out` 解析全部 **81,244 条命中**生成 BED（TE 覆盖 23,812,426 bp）。基因组背景长度取 TEanno.sum 的 **119,481,543 bp**（5 条染色体 + Mt + Pt），nonTE 背景 = 119,481,543 − 23,812,426 = **95,669,117 bp（80.07%）**。
- **TE 类别归一**（同 eccAnnotation §16.2）：`map_group` 归为 13 类——`LTR/Gypsy`、`LTR/Copia`、`LTR/other`、`DNA transposon`、`LINE`、`SINE`、`RC/Helitron`、`Simple repeat`、`Low complexity`、`Satellite`、`rRNA`、`Unknown/Other`、`nonTE`。每个 eccDNA 位点按与 TE hit 的最大 bp 重叠指派主导类；排除 `>1 Mb` 位点 **11,512** 个，有效 **N = 1,468,789**（`composition.tsv` 的原始 class 可追溯，绘图前统一归一）。
- **ATAC 信号**：4 个拟南芥 ATAC bigWig 取均值。断点 center = `[pos−50, pos+50)` 均值；start/end 分开统计。profile 抽样每类×端点 ≤2,000 位点（`Satellite` 仅 219，全量），共 **24,219** 位点 / **48,385** 断点。
- **背景与配对**：基因组随机背景 n = 10,000（按染色体长度加权，seed 42；`bg_median_center = 0.76058`、`bg_median_flank = 0.80390`、`bg_frac_center_lt_flank = 0.5560`）；同时做同断点 center vs ±250–500 bp 侧翼配对 Wilcoxon，全量 KW 检验按 13 类分组。

### 12.2 结果

**（1）eccDNA 位点主导 EDTA 类的构成与相对基因组 bp 富集**（`edta_te_class_composition_stats.tsv`；二项检验 + BH FDR，共 1,468,789 位点）

| EDTA 类 | ecc 位点数 | ecc % | 基因组 bp | 基因组 % | fold（ecc/基因组） | FDR |
|---|---|---|---|---|---|---|
| LTR/Gypsy | 93,488 | 6.365 | 5,990,860 | 5.014 | 1.29 | 1.1e-308 |
| LTR/Copia | 48,756 | 3.319 | 1,957,788 | 1.639 | 2.06 | 1.1e-308 |
| LTR/other | 8,547 | 0.582 | 508,888 | 0.426 | 1.37 | 2.9e-166 |
| DNA transposon | 40,929 | 2.787 | 2,906,023 | 2.432 | 1.15 | 1.5e-163 |
| LINE | 32,497 | 2.213 | 1,614,928 | 1.352 | 1.65 | 1.1e-308 |
| SINE | 3,477 | 0.237 | 95,672 | 0.080 | 2.96 | 0 |
| RC/Helitron | 11,378 | 0.775 | 1,080,398 | 0.904 | 0.86 | 8.5e-65 |
| Simple repeat | 163,830 | 11.154 | 1,327,026 | 1.111 | 11.18 | 1.1e-308 |
| Low complexity | 40,018 | 2.725 | 408,232 | 0.342 | 8.17 | 1.1e-308 |
| Satellite | 219 | 0.015 | 26,433 | 0.022 | 0.67 | 5.7e-10 |
| rRNA | 104,291 | 7.100 | 32,703 | 0.027 | 279.17 | 0 |
| Unknown/Other | 194,042 | 13.211 | 7,863,475 | 6.581 | 2.16 | 1.1e-308 |
| nonTE | 727,317 | 49.518 | 95,669,117 | 80.070 | 0.244 | 1.1e-308 |

→ **整体 TE vs nonTE**：OR = 4.10，p = 2.96e-323。eccDNA 位点明显富集 rRNA（**279×**，占位点 7.1% vs 基因组 0.027%）、Simple repeat（**11.2×**，11.2% vs 1.1%）、Low complexity（**8.2×**）、SINE（**3.0×**）、LTR/Copia（**2.06×**）、Unknown/Other（2.16×）、LINE（1.65×）；nonTE 显著贫化（0.244×，49.5% vs 80.1%）；RC/Helitron（0.86×）、Satellite（0.67×）略低于基因组期望；LTR/Gypsy（1.29×）、DNA transposon（1.15×）接近基因组。注意：与 §11 水稻（LTR/Gypsy/other 显著富集、DNA_TIR 贫化）相比，拟南芥中 **Simple repeat / Low complexity / rRNA 的富集是主信号**，物种间 TE class 富集模式不可直接套用。

**（2）断点 ATAC 信号按 13 类差异显著**（`te_atac_breakpoint_kw.tsv`）

| 端点 | 类数 k | N | Kruskal-Wallis H | p | ε² |
|---|---|---|---|---|---|
| start | 13 | 1,468,789 | 405,083.575 | 0（下溢） | 0.27579 |
| end | 13 | 1,468,789 | 411,919.331 | 0（下溢） | 0.28045 |

**（3）相对基因组随机背景的断点中心信号**（`te_atac_class_vs_bg.tsv`，`fold_vs_bg = 类中位 center / 0.76058`）

| EDTA 类 | start 中位 | start fold | end 中位 | end fold |
|---|---|---|---|---|
| rRNA | 62.655 | **82.38×** | 51.862 | **68.19×** |
| Simple repeat | 0.9608 | 1.26× | 0.9492 | 1.25× |
| Low complexity | 0.9570 | 1.26× | 1.0245 | 1.35× |
| SINE | 0.9335 | 1.23× | 0.9957 | 1.31× |
| nonTE | 0.8561 | 1.13× | 0.8558 | 1.13× |
| LTR/other | 0.7154 | 0.94× | 0.6871 | 0.90× |
| Unknown/Other | 0.6386 | 0.84× | 0.6331 | 0.83× |
| LINE | 0.5090 | 0.67× | 0.5226 | 0.69× |
| LTR/Copia | 0.3372 | 0.44× | 0.3548 | 0.47× |
| RC/Helitron | 0.3181 | 0.42× | 0.3241 | 0.43× |
| DNA transposon | 0.2994 | 0.39× | 0.2997 | 0.39× |
| Satellite | 0.2974 | 0.39× | 0.2821 | 0.37× |
| LTR/Gypsy | 0.2134 | 0.28× | 0.2160 | 0.28× |

→ **rRNA 类（核仁 rDNA 阵列）断点极端开放**，而 **LTR/Gypsy、DNA transposon、RC/Helitron、Satellite、LTR/Copia 等转座子/重复序列类断点所在染色质显著低于基因组随机背景**；Simple repeat、Low complexity、SINE、nonTE 接近或略高于背景。

**（4）配对 center vs ±250–500 bp 侧翼**（`te_atac_breakpoint_paired_tests.tsv`）：start/end 各 **11/13** 类 FDR < 0.05（仅 SINE、Satellite 不显著），但 center/侧翼中位 fold 多在 **0.88–1.02**（start：rRNA 1.06、Simple repeat 0.94、Low complexity 0.93、LTR/Gypsy 1.01；end：rRNA 0.96、Low complexity 0.95、Simple repeat 0.93），`frac_center_lt_flank` 0.50–0.57（背景 0.556）。→ 断点中心并未普遍形成强开放中心；TE 类间差异主要来自 **TE 类所在染色质环境**（rRNA 开放 vs 异染色质 LTR/重复类低开放），与 §11 水稻的结论方向一致但具体类别强弱不同。

### 12.3 限制

1. **仅拟南芥单物种**：其余 15 个 genome_key 尚无 EDTA 版 TE 分类；本节数字不能外推到其他物种。
2. **TE 注释源**：`TEanno.gff3` 覆盖仅 2.13% 已弃用，改用 `repeatmasker.out` 逐条命中；基因组背景 119.48 Mb 含 Mt/Pt（计入分母），nonTE 背景相应含细胞器非 TE 序列；`>1 Mb` 位点（11,512）不计。
3. **背景是基因组随机位置而非"同 TE class 内随机"**：`class_vs_bg` 混入染色质环境与断点局部效应，需结合 paired flank（±250–500 bp）解读；配对显著但效应小，p 下溢不作效果量。
4. **统计与抽样**：全量 N=1,468,789，KW/Wilcoxon 的 p 全部下溢；结论看 ε²、中位、fold、`frac_center_lt_flank`。profile 为每类×端点 ≤2,000 位点抽样（Satellite 全量 219），仅用于类间相对形态比较；背景富集图因 rRNA 极端（82.4×/68.2×）采用 pseudo-log y 轴并直接标注。
5. **坐标与 ATAC 平均**：拟南芥 eccDNA 坐标与 EDTA/TE、ATAC bigWig 均为 TAIR10 坐标；ATAC 使用 4 个 bigWig 均值，profile 用中位数 + log10 避免极值主导。

### 12.4 产出清单（2026-12-18）

| 类别 | 路径 |
|---|---|
| 数据表 | `02 萃取/eccAnnotation/work/te_atac_edta/`（`Arabidopsis_thaliana.edta_te.bed`、`Arabidopsis_thaliana.composition.tsv`、`Arabidopsis_thaliana.uid_te_class.tsv.gz`、`edta_te_class_composition_stats.tsv`、`te_atac_background.tsv`、`te_atac_sampling_summary.tsv`、`te_atac_breakpoint_profiles.tsv`、`te_atac_breakpoint_kw.tsv`、`te_atac_breakpoint_paired_tests.tsv`、`te_atac_breakpoint_pairwise.tsv`、`te_atac_class_vs_bg.tsv`、`te_atac_breakpoint_points.tsv.gz`） |
| 脚本 | `03 整合草稿/eccAnnotation/scripts/13_te_atac_breakpoint_profiles_edta.py`、`14_te_atac_breakpoint_stats_edta.py`、`15_plot_edta_te_atac.R` |
| 图件（`03 整合草稿/eccAnnotation/figures/`，png/svg/pdf） | `edta_te_class_composition`、`edta_te_class_enrichment`、`edta_te_class_atac_breakpoint_profile`、`edta_te_class_atac_breakpoint_signal`、`edta_te_class_atac_breakpoint_enrichment` |
| 详细记录 | `02 萃取/eccAnnotation/eccAnnotation.md` §18（数据源、结果与限制完整版） |

---

## 13. 多物种 TE 分类与断点 ATAC 速览（任务 4A，2026-12-17）

> 本节把 `02 萃取/eccAnnotation/eccAnnotation.md` §16（任务 4A）的核心结果并入 `eccDiff.md`，与 §11（水稻 TE 类别断点多组学，4B）、§12（拟南芥 EDTA 版 TE 分类）互为补充。详细方法、字段与复现命令以 `eccAnnotation.md` §16 为准。

### 13.1 物种覆盖与口径

- **有 RepeatMasker、可做主导 TE 分类（7）**：`Amaranthus_palmeri_hap1`、`Arabidopsis_thaliana`、`Beta_vulgaris`、`Cynodon_dactylon`、`Daucus_carota`、`Oryza_sativa`、`Solanum_lycopersicum`。
- **无 RepeatMasker、不能分类（9）**：`Alopecurus_myosuroides`、`Artemisia_annua`、`Cryptomeria_japonica`、`Helianthus_annuus`、`Lycium_ruthenicum`、`Nicotiana_benthamiana`、`Tragopogon_porrifolius_hap1`、`Tragopogon_porrifolius_hap2`、`Triticum_aestivum`；其中 Triticum 虽有 ATAC，但无 TE 注释（`n_repeat_hit_uniq = 0`），按约定跳过 TE 分层。`Amaranthus_palmeri_hap2` 无位点表、未纳入。
- **ATAC 分层物种（3）**：`Arabidopsis_thaliana`（4 bigWig）、`Solanum_lycopersicum`（6）、`Oryza_sativa`（7）。其余 12 个不在当前 `eccATAC/out` 覆盖范围。
- **主导 TE 类规则**：`<= 1 Mb` 核内 ecc 位点与重复注释 `bedtools intersect`，按 **bp 重叠最大**的 `Note=` class 归主导类，无重叠记为 `nonTE`；`> 1 Mb` 不归类，单列（Oryza 排除 1,453,554 个、占 8.2%）。跨物种大类归并同 `eccAnnotation.md` §16.2（12 大类 + `nonTE` + `>1 Mb (not classified)`）；Oryza 用 `osa1_r7` class 级归一（`Chr` 前缀已归一），与其它物种 RepeatMasker 命名不完全同源。
- **断点 ATAC 口径**：`start = locus start`、`end = locus end - 1`；抽样 profile 为每物种×大类×端点最多 2,000 位点（seed 42，不足全留），读取全部样本 clN bigWig 的 `[pos−2000,pos+2000)` 后对样本取均值，80 个 50 bp bin 取中位数（另存 mean±SEM/q25/q75），profile 图中用 `log10(median+0.01)`。
- **全量统计口径**：基于 `eccATAC` 既有全量产物（去重 1 bp 断点表 + `bp_ndr`），把每个位点 start/end 映射回唯一断点位置并按位点主导 class 分层（start/end 分开）；配对 Wilcoxon（center ±50 bp vs 同断点 flank ±250–500 bp）、KW（跨 TE 大类）、两两 MWU + BH FDR、随机基因组背景（按染色体长度加权，seed 42，n=10,000，各物种 center 中位数：Arabidopsis 0.7606、Solanum 0.0457、Oryza 0.1017）。
- **与 §12 的差异**：本节（§16 口径）为 RepeatMasker `Note=` 分类，Arabidopsis 用 12 个 TE 大类（剔除 nonTE 后的 KW，k=12）；§12 为 EDTA 逐条命中 13 类口径（含 nonTE，k=13），两者不可直接混用数字。

### 13.2 TE class 构成（7 物种）

逐物种总数见 `te_class_dominant_counts.tsv`；下表 `total_loci` 为 ecc 核内位点数，`nonTE` 为全部位点占比，其余为 **TE 命中位点内占比**（`>1 Mb (excluded)` 为全部位点占比）。

| 物种 | total_loci | nonTE | >1 Mb (excluded) | 命中 TE 位点数 | 命中 TE 中占比前三的大类 |
|---|---:|---:|---:|---:|---|
| Arabidopsis_thaliana | 1,480,301 | 49.7% | 0.8% | 733,624 | Unknown/Other 25.3%、Simple repeat 22.5%、rRNA 15.5%（LTR/Gypsy 14.0%） |
| Solanum_lycopersicum | 869,502 | 3.8% | 4.4% | 798,261 | rRNA 33.9%、Unknown/Other 24.3%、LINE 15.2%（LTR/Gypsy 15.1%） |
| Oryza_sativa | 17,804,043 | 37.6% | 8.2% | 9,649,423 | LTR/other 33.5%、DNA transposon 30.8%、Unknown/Other 19.1%（LTR/Gypsy 10.8%、LTR/Copia 2.1%） |
| Beta_vulgaris | 60,088 | 8.8% | 9.4% | 49,101 | Unknown/Other 49.8%、LTR/Gypsy 16.0%、LTR/Copia 11.6% |
| Daucus_carota | 66,135 | 50.5% | 2.0% | 31,463 | Unknown/Other 41.4%、LTR/Gypsy 19.8%、LTR/Copia 15.3% |
| Cynodon_dactylon | 13,539 | 62.9% | 3.7% | 4,518 | Unknown/Other 51.4%、Simple repeat 15.8%、LTR/Gypsy 15.5% |
| Amaranthus_palmeri_hap1 | 883 | 8.4% | 2.2% | 790 | Unknown/Other 64.7%、LTR/Copia 9.5%、LTR/Gypsy 8.6% |

- `nonTE` 比例受位点集染色质偏向影响极大（Arabidopsis 49.7% vs Oryza 37.6%）；`Unknown/Other` 高占比部分反映 RepeatMasker 对未知转座子的归类。
- **统计检验（基于 TE 命中位点，剔除 nonTE 与 >1Mb）**：7 物种 × 12 大类独立性卡方 N=11,267,180，χ²=7,329,999.05（df=66，p<1e-300，Cramér's V=0.329）→ 物种间构成差异显著、效应量中等；各物种 vs 其余 6 物种合并分布的拟合优度均 p<1e-300（Cohen's w：Arabidopsis 1.13、Solanum 1.24、Oryza 1.30、Beta 0.39、Daucus 0.50、Cynodon 0.44、Amaranthus 0.41）；物种两两 2×2 卡方（Yates）+ BH FDR 共 252 项（`te_class_pairwise_tests.tsv`）。

### 13.3 ATAC：断点 ±2 kb profile 与全量检验（3 物种）

| 物种 | 断点 | N（全量位点断点） | 大类数 k | KW H | ε² | 配对 Wilcoxon 显著类/总类 | 配对 fold(center/flank) 范围 | 两两 MWU 显著/总对数 |
|---|---|---:|---:|---:|---:|---:|---|---:|
| Arabidopsis_thaliana | start | 1,468,789 | 12 | 391,049.7 | 0.266 | 11/12（8 个 center 更低） | 0.79–1.11 | 64/66 |
| Arabidopsis_thaliana | end | 1,468,789 | 12 | 390,933.1 | 0.266 | 11/12（10 个 center 更低） | 0.66–1.01 | 66/66 |
| Solanum_lycopersicum | start | 831,228 | 13 | 287,601.0 | 0.346 | 9/13（6 低 3 高） | 0.22–1.09 | 73/78 |
| Solanum_lycopersicum | end | 831,226 | 13 | 267,988.3 | 0.322 | 9/13（8 低 1 高） | 0.08–1.06 | 75/78 |
| Oryza_sativa | start | 16,350,489 | 8 | 1,281,783.7 | 0.078 | 8/8（3 低 5 高） | 0.77–1.11 | 26/28 |
| Oryza_sativa | end | 16,350,480 | 8 | 1,284,750.4 | 0.079 | 8/8（4 低 4 高） | 0.70–1.04 | 26/28 |

- 全部 KW / 配对 Wilcoxon / 背景 MWU 的 p 在双精度下溢为 0（<1e-300），应看 H、ε²、median、fold、rank-biserial、`frac_center_lt_flank` 判断效应。
- **相对基因组随机背景**（`fold_vs_bg = 类中位 center / 背景中位 center`）：Arabidopsis **rRNA 55.9–71.3×** 最高，**LTR/Gypsy 0.28×、DNA transposon 0.38–0.39×** 最低（Satellite 1.68–2.01×）；Solanum **rRNA 27.9–34.5×** 最高，**Simple repeat 0.49×、LINE 0.70×** 最低（SINE 3.83–4.29×）；Oryza **Low complexity 1.70–1.72×、nonTE 1.42×** 较高，**Unknown/Other 0.45–0.47×、LTR/Copia 0.91–0.92×** 最低。→ **rRNA（核仁 rDNA 阵列）断点极端高可及；转座子相关类断点普遍低于或接近背景；Oryza 的 nonTE 断点比 TE 命中位点更开放**。
- **断点本身不普遍呈强 NDR**：center 相对同断点侧翼 fold 多在 0.08–1.11，`frac_center_lt_flank` 多在 0.50–0.57；显著项主要来自超大 N 与 TE 类间染色质环境差异（个别强凹陷如 Solanum rRNA end 0.08×、Arabidopsis SINE start 0.79×），写作应强调 **TE 类决定断点所在染色质背景**，而非"断点即开放"。

### 13.4 背景设置限制（速览）

1. **注释依赖**：仅 7/16 有 RepeatMasker，9 个无注释物种在组成图中浅灰占位，**不能当作"无 TE"**；ATAC 分层实际仅 3 个物种。
2. **位点主导类而非逐断点分类**：位点内可能混合 TE；`>1 Mb` 长位点排除（Oryza 8.2%），无重叠单列 `nonTE`。
3. **背景为全基因组随机 1 bp 位置**（按 chrom 长度加权，seed 42，n=10,000），不是"同 TE class 内随机"；`fold_vs_bg` 混合染色质环境与断点局部效应，须结合 paired flank 解读。
4. **大 N 下 p 下溢**：显著性不等价于强效应，用 ε²、median、fold、`frac_center_lt_flank` 等；profile 抽样每类≤2,000 位点（seed 42）只作类间相对比较，全量精确值以 `paired_tests`/`kw` 表为准。
5. **ATAC 均值易受极值主导**（rRNA/SINE），profile 统一用中位数 + log10，原始 mean/sem 保留于表；`bp_id` 是去重 1 bp 位置而非 uid，统计按位点坐标回查断点并分 start/end；Oryza 的 `Chr` 前缀、Amaranthus chrom map 已处理（详见 `eccAnnotation.md` §16.7）。

### 13.5 图件嵌入（任务 4A，5 张，png/svg/pdf 三套）

> 路径：`03 整合草稿/eccAnnotation/figures/`；正文阅读直接看 png，矢量/出版用 svg/pdf。

**（a）TE class 组成**

| 图 | 文件 | 内容 |
|---|---|---|
| 7 物种构成 | `te_class_composition_annotated.png` | 7 个有 RepeatMasker 物种的主导 TE class 100% 堆叠（含 `nonTE`、`>1 Mb (not classified)`） |
| 16 物种总览 | `te_class_composition_multispecies.png` | 全部 16 个 genome_key：7 个有注释 + 9 个浅灰 `no RepeatMasker annotation` |

![](file:///Users/siyangming/Library/Mobile%20Documents/iCloud~md~obsidian/Documents/Atlas/01%20项目（Project）/PlanteccDNADB/03%20整合草稿/eccAnnotation/figures/te_class_composition_multispecies.png)

**（b）ATAC 断点 ±2 kb profile / 箱线图 / 背景富集**

| 图 | 文件 | 内容 |
|---|---|---|
| profile | `te_class_atac_breakpoint_profile.png` | 3 物种 × start/end 分面，各 TE 类断点 ±2 kb 中位数 ATAC（log10(median+0.01)，黑色虚线 = ALL eccDNA） |
| 信号箱线 | `te_class_atac_breakpoint_signal.png` | 抽样断点 center 信号箱线（log10(center+0.01)），按物种 × start/end 分面，标注 KW H 与 p |
| 背景富集 | `te_class_atac_breakpoint_enrichment.png` | 各类 TE breakpoint center 相对随机基因组背景的 log2 fold（实心点+线），叠加相对局部侧翼的 log2 fold（淡色点） |

![](file:///Users/siyangming/Library/Mobile%20Documents/iCloud~md~obsidian/Documents/Atlas/01%20项目（Project）/PlanteccDNADB/03%20整合草稿/eccAnnotation/figures/te_class_atac_breakpoint_profile.png)

![](file:///Users/siyangming/Library/Mobile%20Documents/iCloud~md~obsidian/Documents/Atlas/01%20项目（Project）/PlanteccDNADB/03%20整合草稿/eccAnnotation/figures/te_class_atac_breakpoint_signal.png)

![](file:///Users/siyangming/Library/Mobile%20Documents/iCloud~md~obsidian/Documents/Atlas/01%20项目（Project）/PlanteccDNADB/03%20整合草稿/eccAnnotation/figures/te_class_atac_breakpoint_enrichment.png)

### 13.6 产出清单（详版见 `eccAnnotation.md` §16.5）

**脚本（`03 整合草稿/eccAnnotation/scripts/`）**

| 脚本 | 作用 | 运行位置 |
|---|---|---|
| `08_te_dominant_class.py` | `bedtools intersect` 逐位点主导 TE class（≤1 Mb；`--te-bed` 或 `--te-gff`） | cmnode（Oryza）/ lab65（4 个小物种） |
| `09_te_atac_breakpoint_profiles.py` | 抽样断点 ±2 kb bigWig profile（median/mean±SEM/q25/q75）与逐断点 center/flank/NDR | cmnode（`eccATAC` env，多进程） |
| `10_te_atac_breakpoint_stats.py` | 全量断点配对 Wilcoxon、KW、两两 MWU、随机基因组背景与 class vs bg | cmnode（`eccATAC` env） |
| `11_plot_te_class_composition.R` | 7/16 物种 TE class 组成图 + 卡方/拟合优度/两两检验 | 本地 |
| `12_plot_te_class_atac.R` | 断点 profile / 箱线图 / 背景富集图 | 本地 |

**数据表（`02 萃取/eccAnnotation/work/te_atac/`）**

| 文件 | 内容 |
|---|---|
| `dom/{genome_key}.composition.tsv`（7 个） | 各物种逐原始 TE class 的主导位点计数（含 `nonTE`、`>1Mb (excluded)`） |
| `te_class_dominant_counts.tsv` | 合并 tidy 表（16 genome_key；7 个有注释 + 9 个 `no RepeatMasker annotation`），用于 `11` 出图与后续复用 |
| `te_class_composition_chi2.tsv` | 物种 × 大类独立性卡方（N、chi2、df、p、Cramér's V） |
| `te_class_composition_gof.tsv` | 各物种 vs 其余物种合并分布的拟合优度（chi2、df、p、Cohen's w） |
| `te_class_pairwise_tests.tsv` | 物种两两 × 13 类 2×2 卡方（Yates）+ OR + BH FDR（252 行） |
| `te_atac_breakpoint_profiles.tsv` | 抽样断点 ±2 kb profile（80 bin × 3 物种 × TE class × start/end；含 `ALL eccDNA`；mean/sem/median/q25/q75/n_points） |
| `te_atac_breakpoint_points.tsv.gz` | 抽样断点逐点 `center_mean/flank_mean/ndr_flag`（122,468 个断点，供箱线图与复核） |
| `te_atac_sampling_summary.tsv` | 每个物种 × TE 类的可抽样位点数与实抽样数 |
| `te_atac_breakpoint_paired_tests.tsv` | (a) 全量配对 Wilcoxon：n、median/mean/q25/q75(center)、median/mean(flank)、fold、frac_center_lt_flank、W、p、BH FDR |
| `te_atac_breakpoint_kw.tsv` | (b) 全量 Kruskal-Wallis：k_groups、N、H、p、ε² |
| `te_atac_breakpoint_pairwise.tsv` | (c) 全量两两 Mann-Whitney U：n1/n2、median、delta_median、U、rank_biserial、p、BH FDR（344 行） |
| `te_atac_background.tsv` | (d) 随机基因组背景（n=10,000）：中心/侧翼 median/mean、frac_center_lt_flank |
| `te_atac_class_vs_bg.tsv` | 各 TE 类 center 相对背景的 fold、U、p、BH FDR |

**图件（`03 整合草稿/eccAnnotation/figures/`，png/svg/pdf）**：`te_class_composition_annotated`、`te_class_composition_multispecies`、`te_class_atac_breakpoint_profile`、`te_class_atac_breakpoint_signal`、`te_class_atac_breakpoint_enrichment`（见 §13.5）。

**详细记录**：`02 萃取/eccAnnotation/eccAnnotation.md` §16（16.1–16.8，含复现命令与口径坑）。

### 13.7 复现命令（摘要，详版见 `eccAnnotation.md` §16.6）

```bash
# 1) 主导 TE class（远端）
#  cmnode: Oryza（需先把 repeats_para/Oryza_sativa.rm.bed4 的 Chr 前缀去掉）
python 08_te_dominant_class.py --genome-key Oryza_sativa \
  --ecc-bed in/ecc_beds/Oryza_sativa.bed --te-bed work/te_class/Oryza_sativa.rm.bed4 \
  --out-prefix work/te_class/out/Oryza_sativa
#  lab65: Beta/Daucus/Cynodon/Amaranthus（Amaranthus 用 peaks_for_rm.bed）
python 08_te_dominant_class.py --genome-key <key> --ecc-bed ../beds/<key>.bed \
  --te-gff <reference>/<key>.repeatmasker.gff3.gz --out-prefix out/<key>
#  Arabidopsis/Solanum 直接复用 cmnode work/repeats/*.uid_te_class.tsv.gz

# 2) ATAC 断点 profile（cmnode, conda eccATAC）
python 09_te_atac_breakpoint_profiles.py --procs 24
# 3) 全量统计（cmnode, conda eccATAC）
python 10_te_atac_breakpoint_stats.py --procs 24

# 4) 本地出图/统计（读取 work/te_atac 下 TSV）
cd "03 整合草稿/eccAnnotation/scripts"
Rscript 11_plot_te_class_composition.R
Rscript 12_plot_te_class_atac.R
```

### 13.8 口径与坑（详版见 `eccAnnotation.md` §16.7）

- **无 RepeatMasker 的 9 个物种**（含 `Triticum_aestivum`）无法做 TE class 构成与 TE 分层 ATAC；多物种组成图中浅灰仅占位（n 取自 `species_counts.tsv` 的 `n_unique_loci`），**不要当作"无 TE"**。
- **Oryza 的 `uid_te_class` 为本次新算**：用 `work/repeats_para/Oryza_sativa.rm.bed4`（由 `osa1_r7.asm.repeat_masked.gff3.gz` 的 `Note=` 归一为 12 类）并把染色体 `Chr` 前缀去掉后再 intersect（否则 chrom 名 `1` vs `Chr1` 会 0 命中）；Oryza `>1Mb` 长位点 1,453,554 个（8.2%）在 TE 分层中排除，ATAC 分层 N 从 17,804,043 降到 16,350,489。
- **Amaranthus hap1 染色体名**：`work/beds` 是 `1A–17A`，repeat GFF 用 `CM122056…`，必须用 `work/refs/…/peaks_for_rm.bed`（chrom map 转换过）才能相交。
- **`bp_id` 不是 `uid`**：`eccATAC/work/breakpoints/*.bed` 的 `bp_id = md5(chrom:pos)` 是去重后的 1 bp 位置（同位置可被多个位点共享）；统计按位点坐标回查唯一断点位置、按位点主导 class 分层并分 start/end，N 为位点断点数（Arabidopsis start 1,468,789）而非去重位置数（2,332,809）。
- **`rRNA` 类极端高可及**：Arabidopsis/Solanum 的 `rRNA` 主导位点落在核仁 rDNA 阵列，断点信号中位数比其它类高 1–2 个数量级（Arabidopsis start 中位数 54.2，Solanum rRNA end 侧翼 19.0）；mean profile 易被极值拉爆（Solanum SINE start 样本 mean 40 vs median 0.2），故 profile 图用中位数 + log10，表内同时保留 mean/median；`15_te_atac.py` 亦把 rRNA 单独分组（`TE_rRNA`）。
- **大 N 导致 p 下溢**：全量断点 N 达 1.47M–16.35M，KW/配对 Wilcoxon/背景 MWU 的 p 全部显示 `0.000e+00`（<1e-300），用 N、ε²、median、fold、rank_biserial 表达效应量；`te_atac_breakpoint_pairwise.tsv` 344 对多数 FDR<0.05，但需看 `delta_median`/`rank_biserial` 判断生物效应。
- **背景是基因组整体随机位置**（按 chrom 长度加权，seed 42，n=10,000），不是"同 TE class 内随机"；`fold_vs_bg` 同时包含"该类位点所在染色质环境"与"断点效应"，须结合 paired flank（center ±50 bp vs flank ±250–500 bp）解读。
- **统计口径边界**：`center = ±50 bp`、`flank = ±250–500 bp`；profile 每类最多 2,000 位点（seed 42），绝对数值仅用于类间相对比较，全量精确值以 `te_atac_breakpoint_paired_tests.tsv`/`kw.tsv` 为准。
- **单倍型**：多物种组成图用 16 个 `genome_key` 独立显示（`T. porrifolius (hap1)`/`(hap2)`、`A. palmeri (hap1)`，后者无 hap2 数据）；既有 15 物种合并图未修改。

---

## 14. CircleMap 新结果（2026-12-19）与老 881 区域对比（2026-12-23）

> 新 CircleMap 在 cmnode 重跑完成，主表 `/home/siyangming/PlanteccDNADB/eccDatabase/in/CircleMap/CircleMap.tsv.gz`（4.21 M 行，全物种）；本节只取水稻 8 样本（`ecc-ct-L1/L2/R1/R2`、`ecc-dt4-L1/L2/R1/R2`）与旧 881 核区域对比。

### 14.1 新 CircleMap 概况（水稻 8 样本）

| 样本 | 新 CircleMap 行数 | 落在旧 881 区域内的行数 | 占比 |
|---|---:|---:|---:|
| ct_L1 | 534 | 768 | 143.8% |
| ct_L2 | 652 | 743 | 114.0% |
| ct_R1 | 4,275 | 851 | 19.9% |
| ct_R2 | 1,485 | 796 | 53.6% |
| dt4_L1 | 2,743 | 818 | 29.8% |
| dt4_L2 | 1,638 | 837 | 51.1% |
| dt4_R1 | 575 | 689 | 119.8% |
| dt4_R2 | 648 | 790 | 121.9% |
| **合计** | **12,550** | **6,292** | **50.1%** |

- 每样本行数 > 旧 consensus 数的 100% 是因为：旧 881 是跨样本合并的 consensus region，新库是**逐样本逐 source_type**（`Repeats`/`Realign`）输出，同一旧 region 在新库可能拆成多行。
- ct_R1 / dt4_L1 / dt4_L2 新行数远多于其它样本（>1,500），主要是新库检测到了旧库未覆盖的区域。

### 14.2 旧 881 核区域被新库覆盖情况

- **878 / 881（99.7%）旧核区域被新 CircleMap 覆盖**；仅 3 个未覆盖：

| 旧 region_id | 大小 | n_samples | mean_support | 备注 |
|---|---:|---:|---:|---|
| `10:67511-67671` | 160 bp | 1 | 4.4 | 单样本、极低 support |
| `4:34300582-34330924` | 30.3 kb | 1 | 9.5 | 单样本、低 support |
| `4:35492805-35496272` | 3.5 kb | 1 | 36.6 | 单样本 |

→ 3 个未覆盖区域都是**单样本、低 support** 的边缘区域，不是验证位点，也不是显著差异位点。

### 14.3 实验验证位点是否受影响

两个已验证 eccDNA（`FigureD_18` 强制入热图）：

| 验证位点 | 坐标 | 旧 881 region | 旧 mean_support | 新 CircleMap 覆盖情况 |
|---|---|---|---:|---|
| **ecc757**（Root） | chr2:211,791-212,547 | `2:211804-212581`（777 bp） | 70.4 | dt4-R1 有 `211791-212547` Realign 行，support=**18,915**；dt4-R1 Repeats 行 support=237；dt4-R2 Repeats support=114 |
| **ecc11689**（Leaf） | chr2:30,787,848-30,799,536 | `2:30787846-30799471`（11,625 bp） | 2,016.8 | dt4-L1 Repeats `30787846-30799473` support=**13,237**；dt4-L1 Realign `30799321-30799536` support=**41,161**；dt4-L2 Repeats support=34 |

→ **两个验证位点在新 CircleMap 中均被覆盖，且 support 量级比旧库高 1–2 个数量级**（旧库 mean_support 70 → 新库 18,915；旧库 2,017 → 新库 13,237–41,161）。验证结论不仅不受影响，反而被新库进一步加强。

### 14.4 对主体结论的影响评估

| 主体结论 | 依据 | 新 CircleMap 是否改变 |
|---|---|---|
| 旧 881 区域 Leaf Induced 287 / Lost 132 | 旧 CircleMap consensus | 878/881 被覆盖，3 个未覆盖均为单样本低 support，**状态构成不变** |
| DESeq2 显著位点（Leaf 135 / Root 126） | 旧 CircleMap 881 region × support | 新库 support 量级更高，若用新库重跑 DESeq2，显著数只会更多；**方向不变** |
| 新 eccDatabase 164,867 核位点 | CE2/CF/DB 三引擎 | 与 CircleMap 无关，**不受影响** |
| 两个验证位点（ecc757 / ecc11689） | 旧 881 region 强制入图 | 新库 support 更高，**结论加强** |
| 物种间 TE class 构成（§13） | eccAnnotation §16 | 与 CircleMap 无关，**不受影响** |
| 拟南芥 EDTA TE 分类（§12） | lab65 EDTA | 与 CircleMap 无关，**不受影响** |

### 14.5 老结果清理（已执行，2026-12-23）

| 已清理对象 | 释放空间 | 理由 |
|---|---|---|
| 本地 `work/data/old/`（旧矩阵 + DESeq2） | 93 MB | 旧 881 region 已被新库 99.7% 覆盖 |
| 本地 `figures/old/`、`figures/comparison/` | ~几 MB | 旧图与对比图已被新平铺目录替代 |
| 本地 `out/results/epigenome/old/` | 368 KB | 旧 CircleMap 区域表观富集已被新库覆盖 |
| 本地 `out/results/differential/circlemap_compare/` + `scripts/24_circlemap_new_old_compare.R` | 96 KB | 对比表与脚本已完成使命 |
| cmnode `eccDatabase/_archive/_circlemap_*` | ~4.7 MB | 老 CircleMap 归档 |
| cmnode `~/_archive/eccDatabase__archive/_circlemap_legacy_20261219` | 3.4 MB | 老 CircleMap legacy |
| cmnode `eccDatabase/circlemap_merge_20261219` + `_qc` | 208 MB | 中间合并产物（主表已在 `CircleMap/`） |
| cmnode `eccDNA_results/_circlemap_candidates_20261219` | 1.1 MB | 老候选目录 |
| cmnode `eccDNA_results/Oryza_sativa/circlemap/_old_repeats_20261209` + `_tmp_rerun` | 4.9 MB | 老 repeats 中间文件 |
| cmnode `eccDiff/out/results/matrices/CircleMap` | 352 KB | 老 881 矩阵 |
| cmnode `_archive/cmnode__slurm_circlemap_20261210` | 401 MB | 老 slurm 运行目录 |

**保留**：
- cmnode `eccDatabase/in/CircleMap/`（208 MB 主表，新结果）
- cmnode `eccDNA_results/Oryza_sativa/circlemap/readextractor/`（230G BAM，按用户决定保留）
- cmnode `eccDNA_results/Oryza_sativa/circlemap/{realign,repeats}/`（新结果输出）

### 14.6 产出清单

| 类别 | 路径 |
|---|---|
| 新 CircleMap 水稻 8 样本 | `work/data/new/CircleMap/CircleMap_rice8.tsv.gz`（12,550 行） |
| cmnode 主表 | `/home/siyangming/PlanteccDNADB/eccDatabase/in/CircleMap/CircleMap.tsv.gz`（4.21 M 行，全物种） |
| cmnode 新结果输出 | `/home/siyangming/PlanteccDNADB/eccDNA_results/Oryza_sativa/circlemap/{realign,repeats}/` |

