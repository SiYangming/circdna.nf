# eccDNA 数据库构建与可视化任务说明

> 数据根（本地镜像）：`02 萃取/eccDatabase/`（`in/ config/ work/ out/`；`scripts/` 为代码镜像，`legacy/` 为旧脚本）
> 数据根（服务器 cmnode）：`/home/siyangming/PlanteccDNADB/eccDatabase/`（`in/` 引擎与输入、`config/`、`work/`、`out/`）
> 代码目录（服务器）：`/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDatabase/scripts/`
> 旧数据/旧脚本归档：`~/_archive/eccDatabase_old_20261224/`、`~/_archive/eccDatabase__archive/`（2026-12-24 目录整理，旧→新映射见 §七）
> 说明：文中 lab65 时期 `/data1/...` 路径为历史记录，现统一位于 cmnode `/home/siyangming/...`。
> 位点来源：九款检测引擎的归一化结果表
> 下游消费方：`eccAnnotation`（基因/TE 注释）、`eccATAC`（可及性）、`eccEvolution`（进化）

## 一、任务目标

把 eccDNA 检测引擎的原始输出统一成**可查询、可追溯、可复用**的数据库，交付四类内容：

1. **引擎归一化表**：每引擎一张 `*.tsv.gz`，列语义固定在对应 `*_columns.md`（**本地已确认交付八款**：CIRCexplorer2、CircleFinder、CircleSeeker、find_circ、FLEd、Flye、ecc_finder、CircleMap；ecc_finder 于 2026-12-17 交付，见 16.5；CircleMap 于 2026-12-19 交付，见 16.8）；
2. **运行追踪与样本元数据**：`eccDNA_run_tracking.tsv`、`eccDNA_samples_info.tsv`、`eccDNA_engine_inventory.tsv`；
3. **整合位点库**：按片段做相互重叠（RO）归并、带支持引擎数与链一致度的 `eccDNA_locus_ro*` 会员表与汇总表（第十五章，待实现）；旧的 `eccDNA_locus_database.tsv.gz` 与九引擎合并表已于 2026-12-13 归档（8.5）；
4. **图表**：Figure 2 系列（长度分布、多区域结构、圈图、染色质热图、引擎排名），全部由 R 脚本产出，PNG/SVG/PDF 三格式、每图独立文件。

## 二、工作目录与运行环境

### 2.1 目录总约定

数据根统一为 `eccDatabase/{in,config,work,out}`，代码独立放在 `eccdnaPipline/run_scripts/eccDatabase/scripts/`：

- 本地（Obsidian 镜像）：`02 萃取/eccDatabase/`（`in/ out/ config/ work/` + `scripts/` 代码镜像 + `legacy/` 旧脚本 + `_archive/` 本地归档）
- 服务器（cmnode）数据根：`/home/siyangming/PlanteccDNADB/eccDatabase/`
- 服务器代码目录：`/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDatabase/scripts/`
- 旧版本/旧脚本归档：`~/_archive/eccDatabase_old_20261224/` 与 `~/_archive/eccDatabase__archive/`
- 脚本默认数据根可用 `ECCDB_ROOT` 覆盖（默认 `/home/siyangming/PlanteccDNADB/eccDatabase`）。

### 2.2 机器分工

| 机器 | 角色 | 说明 |
|---|---|---|
| **lab65** | 建库主运行机 | 引擎输出、HOMER、bedtools 都在本机；`/data1` 剩余约 1.1 TB（2026-12-13 归档后），RO 三档产物与旧版本需定期清理 |
| cmnode | 图与下游分析 | 磁盘 272 TB；`eccATAC` 环境已就绪，可复用其 R/deepTools |

### 2.3 运行环境

| 环境 | 机器 | 工具 |
|---|---|---|
| `ecc_anno` | lab65 | bedtools 2.30、HOMER（`annotatePeaks.pl`） |
| `repeat_annotation` | lab65 | minimap2、blastp、RepeatMasker |
| `eccATAC` | cmnode | R 4.x、bedtools、samtools、deepTools |
| 本地 R | 本机 | `/opt/homebrew/bin/Rscript`（已实测可运行 Figure2 脚本） |

**脚本路径自举**：6 个 R 脚本顶部统一插入以下块，从而支持从任意工作目录运行：

```r
if (!exists("PROJ_ROOT")) {
  .find_proj_root <- function(start = getwd()) {
    d <- normalizePath(start, mustWork = FALSE)
    for (i in seq_len(8)) {
      if (file.exists(file.path(d, "00_theme.R"))) return(d)
      if (dirname(d) == d) break
      d <- dirname(d)
    }
    stop("找不到项目根（00_theme.R）")
  }
  PROJ_ROOT <- Sys.getenv("PROJECT_ROOT", unset = .find_proj_root())
  Sys.setenv(PROJECT_ROOT = PROJ_ROOT)
}
```

`00_theme.R` 仍留在项目根（eccATAC、eccEvolution 共用），脚本以 `source(file.path(PROJ_ROOT, "00_theme.R"))` 引入。

## 三、输入数据

### 3.1 引擎归一化表（九款设计，本地交付八款）

| 引擎 | 文件 | 列定义 | 备注 |
|---|---|---|---|
| CIRCexplorer2 | `CIRCexplorer2.tsv.gz` | `CIRCexplorer2_columns.md` | 原生 BED 体系，0-based |
| CircleFinder | `CircleFinder.tsv.gz` | `CircleFinder_columns.md` | `start` 0-based、`end` 为开区间末端 |
| CircleSeeker | `CircleSeeker.tsv.gz` | `CircleSeeker_columns.md` | 已统一为 0-based；另有 `_CeccDNA_junctions`、`_Confirmed`、`_inferred`、`_regions`、`_summary` |
| find_circ | `find_circ.tsv.gz` | `find_circ_columns.md` | |
| FLEd | `FLEd.tsv.gz` | `FLEd_columns.md` | `OnesegJunction` + `MulsegFullJunction` |
| Flye | `Flye.tsv.gz` | `Flye_columns.md` | `contig_count/contig_loci` |
| CircleMap | `in/CircleMap/CircleMap.tsv.gz`（另附 `CircleMap_qc.tsv.gz`、`CircleMap_source_files.tsv.gz`、`CircleMap_candidate_bam.tsv.gz`） | `in/CircleMap/CircleMap_columns.md` | Repeats + Realign 合并为一张主表，`source_type` 区分来源；17 列、无 `strand`、0-based；2026-12-19 交付（16.8） |
| CReSIL | 同上 | — | 仅 ONT；链方向不可靠，见风险 |
| ecc_finder | `in/ecc_finder/ecc_finder.tsv.gz` + `in/ecc_finder/ecc_finder.fasta.gz`（另附 `ecc_finder_evidence.tsv.gz`、`ecc_finder_support_reads.tsv.gz`、`ecc_finder_qc.tsv.gz`、`distribution/` 127 图） | `in/ecc_finder/ecc_finder_columns.md` | 仅长读 ONT；9 列、无 `strand`（原生全为 `.`）；0-based；原 CSV 全列 + 证据/支持读段/QC 表齐全 |

**坐标基准统一为 0-based half-open**。转换记录在各自的 `*_columns.md` 中（CircleSeeker 由 1-based 减 1；CircleFinder 的 `end` 数值上等同 0-based 开区间末端；in/Flye/CIRCexplorer2 原生 0-based）。**下游不再做 `±1`。**

**本地交付范围**：本地标准现含八款（CIRCexplorer2、CircleFinder、CircleSeeker、find_circ、FLEd、Flye、ecc_finder、CircleMap）；ecc_finder 于 2026-12-17 交付（16.5），CircleMap 于 2026-12-19 按同一 schema 交付（16.8，含 Repeats+Realign 两分支与候选读段 BAM 证据）。仅 CReSIL 的归一化表只存在于已归档的服务器旧层（8.5）；第十五章的 RO 层仍按原六引擎快照归档，尚未重算。

### 3.2 辅助输入

| 文件 | 用途 |
|---|---|
| `eccDNA_run_tracking.tsv` | 308 行主表（296 唯一 sample）：每个 run 的 `status`（in_db / excluded / analyzing / not_analyzed）、`status_reason`、`in_integrated_db`、`exclusion_reason`、九引擎是否有输出、组装/注释状态；2026-12-17 起 `ecc_finder=true` 127 行 |
| `eccDNA_samples_info.tsv` | 166 行入库样本元数据（物种、平台、clean 指标、组装、注释状态） |
| `eccDNA_engine_inventory.tsv` | 299 行 × 9 引擎的 yes/no 矩阵（2026-12-17 起 ecc_finder yes 118 / no 181；2026-12-19 起 CircleMap yes 118 / no 181） |
| `species_catalog.tsv` | （服务器 `eccdna_locus_annotation/`）参考与注释的单一来源 |

## 四、合并与建库规则

### 4.1 位点键与去重

- 位点键：`(chrom, start, end, strand)`，坐标 0-based half-open。
- 同一引擎内的重复记录按该键去重；跨引擎**不直接合并坐标**，先由整合层判定同一位点。
- 整合层现有两套判定：① 精确键（坐标完全相等）；② 相互重叠（RO）→ 第十五章。RO 判定作用在**片段层**，输入为本地六张已确认引擎表，不作用于多段事件的跨段包络（见 15.4）。

### 4.2 链符号规则（易错点，必须遵守）

| 证据集合 | 处理 |
|---|---|
| 仅 `+` 与 `.` | 保留 `+` |
| 仅 `-` 与 `.` | 保留 `-` |
| 仅 `.` | 记未知 `.` |
| `+` 与 `-` 同时存在（含与 `.` 共存） | **判为冲突，strand 记 `.`**，不强行取多数 |

- CIRCexplorer2 的输出把 strand 一律写成 `+`，**不代表真实方向**，建库时按常量未知处理，记为 `.`。
- 不单独生成 `eccDNA_strand_conflict.tsv.gz`，冲突位点直接在主合并表中以 `.` 体现。

### 4.3 多段（嵌合/多来源）位点

- CircleSeeker `Cecc/Mecc`：按 `Regions`（`;` 或 `|` 分隔）拆段，每段独立成行。
- FLEd `MulsegFullJunction`（`chrom=multi`）：解析 `regions`（`|` 分隔 `Chr:start-end`），多数无链记 `.`。
- Flye `contig_count ≥ 2`：解析 `contig_loci`（逗号分隔），每 contig 一段。
- 拆段后保留 `parent_id / segment_index / n_segments`，供下游区分单来源与多来源成环。
- 现状（2026-12-17 引擎表更新后）：六张引擎表中，FLEd 的 915 行 `MulsegFullJunction`、Flye 的 2,006 行 `contig_count ≥ 2`、CircleSeeker 的 154 行 `Cecc` 仍是「一行一事件」，段坐标只存在 `regions` / `contig_loci` / `location` 字段里。RO 归并前必须先物化为「事件表 + 片段表」（15.4）；CircleSeeker 的 `Mecc` 属多映射、不得拆段。RO/去重层仍是 2026-12-13/14 按旧引擎表构建的版本，未含 2026-12-17 的 wheat 增量（见第十六章）。

### 4.4 样本与数据集排除

- 排除名单的**唯一权威源**是 `eccDNA_run_tracking.tsv` 中 `status = excluded` 的样本（2026-12-11 起不再维护独立的 `eccDNA_excluded_samples_info.tsv`）。
- 数据集级排除（如 `*_unicycler` 目录）由 tracking 的 dataset 信息表达。
- 排除原因查 `exclusion_reason`（如 `no_gff`、`no eccDNA 检测输出`、`circrna mis-routed`、`批次未分析完成`）。
- 2026-12-17 复核 26 行排除名单：`ERR12724359` 的排除原因已过期，改判为 `analyzing`（移出排除名单）；其余 25 行维持 `excluded`（含独立 CIDER-Seq2 分支的长芒苋 CIDER-seq `SRR16958693`）。详见 16.5。

### 4.5 置信分层

- 分层依据是**支持该位点的独立引擎数**与引擎类型（短读/长读）。
- 分层必须在 `*_confidence_sets_*` 生成脚本或文档中**显式定义 S1–S4 的语义**；当前仓库内未见定义（见 8.4），在补上定义前不得对外发布该表。
- RO 层另设 `evidence_class`（15.8），与 S1–S4 **不是同一套口径**，不得互相映射；S1–S4 仍不得对外发布。

## 五、输出表

### 5.1 引擎层

| 文件 | 内容 |
|---|---|
| `{Engine}.tsv.gz` | 归一化引擎输出（列见对应 `*_columns.md`） |
| `{Engine}.fasta.gz` | 部分引擎（in/CircleSeeker/in/FLEd/Flye）附带序列；ecc_finder 为 `in/ecc_finder/ecc_finder.fasta.gz` 与表逐行对应 |
| `find_circ_log.tsv.gz`、`find_circ_reads.fasta.gz` | find_circ 日志与 reads |
| `Flye_remap_qc.tsv.gz` | Flye 回贴质控 |

### 5.2 追踪与元数据层

| 文件 | 行数 | 说明 |
|---|---|---|
| `eccDNA_run_tracking.tsv` | 308 行（296 唯一 sample；含 Tragopogon / Amaranthus hap1-hap2 展开行）× 72 列 | 主表，含 status / exclusion_reason / 九引擎输出标志 / 组装注释状态 / `gdna_full`（2026-12-19 新增，yes/no，gDNA 分析产出标记） |
| `eccDNA_samples_info.tsv` | 166 行（163 唯一 sample） | 入库样本元数据 |
| `eccDNA_engine_inventory.tsv` | 299 行 × 9 引擎 | yes/no 矩阵，用于图和统计 |

### 5.3 整合层（服务器 `eccDatabase`，2026-12-13 已归档）

> 以下旧位点层已整体移入 `_archive/20261213_deprecated_locus_layer/`，原目录只留 `DEPRECATED.md`。**唯一权威为本地 `02 萃取/eccDatabase`**（见 8.5）；归档层不得再作为输入或口径依据，下表仅作历史规模记录。

| 文件 | 大小量级 | 内容 |
|---|---|---|
| `eccDNA_locus_database.tsv.gz` | 4.8 GB | 逐位点明细（含引擎来源、支持数） |
| `eccDNA_locus_nine_merge.tsv.gz` | 2.3 GB | 九引擎合并后的位点表 |
| `eccDNA_locus_nine_merge_clusters.tsv.gz` | 8.2 MB | 聚类结果 |
| `eccDNA_locus_nine_merge_cluster_members.tsv.gz` | 283 MB | 聚类成员 |
| `eccDNA_locus_nine_merge_stats.tsv` / `_cluster_stats.tsv` | 小 | 汇总统计 |
| `eccDNA_locus_soft_merge_stats.tsv` | 6.6 KB | 软合并统计 |

### 5.4 置信分层表（已入库，口径待补）

| 文件 | 行数 | 内容 |
|---|---|---|
| `eccDNA_confidence_sets_by_species.tsv` | 16 | `species × total_loci × S1–S4` 计数与三类百分比 |
| `eccDNA_confidence_sets_by_chromosome.tsv` | 2,135 | 同口径下钻到染色体级 |

两表已于 2026-12-13 从项目根移入本目录统一管理。字段为 `S1_n…S4_n` 及其 `pct_of_chrom / pct_of_species_set / pct_of_global_set`，**S1–S4 的语义未在仓库任何文档中定义**，见 8.4。

### 5.5 RO 归并层（2026-12-13 已生成，2026-12-17 已归档）

> **2026-12-17 已归档**：RO 层基于 2026-12-13 的引擎表快照，不含 2026-12-17 的 wheat 增量，整体移出主目录。本地文件在 `_archive/_ro_layer_20261217/`（9 个统计/诊断表），lab65 的 GB 级产物在 `eccDatabase/_archive/ro_layer_20261217/`（原 `ro_layer/`，4.8 GB）。下表保留为历史规模记录；RO 层整体归档、不再需要，构建脚本 `scripts/build_locus_ro_*.py` 亦已移入 `_archive/_ro_layer_20261217/scripts/`，后续不再重建。

> 原运行位置：lab65 `/data1/users/siyangming/PlanteccDNADB/eccDatabase/ro_layer/`（段表 25,807,357 行；三档成员表各 25,807,357 行，行数守恒）。本地只保存统计表与诊断表；GB 级成员/片段表保留在服务器。

| 文件 | 大小量级 | 内容 |
|---|---|---|
| `eccDNA_locus_events.tsv.gz` | 65 MB | 事件主表：25,803,678 行（单段/多段），含 `source_type`、`n_segments`、`assembled_length_bp`、`chroms_involved` |
| `eccDNA_locus_segments.tsv.gz` | 479 MB | 片段明细表：25,807,357 行，`event_uid + seg_order + chrom/start/end/strand`，RO 的唯一输入 |
| `eccDNA_locus_ro050.tsv.gz` / `_ro080` / `_ro090` | 82 / 158 / 194 MB | 三档阈值的 ecc_locus 汇总表（15.7 字段），loci 数 2,954,932 / 5,982,406 / 7,846,282 |
| `eccDNA_locus_ro{050,080,090}_members.tsv.gz` | 每档约 525 MB | 片段 → locus 映射（25,807,357 行/档） |
| `eccDNA_locus_ro_event_map.tsv.gz` | 642 MB | 事件 → 各段所属 locus 的双索引 |
| `eccDNA_locus_ro_stats.tsv` | KB | 阈值 × 物种的位点/支持度分布 |
| `eccDNA_locus_ro_threshold_compare.tsv` | KB | 三档两两对比（拆分/合并计数） |
| `eccDNA_ro_chain_inflated_loci.tsv` / `_summary.tsv` / `_offset_hist.tsv` | 55 MB / KB / KB | 链式膨胀诊断：逐 locus 的成员长度与 start/end 偏移统计、物种汇总、分箱直方图 |
| `eccDNA_ro_breakpoint_deviation_summary.tsv` / `_hist.tsv` | 12 KB / 155 KB | 断点偏差经验分布：跨软件同一样本、同软件跨样本，按引擎/平台/项目/长度类分层 |
| `eccDNA_ro_cross_tool_coordinate_match.tsv` | 1.4 KB | 0/1 bp 软件匹配模型：`(0,0)/(1,0)/(0,1)/(1,1)/其他` 计数与占比，按引擎对与链向分层 |

字段、口径与验收见第十五章；命名中的 `ro050/ro080/ro090` 对应 0.50/0.80/0.90 三档，未指定主版本前下游默认读 `ro080`。

### 5.6 引擎跨样本去重层（八引擎已齐；2026-12-19 全量重跑）

每个引擎一个文件，位于本目录 `out/dedup_cross_sample/`：

| 文件 | 行数（loci） | n_samples ≥ 2 | 大小 |
|---|---:|---:|---:|
| `CIRCexplorer2.cross_sample_dedup.tsv.gz` | 14,954,092 | 1,497,336（10.01%） | 114 MB |
| `CircleFinder.cross_sample_dedup.tsv.gz` | 7,213,402 | 489,197（6.78%） | 50 MB |
| `find_circ.cross_sample_dedup.tsv.gz` | 12,774 | 109（0.85%） | 260 KB |
| `CircleSeeker.cross_sample_dedup.tsv.gz` | 364 | 4（1.10%） | 18 KB |
| `FLEd.cross_sample_dedup.tsv.gz` | 870,301 | 439（0.05%） | 57 MB |
| `Flye.cross_sample_dedup.tsv.gz` | 211,480 | 147（0.07%） | 4.8 MB |
| `ecc_finder.cross_sample_dedup.tsv.gz` | 1,078,702 | 3,557（0.33%） | 14.8 MB |
| `CircleMap.cross_sample_dedup.tsv.gz` | 4,003,078 | 182,374（4.56%） | 210.6 MB |

口径：

- 去重键 `(species, haplotype, chrom, start, end, strand)`；strand 按 4.2 归一（CIRCexplorer2 恒 `+`、CircleFinder 无链列、ecc_finder 与 CircleMap 无链列，均写 `.`）。
- 不进入本层的行：`chrom = multi` 或坐标无效（FLEd Mulseg 772、CircleSeeker Cecc 154、CE2 无效 412、find_circ linear 3,285），多段事件见 15.4 的事件/片段表。
- 固定列 `engine, species, haplotype, chrom, start, end, strand, n_samples, n_records, support_max, support_min, support_sum`；其余引擎原生列逐列判断——**跨样本全部一致时保留该值，任一不同则置 `NA`**（跨样本不同的信息不保留）。
- 生成脚本：`scripts/build_engine_cross_sample_dedup.py`（流式外排序，`sort -k1,1 -k2,2 -k3,3 -k4,4n -k5,5n -k6,6`）。

> 更新说明（2026-12-19）：按八引擎引擎表统一重跑全部 8 张跨样本去重表（`scripts/build_engine_cross_sample_dedup.py`，旧文件归档在 `_archive/_dedup_update_20261219/before/`）。in/CIRCexplorer2/in/CircleFinder/in/find_circ/in/CircleSeeker/in/FLEd/Flye 六张数值与旧快照完全一致（rows/`n_samples≥2` 均未变）；新增 ecc_finder 1,078,702 行（n_samples≥2 3,557）与 CircleMap 4,003,078 行（n_samples≥2 182,374）。脚本 `ENGINES` 已扩展为 8 引擎，`NO_STRAND` 增加 in/ecc_finder/CircleMap；CircleMap 的 `source_type`/`row_index` 等原生列与 ecc_finder 的 `repeat_unit`/`ecc_len` 作为 payload 保留（跨样本不一致时为 `NA`）。

#### 跨引擎合并去重单表（八引擎合并，2026-12-22）

把 8 张 `*.cross_sample_dedup.tsv.gz` 合并为一张跨引擎位点表：

| 文件 | 行数 | 大小 | 内容 |
|---|---:|---:|---|
| `out/dedup_cross_sample/eccDNA_all_engines_dedup.tsv.gz` | 25,262,232 loci | 220.2 MB | 跨引擎去重单表（19 列） |
| `out/dedup_cross_sample/eccDNA_all_engines_dedup_summary.tsv` | 57 行（含表头） | KB | 构建统计（`scope / metric / value`） |

口径与列定义：

- **输入**：8 张引擎主表（与 5.6 同一过滤/链归一规则，从样本级记录重算，因为 per-engine 去重表不含 sample 列）；样本测序类型映射自 `out/merged/eccDNA_run_tracking.tsv` 的 `platform` / `read_type`（同一样本多行取值一致；296 唯一 sample）。
- **去重键** `(species, haplotype, chrom, start, end)`，**不含 strand**；同一坐标的正/负/无链记录并入同一 locus。行过滤与 5.6 一致：跳过字段不足行、`find_circ` `record_type == linear`、`chrom ∈ {multi, NA, 空}`、`end <= start`；多段事件仍见 15.4。
- **列（固定 19 列）**：
  `species, haplotype, chrom, start, end, strand, n_engines, engines, n_samples, samples, n_samples_plus, n_samples_minus, n_samples_unstranded, n_samples_mixed, n_records, read_type, platform, read_class, engine_n_samples`
  - `strand`：组内全部记录链统一 `+` → `+`；统一 `-` → `-`；其余（全部 `.` 或 `+`/`-`/`.` 混合、冲突）→ `.`。记录级链归一沿用 4.2（`in/CIRCexplorer2/in/CircleFinder/in/ecc_finder/CircleMap` 恒 `.`，其余只接受 `+`/`-`，否则 `.`）。
  - `n_engines` / `engines`：支持该位点的引擎数 / 引擎列表（`ENGINES` 顺序，`;` 连接）。
  - `n_samples` / `samples`：distinct sample 数 / 样本 ID 列表（字典序，`;` 连接）。
  - `n_samples_plus / n_samples_minus / n_samples_unstranded / n_samples_mixed`：按样本统计链——该样本在本位点全部记录链为 `+` → plus，`-` → minus，`.` → unstranded，其余（跨引擎 `+`/`-` 或与 `.` 混合）→ mixed；四者之和恒等于 `n_samples`。
  - `n_records`：组内记录总行数（跨引擎、跨样本）。
  - `read_type` / `platform`：支持样本在 `run_tracking` 中的 distinct 取值（排序，`;` 连接）；`read_class` 由 `read_type` 派生（`pe → short`，`clr/hifi/ont → long`）；无映射写 `NA`。
  - `engine_n_samples`：每引擎在本位点的 distinct 样本数，格式 `CIRCexplorer2:3;FLEd:1`（`ENGINES` 顺序）。
- **不保留**各引擎 payload 列与 `support_*`（payload/support 以 8 张 per-engine dedup 表为准）。
- **生成脚本**：`scripts/build_cross_engine_locus_table.py`（流式外排序 `sort -k1,1 -k2,2 -k3,3 -k4,4n -k5,5n`，按前 5 列 key 聚合；临时文件在系统临时目录，结束删除）。

统计（`summary.tsv`）：合并 loci 25,262,232；`n_engines ≥ 2` 2,590,759；`n_samples ≥ 2` 1,953,684；覆盖 sample 234（未映射 `unmapped_samples` 0）；locus `strand`：`+` 601,554 / `-` 317,286 / `.` 24,343,392；`n_engines` 分布：1→22,671,473、2→2,102,149、3→486,405、4→2,200、5→4、6→1、7/8→0。

| 引擎 | 输入行 | 跳过 | 纳入 | 合并 loci（含该引擎） | 样本数 |
|---|---:|---:|---:|---:|---:|
| CIRCexplorer2 | 17,096,239 | 412 | 17,095,827 | 14,954,092 | 116 |
| CircleFinder | 7,903,929 | 0 | 7,903,929 | 7,213,402 | 109 |
| find_circ | 16,190 | 3,285 | 12,905 | 12,774 | 87 |
| CircleSeeker | 522 | 154 | 368 | 362 | 6 |
| FLEd | 872,315 | 915 | 871,400 | 870,026 | 118 |
| Flye | 211,728 | 0 | 211,728 | 211,376 | 118 |
| ecc_finder | 1,085,194 | 0 | 1,085,194 | 1,078,702 | 118 |
| CircleMap | 4,214,306 | 0 | 4,214,306 | 4,003,078 | 115 |

（`n_records` 合计 31,395,657 = 8 张主表纳入行合计；与 per-engine dedup 投影相比 loci 数差异来自同引擎同坐标不同 strand 的合并：CircleSeeker 364→362、FLEd 870,301→870,026、Flye 211,480→211,376，其余 5 张不变。）

#### 多段事件片段展开表（CircleSeeker Cecc + FLEd Mulseg，2026-12-24）

跨引擎 locus 表中被跳过的 `chrom=multi`、`start/end=NA` 多段事件，按**每个片段一行**单独物化：

| 文件 | 行数 | 大小 | 内容 |
|---|---:|---:|---|
| `out/dedup_cross_sample/eccDNA_all_engines_multiseg_segments.tsv.gz` | 2,536 片段 | 141 KB | 1,069 个多段事件展开（CircleSeeker `Cecc` 154 事件 / 583 片段；FLEd `MulsegFullJunction` 915 事件 / 1,953 片段） |

- **输入**：`in/CircleSeeker/CircleSeeker.tsv.gz` 的 `chrom=multi`、`type=Cecc`（解析 `location`，`;` 分隔 `Chr:start-end(strand)`）；`in/FLEd/FLEd.tsv.gz` 的 `chrom=multi`、`source_type=MulsegFullJunction`（解析 `regions`，`|` 分隔 `Chr:start-end`，无逐段链向写 `.`）。
- **坐标**：沿用引擎表 0-based half-open，**不再平移**（核对 CircleSeeker `Uecc` 行 `location` 与表 `start/end` 完全一致；FLEd `regions` 直接沿用）。
- **列（24 列）**：`segment_uid, event_uid, native_id, engine, species, haplotype, sample, event_type, event_class, n_segments, seg_order, chrom, start, end, strand, seg_length, chroms_involved, event_segments, related_segment_uids, related_segments, junction_partner, junction_type, event_length_bp, support`
  - `event_uid`：`CircleSeeker|{sample}|{eccDNA_id}` / `FLEd|{sample}|row{行号}`；`native_id` 为 `eccDNA_id` / `row{行号}`。
  - `event_type`：原生事件类型（`Cecc` / `MulsegFullJunction`）；`event_class`：`multi_segment_same_chr` / `multi_segment_inter_chr`。
  - `seg_order`：原生片段顺序 1..n；`seg_length = end - start`；`event_length_bp = Σ seg_length`。
  - `event_segments`：本事件全部片段摘要（`s1:Chr1:start-end(strand);...`）；`related_segment_uids`：**本事件中除自身外的其它片段 UID**（`;` 连接）；`related_segments`：同样范围的片段坐标摘要。
  - `junction_partner`：环形顺序下一段 `segment_uid`（末段指回首段）；`junction_type`：`adjacent` / `closing`（末段回指首段）。
- **校验**：1,069 个事件均满足 `n_segments` 与 `seg_order` 1..n 无缺口、`event_length_bp = Σ seg_length`、`related_segment_uids` 恰为同事件其它片段集合；`segment_uid` 全局唯一（2,536）。
- **生成脚本**：`run_scripts/eccAnnotation/scripts/build_multiseg_segments.py`。
- **下游注释**：`eccAnnotation` 已将该多段片段表与 `eccDNA_all_engines_dedup.tsv.gz` 一起作为唯一注释输入（不再直接读原始引擎表），输出 `eccAnnotation/out/eccDNA_all_engines_multiseg_segments_annotated.tsv.gz`（2,536 行 × 99 列）与 `eccDNA_all_engines_dedup_annotated.tsv.gz`（25,262,232 行 × 94 列），详见 `eccAnnotation.md` 第二十章。

### 6.1 绘图规范（强制）

- 全部用 **R** 绘制，统一 `source(file.path(PROJ_ROOT, "00_theme.R"))`，复用 `theme_ncs()`、`FONT`、`SP_COLORS`、`save_fig()`。
- 字体 **Times New Roman**。
- 每图**单独一个文件**，同时输出 **PNG + SVG + PDF**；调用 `save_fig()` 自动三格式。
- **不拼图**：不用 `patchwork`/`cowplot` 合并多面板；多面板拆成多个文件。
- 尺寸单位 `mm`，默认 `120 × 90`（结构图用 `180 × 96`，长度分布用 `180 × 150`）。

### 6.2 脚本与产物（已迁移到 `scripts/` + `out/figures/<类型>/`）

| 脚本 | 输出子目录 | 产物 |
|---|---|---|
| `Figure2_ecc_length_distribution_polar.R` | `out/figures/length_distribution/` | `Figure2_length_distribution_polar`（三格式）；旧折线/密度/柱状三版代码归档在 `legacy/scripts_archive/Figure2_ecc_length_distribution_density.R`，对应图片已删除 |
| `Figure2_ecc_breakpoint_support_profile.R` | `out/figures/breakpoint_support/` | `Figure2_breakpoint_support_start` / `_end`（三格式）：短读长 BAM 的断点 ±1 kb 覆盖度 metaplot（RPM）。输入 `out/breakpoint_profile/short_read_breakpoint_rpm_profile.tsv`，由 `Figure2_ecc_breakpoint_support_extract.py` 在 lab65 上计算 |
| `Figure2_multiregion_architecture.R` | `out/figures/multiregion_architecture/` | `Figure2_multiregion_architecture_{species}_{n}`（三格式） |
| `Figure2_multiregion_architecture_circular.R` | `out/figures/multiregion_architecture_circular/` | `Figure2_multiregion_architecture_circular_{species}_{n}`（三格式） |
| `Figure2_multiregion_circos.R` | `out/figures/multiregion_circos/` | `Figure2_multiregion_circos_{species}`（三格式） |
| `Figure2_ecc_chromatin_heatmap.R` | `out/figures/engine_rank/` | **染色质排名图**：仅保留 `{species}_merged_rank`（该物种所有可用引擎并集），共 15 组 × 三格式；单引擎图已删除 |
| `Figure2_multiregion_common.R` | —（公共库） | 读表、代表位点、覆盖率、配色等共享函数 |

`Figure2_ecc_chromatin_heatmap.R` 的实际作用是**染色质 ideogram + 1 Mb 滑窗计数的百分位着色**（`transform = "rank"`）：逐物种取全部可用引擎并集，以坐标去重后的位点集合出 `_merged_rank`，因此文件名带 `rank`。产物路径为 `out/figures/engine_rank/`。

该脚本经 RIdeogram 只直接产出 SVG 与 PNG，PDF 由脚本内 `ensure_pdf()`（`rsvg::rsvg_pdf`）或外部 `rsvg-convert` 补齐；当前 15 组已三格式齐全。按引擎单独统计的图已移除，只保留合并图（2026-12-15）。

脚本内的数据目录已改为 `PROJ_ROOT/02 萃取/eccDatabase`，输出目录 `FIGD` 已指向各自子目录，**不再写入 `out/figures/main`**。

### 6.3 中间素材

`Figure2_multiregion/`（脚本输入，不随图迁移）：

```text
Figure2_multiregion/
  representatives.tsv          # 入选代表位点
  coverage/*.depth.tsv         # 逐位点深度（用于 in/out 覆盖比）
  chrom_maps/*.tsv             # 坐标映射（Amaranthus/Alopecurus/Nicotiana）
  chrom_sizes/*.tsv            # 圈图用染色体长度
```

## 七、目录布局

```text
数据根（服务器 ~/PlanteccDNADB/eccDatabase/；本地镜像是同构子集）：
eccDatabase/
  config/                        # 物种 chrom/ID 映射表（*.tsv、gff_seqids.tsv）
    circlemap_sample_manifest.tsv
    ecc_finder_sample_manifest.tsv
  in/                            # 各引擎归一化表（八引擎）
    CIRCexplorer2/CIRCexplorer2.tsv.gz + CIRCexplorer2_columns.md
    CircleFinder/CircleFinder.tsv.gz + CircleFinder_columns.md
    CircleSeeker/CircleSeeker*.tsv.gz … + CircleSeeker_columns.md
    find_circ/find_circ.tsv.gz … + find_circ_columns.md
    FLEd/FLEd.{tsv,fasta}.gz + FLEd_columns.md
    Flye/Flye.{tsv,fasta}.gz … + Flye_columns.md
    ecc_finder/ecc_finder.{tsv,fasta}.gz、ecc_finder_{evidence,support_reads,qc}.tsv.gz、distribution/ 127 PNG + ecc_finder_columns.md
    CircleMap/CircleMap.tsv.gz、CircleMap_{qc,source_files,candidate_bam}.tsv.gz + CircleMap_columns.md
  work/                          # 中间产物与日志
    ecc_finder_evidence_20261217/  # ecc_finder 证据/支持读段/QC staging
    ecc_finder_merge_20261217/     # ecc_finder 合并 staging（merge_summary.tsv、removed_rows.tsv.gz）
    logs/                          # circlemap/_ecc_finder 合并与证据日志
  out/                           # 输出
    merged/                      # eccDNA_run_tracking.tsv、eccDNA_samples_info.tsv、eccDNA_engine_inventory.tsv、置信分层表、cross_engine_offset_matrix.tsv
    dedup_cross_sample/          # 8 引擎跨样本去重表（<Engine>.cross_sample_dedup.tsv.gz）+ 跨引擎合并单表 eccDNA_all_engines_dedup.tsv.gz 与 eccDNA_all_engines_dedup_summary.tsv
    breakpoint_profile/          # short_read_breakpoint_{loci,rpm_profile}.tsv
    figures/                     # 全部图，按类型分子目录（本机为空，图件产出在本地 03 整合草稿/eccDatabase）
    ecc_finder_official_backfill_20261212.tsv / _20261217.tsv
    ecc_finder_repair_run_20261217.tsv

代码目录（~/PlanteccDNADB/eccdnaPipline/run_scripts/eccDatabase/）：
  README.md / eccDatabase.md     # 说明
  scripts/                       # 现行脚本（build_engine_cross_sample_dedup.py、build_cross_engine_locus_table.py、analyze_cross_engine_offset_matrix.py、merge_circlemap.py、merge_ecc_finder.py、repair_ecc_ont_merge_6col.py、make_cm_refs.py、make_distribution.py 等）

归档（~/_archive/，2026-12-24 整理）：
  eccDatabase_old_20261224/
    legacy/                      # RO 历史诊断脚本（analyze_ro_*.py、backfill_ro_metadata.py）与 lab65 专用 Figure2_ecc_breakpoint_support_extract.py
    figures_test/                # 旧测试产物（den_cairo_test / zz_test_savefig）
    *_pycache/
  eccDatabase__archive/          # 各轮修订旧表与快照（_dedup_update_*、_circlemap_merge_20261219、_ro_layer_20261217 等）
```

约定：

- `out/figures/` 下**不出现 `main/`**；每类图一个子目录，目录名与脚本一一对应。
- 归档只放修订前的旧表/旧脚本，不参与流程（本地镜像沿用 `_archive/`，服务器在 `~/_archive/eccDatabase__archive/`）。
- 图与代码分置：代码在 `run_scripts/eccDatabase/scripts/`，图件在本地 `03 整合草稿/eccDatabase/`。

## 八、历史文件与旧层处置（2026-12-13 已执行）

### 8.1 `engine_manifest.tsv`（779 行）→ 已归档

`engine<TAB>sample` 两列，从输出文件清单反推的「引擎 × 样本」关系。已被 `eccDNA_engine_inventory.tsv` 完全覆盖（后者含 9 引擎 yes/no 与 status），**不再放在一级目录**，现存于
`_archive/_engine_manifest_20261213/engine_manifest.tsv`，仅作溯源。

### 8.2 `engine_manifest_raw.tsv`（904 行）→ 已归档

`engine<TAB>相对路径`，记录扫描到的每个引擎输出文件，能证明「某样本的某引擎输出确实存在过」，属审计证据，不参与分析。现存于
`_archive/_engine_manifest_20261213/engine_manifest_raw.tsv`。

### 8.3 `eccDNA_confidence_sets_by_chromosome.tsv`（2,135 行）→ 已入库本目录

`species × chrom × total_loci × S1–S4`。粒度最细，适合做「染色体级置信分布」图；当前无脚本消费，但保留在目录根部作为数据表（5.4）。

### 8.4 `eccDNA_confidence_sets_by_species.tsv`（16 行）→ 已入库本目录

`species × total_loci × S1–S4`，是 8.3 的物种级汇总，可直接做置信分层柱图。

> **共同问题（未解决）**：`S1–S4` 的语义（例如「恰好 1 个引擎 / ≥2 个引擎 / 短读共识 / 长读共识」）在 `.trae/documents` 与 `*_columns.md` 中均无定义；且 Oryza 的 S1+S2+S3+S4 = 17,747,353 > total_loci 16,108,659，说明四类**不是互斥划分**。因此在补上定义前：
> - 不能作为数据库对外字段；
> - 若要出图，必须在图注写明分层口径，或由脚本显式重算。

### 8.5 服务器旧位点层（2026-12-13 归档）

`eccDatabase/` 下的 `eccDNA_locus_database.tsv.gz`、`eccDNA_locus_nine_merge*.{tsv,gz}`、`eccDNA_locus_nine_merge_by_engine/`（九个引擎宽表）、`eccDNA_locus_nine_merge_clusters*.{tsv,gz}`、`eccDNA_locus_nine_merge_{samples,stats,cluster_stats}.tsv`、`eccDNA_locus_soft_merge_stats.tsv`，连同 `NINE_MERGE_README.md`、`REBUILD_SOP.md` 与生成脚本（`build_locus_database.py` 及其 `.bak`、`build_locus_highconf.py`、`build_locus_nine_merge.py`、`build_locus_nine_merge_clusters.py`、`pivot_nine_merge_by_engine.py`、`fix_engine_wide_sample_cols.py`、`annotate_eccdna_loci.py`、`fill_cm_repeat_region.py`、`fill_copy_number.py`），已整体移入：

```text
/data1/users/siyangming/PlanteccDNADB/eccDatabase/_archive/20261213_deprecated_locus_layer/
  MANIFEST.tsv        # 原相对路径 / 字节数 / mtime，29 个文件
  ...                 # 上述数据、文档与脚本
```

原目录仅保留 `DEPRECATED.md` 指针。**唯一权威为本地 `02 萃取/eccDatabase`**；该归档层不得作为任何流程的输入，也不得在文档、图注或脚本中作为口径依据。保留在原位、仍属当前流程的有：`merge_flye.py`、`build_sample_tables.py`、`eccDNA_run_tracking.tsv`、`eccDNA_samples_info.tsv`、`eccDNA_engine_inventory.tsv`、`ecc_finder_official_backfill_20261212.tsv`、`_work/`、`sample_tables/`、`out/figures/`。

## 九、分析流程

```mermaid
flowchart TD
  raw["六引擎归一化输出"] --> norm["归一化：0-based + 链符号规则"]
  norm --> eng["{Engine}.tsv.gz"]
  eng --> inv["engine_inventory：样本 × 引擎 yes/no"]
  eng --> evt["事件表 + 片段表（多段拆行）"]
  evt --> ro["RO 归并：0.50/0.80/0.90 三档 ecc_locus"]
  ro --> roout["eccDNA_locus_ro* + members + event_map + stats"]
  roout --> fig["Figure2 脚本（R）"]
  eng --> fig
  inv --> meta["run_tracking / samples_info"]
  fig --> out["out/figures/<type>/*.png|svg|pdf"]
```

1. **归一化**：按 3.1 的表把引擎结果统一成 0-based、拆分多段、套用链符号规则。
2. **追踪表**：由 `run_tracking` 的 `status` 决定是否入库；排除原因写 `exclusion_reason`。
3. **整合**：先由六引擎表生成事件表与片段表，再按片段做 RO 归并，产出三档 `eccDNA_locus_ro*`、成员映射、`event_map` 与统计（第十五章）。
4. **置信分层**：待口径定义后重算（当前表按 8.4 处理）；RO 层另用 `evidence_class`，两套不得混用。
5. **出图**：`cd 02 萃取/eccDatabase/scripts && Rscript Figure2_xxx.R`，产物落 `out/figures/<type>/`。

## 十、运行前必查三件事

1. **坐标与链**：新引擎表必须是 0-based；链冲突位点是否已按 4.2 记 `.`，不能出现「多数投票」式赋值。
2. **样本口径**：`run_tracking` 的 `status` 与 `samples_info` 的入库样本数是否一致（当前 163 唯一样本 in_db）。
3. **图不复用旧目录**：确认脚本 `FIGD` 指向 `out/figures/<type>/`，跑完检查 `out/figures/main` 未再生新文件。

## 十一、交付物

1. 引擎归一化表（本地八款，2026-12-17 起含 `in/ecc_finder/`，2026-12-19 起含 `in/CircleMap/`）+ `*_columns.md`
2. 三张追踪/元数据表（tracking / samples_info / engine_inventory）
3. 旧整合位点库与九引擎合并表（2026-12-13 已归档，仅作历史追溯，见 8.5）
4. `scripts/` 6 个 R 脚本（路径自举、按类型输出）
5. `out/figures/` 5 个子目录的图（每图 png+svg+pdf）
6. 置信分层两表（物种级 / 染色体级，口径待补）
7. 本说明 `eccDatabase.md`
8. RO 归并层（2026-12-13 已生成，2026-12-17 已归档）：事件表、片段表、三档阈值 `eccDNA_locus_ro*` 汇总表与成员映射、`event_map`、`stats`、`threshold_compare`，以及链式膨胀与断点偏差诊断表；大表在 lab65 `_archive/ro_layer_20261217/`，小表在 `_archive/_ro_layer_20261217/`（5.5）

## 十二、验证

- 每个引擎表行数与对应 `*_columns.md` 记录的一致；`status=ok` 比例合理。
- `run_tracking` 中 `in_integrated_db=yes` 的样本集 == `samples_info` 的样本集（当前 163）。
- `engine_inventory` 的 9 列 true 计数与 `engine_manifest` 一致（2026-12-12 快照：CIRCexplorer2 119、CircleMap 116、find_circ 89、CircleFinder 109、CReSIL 76、FLEd 97、ecc_finder 97、CircleSeeker 6、Flye 97）；2026-12-17 增补：in/FLEd/Flye 118（wheat 补跑增量，见 16.1）、ecc_finder 118（见 16.5）；2026-12-19 增补：CircleMap 118（116→118，见 16.8）。
- ecc_finder 引擎表：1,085,194 行 / 1,085,194 条 FASTA（逐行对应），127 个样本块（118 唯一 sample），`support ≥ 3`、`ecc_len = end - start`、`chrom` 均在物种 GFF seqid 白名单内；移除行 2,049 全部归档；tracking `ecc_finder=true` 127 行，status 计数 in_db 175 / analyzing 71 / not_analyzed 37 / excluded 25（308 行合计）。
- ecc_finder 伴随表（2026-12-17 补齐）：`ecc_finder_evidence.tsv.gz` 1,085,194 行 × 17 列（逐行同序，含原始 `refID` + Genrich narrowPeak 10 列证据，100% 精确匹配峰）；`ecc_finder_support_reads.tsv.gz` 7,575,598 行 × 11 列（逐位点支撑 read 列表，`read_id/qlen/direction/max_overlap_bp/n_supporting_alignments`，每位点去重读段数 == `support`）；`ecc_finder_qc.tsv.gz` 127 行 × 19 列（Genrich 峰 14,983,540 = ont_merge 1,087,243 + 读段过滤丢弃 13,898,346；paf_filter 400,997,029 行；delivered 1,085,194 / removed 2,049 / support_reads 7,575,598 全链条对账，127/127 repair_status=ok）；`distribution/` 127 张官方图（4,264,221 bytes）。原始 BAM/PAF/unit/TideHunter/未入选峰仍在 cmnode（见 `ecc_finder_columns.md` 8.5）。
- CircleMap 引擎表（2026-12-19 交付）：`CircleMap.tsv.gz` 4,214,306 行 × 17 列（Repeats 52,674 + Realign 4,161,632 经 Nicotiana 过滤 27 行后；`source_type` 区分来源），表头列固定；样本块 119（12 物种），`chrom` 经 Nicotiana/Cryptomeria 映射，无 Nicotiana `CM*`/`JAXGFW*`、无 Cryptomeria 未加 `.1` 名称；`CircleMap_qc.tsv.gz` 119 行 × 21 列（含空样本 4/1、Realign 重复坐标 5,723、完全重复行 392、旧 repeats 59,708、候选 BAM reads 等）；`CircleMap_source_files.tsv.gz` 238 行源 BED 清单；`CircleMap_candidate_bam.tsv.gz` 119 行候选 BAM 清单；`inventory CircleMap yes=118/no=181`；tracking 未变（`circlemap=true` 119 行）。
- 图的四件套完整：每类图 `png/svg/pdf` 数量相同（`engine_rank` 为 15/15/15），且无 `out/figures/main` 残留。
- 抽查 5 个位点：引擎表坐标、合并表坐标、图上展示区间三者一致。
- RO 片段守恒：事件表 `n_segments` 之和 = 片段表行数；FLEd 772→1,660、Flye 1,887→4,249、Cecc 154→583；`seg_order` 为 1..n 无缺口。
- RO 行数守恒：三档成员表行数均等于 25,807,357；同一精确坐标在任两档落在同一 locus。
- RO 阈值单调：`n_loci(0.50) ≤ n_loci(0.80) ≤ n_loci(0.90)`；每档 `n_tools ≤ 6`、`n_samples ≥ 1`、`n_events ≥ 1`。
- RO 已知位点：`ecc757`（`2:211,789-212,548`）与 `ecc11689`（`2:30,787,846-30,799,536`）三档各归并为唯一 locus。

## 十三、风险与默认处理

- **链方向不可判定**：CReSIL 的 802 个冲突位点多数投票接近 50/50，不可复现；一律记 `.`，下游按「方向未知」处理。CIRCexplorer2 全为 `+`，按 `.` 处理。
- **circRNA 工具当候选层**：CIRCexplorer2 与 find_circ 原为 circRNA 设计，只能作为候选召回层，需与短读/长读引擎交叉验证后才算有效位点。
- **CReSIL 平台限制**：仅适用于 ONT；PacBio RCA 样本跑 CReSIL 会产生假阳性（此前曾引入 825 个假位点）。
- **CReSIL 分布偏倚**：结果高度集中在小麦与拟南芥，是基因组重复度、文库类型、测序深度与 200 nt 阈值的综合结果，不等于生物学差异。
- **置信分层口径缺失**：`S1–S4` 未定义且互斥性不成立，**不得对外发布**，需先补定义再重算。
- **磁盘**：lab65 `/data1` 剩余约 1.1 TB（2026-12-13 归档后）；归档层约 7.4 GB 仍在同一分区、不额外释放空间；RO 三档产物 5–8 GB，重建前先清理旧版本。
- **多段事件按包络取值即失真**：多段拼接事件必须按片段参与 RO 与区间交集；写成跨段包络会把中间无关区段算进长度、交集与基因/TE 注释（15.4 禁止）。
- **链式传递**：A–B、B–C 达标而 A–C 不达标时仍同簇，重复区尤甚；用 `dispersed` / `oversized` 标记，不静默删除。
- **CIRCexplorer2 体量**：1,710 万行（占六引擎 66%）在低阈值下会形成超大簇；这也是三档并列而非只跑 0.50 的原因。
- **RO 三档体积**：汇总表 + 成员表合计 5–8 GB，重建前先落 `_archive/`。

## 十四、命名与版本约定

- 物种键：`Species_name`（下划线学名）；单倍型加 `_hap1/_hap2`；`Amaranthus_palmeri` 默认按 hap1。
- 表名：引擎表首字母大写（`CIRCexplorer2.tsv.gz`、`CircleFinder.tsv.gz`），`find_circ` 保持小写。
- 坐标：**0-based half-open**，全库一致，不做 `±1`。
- 图名：`Figure2_{type}_{species}_{index}`，不含日期；重跑覆盖同名文件。
- `NA` 表示缺失或未判定，不得用其他引擎/版本的值替代。

## 十五、六引擎 ecc_locus 相互重叠（RO）归并方案（2026-12-17 已归档，不再需要）

> 本章为**方案**，尚未实现，不影响现有产物。输入固定为本地 `02 萃取/eccDatabase` 的六张已确认引擎表（3.1），不使用已归档的服务器旧位点层（8.5）。

### 15.1 为什么需要第二套归并口径

精确键要求 `(species, chrom, start, end)` 完全相等。同一事件在不同引擎的边界常差 5–20 bp：

| 明细 | 坐标 | 长度 |
|---|---|---|
| ecc_01 | `chr1:1000–2000` | 1,000 |
| ecc_02 | `chr1:1015–1990` | 975 |
| ecc_03 | `chr1:1005–2010` | 1,005 |

三者两两 RO 均 >97%，精确键会把它们拆成 3 个位点。RO 归并解决这类边界漂移；精确键与邻近簇的结论保留不废。

### 15.2 RO 定义与判定

- 设两区间 A、B：`inter = min(eA,eB) - max(sA,sB)`，`RO = min(inter/lenA, inter/lenB)`，坐标为 0-based half-open。
- 反例：`1000–2000` vs `1020–1980` → inter=960，RO=96%（同一事件）；`5000–5200`（200 bp）vs `5000–8000`（3000 bp）→ inter=200，RO=6.7%（不合并，避免小环落在大环里）。
- 性质：`RO ≥ t` 蕴含 `len_short / len_long ≥ t`，因此无需再按 `size_group` 预分桶即可排除「包含关系」。
- `inter ≤ 0` 记 0；长度 ≤ 0 的片段不参与。

### 15.3 输入、口径与元数据拼接

- 输入：`CIRCexplorer2.tsv.gz`、`CircleFinder.tsv.gz`、`find_circ.tsv.gz`、`CircleSeeker.tsv.gz`、`FLEd.tsv.gz`、`Flye.tsv.gz`；坐标已统一 0-based half-open，**不再 ±1**。
- 过滤：`find_circ` 剔 `record_type=linear`；`chrom` 非真实序列名（`multi`）的行进入 15.4 拆段、不直接参与 RO；`end <= start` 剔除；`Mt`/`Pt` 等细胞器 contig 照常参与但按 `chrom` 独立分桶。
- 样本口径：以 `eccDNA_run_tracking.tsv` 的 `in_integrated_db=yes`（163 样本）为准；六表本身已按该口径产出，执行时再核一次样本差集。
- 元数据：`platform` / `data_mode` / `bioproject` 从 `eccDNA_samples_info.tsv` 按 `(species, sample)` 拼接。注意物种名不统一：引擎表为 `Tragopogon porrifolius` + `haplotype=hap1/hap2`，样本表为 `Tragopogon porrifolius hap1/hap2`，须先归一。
- `species_key = 下划线化(species) + ("_"+haplotype if haplotype != NA)`；表中同时保留 `species` 与 `haplotype` 两列。

### 15.4 多来源（多段拼接）eccDNA 的两层记录

**为什么不能只填一个 start–end**：一条由 `chr1:1000-1500` 与 `chr5:8000-8600` 拼接成的 eccDNA，若写成 `chr1:1000-8600`，中间几 Mb 无关区段会被算进长度、交集、ATAC/DMR/TE 与基因注释，全部失真。

**实测形态**（六表中多段事件仍是「一行一事件」）：

| 引擎 | 判据 | 事件数 | 片段数 | 段坐标字段 |
|---|---|---:|---:|---|
| FLEd | `source_type=MulsegFullJunction`（`chrom=multi`） | 772 | 1,660 | `regions`，以竖线分隔 `Chr:start-end`，无逐段链向 |
| Flye | `contig_count ≥ 2`（`chrom` 为真实染色体） | 1,887 | 4,249 | `contig_loci`，`,` 分隔 `Chr:start-end:strand`；行坐标等于第一段 |
| CircleSeeker | `type=Cecc`（`chrom=multi`，`start/end=NA`） | 154 | 583 | `location`，`;` 分隔 `Chr:start-end(strand)` |
| 合计 | — | **2,813** | **6,492** | — |

两类**不可当多段**：`CircleSeeker type=Mecc`（86 行）是重复序列多映射，按单段 + `multi_mapping=yes`；`find_circ record_type=linear`（3,285 行）不是环化位点，直接剔除。

**事件主表 `eccDNA_locus_events.tsv.gz`（一行一个事件）**

| 列 | 含义 |
|---|---|
| `event_uid` | `engine\|sample\|native_id`；FLEd 用 `sample\|row<行号>`，Flye 用 `sample\|contig_ids` |
| `species`, `haplotype`, `sample`, `platform`, `data_mode`, `bioproject`, `engine`, `engine_group` | 归属与溯源 |
| `source_type` | `single_segment` / `multi_segment_same_chr` / `multi_segment_inter_chr` |
| `n_segments` | 组成片段数（单段为 1） |
| `assembled_length_bp` | Σ 各段长度（环状分子实际序列长度） |
| `span_bp` | 仅 `same_chr` 给跨段跨度；`inter_chr` 记 `NA` |
| `chroms_involved` | 涉及染色体列表，`;` 分隔 |
| `segments_summary` | 如 `Chr1:251311957-251312592;Chr6:56537549-56537926` |
| `multi_mapping` | `yes` 仅 CircleSeeker Mecc |
| `support` / `support_type` | 沿用该引擎口径 |
| `n_loci` / `locus_uids` | 不写在事件表内，统一由 `eccDNA_locus_ro_event_map.tsv.gz` 给出（`threshold, event_uid, n_loci, locus_uids`） |

**片段明细表 `eccDNA_locus_segments.tsv.gz`（一行一个片段，RO 的唯一输入）**

| 列 | 含义 |
|---|---|
| `segment_uid` | `event_uid#seg<order>` |
| `event_uid` | 关联事件主表 |
| `seg_order` | 环形结构中的拼接/排列顺序 1..n（沿用原生顺序：`regions` 竖线、`contig_loci` 逗号、`location` 分号） |
| `chrom`, `start`, `end`, `strand` | 片段自身坐标与方向；FLEd Mulseg 无逐段链向 → `.` |
| `seg_length` | `end-start` |
| `junction_partner` | 顺序确定时记下一段 `segment_uid`（末段指回首段）；否则 `NA` |
| `junction_type` | `adjacent` / `closing` / `NA` |
| `species`, `haplotype`, `sample`, `bioproject`, `engine`, `engine_group`, `support` | 与事件一致的归属列 |

**硬规则**：

1. RO、`bedtools intersect`、ATAC/DMR/TE/基因映射、长度分布**一律用片段表**；
2. Circos / 多区域结构图用**事件表 + 片段对**（`n_segments ≥ 2` 画连线，`=1` 走密度/柱状），与 `Figure2_multiregion/representatives.tsv` 同构；
3. 同一事件的不同片段可落在**不同 locus**（跨染色体必然如此），禁止为让事件「完整」而把不同染色体的段并成一个 locus；
4. locus 汇总表的 `chrom` 唯一，绝不出现 `multi`。

### 15.5 分桶与边构造

- 桶键 `(species, haplotype, chrom)`，桶内按 `start` 排序。
- 剪枝：只扫 `start < end_A` 的 B，先判 `min(len) >= t * max(len)`，再算 `inter`。
- **三档一次读入**：同一次扫描为 0.50 / 0.80 / 0.90 各维护一套并查集，避免三次全量 I/O。
- 边规则只保留 `reciprocal`，不引入 `breakpoint` 或 `containment`。

### 15.6 连通分量与链式传递

- 连边后用并查集取连通分量：A–B、B–C 达标而 A–C 不达标时，A/B/C 仍同簇。
- 不做 clique 化：会把重复区的连续位点切碎，且与一遍扫描实现不一致。
- `min_internal_ro`（`n_records ≤ 50` 时计算，否则 `NA`）暴露簇内最弱连线；`dispersed = span / median_length > 2` 标记被拉长的簇。

### 15.7 代表区间、locus 标识与汇总表

- 代表区间：并集包络 `start=min(start)`、`end=max(end)`；另存 `median_start/median_end` 作抗噪备选。
- `locus_uid = "ro{050|080|090}|{species_key}|{chrom}:{start}-{end}"`；坐标变化即换 ID，不用自增序号。
- 汇总表字段：`locus_uid, species, haplotype, chrom, start, end, length, median_start, median_end, span_ratio, size_group, n_records, n_events, n_multiseg_events, event_ids, n_tools, tools, n_short_read_tools, n_long_read_tools, n_samples, samples, n_projects, projects, support_by_engine, max_support, total_support, strand_plus_n, strand_minus_n, strand_unknown_n, strand_concordance, strand_label, strand, strand_status, circrna_only_tools, oversized, dispersed, min_internal_ro, evidence_class`。
- 成员表字段：`locus_uid, segment_uid, event_uid, seg_order, n_segments, source_type, species, haplotype, sample, bioproject, engine, engine_group, chrom, start, end, strand, support, ro_to_span`。
- `samples` / `projects` / `event_ids` 超过 20 个时写前 20 个 + `+n`，完整名单回查成员表与 `event_map`。
- `size_group` 按并集长度重判：`eccDNA < 100 kb`、`ecDNA ≥ 100 kb`。

### 15.8 支持度、链一致度与证据分层

- 引擎归属固定：短读 = CIRCexplorer2 / CircleFinder / find_circ；长读 = CircleSeeker / FLEd / Flye。
- `n_tools` / `tools`：不同引擎数（本轮上限 6）。
- `n_samples` / `samples`：不同 `sample` 数；**同一样本的多引擎、多单倍型只计 1**。
- `n_projects` / `projects`：不同 `bioproject` 数，用于区分「同项目技术重复」与「跨项目重现」。
- `n_events` / `n_multiseg_events`：成员片段来自多少事件、其中多少是多段事件。
- 链一致度：只用 find_circ / CircleSeeker / FLEd / Flye 的 `strand`；CIRCexplorer2（恒 `+`）与 CircleFinder（无链列）一律按 `.`。`strand_concordance = max(plus,minus)/(plus+minus)`（分母 0 记 `NA`）；`strand_label` 六态：`all_plus` / `mostly_plus`（≥0.80）/ `both`（<0.80 且两侧都有）/ `all_minus` / `mostly_minus` / `unknown`。`strand` 与 `strand_status` 按 4.2 解析（`+`/`-` 并存 → `.` + `conflict`）。
- `circrna_only_tools = yes`：`tools ⊆ {CIRCexplorer2, find_circ}`，按 3.1 只作候选层。
- `evidence_class`（与 S1–S4 无关）：`E1` = `n_tools ≥ 2` 且 `n_samples ≥ 2` 且 `n_long_read_tools ≥ 1`；`E2` = `n_tools ≥ 2` 且 `n_samples ≥ 2`；`E3` = 两者其一；`E4` = 单引擎单样本；`circrna_only_tools=yes` 且无长读的降一级。

### 15.9 三档产物与命名

| 阈值 | 汇总表 | 成员表 |
|---|---|---|
| 0.50 | `eccDNA_locus_ro050.tsv.gz` | `eccDNA_locus_ro050_members.tsv.gz` |
| 0.80 | `eccDNA_locus_ro080.tsv.gz` | `eccDNA_locus_ro080_members.tsv.gz` |
| 0.90 | `eccDNA_locus_ro090.tsv.gz` | `eccDNA_locus_ro090_members.tsv.gz` |

三档同结构同字段。主口径指定流程：先出 `stats` 与 `threshold_compare`，比较 `n_loci`、`n_tools≥2` 占比、`n_samples≥2` 占比，由用户书面指定主版本；未指定前下游按 0.80 读取并在图注写明阈值。不做阈值插值，不生成并集表。

### 15.10 阈值敏感性统计

`eccDNA_locus_ro_stats.tsv`：`threshold, species, haplotype, n_loci, n_members, n_events, n_multiseg_events, n_tools_ge2, n_samples_ge2, n_long_read, median_length, n_oversized, n_dispersed, pct_tools_ge2, pct_samples_ge2`，末尾 `TOTAL` 行。

`eccDNA_locus_ro_threshold_compare.tsv`：`pair, species, n_loci_low, n_loci_high, median_low_loci_per_high_locus, p95_low_loci_per_high_locus, pct_high_loci_unchanged`；用成员表 `segment_uid` 在两档间 join，统计「高阈值的一个 locus 在低阈值被拆成几个」，只统计、不回写。该表由 `build_locus_ro_compare.py` 单独生成，`build_locus_ro_merge.py` 只出 `stats` 与 `event_map`。

### 15.11 与现有资产的关系

- 服务器旧位点层（明细/精确键/邻近簇）已于 2026-12-13 归档（8.5），本层不读、不覆盖，也不以其作为口径依据。
- `Figure2_ecc_length_distribution_density.R`（六引擎按 `species/chrom/start/end` 去重、`support` 取各引擎最大值）与 `Figure2_multiregion_*` 已是六引擎口径，RO 层沿用同一引擎集合，可复用其去重与代表事件逻辑。
- 下游 `eccAnnotation` / `eccATAC` / `eccDiff` / `eccEvolution`：片段级用 `segment_uid → locus_uid`；事件级用 `event_uid → locus_uids` 做跨区段组合统计。
- 置信分层两表不动，S1–S4 语义仍缺（8.4）。

### 15.12 实现与运行（2026-12-13 已执行，RO 层已于 2026-12-17 全部归档、不再需要）

- 脚本（已归档）：`_archive/_ro_layer_20261217/scripts/build_locus_ro_events.py`（事件/片段两层）、`build_locus_ro_merge.py`（三档 RO + stats + event_map）、`build_locus_ro_compare.py`（阈值敏感性对比）；同批分析脚本 `legacy/backfill_ro_metadata.py`（platform/data_mode/bioproject 回填，样本表缺失时用 tracking 兜底）、`legacy/analyze_ro_chain_inflation.py`（链式膨胀诊断）、`legacy/analyze_ro_breakpoint_deviation.py`（断点偏差经验分布）、`legacy/analyze_ro_coordinate_match.py`（0/1 bp 匹配模型与链向验证）仅作历史参考。
- 参数：`--data-dir`（默认 `PROJ_ROOT/02 萃取/eccDatabase`）、`--thresholds 0.5,0.8,0.9`、`--species`、`--out-dir`、`--min-len`、`--max-members-warn 10000`、`--dispersed-ratio 2`、`--limit-rows`。
- 一次读入、三档并查集同时推进；按 `species → haplotype → chrom` 顺序写出；先写 `*.tmp` 再 `os.replace`，任一档失败不覆盖旧文件。
- 运行顺序：六张引擎表 → 事件/片段两层 → RO 三档 → stats/compare。
- 资源：片段层常驻内存约 3–5 GB（25,807,357 × 12 字段 + 三套并查集）；三档产物合计 5–8 GB。

### 15.13 验收

1. 片段守恒：事件表 `n_segments` 之和 = 片段表行数；单段事件恒 1；`seg_order` 为 1..n 无缺口。
2. 拆段对账：FLEd 772→1,660、Flye 1,887→4,249、Cecc 154→583；Flye 行坐标与 `contig_loci` 第一段一致。
3. 归属完整：每片段 `event_uid` 可在事件表查到；`assembled_length_bp = Σ seg_length`。
4. 每档成员表行数 = 25,807,357；`locus_uid` 双向可查。
5. 同一精确 `(species, haplotype, chrom, start, end)` 的任意两片段在任三档中 `locus_uid` 相同。
6. `n_loci(0.50) ≤ n_loci(0.80) ≤ n_loci(0.90)`；每档 `n_tools ≤ 6`、`n_samples ≥ 1`、`n_events ≥ 1`。
7. 多段事件：跨染色体事件各段必须落在不同 `chrom` 的 locus；任何 locus 的 `chrom` 不得为 `multi`。
8. 链向自检：`strand_label=all_plus` 的 locus `strand_minus_n=0`；`conflict` 的 locus `plus/minus` 均 > 0。
9. 已知位点：`ecc757`、`ecc11689` 三档各归并为唯一 locus。
10. 抽查 20 个 locus：手工复算 `RO ≥ 阈值`，`start/end` 等于成员最值。
11. `oversized=yes` 数量与最大 `n_records` 写入 `stats`，并与 CIRCexplorer2 的 1,710 万行量级对照。

### 15.14 风险与默认处理

- 链式传递 + 重复区：用 `dispersed` / `oversized` 标记，不删。
- CIRCexplorer2、CircleFinder 无有效方向，链一致度只反映 4 款引擎；`strand_label` 不能当生物学方向结论。
- 多段事件按包络取值即失真；跨染色体段分属不同 locus 是预期结果。
- CircleSeeker Mecc 是多映射，不得拆段、不得算 `n_segments > 1`。
- 三档表体积与磁盘：重建前先归档。
- 六张引擎表日后重建时，三档表必须整体重跑，禁止增量修补。
- `total_support` 不作置信度：CE2 junction reads、Flye contig 数、CircleFinder split reads 语义不同。

### 15.15 链式膨胀与断点偏差实测（2026-12-13）

**A. 链式膨胀**（`span_ratio = 包络长度 / 成员长度中位数 > 2`）

| 阈值 | loci | 膨胀 loci | 膨胀内成员 | 占全部成员 | severe* |
|---|---:|---:|---:|---:|---:|
| 0.50 | 2,954,932 | 208,651 | 18,441,821 | 71.5% | 3,488 |
| 0.80 | 5,982,406 | 16,742 | 8,119,200 | 31.5% | 244 |
| 0.90 | 7,846,282 | 2,124 | 5,204,295 | 20.2% | 76 |

\* severe = `span_ratio > 10` 或 locus > 1 Mb。

0.80 下膨胀 loci 的成员 start 偏移分箱（end 几乎对称）：0–100 bp 43.1 万、100 bp–1 kb 226 万、1–10 kb 147 万、10–100 kb 156 万、100 kb–1 Mb 58 万、>1 Mb 183 万；逐 locus 的 p90 偏移中位数只有 275 bp。也就是说多数膨胀是**轻度**的（包络约为成员中位长度的 2–4 倍），极端长度来自引擎自身的超长区间：CE2 有 1,841,136 条 >1 Mb（其中 988,640 条 >10 Mb），CircleFinder 26,757 条，find_circ 771 条，FLEd 280 条，Flye 0 条。最极端例子：`Cryptomeria NC_081411.1:2,183,195-861,401,047`（859 Mb，83 成员）、`Triticum 3B:280,611-830,595,329`（830 Mb，1,254 成员），其成员本身就是几百 Mb 的 CE2 区间。

**B. 断点偏差经验分布**

在 0.80 / 0.90 的 locus 内取两类可比记录对：`cross_tool`（同一样本、不同引擎）与 `cross_sample`（同一引擎、不同样本），统计 `|Δstart|`、`|Δend|`、`RO`、`|Δlength|`，按引擎对/引擎、平台、是否同 BioProject、长度类分层。0.80 共 1,751 万跨软件对、8,624 万跨样本对；0.90 为 1,507 万 / 6,149 万。下表为 0.80、`eccDNA < 100 kb`、单位 bp（RO 除外）。

| 分层 | n 对 | Δstart P50 / P90 / P95 / P99 | Δend P50 / P90 / P95 / P99 |
|---|---:|---|---|
| CE2 × CircleFinder（短读） | 17,290,791 | 16 / 256 / 473 / 1,170 | 16 / 256 / 474 / 1,176 |
| CircleFinder × find_circ（短读） | 84,298 | 4.8 / 39 / **56** / 115 | 4.5 / 39 / **56** / 116 |
| FLEd × Flye（长读） | 79,955 | 0.6 / 11 / **55** / 397 | 1.3 / 13 / **60** / 411 |
| CE2 × find_circ（短读） | 18,801 | 2.2 / 77 / 148 / 1,022 | 2.3 / 78 / 149 / 937 |
| CE2 跨样本（同项目） | 41,511,878 | 49 / 290 / 613 / 5,469 | 47 / 277 / 569 / 5,032 |
| CircleFinder 跨样本（同项目） | 39,125,079 | 35 / 145 / 195 / 388 | 34 / 144 / 194 / 389 |
| FLEd 跨样本（同项目） | 104,660 | 153 / 859 / 1,343 / 2,519 | 159 / 859 / 1,307 / 2,540 |
| Flye 跨样本（同项目） | 15,276 | 73 / 346 / 557 / 1,158 | 78 / 393 / 626 / 1,208 |
| CircleSeeker 跨样本（同项目） | 3,376 | 0.8 / 79 / 123 / 191 | 0.7 / 15 / 33 / 86 |

**结论与建议**：

- **10 bp 过严**：CE2 × CircleFinder 的 P50 已达 16 bp，跨样本 CE2 的 P50 为 49 bp；用 10 bp 判「同一断点」会拆掉大多数真实重复。
- **短读分裂比对**（CircleFinder / find_circ）P95 ≈ 56 bp → 断点容差取 **50 bp** 与数据一致。
- **长读组装**（FLEd / Flye）跨软件 P95 ≈ 55–60 bp，但跨样本 P95 达 557–1,343 bp：组装边界在样本间不稳定，不能用 50 bp 判定同一位点，建议长读跨样本只用 RO、不叠加断点判等。
- **CE2 存在系统性边界偏差**（对 CircleFinder P95 473 bp、跨样本 P95 613 bp），与 3.1「CE2 只作候选层」一致；不应把 CE2 的断点当作精确定位。
- 因此保留两层判定：**RO 0.50/0.80/0.90 定同一位点**；**断点容差仅用于「同一断点」的展示与验证**——短读 50 bp、长读跨软件 200 bp、长读跨样本不设断点判等。

**C. 元数据**：首轮生成的 platform / data_mode / bioproject 为空（服务器 `eccAnnotation/` 没有 `eccDNA_samples_info.tsv`），已用 `eccDNA_samples_info.tsv` + `eccDNA_run_tracking.tsv` 兜底回填，六引擎缺失率均为 0%。

**D. 0/1 bp 软件匹配模型检验**（0.80，跨软件同一样本，绝对差）

模型约定：`(0,0)` 匹配、`(1,0)` 匹配、`(0,1)` 不匹配、`(1,1)` 匹配、任一 >1 不匹配。

| 引擎对 | n 对 | (0,0) | (1,0) | (0,1) | (1,1) | 其他 | 模型判为匹配 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 全部 | 17,492,361 | 13.27% | 0.57% | 6.81% | 0.86% | 78.49% | **14.69%** |
| CE2 × CircleFinder | 17,335,127 | 13.22% | 0.56% | 6.80% | 0.84% | 78.58% | 14.62% |
| CE2 × find_circ | 20,337 | 30.86% | 0.41% | 0.89% | 10.92% | 56.92% | 42.19% |
| CircleFinder × find_circ | 84,432 | 3.10% | 1.87% | 2.84% | 1.48% | 90.71% | 6.45% |
| FLEd × Flye | 79,955 | 40.50% | 0.23% | 20.46% | 0.15% | 38.66% | 40.88% |

链方向验证（仅 FLEd × Flye 两边都有方向）：正链 `(1,0)=0.26%`、`(0,1)=19.69%`；负链 `(1,0)=0.29%`、`(0,1)=20.61%`。**未观察到「正链富集 (1,0)、负链富集 (0,1)」**；两个链向都以 `(0,1)` 为主，差异 <1 个百分点。

结论：0/1 bp 模型在整体数据上只能覆盖 14.7% 的跨软件对（CE2 × CircleFinder 因区间定义不同，78.6% 落「其他」），且 `(0,1)` 在两个链向都大量出现（FLEd × Flye 约 20%），说明它更像**坐标体系差异（end 的 0/1-based 约定）**，而不是链方向效应。因此该模型不宜作为唯一位点合并判据：应把 `(0,1)` 当作坐标归一化处理，合并仍用 RO。

**E. 有符号偏移（Δ = 软件 B − 软件 A，A/B 按引擎名排序；0.80，跨软件同一样本）**

条件 1：`ΔEnd = 0` 时 `ΔStart` 的分布

| 引擎对 | n | ΔStart=0 | +1 | −1 | 其他 |
|---|---:|---:|---:|---:|---:|
| 全部 | 2,856,016 | 81.3% | 3.2% | 0.3% | 15.2% |
| CE2 × CircleFinder | 2,810,339 | 81.5% | 3.2% | 0.2% | 15.0% |
| CE2 × find_circ | 6,477 | 96.9% | 0.3% | 1.0% | 1.8% |
| CircleFinder × find_circ | 15,793 | 16.6% | 1.2% | 8.8% | 73.4% |
| FLEd × Flye | 23,367 | 91.7% | 0.2% | 0.3% | 7.9% |

条件 2：`ΔStart = 0` 时 `ΔEnd` 的分布

| 引擎对 | n | ΔEnd=0 | +1 | −1 | 其他 |
|---|---:|---:|---:|---:|---:|
| 全部 | 5,098,036 | 45.5% | **21.8%** | 1.6% | 31.1% |
| CE2 × CircleFinder | 5,027,344 | 45.6% | **21.8%** | 1.6% | 31.0% |
| CE2 × find_circ | 6,630 | 94.6% | 1.9% | 0.8% | 2.6% |
| CircleFinder × find_circ | 20,274 | 12.9% | 6.7% | 5.2% | 75.3% |
| FLEd × Flye | 43,788 | 48.9% | **24.3%** | 0.4% | 26.3% |

条件 3：两端同时 ±1 bp（`|ΔStart|=|ΔEnd|=1`）

| 引擎对 | n | (+1,+1) | (+1,−1) | (−1,+1) | (−1,−1) |
|---|---:|---:|---:|---:|---:|
| 全部 | 149,673 | 31.6% | 22.0% | 3.0% | 43.4% |
| CE2 × CircleFinder | 146,124 | 31.1% | 22.5% | 2.8% | 43.6% |
| CE2 × find_circ | 2,221 | 59.4% | 0.3% | 0.6% | 39.7% |
| CircleFinder × find_circ | 1,252 | 41.9% | 5.9% | 22.6% | 29.6% |
| FLEd × Flye | 76 | 35.5% | 0.0% | 60.5% | 3.9% |

**链向检验（FLEd × Flye）**：正链 `ΔStart=0` 时 `ΔEnd=+1` 占 23.7%、−1 占 0.5%（n=15,566）；负链为 24.5% / 0.5%（n=7,049）；`both_1bp` 正链 31 对、负链 14 对。**正负链没有可分辨的差异**，不支持「链方向决定 ±1 bp 偏移方向」。

**结论**：

- 终点相同时，起点几乎不变（81.3% 为 0，±1 合计 3.5%）；
- 起点相同时，终点出现显著的 **+1 偏移**（21.8% vs −1 的 1.6%；CE2×CircleFinder 21.8% vs 1.6%，FLEd×Flye 24.3% vs 0.4%）——B 引擎（CircleFinder、Flye）的 end 比 A 大 1 bp，符合「1-based inclusive vs 0-based half-open」的 end 约定差；
- 但方向随引擎对变化（CircleFinder×find_circ 的 ΔStart=−1 占 8.8%），**不存在全局统一方向**；
- 两端同时 ±1 时以同向平移为主（(−1,−1) 43.4% + (+1,+1) 31.6% = 75.0%）；
- 因此 ±1 bp 是**引擎对的坐标约定差**，与链方向无关；应逐引擎对登记 end 约定并归一化，合并仍用 RO。

**F. 跨引擎 dedup 表的全体配对偏移矩阵（RO ≥ 0.8，2026-12-14）**

配对规则：两引擎的跨样本去重表（5.6）在**同一 `(species, haplotype, chrom)`** 内、区间有重叠且 **RO ≥ 0.8** 的所有记录对；Δ = 软件 B − 软件 A（A/B 按引擎对顺序）。四对总对数：CIRCexplorer2 × CircleFinder 273,050,039；CIRCexplorer2 × find_circ 1,993,778；CircleFinder × find_circ 732,629；FLEd × Flye 106,686。逐格计数见 `cross_engine_offset_matrix.tsv`（列 `engine_pair, dstart, dend, n_pairs`）。

读法：CE2 × CircleFinder 的 94.66% 落在 `other × other`（两者区间定义不同，即使 RO ≥ 0.8 也常是 20% 级边界差）；可读信号集中在 `0/0`（0.84%）、`0/+1`（0.41%）与 `+1/+1`（0.03%）。FLEd × Flye 的 `0/0` 为 29.92%、`0/+1` 为 14.93%，其余以 `other × other`（33.16%）与 `other/0`、`0/other` 为主。

### 15.16 后续

- ecc_finder 已于 2026-12-17 交付（16.5），CircleMap 已于 2026-12-19 交付（16.8，第 8 个引擎）；重建 RO/位点合并时按同一 schema 追加（`n_tools` 上限随后扩至 8，CircleMap 取 `support` 列、无链按 `.`，两分支按 `source_type` 区分）；CReSIL 交付后再追加至 9。
- 待 S1–S4 口径补齐后，再决定 `evidence_class` 是否作为其输入。
- 下游默认按 `evidence_class ∈ {E1,E2}` 或 `n_tools ≥ 2 且 n_samples ≥ 2` 取高置信位点，其余保留全量。

## 十六、引擎表增量更新记录

### 16.1 2026-12-17 Triticum aestivum 补跑结果并入（FLEd / Flye）

- 来源：cmnode `~/PlanteccDNADB/eccDNA_results/Triticum_aestivum_longread/long_read/{fled,flye_minimap2_asm5}`。相关样本目录已同步拷贝到 lab65 同名目录（lab65 的 wheat `fled` 59→80、`flye_minimap2_asm5` 59→65，与 cmnode 一致）。
- **FLEd**：新增 21 个样本（ERR12724337、ERR12724342、ERR12724344、ERR12724348、ERR12724350、ERR12724352、ERR12724358、ERR12724365、ERR12724376、ERR12724378、ERR12724380、ERR12724384、ERR12724389、ERR12724390、ERR12724391、ERR12724396、ERR12724399、ERR12724404、ERR12724405、ERR12724410、ERR6326021），新增 231,564 行（OnesegJunction 231,421、MulsegFullJunction 143）与 217,544 条 FASTA 记录。`FLEd.tsv.gz` 97→118 样本、640,751→872,315 行；`FLEd.fasta.gz` 591,902→809,446 条。
- **Flye**：分三批并入。第一批 6 个样本（ERR12724376、ERR12724389、ERR12724390、ERR12724391、ERR12724405、ERR6326021）已有完整 remap 链，新增 20,137 个位点、31,208 条 FASTA 记录；第二批 6 个样本（ERR12724342、ERR12724348、ERR12724350、ERR12724365、ERR12724384、ERR12724396）原先只完成组装与环状 contig 提取，2026-12-17 在 cmnode 用 `run_flye_remap.sh` 复用缓存补跑 remap 链（6/6 `status=ok`）后再并入，新增 12,475 个位点、16,708 条 FASTA 记录；第三批 9 个样本（ERR12724337、ERR12724344、ERR12724352、ERR12724358、ERR12724378、ERR12724380、ERR12724399、ERR12724404、ERR12724410）的组装来自 batch_06/07/08、早已完成，但从未跑过提取与 remap，2026-12-17 用 `flye_remap_one.sh`（SLURM array `submit_flye_remap9.sbatch`，同容器同命令）手工补齐，新增 29,372 个位点、40,066 条 FASTA 记录（9/9 `status=ok`）。合计 21 个 wheat 样本，`Flye.tsv.gz` 97→118 样本、149,744→211,728 行；`Flye.fasta.gz` 203,365→291,347 条；`Flye_remap_qc.tsv.gz` 106→127 行。
- **排序与对齐**：新样本按 `(species, sample)` 插入 wheat 区块；Flye FASTA 块按 `Flye_remap_qc.tsv.gz` 行序重建（同时修正 hap2 块此前被追加到文件末尾、与 QC 行序不符的问题，127 块逐一校验）；FLEd FASTA 新记录追加到文件末尾（表头第二列含 sample，按表头 join，不依赖位置）。
- **脚本**：FLEd 用 `merge_fled.py`（先在已交付样本 ERR12724336 上复现 16,397 行与 31,058 行 FASTA 逐字节一致，再用于新样本）；Flye 用 `merge_flye.py`（collapse 复现断言照旧通过）；三次拼装分别用 `_archive/_wheat_update_20261217/update_wheat_20261217.py`、`_archive/_wheat_remap_20261217/update_flye_remap6.py`（通用，后两批都用它）与 `_archive/_wheat_remap9_20261217/`。`merge_fled.py` 同时上传 lab65 `eccDatabase/`；两批 remap 补跑脚本 `run_flye_remap.sh`/`submit_flye_remap.sbatch` 与 `flye_remap_one.sh`/`submit_flye_remap9.sbatch` 留在 cmnode `eccDNA_results/batch_runs/wheat/`。
- **元数据**：`out/merged/eccDNA_run_tracking.tsv` 中 21 行 `fled=true`、21 行 `flye=true`，并重算 `n_engine_outputs` / `engines_with_output`；`out/merged/eccDNA_engine_inventory.tsv` 同步为 FLEd yes 118、Flye yes 118（与引擎表样本数一致）。
- **归档**：`_archive/_wheat_update_20261217/`（第一批）、`_archive/_wheat_remap_20261217/`（第二批）、`_archive/_wheat_remap9_20261217/`（第三批）：旧 in/FLEd/Flye 表与 columns、旧 tracking/inventory、旧 eccDatabase.md、`fasta_before.sha256`、脚本与 `change_summary.tsv`。

### 16.2 尚未并入的 cmnode 结果

- 无其它待并入样本：cmnode 的 `Triticum_aestivum_longread` 中，21 个新增 wheat 样本的 FLEd 与 Flye 结果均已入库；ecc_finder 已在 16.5 交付（8 个长读数据集、127 样本）。
- 仅保留待另立任务处理的独立分支：长芒苋 CIDER-seq `SRR16958693`（CIDER-Seq2 分支，未纳入 9 引擎 eccDNA 库；见 16.5）。

### 16.3 下游产物处置（2026-12-17）

- **RO 三档层已归档**：本地 `out/merged/` 下 9 个 RO 统计/诊断表（`eccDNA_locus_ro_*`、`eccDNA_ro_*`）移入 `_archive/_ro_layer_20261217/`；lab65 `eccDatabase/ro_layer/`（4.8 GB，含 ro050/080/090 汇总/成员/event_map）移入 `eccDatabase/_archive/ro_layer_20261217/`。RO 层整体归档、不再需要；构建脚本 `scripts/build_locus_ro_*.py` 已移入 `_archive/_ro_layer_20261217/scripts/`，后续不再重建。
- **跨样本去重层已重建 FLEd / Flye 两张**：`out/dedup_cross_sample/FLEd.cross_sample_dedup.tsv.gz` 639,050 → 870,301 loci（`n_samples ≥ 2` 388 → 439），`Flye.cross_sample_dedup.tsv.gz` 149,572 → 211,480 loci（100 → 147）；旧文件在 `_archive/_dedup_update_20261217/`。其余四张引擎表未变，去重表保持 2026-12-14 版本。
- 仍为旧快照、未重建：`out/figures/` 中依赖引擎表或 RO/去重层的统计图；`scripts/analyze_*` 的偏移/链膨胀/断点偏差诊断；`out/merged/cross_engine_offset_matrix.tsv`。
- 引擎层本身（`in/FLEd/`、`in/Flye/`）、`out/merged/` 追踪与清单、两份 `*_columns.md` 已与本次增量同步。
- 2026-12-17 ecc_finder 交付后：跨样本去重层仍只有原 6 个引擎文件（in/FLEd/Flye 为含 wheat 的版本），**不含 ecc_finder**；RO 层、跨引擎交集、偏移矩阵与 figures 均仍是旧快照，需按 7 引擎另行重算（脚本需扩展引擎列表，`support` 取 ecc_finder 的 `read_number`、无链记 `.`）。

### 16.4 流程侧清理：移除项目自造的统一 BED / 过滤汇总链路（2026-12-17）

- `circdna.nf` 在 commit `9270b61`（前置 `4624b1a` 补齐 docs）中删除整条非原生、且与入库无关的链：模块/子流程 `FLED_JUNCTION_TO_BED`、`CRESIL_TO_BED`、`ECC_FINDER_ONT_CSV_TO_BED`、`LONG_READ_FILTERING`（`FILTER_ECCDNA_BY_SUPPORT`、黑名单 intersect、`REPEATS_ANNOTATE`）、`ORGANELLE_TAG`、`COLLECT_LONG_READ_BED`；脚本 `bin/{fled_to_bed,circleseeker_to_bed,convert_cresil_to_bed,eccfinder_ont_to_bed,filter_by_read_support,collect_long_read_bed,annotate_te_overlap,tag_organelle_origin}.py`；参数 `min_read_support`、`blacklist_bed`、`repeats_bed`、`filter_organelle`、`organelle_genome`、`drop_organelle_candidates`、`organelle_min_overlap`；`CircleSeeker` 模块的 `*.circleseeker.bed` 输出一并去掉。
- lab65 / cmnode 上对应发布结果已删除：各数据集 `long_read/filtering/`、`long_read/candidates/`、`ecc_finder_slim/ont/site_bed/`、`long_read/circleseeker/*/*.circleseeker.bed`、`long_read/cresil/*/*.cresil.bed` 以及 `intermediate/` 下的 `FLED_JUNCTION_TO_BED`、`ECC_FINDER_ONT_CSV_TO_BED` 副本；`batch_runs/*/work` 的 Nextflow 任务缓存与 `_archive`/`_retired_*` 中的历史副本未动。
- 本库六张既有引擎表、2026-12-17 交付的 ecc_finder 引擎表、追踪表与所有下游计算均不依赖这些文件（引擎层使用各自原生输出，Flye 层用 `long_read/flye_minimap2_asm5/`，ecc_finder 用 `ont_merge/` 与 `distribution/`），因此本次清理不影响任何交付表。

### 16.5 2026-12-17 ecc_finder 交付与修复（第 7 引擎，ONT 长读）

**交付范围与产物**：8 个长读数据集、127 个 dataset-sample（118 唯一 sample；Amaranthus palmeri hap1/hap2 各 9 个共享 sample ID）。本地新增 `in/ecc_finder/ecc_finder.tsv.gz`（9 列，1,085,194 行）、`in/ecc_finder/ecc_finder.fasta.gz`（1,085,194 条，逐行同序）、`in/ecc_finder/ecc_finder_columns.md`；2026-12-17 复核补齐伴随表：`in/ecc_finder/ecc_finder_evidence.tsv.gz`（1,085,194 行 × 17 列，逐行同序，原始 `refID` + Genrich narrowPeak `peak_name/peak_score/peak_strand/signal_value/p_value/q_value/peak_offset` 证据；全部峰 `peak_strand='.'`）、`in/ecc_finder/ecc_finder_support_reads.tsv.gz`（7,575,598 行 × 11 列，逐位点支撑 read：`read_id/qlen/direction/max_overlap_bp/n_supporting_alignments`，行数=sum(`support`)，每位点去重 read 数=`support`）、`in/ecc_finder/ecc_finder_qc.tsv.gz`（127 行 × 19 列：Genrich 峰 14,983,540、ont_merge 源位点 1,087,243、合并前峰过滤丢弃 13,898,346、paf_filter 400,997,029、delivered 1,085,194、removed 2,049、support_reads 7,575,598、长度统计、distribution 字节数、repair_status），并把 127 张官方 `distribution/<dataset>/<sample>.distribution.png` 复制到本地 `in/ecc_finder/distribution/`。删除行归档 `_archive/_ecc_finder_filter_20261217/removed_rows.tsv.gz`（2,049 行）；合并脚本/清单/汇总/回填台账及伴随表构建脚本在 `_archive/_ecc_finder_merge_20261217/`；元数据更新与排除审计在 `_archive/_ecc_finder_update_20261217/`。列口径：`species sample haplotype chrom start end support repeat_unit ecc_len`（0-based half-open；`support`=原生 `read_number` 独立环状读段数，`repeat_unit`=PAF 比对条数，`ecc_len=end-start`；**无 `strand` 列，下游按 `.` 处理**）；FASTA header `>{chrom}:{start}-{end}\t{sample}\tlength={ecc_len}`。未复制本地的多 GB 原始中间件（minimap2 PAF/BAM、unit/TideHunter FASTA、BAM、genrich_prep SAM、未入选的 13,898,346 个 Genrich 峰）保留在 cmnode，其逐样本数量已全部记入 `ecc_finder_qc.tsv.gz`，对账闭环。

**版本与修复**：
- 原旧流程把 `GENRICH peak` 与 `PAF_FILTER bed` 两通道按完成顺序配对，导致样本错配（小麦 20 个 merge 中 19 个错配；例 `ERR12724336` 旧 4,306 行）。修复为按 `meta.id` 配对（`join(..., by: [0])`）。小麦 80 个样本于 2026-12-16 在 cmnode 重跑（`ERR12724336` 14,581 行、`ERR12724338` 15,352、`ERR6326020` 3,449），作废 lab65 2026-12-12 回填的 59 个旧小麦结果（已归档在 lab65 `.../Triticum_aestivum_longread/ecc_finder_slim/ont_superseded_20261212`，旧台账 `ecc_finder_official_backfill_20261212.tsv` 仅留作历史记录）。
- 7 个非小麦数据集（Alopecurus 7、Amaranthus hap1/hap2 各 9、Arabidopsis 15、Helianthus 1、Nicotiana 4、Solanum 2，共 47 个数据集样本）中 5 个数据集也存在完成顺序不一致，不能直接沿用旧 6 列回填结果（且旧 `repeat_unit` 全为 `.`）。2026-12-17 在 cmnode 用仓库 6 列 `bin/ont_merge.py` 对全部 8 个数据集、127 个样本统一重跑（`repair_ecc_ont_merge_6col.py`；使用 apptainer 镜像 `ecc_finder_slim:1.0.0` 并显式挂载仓库 `bin/ont_merge.py`），127/127 `status=ok`，产出官方 6 列 CSV、`>{refID}:{rstart}-{rend}` FASTA 与 `distribution/*.png`；汇总 `eccDatabase/out/ecc_finder_repair_run_20261217.tsv`。旧结果（cmnode 全部 8 数据集）归档到 `eccDNA_results/_archive_ecc_finder_pre_repair_20261217/`。
- 重跑中发现并修复 `bin/ont_merge.py` 两个数据类型缺陷（拟南芥数字染色体 `1`–`5` 与 `Mt`/`Pt` 混合）：(1) `pandas` 合并位点表与覆盖度表时类型不一致（object vs int64）；(2) `groupby(["chrom","start","end"])` 把 `5` 与 `'5'` 分成不同组，产生重复坐标行且与 FASTA 条数不齐。修复为在 `groupby` 与 `merge` 前对 `chrom`/`p_chrom` 统一 `astype(str)`；随后重跑全部 15 个拟南芥样本（24,349 → 24,347 行，重复坐标清零，例 `SRR24693338` 1,662 → 1,660）。
- 原生参考空间需跨物种映射：Alopecurus `CM054057`–`CM054063`→`Chr1`–`Chr7`、Amaranthus hap1 `CM122056`–`CM122072`→`1A`–`17A`、hap2 `CM122073`–`CM122089`→`1B`–`17B`、Nicotiana `CM067323`–`CM067341`→`Chr1`–`Chr19` 且 `JAXGFW*` 映射到 GFF 内的 `HiC_scaffold_*`。Alopecurus/Nicotiana 在 cmnode 缺原始 CM 参考 FASTA，按既有 `chrom_maps` 由 canonical FASTA 重新生成 `refs/Alopecurus_myosuroides_CM.fasta`、`refs/Nicotiana_benthamiana_CM.fasta`（`scripts/make_cm_refs.py`）；Alopecurus 缺 `JAPCYS*` scaffolds 但该部分行在合并时全部被过滤，不影响保留行序列。
- 映射过滤后：源 CSV 1,087,243 行 → 交付 1,085,194 行，删除 2,049 行（Alopecurus `JAPCYS*` 316；Amaranthus hap1 `JBEFMX*` 656；hap2 `JBEFMY*` 867；Nicotiana `JAXGFW*` 无 GFF seqid 210）。按物种交付行数：Triticum 1,032,703（`Un` 96,514 保留）/ Arabidopsis 24,347 / Amaranthus hap1 10,462 + hap2 10,413 / Helianthus 3,775 / Alopecurus 2,002 / Nicotiana 818（`Chr1`–`Chr19` + 11 个 `HiC_scaffold_*`）/ Solanum 674。
- `ecc_finder_slim/ont/site_bed/` 属项目自造的统一 BED6+read_count 链，已随 16.4 的 commit `9270b61` 从流程与发布结果删除；本次交付不含 `site_bed`，pre-repair 归档 `manifest.sha256` 中 127 条 `site_bed` 哈希对应的文件已按该清理移除（归档目录附 `site_bed_removed_20261217.txt` 说明）。

**元数据更新与排除名单审计（26 → 25）**：
- tracking：21 个新增小麦样本（`ERR12724337` 等，名单同 16.1）`ecc_finder false→true`、`n_engine_outputs 2→3`、`engines_with_output 'fled;flye'→'fled;flye;ecc_finder'`；`ecc_finder=true` 106→127。inventory：21 行 `ecc_finder no→yes`，yes 97→118。
- `ERR12724359`（Triticum aestivum）：其 ecc_finder 2026-12-16/17 修复版完整（21,409 行 CSV / 21,409 条 FASTA，100% 落在自身 narrowPeak；FLEd 3,757 行、Flye 261 行、CReSIL 输出亦在），原排除原因「小麦三代长读 ONT RCA 批次尚未分析完成」已过期 → `status: excluded→analyzing`、`status_reason='analysis in progress; not in current DB'`、`in_integrated_db=no`、`exclusion_reason='NA'`，不自动入 `in_db`；引擎表仍含其全部位点。
- 其余 25 行维持 excluded：12 Arabidopsis WGS/gDNA 对照、6 Amaranthus WGS/HiFi、3 Helianthus WGS、1 Oryza WGS、2 Oryza RNA-Seq/cDNA、1 Amaranthus CIDER-seq `SRR16958693`、0 其它；逐行审计见 `_archive/_ecc_finder_update_20261217/exclusion_audit_20261217.tsv`。更新后 tracking 状态计数：in_db 175 / analyzing 71 / not_analyzed 37 / excluded 25（308 行）。
- **CIDER-seq / SRR16958693 专项**：CIDER-seq（Circular DNA Enrichment and Sequencing）是长读 eccDNA 富集方法（RCA 扩增后 PacBio 测序，reads 常带串联多聚体，需 deconcat/phase）。`SRR16958693` 为 Amaranthus palmeri、BioProject `PRJNA780915`、PacBio RS、`assay=ciderseq`、`library_strategy=AMPLICON`、RCA、`clr`、24,796 reads / 113.6 Mb / 平均 4,581.8 bp / N50 5,626 bp。它是真 eccDNA 富集数据，不属于 WGS/RNA 负对照，但走独立 **CIDER-Seq2 分支**（`circdna.nf` 中 `CIDERSEQ_PIPELINE`：separate→align→deconcat→annotate→phase，`--long_read_identifier ciderseq`；已有 `samplesheets/ciderseq_prod.csv` 含该样本，但生产配置/db 尚未启用，cmnode `eccDNA_results/Amaranthus_palmeri_ciderseq/` 只有空 `pipeline_info`，无任何引擎产出），不属 9 引擎库范畴，因此**维持 excluded**，不塞入 ecc_finder 合并。按当前流程它可支持：可用 CIDER-Seq2 分支（配置就绪后单样本预计几十分钟~1 小时量级）；CReSIL 仅支持 ONT，CircleSeeker 需 hifi+rca+concatemer，均不适配；in/FLEd/in/Flye/ecc_finder 只接 `rca/enriched` assay 不路由该样本（强行映射需去串联且非官方路线，几分钟~十几分钟级）。若未来纳入，需另立任务并单独设计 schema/证据口径。

**验收**：127/127 修复样本 ok；合并表 9 列、1,085,194 行、127 个连续排序样本块、无重复坐标、`support ≥ 3`、`ecc_len=end-start`、`chrom` 全在物种 GFF 白名单；FASTA 1,085,194 条逐行与表同序、header 与序列长度全量匹配；删除行 2,049 行与源行数守恒；tracking/inventory 变更仅 22 个样本（21 小麦 + ERR12724359），既有 6 张引擎表与 `eccDNA_samples_info.tsv` 未改动。
**下游待办**：`dedup_cross_sample` 已按 7 引擎重算并加入 `ecc_finder.cross_sample_dedup.tsv.gz`（2026-12-19 八引擎全量重跑，含 CircleMap）；跨引擎交集/偏移矩阵、figures 与依赖它们的诊断脚本仍为旧快照，需按 8 引擎口径重算；RO 三档层及其构建脚本 `build_locus_ro_*.py` 已整体归档、不再需要。

### 16.6 2026-12-19 gDNA（gdna_full）结果按 `<数据集>_gdna` 分布与样本登记

- **目录分布**：gDNA 分析（`circdna.nf` `gdna` 分支：短读 BWA+去重、长读 minimap2，mosdepth 覆盖 + manta/cnvkit/bcftools/sniffles/cnvpytor/clair3 变异与 `gdna/joint` 联合分析）结果从 cmnode `eccDNA_results/_gdna_full/<species>/` 改为与 eccResults 一致的按数据集顶层目录 `eccDNA_results/<数据集>_gdna/`（`eccDNA_results` 后续改名 `eccResults` 时随之移动；输入 CSV、运行脚本与日志仍留在 `eccDNA_results/batch_runs/gdna_full/`）。

| 结果目录（cmnode `eccDNA_results/`） | 输入样本 | 读段类型 | 已有输出子目录 |
|---|---|---|---|
| `Amaranthus_palmeri_hap1_gdna/` | SRR30359583–88（6） | long_read（PacBio HiFi WGS） | gdna/intermediate/long_read/mosdepth/multiqc/pipeline_info；`gdna/`：clair3、cnvpytor、sniffles |
| `Amaranthus_palmeri_hap2_gdna/` | 同上（6） | long_read | 2026-12-19 08:21 起在 cmnode 运行中（`run_amaranthus_hap2_cmnode.sh`，暂位于 `_gdna_full/Amaranthus_palmeri_hap2/`，完成后更名为 `Amaranthus_palmeri_hap2_gdna/`） |
| `Arabidopsis_thaliana_gdna/` | ERR1830498–501、SRR10163228–39、SRR24335749–761（28） | 16 短读 + 12 ONT 长读 | bwa/gdna/intermediate/long_read/markduplicates/mosdepth/multiqc/pipeline_info/reports/trimgalore；`gdna/`：bcftools、clair3、cnvkit、cnvpytor、manta、sniffles |
| `Artemisia_annua_gdna/` | ERR11535563（1） | short_read | bwa/gdna/intermediate/markduplicates/mosdepth/pipeline_info/reports/trimgalore；`gdna/`：bcftools、manta（lab65 重跑完成后由迁移脚本补齐覆盖更新） |
| `Helianthus_annuus_gdna/` | SRR31773425–27（3） | long_read | gdna/intermediate/long_read/mosdepth/multiqc/pipeline_info；`gdna/`：clair3、cnvpytor、sniffles |
| `Tragopogon_porrifolius_hap1_gdna/` | ERR11535566（1） | short_read | bwa/gdna/intermediate/markduplicates/mosdepth/pipeline_info/reports/trimgalore；`gdna/`：cnvkit |

- **tracking 登记**：`out/merged/eccDNA_run_tracking.tsv` 末尾新增 `gdna_full` 列（yes/no，72 列、308 行）。`yes` 39 行：Amaranthus 6 行（species_key `Amaranthus_palmeri`，同时对应 hap1/hap2 两套 `*_gdna` 结果）、Arabidopsis 28 行、Artemisia 1 行、Helianthus 3 行、Tragopogon hap1 1 行；其余 269 行 `no`（含 Tragopogon hap2 的同一 ERR11535566 行——gdna_full 只针对 hap1 基因组；未跑 gDNA 分析的 Nicotiana/Oryza/Triticum gDNA 行保持 `no`；eccdna 行一律 `no`）。行级明细见 `_archive/_gdna_full_update_20261219/change_summary.tsv`（45 条 dataset 归属映射、39 条唯一行）。
- **未改动**：`eccDNA_samples_info.tsv`（入库样本元数据，口径不变）、`eccDNA_engine_inventory.tsv`（仅九引擎矩阵，gdna 不是 eccDNA 检测引擎）。
- **归档**：`_archive/_gdna_full_update_20261219/`：`before/{eccDNA_run_tracking.tsv,eccDatabase.md,eccDNA_engine_inventory.tsv}`、`before_sha256.txt`、`change_summary.tsv`。

### 16.7 2026-12-19 Circle-Map Repeats 新旧结果差异统计与极端个案核查

对比对象（cmnode `eccDNA_results/<dataset>/circlemap/`）：

- **新**：`repeats/<sample>_circularDNA_repeats_coordinates.bed`（2026-12-10 ~ 12 重跑，Circle-Map 1.1.4 + 兜底包装 `bin/Circle-Map`）
- **旧**：`_old_repeats_20261209/<sample>_circularDNA_repeats_coordinates.bed`（2026-08/09 原管道产出）

范围：13 个数据集 / **119 个样本**（新旧文件数均为 119）。对齐主键：`chrom + start + end`；两侧均为 11 列同一 schema。比较字段：第 4 列 `discordants`（支持读段数）、第 6 列 `score`（以及位点集合本身）。

#### 16.7.1 总体

| 指标 | 旧 | 新 | 变化 |
|---|---:|---:|---:|
| 样本数 | 119 | 119 | — |
| 位点数 | 59,707 | 52,679 | −7,028（−11.8%） |
| 支持读段合计 | 59,116,899 | 29,089,209 | −30,027,690（−50.8%） |
| 新旧共有位点 | — | 24,550 | 占旧 41.1% / 占新 46.6% |
| 旧有新无 | — | 35,157 | — |
| 新有旧无 | — | 28,129 | — |
| 全字段完全一致的共有行 | — | 0 | — |
| 新旧均空的样本 | — | 1 | — |
| 旧有读数、新为空的样本 | — | 3 | — |

#### 16.7.2 共有位点上的支持读段（n = 24,550）

- 下降 23,160，上升 93，持平 1,297
- Δ = 新 − 旧，分位：p1 **−1,699**，p25 **−34**，中位 **−11**，p75 **−4**，p95 **0**，最大 **+3,886**
- 样本级「新支持总数 / 旧支持总数」：中位 **0.382**，范围 0 ~ 0.962
- 118 个旧读数 > 0 的样本**全部下降**，无一个上升

score（第 6 列）Δ 分位：p1 −737.2，p25 −11.41，中位 **−6.19**，p75 −1.39，p95 −0.13。

#### 16.7.3 坐标集合差异

新独有位点 28,129 个中，**8,842（31.4%）** 能在同一条染色体的旧独有位点 ±100 bp 内找到近似位点（属坐标轻微漂移）；其余 19,287（68.6%）是真正的不同位点。

#### 16.7.4 逐数据集

| 数据集 | 样本 | 旧位点 | 新位点 | 共有 | 旧独有 | 新独有 | 旧支持总数 | 新支持总数 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Arabidopsis_thaliana | 45 | 2,359 | 1,251 | 657 | 1,702 | 594 | 6,851,604 | 600,426 |
| Artemisia_annua | 3 | 269 | 109 | 50 | 219 | 59 | 14,614 | 5,067 |
| Beta_vulgaris | 1 | 317 | 218 | 123 | 194 | 95 | 83,061 | 58,416 |
| Cryptomeria_japonica | 2 | 19 | 16 | 7 | 12 | 9 | 1,032 | 661 |
| Cynodon_dactylon | 6 | 98 | 80 | 59 | 39 | 21 | 4,018,550 | 3,386,565 |
| Daucus_carota | 4 | 40 | 31 | 20 | 20 | 11 | 2,361 | 1,581 |
| Lycium_ruthenicum | 2 | 5,357 | 3,260 | 1,375 | 3,982 | 1,885 | 879,199 | 508,284 |
| Nicotiana_benthamiana | 3 | 189 | 151 | 89 | 100 | 62 | 42,582 | 31,631 |
| Oryza_sativa | 39 | 45,264 | 43,683 | 20,241 | 25,023 | 23,442 | 44,872,256 | 23,497,663 |
| Solanum_lycopersicum | 6 | 4,608 | 3,189 | 1,488 | 3,120 | 1,701 | 2,250,101 | 957,724 |
| Tragopogon_porrifolius_hap1 | 3 | 198 | 83 | 35 | 163 | 48 | 18,903 | 3,534 |
| Tragopogon_porrifolius_hap2 | 3 | 219 | 104 | 47 | 172 | 57 | 17,355 | 5,048 |
| Triticum_aestivum | 2 | 770 | 504 | 359 | 411 | 145 | 65,281 | 32,609 |
| **合计** | **119** | **59,707** | **52,679** | **24,550** | **35,157** | **28,129** | **59,116,899** | **29,089,209** |

#### 16.7.5 极端个案

**共有位点支持数降幅最大（Top 10）**

| Δ | 数据集/样本 | 位点 | 旧 → 新 |
|---:|---|---|---:|
| −1,010,455 | Oryza_sativa / ERR10889852 | 5:20059713-20071915 | 1,164,901 → 154,446 |
| −252,983 | Oryza_sativa / ERR12389803 | 3:28260093-30978633 | 259,371 → 6,388 |
| −218,453 | Oryza_sativa / ERR12389800 | 3:28260093-30978635 | 222,604 → 4,151 |
| −169,184 | Cynodon_dactylon / CRR3168888 | GWHDUCR00000004:4919186-15163780 | 838,880 → 669,696 |
| −140,733 | Oryza_sativa / ERR10889855 | 8:26052519-26057266 | 285,693 → 144,960 |
| −102,433 | Oryza_sativa / ecc-ct-L1 | 1:29719-31410783 | 204,944 → 102,511 |
| −86,451 | Oryza_sativa / ERR12389808 | 5:20059711-20072686 | 219,282 → 132,831 |
| −84,607 | Oryza_sativa / ERR10889854 | 5:20059703-20072027 | 205,917 → 121,310 |
| −82,847 | Cynodon_dactylon / CRR3168890 | GWHDUCR00000004:4919187-15163780 | 413,737 → 330,890 |
| −56,147 | Oryza_sativa / ecc-dt4-R2 | 11:14386450-14423180 | 121,588 → 65,441 |

**支持总数降幅最大 / 归零的样本**

| 数据集/样本 | 旧 → 新 | 新旧比 |
|---|---:|---:|
| Arabidopsis_thaliana / ERR6326076 | 48,532 → 0 | 0 |
| Arabidopsis_thaliana / ERR6326077 | 11,667 → 0 | 0 |
| Oryza_sativa / ERR1830504 | 5,713 → 0 | 0 |
| Arabidopsis_thaliana / ERR6326075 | 56,483 → 24 | 0.0004 |
| Oryza_sativa / ERR1830502 | 9,616 → 22 | 0.002 |

（降幅最小的是 Cynodon 的三个样本，比值约 0.85；其余数据集都在 0.38 以下或直接归零。）

#### 16.7.6 解读

1. **差异是系统性的，不是随机波动**：118 个有读数的样本新结果全部低于旧结果，中位比值 0.382；位点集合也只剩 41% 重合。
2. **输入未变**：`markduplicates/bam/<sample>.md.bam` 的时间戳与旧 repeats 同月（Arabidopsis 2026-08-06、Oryza 2026-08-28、Nicotiana 2026-08-09），即两次使用的是同一份 BWA + markdup 产物；git 记录中 Circle-Map 镜像 tag 自 2026-07-01 起未变，`ext.args` 也均为空。
3. **环境存在一处明确差别**：旧结果由 `circle_map.py Repeats ...` 产出，而当前拉取的 `quay.io/biocontainers/circle-map:1.1.4--pyh5e36f6f_2` 镜像里**没有 `circle_map.py`**（只有 `Circle-Map`，也没有 samtools）。这说明 2026-08 实际用的镜像与现在拉取的不是同一份构建（biocontainers 重建/重推了同名 tag，或当时用的是另一镜像）。
4. 最合理的解释：新旧分别由不同构建的 Circle-Map（含 pandas / pybedtools 等依赖差异）或不同 ReadExtractor 行为产出，导致支持读段数整体下降、通过 0.6 比值的位点也减少。
5. 现有证据无法把差异进一步归到某个具体包或函数；若要确认，需找到旧镜像构建复跑同一样本对照。

#### 16.7.7 产物与复现

- 逐样本：`per_sample.tsv`（119 行）
- 逐数据集：`per_dataset.tsv`（13 行）
- 本地目录：`_archive/_repeats_diff_20261219/`（`per_sample.tsv`、`per_dataset.tsv`）
- 服务器：`/home/siyangming/PlanteccDNADB/_repeats_diff_20261219/{per_sample.tsv,per_dataset.tsv,diff.py,diff2.py}`（cmnode）
- 统计口径：位点主键 `chrom+start+end`；`Δ = 新 − 旧`；"旧独有/新独有"为未共享位点数；"近似匹配"判定为同染色体 ±100 bp 内存在旧独有位点。

#### 16.7.8 极端个案核查（2026-12-19）

##### 旧结果的读数几乎全部来自细胞器（Pt / Mt）巨区间

| 样本 | 旧支持总数 | 最大位点 | 占比 |
|---|---:|---|---:|
| Arabidopsis ERR6326076 | 48,532 | **Pt:84151-154687 = 48,476** | 99.9% |
| Arabidopsis ERR6326077 | 11,667 | **Pt:84139-154684 = 11,604** | 99.5% |
| Arabidopsis ERR6326075 | 56,483 | **Pt:84144-154695 = 56,275** | 99.6% |
| Oryza ERR1830504 | 5,713 | **Mt:1-134679 = 3,076** + **Mt:144461-489450 = 2,570** | 98.8% |
| Oryza ERR1830502 | 9,616 | **Mt:1-134698 = 5,451** + **Mt:144413-489096 = 4,041** | 98.7% |

这 4 个归零/近归零样本的旧读数几乎都是一个覆盖叶绿体或线粒体大半的巨区间；把它们去掉后，这几个样本剩下的核染色体位点只有 20–112 条读段。

##### 复现实验（ERR6326076，md.bam 在 cmnode 直接跑）

| 试验 | 结果 |
|---|---|
| 原样重跑（ReadExtractor 默认 `-q 10`）→ Repeats | **0 行**（复现新结果） |
| md.bam 直接跑 Repeats（跳过候选提取） | 20 行，**不含 Pt 行** |
| ReadExtractor 改 `-q 0` → Repeats | 找到同一坐标 **Pt:84151-154687，71,826 reads**，但 `start_ratio 0.431 / end_ratio 0.0016` → **被 0.6 阈值过滤掉** |
| 旧结果同一坐标 | `Pt:84151-154687, 48,476`，`start_ratio 0.594 / end_ratio 0.671` → 通过 |

过程量化：

| 阶段 | Pt 读段 | Pt 带 XA 读段 |
|---|---:|---:|
| md.bam（全量） | 392,116 | 252,433 |
| 当前 ReadExtractor 候选 BAM | 32,820 | 1,295 |

即：该位点并非没数据，而是两层原因叠加：
1. **候选 BAM 里 Pt 读段大量丢失**（XA 读段 252,433 → 1,295）；
2. 即便用 `-q 0` 把 Pt 找回来，`end_ratio` 也只有 0.0016，过不了 0.6 阈值（旧构建同一位点是 0.671）。另外该区间终点 154,687 **已超出 Pt 全长 154,478**，比值计算对边界截断很敏感。

##### 单点大幅下降（ERR10889852 等）是同一机制

对 `Oryza_sativa / ERR10889852` 的 `5:20059713-20071915`（旧 1,164,901 → 新 154,446）：

| md.bam 该区间实测 | 数值 |
|---|---:|
| 读段总数 | 4,442,526 |
| 带 XA | 2,396,573 |
| XA 且 NM ≤ 2 | 2,282,286 |
| XA 且 NM ≤ 2 且唯一同染色体 | **1,059,984** |

1,059,984 与**旧支持 1,164,901 同量级**（旧构建几乎把符合条件的读段都记上了）；新结果 154,446 只有 14.6%，差在**候选 BAM 的抽取量**。

最小尺度验证（Arabidopsis ERR1830498，同位点 `4:2302865-2307811`）：md.bam 中符合 Repeats 条件的读段 41 条 → 旧结果 34 条（83%）→ 当前候选 27 条（66%）。

##### 根因：两个 Circle-Map 1.1.4 构建行为不同

- 2026-08-06 的 trace 里入口是 **`circle_map.py`**（`circle_map.py ReadExtractor -i ...qname.sorted.bam`、`circle_map.py Repeats -i ...circular_read_candidates.sorted.bam`），容器 tag 写的同样是 `quay.io/biocontainers/circle-map:1.1.4--pyh5e36f6f_2`；但**当前从同一 tag 拉到的镜像里没有 `circle_map.py`**（只有 `Circle-Map`）→ 该 tag 镜像被重建过，或旧环境用的是另一份构建。
- 旧执行报告里 `CIRCLEMAP_READEXTRACTOR` 对 ERR6326076 的输出大小 **17.1 MB**，当前构建同命令同输入只有 **10.3 MB** —— 同输入不同输出，直接证明是构建差异。
- 旧构建的 ReadExtractor 保留了明显更多读段（叶绿体/线粒体高拷贝重复区尤甚），故旧构建在这些大区间支持数极高；新构建丢掉了大部分，落回阈值以下。

##### 结论

- 极端个案**不是生物学信号，也不是重跑参数问题**，而是阈值边缘的叶绿体/线粒体高拷贝位点在两套 Circle-Map 构建下的候选读段量差异被放大；
- 受影响的都是大支持数区间（数万到百万级）；其余核染色体位点的变化即汇总口径：系统性下降、中位 −11、样本级中位比 0.382。

### 16.8 2026-12-19 CircleMap 交付与候选读段 BAM 重建（第 8 引擎，短读）

**交付范围与产物**：13 个短读数据集、119 个样本；`in/CircleMap/CircleMap.tsv.gz`（17 列，4,214,306 行，Repeats + Realign 合并为一张表，第 4 列 `source_type` 取值 `Repeats`/`Realign` 区分来源，保留全部 11 个原生列 + `support` 列；0-based half-open；无 `strand` 列），以及 `CircleMap_qc.tsv.gz`（119 行 × 21 列）、`CircleMap_source_files.tsv.gz`（238 个源 BED 的清单元数据/哈希）、`CircleMap_candidate_bam.tsv.gz`（119 样本候选 BAM 清单）、`in/CircleMap/CircleMap_columns.md`。

**口径**：Repeats 52,679 行 + Realign 4,161,654 行 = 源 4,214,333 行；Nicotiana 映射过滤 27 行（`no_chrom_map` 5 + `mapped_not_in_gff_seqids` 22）→ 交付 4,214,306 行（Repeats 52,674 + Realign 4,161,632）；118 个非空样本块（`SRR24335769` 两分支皆空，QC 保留行）；12 物种。`support`：Repeats=`discordants`，Realign=`discordants+soft_clipped`；`discordants`/`soft_clipped`/`score`/`mean`/`std`/`start_ratio`/`end_ratio`/`continuity` 全部原生列保留（空串/`nan`/`NA`→`NA`，Repeats `soft_clipped` 原 `.` → `NA`）；`row_index` 为分支内 1-based 源行号；Realign 保留同坐标重复行（重复坐标额外行 5,723，完全重复行 392），不做去重。染色体：Nicotiana `CM067323`–`CM067341`→`Chr1`–`Chr19`、`JAXGFW*`→`HiC_scaffold_*`（`config/Nicotiana_benthamiana.tsv` + `gff_seqids.tsv`白名单，保留 24 个注释 seqid、6,717 行）；Cryptomeria 14 个 chrom 加 `.1`（`config/Cryptomeria_japonica.tsv`，428 行全保留）；其余 10 物种原样保留 native chrom（含 `LrChrUn` 328 行等）。

**旧结果与排除数据集（归档，不入主表）**：`_archive/_circlemap_legacy_20261219/`：`legacy_repeats.tsv.gz`（`_old_repeats_20261209` 119 文件、59,708 行）、`excluded_huazhan_repeats.tsv.gz`（`Oryza_sativa_Huazhan` 8 文件、2,062 行）、`excluded_beta_dedup_compare_repeats.tsv.gz`（`Beta_vulgaris_dedup_compare` 1 文件、233 行）、`manifest.tsv`；`_archive/_circlemap_filter_20261219/removed_rows.tsv.gz`（27 行）。`_slurm_circlemap_20261210/out` 的 27+27 文件与最终 Oryza BED 逐字节一致，仅作副本证据。`_tmp_rerun` 遗留 5 目录（仅 Triticum `ERR6326085` 非空）未修改、不入库。

**候选 BAM 重建（2026-12-19，用户确认补跑）**：对 119 样本 `markduplicates/bam/<sample>.md.bam`（740.5 GB）重跑 `samtools sort -n` → `Circle-Map ReadExtractor` → `samtools sort` → `samtools index -c`（CSI；因 Cryptomeria/Triticum 染色体 >512 Mb，BAI 不支持）；输出 `<dataset>/circlemap/readextractor/<sample>.qname.sorted.circular_read_candidates.bam`（原生 ReadExtractor 输出，`SO:queryname`）与 `<sample>.circular_read_candidates.sorted.bam` + `.csi`；119/119 `status=ok`（含 `SRR24335769` 合法 0 reads/空候选 BAM，QC 标 `empty_both`），均通过 `quickcheck`、qname/sorted 读段数相等；候选 reads 合计 2,036,909,373，qname+sorted+csi 合计 331.3 GB；逐样本候选 reads/sha256/bytes 见 `CircleMap_candidate_bam.tsv.gz` 与 QC 的 `candidate_reads`/`candidate_bam_*` 字段；summary 与日志在 cmnode `eccDNA_results/_circlemap_candidates_20261219/` 与 `_archive/_circlemap_merge_20261219/readextractor_summary.tsv`。候选 BAM 保留在 cmnode（不入 iCloud 同步目录）；它是逐 read 证据，Circle-Map 原生不输出 per-locus read 列表，也不编造与该计数不等价的逐位点关联表。

**元数据与文档**：`eccDNA_engine_inventory.tsv` 仅 2 行变更（`ERR6326076`、`ERR6326077` CircleMap `no→yes`），CircleMap `yes 116→118`、`no 183→181`；`eccDNA_run_tracking.tsv` 不变（`circlemap=true` 119 行、sha 不变）；`eccDatabase.md` 3.1/3.2/七/十一/十二/十四/十五同步，并修正 `02 萃取/eccdnaPipline.md` 中“realign 全败/已停用”的过时描述。**与 8 引擎位点合并的关系**：其余 7 张引擎表未被修改；本次新增 `in/CircleMap/CircleMap.tsv.gz` 作为第 8 张引擎表，旧 repeats/Huazhan/dedup_compare/遗留 BAM/候选 BAM 重建均不进入主表位点集合，不影响 8 软件位点合并的位点输入（8 引擎合并读取新的 CircleMap 表作为第 8 引擎）。

**下游待办**：`out/dedup_cross_sample/` 已按 8 引擎重算完成（`ecc_finder.cross_sample_dedup.tsv.gz` 1,078,702 行、`CircleMap.cross_sample_dedup.tsv.gz` 4,003,078 行；2026-12-19，旧文件归档 `_archive/_dedup_update_20261219/before/`）；RO/跨引擎交集/偏移矩阵、figures 仍为旧快照，需按 8 引擎口径重算。

### 16.9 2026-12-22 dedup_cross_sample 八引擎合并为单张跨引擎去重表

**产出**：`out/dedup_cross_sample/eccDNA_all_engines_dedup.tsv.gz`（25,262,232 loci，19 列，220.2 MB）与 `out/dedup_cross_sample/eccDNA_all_engines_dedup_summary.tsv`（57 行）；生成脚本 `scripts/build_cross_engine_locus_table.py`（本地运行，流式外排序 + 单遍聚合，临时文件在系统临时目录并已清理）。8 张 per-engine dedup 表与引擎主表未改动。口径与列定义见 5.6「跨引擎合并去重单表」。

**关键数字**：
- 去重键 `(species, haplotype, chrom, start, end)`（不含 strand）；输入 8 张主表，纳入行合计 31,395,657 → 合并 loci 25,262,232。
- `n_engines ≥ 2` 2,590,759；`n_samples ≥ 2` 1,953,684；覆盖 sample 234；`unmapped_samples` 0（全部支持样本均在 `out/merged/eccDNA_run_tracking.tsv` 中有 `platform/read_type` 映射）。
- locus `strand`：`+` 601,554 / `-` 317,286 / `.` 24,343,392；`n_engines` 分布：1→22,671,473、2→2,102,149、3→486,405、4→2,200、5→4、6→1、7→0、8→0。
- 跳过行与 per-engine dedup 同口径：CE2 412、find_circ linear 3,285、CircleSeeker 154、FLEd 915；其余引擎 0。

**验收**：
- `gzip -t` 通过；输出表头与 19 列定义一致；全量不变量扫描 0 失败（`strand ∈ {+,-,.}`、`1 ≤ n_engines ≤ 8`、`n_samples ≥ 1`、四类链计数之和 == `n_samples`、`len(samples)==n_samples`、`len(engines)==n_engines`、`n_records ≥ n_samples`、`start < end`、key 严格递增、`read_type/platform/read_class` 取值合法）。
- 行守恒：`sum(n_records) = 31,395,657` = 8 张主表 `included_rows` 合计。
- 与 8 张 per-engine dedup 表投影核对：每引擎合并 loci 含该引擎的计数与「dedup 表去掉 strand 后 distinct 坐标键数」逐一对齐（CE2 14,954,092、CircleFinder 7,213,402、find_circ 12,774、CircleSeeker 362、FLEd 870,026、Flye 211,376、ecc_finder 1,078,702、CircleMap 4,003,078 全部 OK）。
- 回查 3 个抽查位点（Alopecurus `Chr1:72832490-72834256` Flye+ecc_finder；Arabidopsis `1:356737-356972` 四引擎短读；Arabidopsis `1:70668-72902` 三引擎混长/短读）：`samples`、`engines`、链分类计数、`engine_n_samples`、`read_type/platform`、`n_records` 均与主表逐条一致。
