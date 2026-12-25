# eccDNA 基因注释任务说明

> 参考基因组与注释根目录：`/home/siyangming/PublicDB/reference/`（cmnode；原 lab65 `/home/siyangming/PublicDB/reference/`）
> 数据根：`/home/siyangming/PlanteccDNADB/eccAnnotation/`（`in/ config/ work/ out/`）；代码目录：`/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccAnnotation/`（`scripts/ legacy/ README.md environment.yml`）
> 目录布局（2026-12-24 整理）：旧逐物种产物（`out/{genome_key}_annotated.tsv.gz`、`work/beds` 等）与旧脚本归档在 `~/_archive/eccAnnotation_old_20261224/`；旧脚本另见 `legacy/`；合并表注释新流程见 `README.md` 与第二十章。下文历史章节中的 `/data1/...` 已统一改写为 cmnode 现行 `/home/siyangming/...` 路径。

## 一、任务目标

对 eccDNA 检测软件产出的位点（BED）逐条做**基因注释**（HOMER `annotatePeaks.pl`：最近基因、基因名、Distance to TSS、区域类型），并用 `bedtools` **单独**统计位点与**重复序列**的重叠情况；**细胞器序列本轮只记录、不注释**。

主产物按**物种（genome_key）**出表，**不按引擎**出表。

## 二、工作目录与运行环境

**工作目录**：`/home/siyangming/PlanteccDNADB`（cmnode 项目根）

**运行环境**（conda）：

``text
eccAnnotation  *   /home/siyangming/miniforge3/envs/eccAnnotation
``

启用方式：`conda activate ecc_anno`（或 `source activate ecc_anno`）。HOMER 运行需已设置 `LD_LIBRARY_PATH`。

## 三、输入数据

**输入**（检测结果，已放入 `eccAnnotation/`，当前 6 个文件）：

| 引擎 | 文件 | 大小 | 修改时间 |
|---|---|---|---|
| CIRCexplorer2 | `CIRCexplorer2.tsv.gz` | 135,057,983 B（129 MB） | 12-12 11:28 |
| CircleFinder | `CircleFinder.tsv.gz` | 56,052,623 B（53 MB） | 12-12 11:29 |
| CircleSeeker | `CircleSeeker.tsv.gz` | 27,690 B（27 KB） | 12-12 11:29 |
| FLEd | `FLEd.tsv.gz` | 38,734,116 B（37 MB） | 12-12 11:29 |
| Flye | `Flye.tsv.gz` | 3,423,285 B（3.3 MB） | 12-12 11:29 |
| find_circ | `find_circ.tsv.gz` | 324,502 B（317 KB） | 12-12 11:29 |

尚未放入：**CircleMap**、**CReSIL**、**ecc_finder**（三个引擎的 `*.tsv.gz` 已在 `eccDatabase/in/`（本地 `02 萃取/eccDatabase/in/`；旧 lab65 副本归档 `~/_archive/lab65_eccDatabase_20261217/`），需一并拷贝后再注释；本轮先按已到位的 6 个引擎执行）。

**数据体量**（影响调度）：

| 引擎 | 约行数 | 备注 |
|---|---|---|
| CIRCexplorer2 | ~17.1M | Oryza ~13.0M，unique 率约 98%，去重几乎不减负 |
| CircleFinder | ~7.9M | 以 Oryza 为主 |
| FLEd | ~0.64M | 含小麦 ~0.52M；`MulsegFullJunction` ~772（须拆段） |
| Flye | ~0.15M | `contig_count>=2` 须按 `contig_loci` 拆段 |
| find_circ | ~16k | |
| CircleSeeker | 522 | 仅 Alopecurus；含 Cecc/Mecc 多段 |

## 四、参考基因组与注释路径

| 物种 | 基因组 fasta | 基因注释（GFF/GTF） | 重复序列注释（RepeatMasker GFF3） |
|---|---|---|---|
| `Alopecurus myosuroides` | `/home/siyangming/PublicDB/reference/Alopecurus_myosuroides/Alopecurus_myosuroides_v1.fa` | `/home/siyangming/PublicDB/reference/Alopecurus_myosuroides/Alopecurus_myosuroides_v1/Alopecurus_myosuroides_v01.1.gff.gff3` | — |
| `Amaranthus palmeri hap1` | `/home/siyangming/PublicDB/reference/Amaranthus_palmeri/Amaranthus_palmeri_hap1_v01.fa.gz` | `/home/siyangming/PublicDB/reference/Amaranthus_palmeri/Amaranthus_palmeri_annos1-cds0-id_typename-nu1-upa0-add_chr0.gid68302.gff` | `/home/siyangming/PublicDB/reference/Amaranthus_palmeri/Amaranthus_palmeri_hap1.repeatmasker.gff3.gz` |
| `Amaranthus palmeri hap2` | `/home/siyangming/PublicDB/reference/Amaranthus_palmeri/Amaranthus_palmeri_hap2_v01.fa.gz` | — | `/home/siyangming/PublicDB/reference/Amaranthus_palmeri/Amaranthus_palmeri_hap2.repeatmasker.gff3.gz` |
| `Arabidopsis thaliana` | `/home/siyangming/PublicDB/reference/Arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.dna.fa.gz` | `/home/siyangming/PublicDB/reference/Arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.63.gtf.gz` | `/home/siyangming/PublicDB/reference/Arabidopsis_thaliana/Arabidopsis_thaliana.repeatmasker.gff3.gz` |
| `Artemisia annua` | `/home/siyangming/PublicDB/reference/Artemisia_annua/Artemisia_annua_LQ9_phase0.fa.gz` | `/home/siyangming/PublicDB/reference/Artemisia_annua/LQ-9_phase0_genome/LQ-9_phase0_genome.gff3` | — |
| `Beta vulgaris` | `/home/siyangming/PublicDB/reference/Beta_vulgaris/Beta_vulgaris.RefBeet-1.2.2.dna.fa.gz` | `/home/siyangming/PublicDB/reference/Beta_vulgaris/Beta_vulgaris.RefBeet-1.2.2.63.gtf.gz` | `/home/siyangming/PublicDB/reference/Beta_vulgaris/Beta_vulgaris.repeatmasker.gff3.gz` |
| `Cryptomeria japonica` | `/home/siyangming/PublicDB/reference/Cryptomeria_japonica/Cryptomeria_japonica_1.0.fa.gz` | `/home/siyangming/PublicDB/reference/Cryptomeria_japonica/GCF_030272615.1_Sugi_1.0_genomic.gtf.gz` | — |
| `Cynodon dactylon` | `/home/siyangming/PublicDB/reference/Cynodon_dactylon/Cynodon_dactylon_A12359.fa.gz` | `/home/siyangming/PublicDB/reference/Cynodon_dactylon/Cynodon_dactylon_A12359_GWHDUCR00000000/GWHDUCR00000000.gff.gz` | `/home/siyangming/PublicDB/reference/Cynodon_dactylon/Cynodon_dactylon.repeatmasker.gff3.gz` |
| `Daucus carota` | `/home/siyangming/PublicDB/reference/Daucus_carota/Daucus_carota.ASM162521v1.dna.fa.gz` | `/home/siyangming/PublicDB/reference/Daucus_carota/Daucus_carota.ASM162521v1.63.gtf.gz` | `/home/siyangming/PublicDB/reference/Daucus_carota/Daucus_carota.repeatmasker.gff3.gz` |
| `Helianthus annuus` | `/home/siyangming/PublicDB/reference/Helianthus_annuus/Helianthus_annuus.HanXRQr2.0-SUNRISE.dna.fa.gz` | `/home/siyangming/PublicDB/reference/Helianthus_annuus/Helianthus_annuus.HanXRQr2.0-SUNRISE.63.gtf.gz` | — |
| `Lycium ruthenicum` | `/home/siyangming/PublicDB/reference/Lycium_ruthenicum/Lycium_ruthenicum_QHQ1.fa.gz` | `/home/siyangming/PublicDB/reference/Lycium_ruthenicum/QHQ1.all.gff` | — |
| `Nicotiana benthamiana` | `/home/siyangming/PublicDB/reference/Nicotiana_benthamiana/Nicotiana_benthamiana_v1.fa` | `/home/siyangming/PublicDB/reference/Nicotiana_benthamiana/Nicotiana_benthamiana_NbKLAB/Nb_KLAB.gff3` | — |
| `Oryza sativa` | `/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.dna.fa.gz` | `/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.63.gtf.gz` | — |
| `Solanum lycopersicum` | `/home/siyangming/PublicDB/reference/Solanum_lycopersicum/Solanum_lycopersicum_gca000188115v5cm.SL4.0.dna.fa.gz` | `/home/siyangming/PublicDB/reference/Solanum_lycopersicum/Solanum_lycopersicum_gca000188115v5cm.SL4.0.63.gtf.gz` | `/home/siyangming/PublicDB/reference/Solanum_lycopersicum/Solanum_lycopersicum.repeatmasker.gff3.gz` |
| `Tragopogon porrifolius hap1` | `/home/siyangming/PublicDB/reference/Tragopogon_porrifolius/Tragopogon_porrifolius_hap1.1.fa.gz` | `/home/siyangming/PublicDB/reference/Tragopogon_porrifolius/Tragopogon_porrifolius.daTraPorr1.hap1.1.gff3.gz` | — |
| `Tragopogon porrifolius hap2` | `/home/siyangming/PublicDB/reference/Tragopogon_porrifolius/Tragopogon_porrifolius_hap2.1.fa.gz` | `/home/siyangming/PublicDB/reference/Tragopogon_porrifolius/Tragopogon_porrifolius.daTraPorr1.hap2.1.gff3.gz` | — |
| `Triticum aestivum` | `/home/siyangming/PublicDB/reference/Triticum_aestivum/Triticum_aestivum.IWGSC.dna.fa.gz` | `/home/siyangming/PublicDB/reference/Triticum_aestivum/Triticum_aestivum.IWGSC.63.gtf.gz` | — |

说明：
- 物种键由 `species` + `haplotype` 决定，实现上取 `config/reference_map.tsv` 的 **`genome_key`**（普通种 = 学名下划线；`Tragopogon_*_hap1/hap2`、`Amaranthus_palmeri_hap1` 因参考不可混用，各算一个 BED / 一张表）。
- `Amaranthus palmeri` 当前位点染色体为 `1A`–`17A` 且 `haplotype=NA`，**按 hap1 处理**；hap2 本轮无基因注释，仅有 RepeatMasker 时才做重复统计。
- `—` 表示该参考暂无对应文件：Amaranthus hap2 无基因注释（只有重复序列注释），其余物种暂无 RepeatMasker 注释。
- 多数注释文件为 `.gz` 压缩，HOMER 不能直接读取，需先解压为纯文本再传 `-gtf` / `-gff3`。
- Oryza sativa 另有一份 `osa1_r7.asm.repeat_masked.gff3.gz`（重复屏蔽版注释），未纳入上表，如需使用请单独确认坐标版本。
- **2026-12-17 起参考配置变更**：`config/reference_map.tsv` 的主注释层清理为去重后的转录本级原始文件（Beta 用 `.63.gtf.gz`、Cryptomeria 用 NCBI `.gtf.gz`、Lycium 用 `QHQ1.all.gff`、Oryza 用 `63.gtf.gz` + `RNAcentral27.gff3.gz`）；`03_prepare_refs.py` 会把它们合并为转录本级-only 的 `work/homer_refs_raw63/{genome_key}/genes.gtf`（并将 `work/refs/{genome_key}/genes.gtf` 软链到它），详见第十七节。

## 五、已完成重复序列注释的物种

以下 7 个参考已完成 RepeatMasker 注释（路径见上表）：

`Arabidopsis_thaliana`、`Daucus_carota`、`Amaranthus_palmeri_hap1`、`Amaranthus_palmeri_hap2`、`Beta_vulgaris`、`Cynodon_dactylon`、`Solanum_lycopersicum`

无 RM 的物种：`repeat_hit=NA`，跳过第 6 步。

## 六、目录布局

数据根（cmnode `~/PlanteccDNADB/eccAnnotation/`；本地镜像 `02 萃取/eccAnnotation/`）：

```text
eccAnnotation/
  config/
    reference_map.tsv      # 物种→FA/GTF|GFF3/RM（大文件写绝对路径）
    organelle_manifest.tsv # 细胞器清单
    chrom_maps/            # 历史配置副本
  in/
    dedup_cross_sample/    # 合并表输入：eccDNA_all_engines_dedup.tsv.gz、eccDNA_all_engines_multiseg_segments.tsv.gz、eccDNA_all_engines_dedup_summary.tsv
  work/
    beds/ segments/ refs/ homer/ homer_refs_raw63/ gtf_features/ new_annotations/
    repeats/ repeats_para/ reuse/ missing/ tmp_missing/ organelle/ invalid/ logs/ smoke/
  out/
    eccDNA_all_engines_dedup_annotated.tsv.gz             # 合并表注释结果（19+75=94 列）
    eccDNA_all_engines_multiseg_segments_annotated.tsv.gz # 多段片段注释结果（24+75=99 列）
    annotation_summary.tsv  old_annotation_reuse_stats.tsv  target_stats.tsv  new_annotation_stats.tsv
    chrom_check_report.tsv  repeat_class_summary.tsv  repeat_class_taxonomy_summary.tsv
```

- 代码目录：`eccdnaPipline/run_scripts/eccAnnotation/`（`scripts/` 含 `annotation_stats/` 统计图件脚本、`legacy/` 旧逐物种脚本、`ecc_locus_annotation_for_web/`、`environment.yml`、`README.md`）。
- 归档：`~/_archive/eccAnnotation_old_20261224/`（旧 `out/{genome_key}_annotated.tsv.gz`、旧 `work/` 参考/HOMER/重复/GTF 中间产物、旧脚本备份）、`work/_archive_merged_genelevel_20261216/`。
- 说明：下文历史章节（§七至§十七）描述的是旧逐物种（`{genome_key}_annotated.tsv.gz`）流程及其 `scripts/*`；这些旧脚本与旧产物已归入 `legacy/` 与 `~/_archive/eccAnnotation_old_20261224/`，现行合并表注释流程见 `README.md` 与第二十章。

## 七、注释流程

``mermaid
flowchart TD
  engines[Six engine TSV.gz] --> expand[Expand multi-seg to rows]
  expand --> byKey[Group by genome_key]
  byKey --> segTSV["work/segments/genome_key.tsv"]
  byKey --> bed["work/beds/genome_key.bed unique"]
  bed --> chromFix[02 prepare refs and chrom fix]
  chromFix --> smoke[Smoke test 500 peaks]
  smoke --> homer[annotatePeaks.pl]
  chromFix --> rm[bedtools intersect RM]
  homer --> join[Join onto segment rows]
  rm --> join
  join --> out["out/genome_key_annotated.tsv.gz"]
  join --> summary[summary_species.tsv]
``

### 0. 外部小文件入库（先拷后改）

启动流水线前执行 `scripts/00_stage_external.sh`（或等价步骤）：

| 来源 | 拷入本目录 | 随后可改 |
|---|---|---|
| `/home/siyangming/PublicDB/reference/organelle_manifest.tsv` | `config/organelle_manifest.tsv` | 可增补本轮 `organelle_chroms` 对照列 |
| `eccdna_locus_annotation/chrom_maps/*.tsv`（已固化的历史配置副本；旧代码不再作为流程依赖） | `config/chrom_maps/` | 按 HOMER/RM 方向增删映射行 |
| 需摘录 `species_catalog.tsv` 中的键/备注 | 写入 `config/reference_map.tsv`（新建，非原地改上游） | 是 |

**外部文件落盘规则**：本分析用到的外部小文件必须**先拷贝进本目录，再在副本上修改/引用**；脚本与配置只读本目录路径，不直接改上游仓库文件。

- **要拷贝**：染色体同义表、细胞器清单、物种/参考配置表、以及其它小型 TSV/TXT/脚本片段。
- **不拷贝**（继续用原路径只读引用）：基因组 FASTA、基因注释 GFF/GTF/GFF3、RepeatMasker 等大型注释；HOMER 所需的解压/改名副本仅作为 `work/refs/` 运行时产物生成，不把大型原文件整份搬进本目录。
- **当前依赖**：旧 `eccdna_locus_annotation` 位点注释代码已不再使用；本流程依赖下载的参考基因组 + 基因注释 GFF/GTF（`/home/siyangming/PublicDB/reference/`）与 `eccDNA_Analysis/RepeatAnotation/` 产出的重复注释结果（RepeatMasker GFF3 / `-a`）。`config/chrom_maps/` 仅保留为已固化的历史配置副本，不依赖旧代码运行。

### 1. 参考配置表 `config/reference_map.tsv`

按第四节建表，并补上运行所需字段：

- `genome_key`、`species`、`haplotype`
- `fasta`、`gene_anno`、`gene_flag`（`-gtf` / `-gff3`）、`repeat_gff`（可空；均为原库绝对路径）
- `chrom_fix`：`none` | `strip_version` | `map_file`
- `chrom_map_path`：指向 **本目录** `config/chrom_maps/...`（禁止指向上游 chrom_maps）
- `organelle_chroms`：如 Ath / Oryza 的 `Mt,Pt`

本目录内同义表（拷贝后再按用途调整方向）：

- `config/chrom_maps/Amaranthus_palmeri.tsv`：`CM* ↔ 1A`（长度校验）
- Cryptomeria：FA 为 `NC_081405`，BED/GFF 为 `NC_081405.1` → **strip_version**

其余已核对名称一致（Ath、Oryza、Wheat、Tomato、Lycium、Cynodon、Artemisia、Nb、Alopecurus、Tragopogon）。所有大文件原路径已存在（MISSING=0）。

### 2. TSV → 拆段 → 物种 BED（`scripts/02_tsv_to_bed.py`）

六引擎提取后按 `genome_key` 合并；多段拆成多行；再按区间去重写 BED。

**按物种合并 + 多段拆分**：
- 六个引擎中**同一 `genome_key`** 的位点合并为 **一个** `{genome_key}.bed`。
- Cecc / Mecc / FLEd `MulsegFullJunction` / Flye 多 contig 等**多段 ecc** 拆成多行，**每段独立注释**。
- 有多少个有数据的 `genome_key`，就有多少个 BED、多少张注释表（不再按引擎出主表）。

**多段拆分规则**

- **CircleSeeker**
  - `Uecc`：用 `chrom/start/end/strand`（或单段 `Regions`）。
  - `Cecc`：`Regions` 按 `;` 或 `|` 切开，形如 `Chr2:377285231-377288222`；`location` 可补链（`(+)/(-)`）。
  - `Mecc`：即使顶层 `chrom/start/end` 有值，仍以 `Regions`（`|` 分隔）**全部段落**为准拆行。
- **FLEd**
  - `OnesegJunction`：单行 `chrom/start/end/strand`。
  - `MulsegFullJunction`（`chrom=multi`）：解析 `regions`，`|` 分隔 `Chr:start-end`（多数无链 → strand `.`）。
- **Flye**
  - `contig_count==1`：用顶层坐标。
  - `contig_count>=2`：解析 `contig_loci`（逗号分隔，`chrom:start-end:strand`），每 contig 一段。
- **CIRCexplorer2 / CircleFinder / find_circ**：单段 `chrom/start/end[/strand]`。

每段行字段：`genome_key, engine, sample, haplotype, parent_id, segment_index, n_segments, chrom, start, end, strand, source_type`（写入 `work/segments/{genome_key}.tsv`）。

- **去重键**（BED）：`(chrom, start, end, strand)` → `work/beds/{genome_key}.bed`；`name` 列为稳定 `uid`。
- **细胞器**：段落在 `organelle_chroms` → `work/organelle/`，不进 HOMER / RM。
- **无效**：解析失败、`end<=start` → `work/invalid/`（不再把未拆段的 `chrom=multi` 直接丢弃）。
- 坐标：**0-based half-open BED**。

链方向处理：能判断正负链的保留链方向（BED6），不能判断的不输出链信息（BED3 或 strand=`.`）。

### 3. 染色体一致性与参考预处理（`scripts/03_prepare_refs.py`）

输入为 `work/beds/{genome_key}.bed`。运行前必查（写 `chrom_check_report.tsv`）：BED ∩ FA ∩ gene_anno 的 seqid 交集与未匹配计数。

**2026-12-17 增补**：`03_prepare_refs.py` 现在为每个 `genome_key` 生成转录本级-only 的 `work/homer_refs_raw63/{genome_key}/genes.gtf`（由改造后的 `merge_gene_annos.py` 合并主注释 + 去重 extra 层），并生成 HOMER 专用 `work/refs/{key}/peaks_homer.bed`（对纯数字 uid 加 `u` 前缀以避免 HOMER 误判 peakfile 格式）；旧的 merged gene-level `genes.gtf` 已归档到 `work/_archive_merged_genelevel_20261216/refs/`。

| genome_key | 处理 |
|---|---|
| 多数物种 | GTF/GFF `.gz` → `zcat` 到 `work/refs/`；FA 若 `.gz` 则解压或 symlink 明文副本 |
| `Amaranthus_palmeri_hap1` | 位点/GFF 用 `1A`；**将 FA 头按长度映射改名为 `1A`** 供 HOMER；RM 仍为 `CM*`，重复步骤把 BED 映射回 `CM*` |
| `Cryptomeria_japonica` | BED + GFF strip `.version` 对齐 FA |
| `Amaranthus_palmeri_hap2` | 无基因注释 → 跳过 HOMER；有 RM 则只做重复 |

### 4. 抽样试跑（必做）

每个 `genome_key` 取 BED 前 500 行：

``bash
annotatePeaks.pl sample.bed genome.fa -gtf ann.gtf > sample.out
# 或 -gff3
``

检查 `Annotation`、`Gene Name`、`Distance to TSS` 非空率（须已设置 conda `LD_LIBRARY_PATH`）。通过后再全量。

### 5. HOMER 全量（`scripts/04_run_homer.sh`）

- 输入：prepare 后的 `work/refs/{genome_key}/peaks_homer.bed`（来自物种合并 BED；纯数字 uid 已加 `u` 前缀，`06` 回连时剥除）与 `work/refs/{genome_key}/genes.gtf`（→ `work/homer_refs_raw63/{genome_key}/genes.gtf`，转录本级）。
- Oryza / 大 BED：**按固定行数（200,000 行）分块**并行 HOMER，再 `cat` 合并；`SKIP_SMOKE=1` 可跳过 smoke。
- 保留列：`Annotation`、`Gene Name`、`Distance to TSS`、`Detailed Annotation` 等；用 `PeakID`/`uid` 回并到 segment 表。
- **2026-12-17**：全部 16 个 `genome_key` 已用转录本级 GTF + `peaks_homer.bed` 重跑；Helianthus_annuus（仅 36 位点、走 ±100 kb 主注释窗口子集 `genes_subset_pm100kb.gtf` 以避免 HOMER 在全量 RNAcentral 转录本上退化）详见第十七节。

### 6. 重复序列（`scripts/05_run_repeats.sh`）

仅对第五节列出的 7 个参考：

``bash
bedtools intersect -u -a peaks.bed -b repeatmasker.gff3 > hit.bed
bedtools intersect -wa -wb -a peaks.bed -b repeatmasker.gff3 \
  | 汇总 repeat class/family
``

无 RM 的物种：`repeat_hit=NA`。

**逐位点重复明细（`scripts/07_repeat_class_stream.py`，在 05 之后运行）**

`04b` 在同一遍 `bedtools intersect` 流里产出三份结果，不额外增加 intersect 开销：

| 产物 | 内容 |
|---|---|
| `out/repeat_class_summary.tsv` | Motif 名级（`(AG)n`、`rnd-1_family-156`）的 `n_overlaps` |
| `work/repeats/{genome_key}.uid_classes.tsv.gz` | 每个 uid 命中的 Motif 名列表（回并到 annotated 表的 `repeat_classes` 列） |
| `out/repeat_class_taxonomy_summary.tsv` + `work/repeats/{genome_key}.uid_te_classes.tsv.gz` | **RepeatMasker class/family 级**（取 GFF 的 `Note=`，如 `LTR/Gypsy`、`LINE/L1`、`Simple_repeat`），列 `genome_key, te_class, n_overlaps, n_loci` |

`run_pipeline.sh` 的 `full` 分支已在 `06_merge_and_summary.py` 后调用：

``bash
python3 "${ROOT}/scripts/07_repeat_class_stream.py" --genome-key "${ORDER[@]}" --join-annotated
``

单独回填某个物种（会重新 intersect 一遍该物种）：

``bash
python3 scripts/07_repeat_class_stream.py --genome-key Arabidopsis_thaliana --join-annotated
``

若只是被 `06_merge_and_summary.py` 覆盖导致两列丢失、而 `work/repeats/{genome_key}.uid_classes.tsv.gz` 仍在，可直接调用 `annotate_with_classes()` 回填，无需重跑 intersect：

``bash
python3 - <<'PY'
import importlib.util, sys
spec = importlib.util.spec_from_file_location("r04b", "scripts/07_repeat_class_stream.py")
m = importlib.util.module_from_spec(spec); sys.modules["r04b"] = m; spec.loader.exec_module(m)
for gk in ["Arabidopsis_thaliana", "Beta_vulgaris", "Daucus_carota"]:
    m.annotate_with_classes(gk, m.WORK / "repeats" / f"{gk}.uid_classes.tsv.gz")
PY
``

### 7. 回并与汇总（`scripts/06_merge_and_summary.py`）

- 以 `work/segments/{genome_key}.tsv` 为主表，左连 HOMER + 重复结果 → `out/{genome_key}_annotated.tsv.gz`（**一物种一张表**；有 RM 的 7 个 key 为 26 列，无 RM 的 9 个 key 为 24 列：14 位点列 + 8 HOMER 注释列 + `repeat_hit`/`anno_status`[+ `repeat_classes`/`n_repeat_classes`]）。
- 2026-12-17 起：`07_repeat_class_stream.py` 新增 `--join-only`（复用已有 `work/repeats/{key}.uid_classes.tsv.gz` 只回填两列，不重新流式 intersect）；之后运行 `10_gtf_feature_annotate.py` 追加 33 列 GTF feature 注释（有 RM 的 7 key 共 59 列、无 RM 的 9 key 共 57 列）。
- `out/summary_species.tsv`：按 `genome_key`（全 16 行），列含段行数、唯一区间数、基因注释命中、重复命中、细胞器记录数、无效数等。
- 可选 `out/summary_engine_species.tsv`：从 segment 表按引擎×物种聚合。

## 八、注释软件与命令（HOMER）

使用 GTF 的典型写法：

``bash
annotatePeaks.pl your_eccdna.bed genome.fa -gtf annotation.gtf > eccdna_annotated.txt
``

使用 GFF3 的写法：

``bash
annotatePeaks.pl your_eccdna.bed genome.fa -gff3 annotation.gff3 > eccdna_annotated.txt
``

选 `-gtf` 还是 `-gff3` 取决于第四节的注释格式（`.gtf` → `-gtf`，`.gff3`/`.gff` → `-gff3`）；`.gz` 文件需先解压。

## 九、运行前必查三件事

1. **染色体名称一致性**：检查 BED 第 1 列与 FASTA / GTF（第 1 列）是否完全一致。
2. **基因组与注释版本匹配**：确认用的是同一单倍型或同一注释版本（如 `IRGSP-1.0.63.gtf` 对应 `IRGSP-1.0` 基因组）。
3. **先抽样试跑**：先用前几百行 BED 跑一次，确认输出的 `Annotation`、`Gene Name` 和 `Distance to TSS` 正常后，再跑全量。

## 十、重复序列与细胞器：补充统计

`annotatePeaks.pl` 只提供以基因/TSS 为主的视角，而 eccDNA 在植物基因组中常与转座子/重复序列或细胞器序列相关，需要单独补充：

- **重复序列（本轮执行）**：用 `bedtools intersect` 将位点与第四节的 RepeatMasker GFF3 做交集，统计命中比例、按 repeat class/family 汇总。
- **细胞器序列（本轮只记录，不注释）**：清单见 `config/organelle_manifest.tsv`（拷自 `/home/siyangming/PublicDB/reference/organelle_manifest.tsv`，列：`species`、`kind`（plastid/mitochondrion）、`accession`、`length`、`path`）。核基因组上的 `Mt`/`Pt` 只记入 `work/organelle/` 与 organelle 计数，本轮不参加 intersect。

汇总表 `summary_species.tsv` 的指标：段行数、唯一区间数、基因注释命中数、重复序列命中数、细胞器记录数、无效数（细胞器命中比例留待后续轮次）。

## 十一、实现交付物

在 `eccAnnotation/` 落地（已有骨架则按本节修订）：

1. `scripts/00_stage_external.sh`：小文件拷入 `config/`
2. `config/reference_map.tsv` + `01_validate_reference.py`
3. `scripts/lib_anno.py`：含 region 解析（`;` `|` `,` 与可选链）
4. `scripts/02_tsv_to_bed.py`：**拆段 + 六引擎合并为物种 BED**
5. `scripts/03_prepare_refs.py`
6. `scripts/04_run_homer.sh`（smoke + 分块 + `LD_LIBRARY_PATH`）
7. `scripts/05_run_repeats.sh`
8. `scripts/06_merge_and_summary.py`：按 `genome_key` 出注释表与汇总
9. `scripts/07_repeat_class_stream.py`：Motif 名 + RepeatMasker class（`Note=`）双口径重复汇总，含逐 uid 明细；`--join-only` 只回填已有明细（2026-12-17）
10. `scripts/10_gtf_feature_annotate.py`：2.3 调研表全部 31 类 GTF feature 的逐位点 overlap_bp 注释 + `GTF_feature_main`/`GTF_feature_detail`（2026-12-17 新增）
11. `scripts/run_pipeline.sh`：先 stage → 小物种先、Oryza 后，末段调用 `07` → `10`
12. 统计图件（本目录）：`03 整合草稿/eccAnnotation/scripts/`（聚合 + 7 个绘图脚本 + 样式）、`work/annotation_stats/`、`figures/`，见第十五节

不修改 `PublicDB/reference` 原文件；旧 `eccdna_locus_annotation` 已不再作为依赖；小文件只改本目录副本；大文件改名/解压产物只写在 `eccAnnotation/work/refs/`。

## 十二、验证

- CircleSeeker：Cecc/Mecc 拆段后行数 = `Regions` 段数之和；Uecc 行数不变。
- FLEd：Mulseg 段行总和与各行 `n_segments` 一致。
- 每个有数据的 `genome_key` 仅 1 个 bed、1 张 `*_annotated.tsv.gz`。
- smoke：Alopecurus（含 Cecc/Mecc）+ Ath；清除旧的按引擎 `out/*_annotated.tsv.gz` 以免混淆。
- `out/anno_stats/species_counts.tsv`：`n_annotated_uniq + n_pending_uniq` 必须逐物种等于 `summary_species.tsv` 的 `n_unique`（16 个已全部相等）。
- `out/repeat_class_taxonomy_summary.tsv`：每个有 RM 的物种至少含 `Unknown`、`Simple_repeat`、`LTR/*`、`LINE/*`、`DNA/*` 中的多数类别，且 `n_loci ≤ summary_species.tsv$n_unique`。

## 十三、风险与默认处理

- **Oryza 体量**：~13M 唯一峰，HOMER 需分块 + 多核；先完成非水稻物种再开水稻。
- **Amaranthus FA/GFF 命名分裂**：基因注释用改名 FA；重复用本目录 chrom_map 做 CM 映射，避免混用。
- **细胞器**：核基因组上的 `Mt`/`Pt` 只记入 organelle 计数；本目录 `config/organelle_manifest.tsv` 本轮不 intersect。
- **hap2 Amaranthus**：无基因注释；本轮输入也无 hap2 位点（当前均为 `1A` 体系）。

## 十四、物种命名与版本约定

- 物种名统一使用空格分隔学名；单倍型以 ` hap1` / ` hap2` 后缀区分。
- 位点表与样本表的关联键为样本 ID（`sample`），参考基因组以 `genome_key` 标识。
- `NA` / `—` 表示该字段无对应文件或信息，不可用其他版本的注释替代。

## 十五、注释结果统计图件（eccAnnotation 本目录）

### 15.1 目标与位置

把 lab65 上 `eccAnnotation/out/` 的 16 个 `genome_key` 注释结果做**按物种分层**的统计，代码与图件落在本地 `02 萃取/eccAnnotation/`：

| 内容 | 路径 |
|---|---|
| 聚合脚本（在 lab65 上流式读大表） | `03 整合草稿/eccAnnotation/scripts/09_aggregate_stats.py` |
| 一键脚本 | `03 整合草稿/eccAnnotation/scripts/run_plots.sh` |
| 绘图脚本 | `03 整合草稿/eccAnnotation/scripts/01_plot_A_locus_structure.R`、`02_plot_B_gene_annotation.R`、`03_plot_C_length.R`、`04_plot_D_repeat_organelle.R`、`05_plot_main_merged.R`、`06_plot_ecc_composition.R`（2026-12-14 由 eccATAC 迁入）、`07_plot_gtf_feature.R`（2026-12-17 新增，GTF 全 feature 组成）、`08_plot_gtf_biotype.R`（2026-12-18 新增，gene/transcript biotype 组成） |
| 拉回本地的小表 | `eccAnnotation/work/annotation_stats/{annotation_stats_long.tsv,species_counts.tsv,gtf_feature_summary.tsv,gtf_biotype_summary.tsv,summary_species.tsv,summary_engine_species.tsv,run.log}`；另 `class_annotation_summary.tsv`（从 eccATAC `out/` 复制的结构分类小表，仅 `06_plot_ecc_composition.R` 使用） |
| 图件（统计图 21 张 + 第十六节 TE/ATAC 5 张） | `03 整合草稿/eccAnnotation/figures/`（平铺，不再区分主图/附图，文件名不带 M1/S01 前缀） |
| 图件样式 | `03 整合草稿/eccAnnotation/scripts/00_stat_style.R` 定义 `theme_stat()`：Nimbus Roman（缺失时退回 Times New Roman）、全图加粗、轴刻度 9 / 轴标题 10、仅 y 向浅灰网格 `#E5E5E5`、图注 7.5 灰 `#404040`，对齐 `eccATAC/out/figures/eccATAC_across_spieces_profile_end` |

服务器端聚合产物同时保留在 `eccAnnotation/out/anno_stats/`；不上传基因组或 annotated 大表到本地。

### 15.2 统计口径

| 口径 | 定义 |
|---|---|
| `segment` | 以 `{genome_key}_annotated.tsv.gz` 的行计（多段 ecc 拆段后逐段计 1） |
| `unique` | 按 `(chrom, start, end, strand)` 去重后的位点计 1；属性取首次出现，`n_segments` 取该坐标在所有引擎中的最大值 |
| `status` | `annotated`（`status=ok` 且有 `Annotation`）、`pending`（`status=ok` 但 `Annotation` 空）、`organelle`（`status=organelle`） |
| `anno_class` | `Annotation` 截到首个空格前：`promoter-TSS / exon / intron / TTS / Intergenic / NA / pending`；**出图时 `NA` 与 `pending` 均剔除**，百分比以注释类别之和为分母。**2026-12-17 起全部 16 个 `genome_key` 统一为转录本级 GTF 注释**（intron 恢复、纯数字 uid 的 NA/pending 已清零；仅 Cryptomeria 16 个位于无基因注释 scaffold 的位点为 NA，见第十七节）。历史：2026-12-13 重注释后曾有 9 个 `genome_key` 使用合并基因级 GTF（只有 exon、intron≈0） |
| `gtf_feature_main` | 2026-12-17 新增：由 `10_gtf_feature_annotate.py` 追加的 `GTF_feature_main`（31 类 GTF feature 按优先级命中的主类：`five_prime_UTR > three_prime_UTR > start_codon > stop_codon > CDS > exon > noncoding_exon > intron > ncRNA 各类 > pseudogene > transcript/mRNA > gene > predicted_gene > ...`，仅有组装类覆盖时为 `intergenic`；细胞器为 `organelle`） |
| `gtf_biotype_main` | 2026-12-18 新增：`GTF_biotype_main`（27 类 gene/transcript biotype：`protein_coding > nontranslating_CDS > pseudogene > tRNA_pseudogene > transcribed_pseudogene > pre_miRNA > miRNA > lncRNA > sense_intronic > antisense_RNA > tRNA > rRNA > snRNA > snoRNA > SRP_RNA > RNase_MRP_RNA > misc_RNA > ribozyme > scaRNA > precursor_RNA > ncRNA > siRNA > sRNA > autocatalytically_spliced_intron > hammerhead_ribozyme > telomerase_RNA > other`；无重叠为 `none`，细胞器 `organelle`，无注释 scaffold `NA`） |
| `tss_bin` | `Distance to TSS` 分 14 档：`<=-100k, -100k..-10k, -10k..-1k, -1k..-500, -500..-200, -200..-50, -50..0, 0..50, 50..200, 200..500, 500..1k, 1k..10k, 10k..100k, >100k` |
| `length_bin` | `<100 / 100-1k / 1k-10k / 10k-100k / 100k-1M / >1M`（沿用 Figure2 口径） |
| `n_segments` | `1 / 2 / >=3`（多段 ecc 占比） |
| `repeat_hit` | `1 / 0 / NA`；`NA` = 该参考无 RepeatMasker |
| `len_rm` | `长度分箱|repeat_hit` 交叉计数（如 `10k-100k|1`），供长度 × 重复命中的合并图使用 |
| `gene_named` | `Gene Name` 非空（HOMER 的基因名只在少数物种可用） |

- `organelle` 行只进入总量、`strand`、`length_bin` 与 `organelle_share`，不进入 `anno_class`、`tss_bin`、`engine`、`gene_named`、`repeat_hit`。
- `engine` 只在 `segment` 口径统计（唯一位点无法归属单一引擎）。

聚合输出四张小表：

- `annotation_stats_long.tsv`：`genome_key, level(unique|segment), dimension, category, n`；
- `species_counts.tsv`：一物种一行，含段行数、唯一区间数、注释/pending/细胞器分项、有基因名数、重复命中数、多段位数、长度分位数（`len_q05/q25/med/q75/q95`，unique 与 segment 各一套）、染色体数与引擎数；
- `group_length_stats.tsv`：**单倍型合并后**的物种级长度分位数（`genome_group, level, n, len_q05..len_q95`），供 `length_boxplot_unique`/`length_boxplot_segment` 箱体使用；
- `group_length_points.tsv`：每个物种 × 口径的随机长度抽样（≤300 条，`genome_group, level, len_bp`），供 `length_boxplot_unique`/`length_boxplot_segment` 散点使用。

所有图件均按合并后的物种统计：`Tragopogon porrifolius` 的 hap1+hap2、`Amaranthus palmeri` 的 hap1 并为同一物种，共 15 个物种。

### 15.3 图件清单（17 张，每张 png + svg + pdf）

**合并图（单面板堆叠条形图；`05_plot_main_merged.R` 生成）**

| 文件 | 内容 |
|---|---|
| `length_repeat` | 有 RepeatMasker 的物种两根柱（左 = hit、右 = no hit），柱高 = 该组位点数（log10），柱内按长度分箱堆叠；无 RM 的物种只保留一根柱（全部位点） |

单倍型合并：`Tragopogon porrifolius` 的 hap1+hap2、`Amaranthus palmeri` 的 hap1 各自并为同一物种显示（合并后共 15 个物种）。

**其余统计图**

| 文件 | 内容 |
|---|---|
| `strand_composition_unique`/strand_composition_{unique,segment}` | 链方向 `+ / - / .` 组成 |
| `multiseg_composition_segment` | 1 / 2 / ≥3 段占比 |
| `engine_composition_segment` | 六引擎来源组成 |
| `tss_distance_heatmap_unique`/tss_distance_heatmap_{unique,segment}` | 物种 × TSS 距离分箱热图（行内占比） |
| `nonintergenic_rate` | 非基因间区比例（unique 与 segment 并列，分母为全部注释位点） |
| `length_bin_composition_segment` | 长度分箱组成的 segment 口径 |
| `length_boxplot_unique`/length_boxplot_{unique,segment}` | 长度箱线图：箱体按物种着色，叠加每个物种最多 300 个位点的随机抽样散点（箱 = p25–p75，须 = p05/p95） |
| `repeat_hit_composition_segment` | 重复命中率的 segment 口径（保留 `no RepeatMasker`） |
| `organelle_share` | 细胞器来源记录占比（当前只有 Arabidopsis 25.7%、Oryza 2.0%） |
| `repeat_class_composition` | 有 RepeatMasker class 组成的物种的 repeat class/family 组成（100% 堆叠，按 overlap 数；`Note=` 归并为 LTR/Gypsy、LTR/Copia、LINE、DNA transposon、RC/Helitron、Simple repeat、Unknown 等 12 类）。**没有 class 组成的物种不出现在图中**（当前 6 个：A. thaliana、S. lycopersicum、C. dactylon、D. carota、B. vulgaris、A. palmeri；Oryza 完成后自动补入） |
| `class_anno_composition` | 4 个物种 `ecc_class × 注释区域组成`（100% 堆叠，`n_loci ≥ 50`）；`ecc_class` 取自 eccATAC 阶段 A 的结构分类，输入为 `work/annotation_stats/class_annotation_summary.tsv`。2026-12-14 由 eccATAC 的 `class_annotation_composition` 迁入 |
| `gtf_feature_composition_unique`/`gtf_feature_composition_segment` | 2026-12-17 新增：全 31 类 GTF feature 的主分类（`GTF_feature_main`）组成，15 物种合并、100% 堆叠；由 `07_plot_gtf_feature.R` 生成 |
| `gtf_biotype_composition_unique`/`gtf_biotype_composition_segment` | 2026-12-18 新增：27 类 gene/transcript biotype 的主分类（`GTF_biotype_main`）组成，15 物种合并、100% 堆叠；由 `08_plot_gtf_biotype.R` 生成 |

### 15.4 运行

``bash
cd "03 整合草稿/eccAnnotation/scripts"
bash run_plots.sh          # 默认 SSH_HOST=lab65，JOBS=4
``

流程：rsync 聚合脚本到 lab65 → 在 `eccAnnotation/` 下流式聚合 16 个物种（2026-12-17 全量重算 Oryza 548 s，其余合计约 2 分钟）→ rsync 小表回本地 → 7 个 R 脚本出图（样式由 `00_stat_style.R` 统一）。

### 15.5 已验证与注意事项

- **2026-12-13 重注释后的数据基准**：服务器 `out/*_annotated.tsv.gz` 于 04:53–05:05 被重新生成；`06_merge_and_summary.py` 只写 24 列，覆盖掉了此前 `04b` 追加的 `repeat_classes` / `n_repeat_classes`。处理状态：
  - `Arabidopsis_thaliana`、`Beta_vulgaris`、`Daucus_carota`（该批次里有 RM 的 3 个）已于 10:52–10:54 用已有 `work/repeats/{key}.uid_classes.tsv.gz` **直接回填**两列（不重跑 intersect），现为 26 列；
  - `Amaranthus_palmeri_hap1`、`Cynodon_dactylon`、`Solanum_lycopersicum` 未参与该次重写，一直是 26 列；
  - `Oryza_sativa`：旧的单流 `04b` 在 14 h / 310 GB 时终止，改用 `08_repeat_parallel.py`（并行、BED4、Note/Name 归一化）重跑，已于 2026-12-13 完成并 join；`Oryza_sativa_annotated.tsv.gz` 于 2026-12-15 21:51 更新为 26 列，`repeat_classes` 已填（class 级，如 `LTR/other`），`repeat_class_taxonomy_summary.tsv` 现有 7 个物种（含 Oryza，12 个 class 类目）。
  - 其余无 RM 的 8 个 `genome_key` 本来就没有这两列（`repeat_hit=NA`），24 列即为正常状态。
  - **Oryza 的 `repeat_classes` 语义**：其重复注释是 `osa1_r7.asm.repeat_masked.gff3.gz`（Plant Repeat DB 风格，没有标准 RepeatMasker class/family），`04c` 会把 `Note=`/`Name=` 归一化成 `LTR/Gypsy`、`LTR/Copia`、`LTR/other`、`DNA/MITE`、`DNA/other`、`RC/Helitron`、`Telomere`、`Centromere`、`Unclassified`、`Other` 等类目，而不是其他物种那样的 motif 名列表。
  - 本组统计图件只用 `repeat_hit`，不依赖 `repeat_classes`，因此上述列缺失不影响任何图。
- **9 个 `genome_key` 曾用合并基因级 GTF（历史；2026-12-17 已全部替换为转录本级）**：`work/refs/{key}/genes.gtf` 旧头部为 `# merged from N annotation files`、只含 exon（`transcript_id == gene_id`），涉及 `Arabidopsis_thaliana`、`Beta_vulgaris`、`Cryptomeria_japonica`、`Daucus_carota`、`Helianthus_annuus`、`Lycium_ruthenicum`、`Oryza_sativa`、`Tragopogon_porrifolius_hap1/hap2`。旧后果：这些物种 `intron` 近似为 0、`exon` 等于整个基因体、`Intergenic` 明显减少。旧文件已归档到 `work/_archive_merged_genelevel_20261216/`；新结果见第十七节（如 Arabidopsis intron 145,370、Oryza 1,388,862、Lycium 42,072）。
- **跨物种可比性（已修复）**：2026-12-17 起全部 16 个 `genome_key` 均使用转录本级 GTF 口径，`exon/intron` 划分可直接跨物种比较；旧版“8 vs 7 两组不可比”的提醒作废。
- **基因名覆盖**：2026-12-17 后 15/16 物种 `n_gene_named_uniq == n_annotated_uniq`（Cryptomeria 6469/6469，仅 16 个无注释 scaffold 位点为 NA）；Helianthus 仅 4/36 有基因名（其余 32 为 Intergenic、2 intron、2 promoter-TSS，来自 ±100kb 窗口子集注释）。
- **`summary_species.tsv` 全 16 行**（2026-12-17 由完整 16 key 重跑 06 生成，已拉回本地 `work/annotation_stats/`）。
- **`H. annuus` 注释（2026-12-17 更新）**：旧版 36 条全为 `NA`；新版用主注释 ±100kb 窗口子集 `genes_subset_pm100kb.gtf` 重跑 HOMER 得到 Intergenic 32、intron 2、promoter-TSS 2、无 NA，`Gene Name` 覆盖 4 条（见第十七节）。
- 16 个 `genome_key` 的 `n_annotated_uniq + n_pending_uniq` 与各 annotated 表行数一致；`n_segment_rows` 与 `zcat *.gz | wc -l` 相等。
- `pending` = `status=ok` 但 HOMER 未给出 `Annotation` 的位点（历史：Oryza 10,520、Arabidopsis 1,196，均由纯数字 uid 被 HOMER 误判引起；**2026-12-17 已修复，16 物种 `n_pending_*` 全为 0**，仅 Cryptomeria 16 个无基因注释 scaffold 位点为 NA）。
- `unique_anno_class_composition` 保留 5 个注释类别（含 `Intergenic`，`NA`/`pending` 剔除）；`nonintergenic_rate` 以全部注释位点为分母，展示基因区占比。
- `length_boxplot_unique`/`length_boxplot_segment` 的箱体用合并后的物种级分位数绘制，散点为每个物种最多 300 个位点的随机抽样（不是全部位点），图注已标注。
- `length_repeat` 只画 `hit / no hit` 两组，无 RM 的物种不画该柱（只留长度柱）；`repeat_hit_composition_segment` 仍保留 `no RepeatMasker` 类别，用于说明哪些物种无法做重复统计。
- 合并图纵轴为计数（log10）：柱高按 `n_annotated` 或该组位点数确定，柱内色块在 log 高度上按占比切分，因此既能比较物种间规模，也能读出组成比例。
- 字体为 Times New Roman（PDF 已确认嵌入 `TimesNewRomanPSMT` / `TimesNewRomanPS-ItalicMT`），主题继承 `00_theme.R`。
- 读 `annotation_stats_long.tsv` 必须 `fread(..., na.strings = "")`，否则字面 `NA` 注解类别会被当作缺失值，图例出现两个 `NA`。
- 物种标签统一用 `abbr_sp()` 生成（已去掉 `_hap1/_hap2` 后缀），15 个物种按 `GROUPS` 固定排序。
- 图内文字分隔符只用 `|` 或逗号，不用 `·`（服务器/本地 Cairo 会渲染成 `..`）。

- **2026-12-14 图件精简与样式统一**：删除 `genic_locus_count_anno_class`、`anno_class_composition_segment`、`gene_named_rate` 三张图（png/svg/pdf）及其在 `02_plot_B_gene_annotation.R`、`05_plot_main_merged.R` 中的绘图代码；其余 16 张图统一改用 `00_stat_style.R` 的 `theme_stat()`（Nimbus Roman/Times New Roman 加粗 + 浅灰 y 网格）。

- **2026-12-14 两张极坐标图统一口径**：`unique_anno_class_composition` 与 `length_distribution_polar` 均来自 `*_annotated.tsv.gz`（annotated 唯一位点 + 细胞器，`NA`/`pending` 剔除；去重键带链；多段已拆；单倍型都纳入并合并到物种，但 `Amaranthus palmeri` 服务器暂无 hap2 注释表，只计 hap1）。聚合脚本新增 `anno_class` 的 `Organelle` 类别与 `length_bin_ok` 维度（annotated+organelle 的长度分箱），两图每个物种的 n 完全相等。

- **2026-12-16 全量收尾**：lab65 的 eccAnnotation 已全部跑完（16 个 `*_annotated.tsv.gz`，有 RM 的 7 个 `genome_key` 均为 26 列、含 `repeat_classes`；Oryza 的 `repeat_classes` 为 class 级归一化结果）。统计小表已在服务器重算（`out/anno_stats/`，Oryza 816 s）并拉回本地：`02 萃取/eccAnnotation/work/annotation_stats/` 存最终小表，`03 整合草稿/eccAnnotation/figures/` 存统计小表与全部 17 张图（png/svg/pdf）；`03 整合草稿/eccAnnotation/scripts/` 补齐了 `00_stat_style.R` 并全部重跑。`04 最终文稿/figures` 中受影响的 `Figure2`（D 面板注释组成，含 Organelle）与 `FigureS2`（注释/重复组成，S15 类目图新增 Oryza）已重新生成；`eccInternalValidation` 的区域注释与 eccAnnotation 共用同一套 Oryza 参考（RAP-DB GFF + `osa1_r7` repeat GFF），已核对验证位点基因坐标与 eccAnnotation 最终 `work/refs/Oryza_sativa/genes.gtf` 一致；eccInternalValidation 的 `Figure4A`、`Figure4F`、`validation_architecture_circular` 已重出，`04 最终文稿` 的 `Figure4` 与 `FigureS6` 也已重新生成（`validation_architecture` 线性版在本机安装 `gggenes 0.7.0` 后也已重出，`validation_ecc/validation_architecture_ecc757` 与 `validation_architecture_ecc11689` 的 png/pdf/svg 均为 12-16 新版）。

## 脚本重组说明（2026-12-16）

- lab65 分析流水线脚本已同步到 `02 萃取/eccAnnotation/scripts/`，连续编号 `00–10`（`00_stage_external.sh`、`01_validate_reference.py`、`02_tsv_to_bed.py`、`03_prepare_refs.py`、`04_run_homer.sh`、`05_run_repeats.sh`、`06_merge_and_summary.py`、`07_repeat_class_stream.py`、`08_repeat_parallel.py`、`09_aggregate_stats.py`、`10_gtf_feature_annotate.py`）；入口 `run_pipeline.sh`。
- 绘图脚本只在 `03 整合草稿/eccAnnotation/scripts/`（`00_stat_style.R` + `01`–`08` 统计绘图；`09`–`12` 之后为 TE/ATAC 专项），入口 `run_plots.sh`；统计结果统一读 `02 萃取/eccAnnotation/work/annotation_stats/`。
- 旧 `run_annotation_stats.sh` 已拆分，不再存在。

## 十六、多物种 eccDNA 的 TE class 与断点 ATAC 分布（2026-12-17）

本节在 eccAnnotation 归属下新增两块内容：① 多物种 eccDNA 的**主导 TE class 构成**；② 有 ATAC 的物种中，**ATAC 信号在不同 ecc TE class 下围绕 ecc 断点（start / end 分开，±2 kb）的分布与统计检验**。全部脚本在 `03 整合草稿/eccAnnotation/scripts/`（编号 `08`–`12`），中间/最终小表在 `02 萃取/eccAnnotation/work/te_atac/`，图件在 `03 整合草稿/eccAnnotation/figures/`（统一 `te_class_*` 前缀，png + svg + pdf）。

### 16.1 物种覆盖（实测）

| 类别 | 物种（`genome_key`） |
|---|---|
| 有 RepeatMasker，且能算主导 TE class（7） | `Amaranthus_palmeri_hap1`、`Arabidopsis_thaliana`、`Beta_vulgaris`、`Cynodon_dactylon`、`Daucus_carota`、`Oryza_sativa`、`Solanum_lycopersicum` |
| 无 RepeatMasker，不能做 TE 分类（9） | `Alopecurus_myosuroides`、`Artemisia_annua`、`Cryptomeria_japonica`、`Helianthus_annuus`、`Lycium_ruthenicum`、`Nicotiana_benthamiana`、`Tragopogon_porrifolius_hap1`、`Tragopogon_porrifolius_hap2`、`Triticum_aestivum` |
| 有 ATAC 且能按 TE class 分层（3） | `Arabidopsis_thaliana`（4 bigWig）、`Solanum_lycopersicum`（6）、`Oryza_sativa`（7） |

- **`Triticum_aestivum` 虽有 ATAC，但无 RepeatMasker 注释（`n_repeat_hit_uniq = 0`），按约定跳过 TE-class 分层分析**；其余 12 个无 ATAC 物种本就不在当前 `eccATAC/out` 覆盖范围内。
- `Amaranthus_palmeri_hap2` 无位点表、无 RepeatMasker，未纳入。

### 16.2 TE class 口径与脚本

**主导 TE class（`08_te_dominant_class.py`）**：对每个 `<= 1 Mb` 的核内 ecc 位点，与重复注释做 `bedtools intersect -wa -wb`，按 **bp 重叠最大**的 `Note=` class 归为该位点的主导 class（与 `eccATAC/scripts/15_te_atac.py` 相同规则）；无任何重叠记为 `nonTE`；`> 1 Mb` 位点不归类，单列为 `>1Mb (excluded)`（长多 contig 装配单 class 无意义，且 intersect 会爆炸）。`bedtools` 于 cmnode `eccATAC` / lab65 `ecc_anno` 环境运行。

| 物种 | 运行位置 / 输入 |
|---|---|
| `Arabidopsis_thaliana`、`Solanum_lycopersicum` | 直接复用 cmnode `eccATAC/work/repeats/{key}.uid_te_class.tsv.gz`（`15_te_atac.py` 已有，RepeatMasker GFF `Note=`） |
| `Oryza_sativa` | cmnode 上用 `08_te_dominant_class.py` + `work/repeats_para/Oryza_sativa.rm.bed4`（来自 `osa1_r7.asm.repeat_masked.gff3.gz`，共 490,856 条重复区间；`Chr1→1` 前缀映射到 ecc chrom 名）。16,350,489 个 `<=1Mb` 位点、149,828,030 次重叠、9,649,423 个位点命中 TE；耗时约 8 min、峰值内存约 4.6 GB |
| `Beta_vulgaris`、`Daucus_carota`、`Cynodon_dactylon`、`Amaranthus_palmeri_hap1` | lab65 上 `08_te_dominant_class.py --te-gff <RepeatMasker.gff3.gz>` 直接读 `Note=`；Amaranthus 位点表需用 `work/refs/Amaranthus_palmeri_hap1/peaks_for_rm.bed`（`1A–17A → CM122056…` chrom map 已做完的版本） |

**大类归并（跨物种统一，用于图件与检验）**：`LTR/Gypsy`、`LTR/Copia`、`LTR/other`、`DNA transposon`（所有 `DNA/*` 与 `DNA`）、`LINE`、`SINE`、`RC/Helitron`、`Simple repeat`、`Low complexity`（含 `Low_complexity`、Oryza 的 `AT_rich`/`GC_rich`）、`Satellite`（含 `Satellite`/`SUBTEL_sat`/`Centromere`/`Telomere`）、`rRNA`、`Unknown/Other`（含 `Unknown`/`Unclassified`/`Other`/`tRNA`/`snRNA`），以及 `nonTE`、`>1 Mb (not classified)`；未注释物种显示为 `no RepeatMasker annotation`。

### 16.3 关键数字：TE class 构成

逐物种计数表 `te_class_dominant_counts.tsv`（`genome_key, sp, te_class, te_class_group, n_loci, total_loci, frac`），原始 class 计数在 `work/te_atac/dom/*.composition.tsv`。主导 class 分类后各物种规模（`total_loci` 为 ecc 核内位点数）：

| 物种 | total_loci | nonTE | >1 Mb (excluded) | 命中 TE 位点数 | 命中 TE 中占比前三的大类 |
|---|---:|---:|---:|---:|---|
| Arabidopsis_thaliana | 1,480,301 | 49.7% | 0.8% | 733,624 | Unknown/Other 25.3%、Simple repeat 22.5%、rRNA 15.5%（LTR/Gypsy 14.0%） |
| Solanum_lycopersicum | 869,502 | 3.8% | 4.4% | 798,261 | rRNA 33.9%、Unknown/Other 24.3%、LINE 15.2%（LTR/Gypsy 15.1%） |
| Oryza_sativa | 17,804,043 | 37.6% | 8.2% | 9,649,423 | LTR/other 33.5%、DNA transposon 30.8%、Unknown/Other 19.1%（LTR/Gypsy 10.8%、LTR/Copia 2.1%） |
| Beta_vulgaris | 60,088 | 8.8% | 9.4% | 49,101 | Unknown/Other 49.8%、LTR/Gypsy 16.0%、LTR/Copia 11.6% |
| Daucus_carota | 66,135 | 50.5% | 2.0% | 31,463 | Unknown/Other 41.4%、LTR/Gypsy 19.8%、LTR/Copia 15.3% |
| Cynodon_dactylon | 13,539 | 62.9% | 3.7% | 4,518 | Unknown/Other 51.4%、Simple repeat 15.8%、LTR/Gypsy 15.5% |
| Amaranthus_palmeri_hap1 | 883 | 8.4% | 2.2% | 790 | Unknown/Other 64.7%、LTR/Copia 9.5%、LTR/Gypsy 8.6% |

注：`nonTE` 比例受该位点集是否偏向基因区/开放区影响很大（如 Arabidopsis 50% 为非 TE，Oryza 的 ecc 多落在重复区只剩 37.6% nonTE）；`Unknown/Other` 占比高部分反映 RepeatMasker 注释本身对"未知转座子"的归类。`Oryza` 的重复注释是 `osa1_r7` 的 class 级归一化（`DNA/MITE`、`DNA/other`、`LTR/other` 等），与其它物种 RepeatMasker motif class 名不完全同源，比较时需注意。

统计检验（`11_plot_te_class_composition.R`，基于 **TE 命中位点** 的物种 × 大类列联表，剔除 `nonTE` 与 `>1Mb`）：

- 整体独立性卡方：7 物种 × 12 大类，N = 11,267,180，`chi2 = 7,329,999.05`，df = 66，`p < 1e-300`（双精度下溢为 0），Cramér's V = 0.329 → 物种间 TE 大类构成差异显著且效应量中等；
- 各物种拟合优度（vs 其余 6 物种合并分布）：7 个物种均 `p < 1e-300`，Cohen's w：Arabidopsis 1.13、Solanum 1.24、Oryza 1.30、Beta 0.39、Daucus 0.50、Cynodon 0.44、Amaranthus 0.41；
- 物种两两 × 大类 2×2 卡方（Yates 校正，`te_class_pairwise_tests.tsv`）：21 对物种 × 12 类 = 252 项，含 OR 与 BH FDR（部分 OR 因零格为 NA）。

### 16.4 ATAC：断点 ±2 kb profile 与统计（3 个物种）

**断点定义与 deepTools 口径**（`09_te_atac_breakpoint_profiles.py`，cmnode 运行，`eccATAC` conda 环境）：
- 每个 `<=1Mb` 且有主导 TE class 的位点取两个断点：`start = locus start`、`end = locus end - 1`（与 `eccATAC/scripts/17_make_class_points.py` 一致）；每物种-大类-断点类型用固定种子 42 的蓄水池抽样**最多 2000 个位点**（不足 2000 的类别全部保留，如 Arabidopsis Satellite 333、Solanum RC/Helitron 1,076 / Low complexity 1,793 / Satellite 143）。
- 对每个断点读取涉及物种**全部样本的 clN 归一化 bigWig**（`config/atac_samples.tsv`：Arabidopsis 4、Solanum 6、Oryza 7 个），先算单样本 `[pos-2000, pos+2000)` 的 4000 个 1 bp 信号，再对样本取均值（与 `eccATAC/scripts/08_signal.py` 的口径一致）；`NaN` 按 0 处理（对应 computeMatrix `--missingDataAsZero`）。
- profile：`[pos-2000, pos+2000)` 等分 80 个 50 bp bin，对每个 (物种, 大类, 断点类型) 取**中位数**（同时输出 mean±SEM、q25/q75，见 `te_atac_breakpoint_profiles.tsv`）；同时把每个抽样断点的 `center = mean [pos-50, pos+50)`、`flank = mean([pos-500,pos-250) ∪ [pos+250,pos+500))`、`ndr_flag = flank>0 且 center<0.8*flank` 存到 `te_atac_breakpoint_points.tsv.gz`。

**全量断点统计**（`10_te_atac_breakpoint_stats.py`，使用 `eccATAC` 既有全量产物 `work/breakpoints/{key}.bed` + `work/signals/{key}_bp_ndr.tsv`，不抽样）：
- `breakpoints/*.bed` 是**按 1 bp 位置去重**后的断点表（`bp_id = md5(chrom:pos)`，一位置可被多个位点共用），`bp_ndr` 与之一行一对应；分析时把每个位点的 start / end 断点映射回其唯一位置（等价于按 `n_loci` 加权），TE class 使用该位点的主导 class，得到每个 (物种, 断点类型, TE 大类) 的全量 `center/flank` 分布。
- (a) 配对 Wilcoxon 符号秩（center vs 同断点局部 flank），(b) Kruskal-Wallis（跨 TE 大类），(c) 两两 Mann-Whitney U（双侧）+ BH FDR，(d) 随机基因组背景：每物种按染色体长度加权抽 10,000 个 1 bp 随机位置（seed 42），用同样 bigWig 算 center/flank，给出各类 `fold_vs_bg = median(class center)/median(bg center)` 与 Mann-Whitney U + BH FDR。

**核心统计数字**：

| 物种 | 断点类型 | N（全量位点断点） | 大类数 k | KW H | ε² | 配对 Wilcoxon 显著类数（FDR<0.05）/总数 | 配对 fold(center/flank) 范围 | 两两 MWU 显著对数/总数 |
|---|---|---:|---:|---:|---:|---:|---|---:|
| Arabidopsis_thaliana | start | 1,468,789 | 12 | 391,049.7 | 0.266 | 11/12（8 个 center 更低） | 0.79–1.11 | 64/66 |
| Arabidopsis_thaliana | end | 1,468,789 | 12 | 390,933.1 | 0.266 | 11/12（10 个 center 更低） | 0.66–1.01 | 66/66 |
| Solanum_lycopersicum | start | 831,228 | 13 | 287,601.0 | 0.346 | 9/13（6 低 3 高） | 0.22–1.09 | 73/78 |
| Solanum_lycopersicum | end | 831,226 | 13 | 267,988.3 | 0.322 | 9/13（8 低 1 高） | 0.08–1.06 | 75/78 |
| Oryza_sativa | start | 16,350,489 | 8 | 1,281,783.7 | 0.078 | 8/8（3 低 5 高） | 0.77–1.11 | 26/28 |
| Oryza_sativa | end | 16,350,480 | 8 | 1,284,750.4 | 0.079 | 8/8（4 低 4 高） | 0.70–1.04 | 26/28 |

- 所有 KW / Wilcoxon 的 `p` 在双精度下均下溢为 `0.000e+00`（`< 1e-300`），表中同时给出 H、ε²、median、fold 与 N 以便判断效应量；大样本下显著性不直接等价于强效应。
- 背景（随机 10,000 个 1 bp 位点 center 信号中位数）：Arabidopsis 0.7606、Solanum 0.0457、Oryza 0.1017。相对基因组背景的 `log2 fold`（`te_atac_class_vs_bg.tsv`）：Arabidopsis 的 **LTR/Gypsy 0.28×、DNA transposon 0.38–0.39×**（最低）vs **Satellite 1.68–2.01×、rRNA 55.9–71.3×**；Solanum 的 **Simple repeat 0.49×、LINE 0.70×** 最低 vs **SINE 3.83–4.29×、rRNA 27.9–34.5×**；Oryza 的 **Unknown/Other 0.45–0.47×、LTR/Copia 0.91–0.92×** 最低 vs **Low complexity 1.70–1.72×、nonTE 1.42×**。即：**以 rDNA（rRNA 类）为代表的核仁阵列断点显著高可及（两物种 28–71×），转座子相关类（LTR/Gypsy、DNA transposon、Simple repeat、LINE）断点普遍低于或接近背景，Oryza 的 nonTE 位点断点比 TE 命中位点更开放**。
- 断点局部（±50 bp）相对同断点两侧 ±250–500 bp 侧翼的 fold 整体贴近 1（0.08–1.11），且 `frac_center_lt_flank` 多在 0.50–0.57：说明**断点本身并不普遍呈强 NDR 凹陷**；显著项主要来自极大 N 与 TE 类之间的相对差异（如 Solanum rRNA end 0.08×、Arabidopsis SINE start 0.79×），而非全基因组统一的"断点即开放"模式。

### 16.5 输出文件清单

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

**图件（`03 整合草稿/eccAnnotation/figures/`，每张 png + svg + pdf）**

| 文件 | 内容 |
|---|---|
| `te_class_composition_annotated` | 7 个有 RepeatMasker 的物种的主导 TE class 100% 堆叠组成（含 `nonTE`、`>1 Mb (not classified)`） |
| `te_class_composition_multispecies` | 全部 16 个 `genome_key` 总览：7 个有注释 + 9 个无 RepeatMasker 标浅灰 `no RepeatMasker annotation` |
| `te_class_atac_breakpoint_profile` | 3 物种 × start/end 分面；各 TE 类断点 ±2 kb 的**中位数** ATAC profile（log10(median + 0.01)，黑色虚线 = ALL eccDNA） |
| `te_class_atac_breakpoint_signal` | 抽样断点 center 信号箱线图（log10(center+0.01)），按 物种 × start/end 分面，标注 KW H 与 p |
| `te_class_atac_breakpoint_enrichment` | 各类 TE breakpoint center 相对随机基因组背景的 log2 fold（实心点+线），叠加相对局部侧翼的 log2 fold（淡色点） |

### 16.6 复现命令（摘要）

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

### 16.7 口径与坑

- **无 RepeatMasker 的 9 个物种**（含 `Triticum_aestivum`）无法做 TE class 构成，更无法做 TE 分层的 ATAC 分析；`te_class_composition_multispecies` 中仅以浅灰占位并保留其 n（取自 `species_counts.tsv` 的 `n_unique_loci`），**不要把浅灰柱当作"无 TE"**。
- **Oryza 的 `uid_te_class` 为本次新算**：`eccATAC/work/repeats/` 里原先只有 Arabidopsis/Solanum；Oryza 使用 `work/repeats_para/Oryza_sativa.rm.bed4`（由 `osa1_r7.asm.repeat_masked.gff3.gz` 的 `Note=` 归一为 12 类）并把染色体 `Chr` 前缀去掉后再 intersect（否则 chrom 名 `1` vs `Chr1` 会导致 0 命中——踩过坑，第一次跑出 `overlaps=0` 已修复重跑）。Oryza `>1Mb` 长位点有 1,453,554（8.2%），这些位点在 TE 分层里全部排除，导致 ATAC 分层 N 从 17,804,043 降到 16,350,489。
- **Amaranthus hap1 染色体名**：`work/beds` 里是 `1A–17A`，而 repeat GFF 用 `CM122056…`（由 `work/refs/…/peaks_for_rm.bed` 的 chrom map 转换过）；必须用 `peaks_for_rm.bed` 才能与 RepeatMasker 相交（否则 0 命中）。
- **`bp_id` 不是 `uid`**：`eccATAC/work/breakpoints/*.bed` 的 `bp_id = md5(chrom:pos)` 是**去重后的 1 bp 位置**（同一位置可被多个位点共享，`n_loci` 记共享数）；不能把 `bp_ndr.tsv` 的 `bp_id` 当 uid 直接 join `uid_te_class`。`10` 脚本的做法是从 `ecc_beds` 的每个位点按坐标查回唯一断点位置，并按位点的 TE class 分行（start 与 end 分开统计），这样 N 是位点断点数（start 1,468,789 等），而不是去重位置数（Arabidopsis 2,332,809）。
- **`rRNA` 类极端高可及**：Arabidopsis/Solanum 的 `rRNA` 主导位点落在核仁 rDNA 阵列，断点信号中位数比其它类高 1–2 个数量级（Arabidopsis start 中位数 54.2，Solanum rRNA end 侧翼 19.0）；mean profile 会被少数极值拉爆（Solanum SINE start 样本 mean 40 vs median 0.2），所以 profile 图使用**中位数 + log10**，`te_atac_breakpoint_profiles.tsv` 同时保留 mean/median 以便核查；`15_te_atac.py` 也把 rRNA 单独分组（`TE_rRNA`）不与普通 TE 混。
- **大 N 导致 p 下溢**：全量断点 N 达 1.47M–16.35M，KW/配对 Wilcoxon/背景 MWU 的 p 全部显示 `0.000e+00`（实际 < 1e-300），表中用 N、ε²、median、fold、rank_biserial 表达效应量；`te_atac_breakpoint_pairwise.tsv` 的 344 对多数 FDR<0.05，但需看 `delta_median` / `rank_biserial` 判断生物效应。
- **背景是基因组整体随机位置**（按 chrom 长度加权，seed 42，n=10,000），不是"同 TE class 内随机"，因此 `fold_vs_bg` 同时包含"该类位点所在染色质环境"与"断点效应"；对"同 class 内部断点 vs 侧翼"的配对比见 `paired_tests`（fold_median_center_vs_flank 与 frac_center_lt_flank），二者配合解读。
- **统计口径边界**：`center = ±50 bp`、`flank = ±250–500 bp`（本脚本对称取 100 bp center/2×250 bp flank；`eccATAC/scripts/08_signal.py` 的旧 NDR 为 `[pos-50,pos+51)` 与 `[pos-500,pos-249]`/`[pos+251,pos+501]`，两者仅差 1 bp、不影响结论）；profile 采样每类最多 2000 位点，绝对数值仅用于类间相对比较，全量精确值以 `te_atac_breakpoint_paired_tests.tsv`/`kw.tsv` 为准。
- **单倍型**：`te_class_composition_multispecies` 用 16 个 `genome_key` 独立显示（`T. porrifolius (hap1)`/`(hap2)`、`A. palmeri (hap1)`，后者无 hap2 数据）；现有 `01`–`07` 的 15 物种合并图不受影响，未修改任何既有脚本/图件。

### 16.8 任务 4A：背景设置限制与主要结论（速览）

**一、背景与口径限制（哪些不能外推）**

1. **TE 分类依赖 RepeatMasker 注释**：16 个 genome_key 中仅 **7 个**有可用的 repeat 注释（Amaranthus hap1、Arabidopsis、Beta、Cynodon、Daucus、Oryza、Solanum）；其余 9 个（含 **Triticum_aestivum**）无注释，TE 构成图仅浅灰占位，**不能当作"无 TE"**，也无法做 TE 分层 ATAC。ATAC 分层实际为 **3 个物种**（Arabidopsis 4 bigWig、Solanum 6、Oryza 7）。
2. **分类是"位点主导类"而非逐断点分类**：按位点与 TE 注释的 bp 重叠最大者归为 12 大类之一；位点内可能是混合 TE，`>1 Mb` 长位点不参与（Oryza 排除 8.2%），无 TE 单列 `nonTE`。
3. **背景是基因组整体随机 1 bp 位置**（按 chrom 长度加权，seed 42，n=10,000），**不是"同 TE class 内随机"**；因此 `fold_vs_bg` 同时包含"该类位点所在染色质环境"与"断点局部效应"，必须结合同断点旁侧翼的配对比较（center ±50 bp vs flank ±250–500 bp）解读。
4. **统计口径**：全量断点 N 达 1.47M–16.35M，KW/Wilcoxon/MWU 的 p 全部下溢 `<1e-300`，**显著性不等于效应**，应看 ε²、median、fold、rank-biserial、frac_center_lt_flank；profile 抽样为每物种×TE 类×端点 ≤2,000 点位（seed 42），只用于类间相对比较，全量精确值以 `paired_tests`/`kw` 表为准。
5. **ATAC 均值受极值主导**（rRNA 核仁 rDNA、SINE 等，mean 可被拉高 1–2 个数量级），profile 用**中位数 + log10**，`te_atac_breakpoint_profiles.tsv` 同时保留 mean 供核查。
6. **`bp_id` 非 uid**（去重 1 bp 位置），统计按位点坐标回查唯一断点位置并按 start/end 分开；Oryza 的 TE 分类为本次新算（`Chr` 前缀归一后 intersect）。染色体/命名/坐标差异见 §16.7。

**二、主要结论**

- **物种间 TE class 构成差异极大**：7 物种 × 12 大类独立性卡方 χ²=7,329,999（df=66，p<1e-300，Cramér's V=0.329）；各物种拟合优度均 p<1e-300（Cohen's w 0.39–1.30）。主要构成：Arabidopsis nonTE 49.7% / Unknown 25.3% / Simple 22.5% / rRNA 15.5% / LTR-Gypsy 14.0%（均按 TE-hit 占比口径，nonTE 为全部位点占比）；Solanum nonTE 3.8% / rRNA 33.9% / Unknown 24.3% / LINE 15.2% / LTR-Gypsy 15.1%；Oryza nonTE 37.6% / >1 Mb 8.2% / LTR-other 33.5% / DNA transposon 30.8% / Unknown 19.1% / LTR-Gypsy 10.8%。
- **不同 TE 类的断点 ATAC 信号差异明显**（KW，全部 p<1e-300）：Arabidopsis H≈391,050（ε²=0.266，k=12）、Solanum H≈287,601 / 267,988（ε²=0.346 / 0.322，k=13）、Oryza H≈1,281,784 / 1,284,750（ε²=0.078，k=8）；断点 center vs 局部侧翼配对 Wilcoxon 显著类 Arabidopsis 11/12、Solanum 9/13、Oryza 8/8（分 start/end 计）。
- **相对基因组背景**：**rRNA 类（核仁 rDNA 阵列）断点极端开放**（Arabidopsis 55.9–71.3×、Solanum 27.9–34.5×）；**转座子相关类多低于或接近背景**（Arabidopsis：LTR/Gypsy 0.28×、DNA transposon 0.38–0.39×；Solanum：Simple repeat 0.49×、LINE 0.70×；Oryza：Unknown/Other 0.45–0.47×、LTR/Copia 0.91–0.92×），Oryza 的 `nonTE` 为 1.42×（比 TE 命中位点更开放）。
- **断点本身不普遍呈强 NDR**：center 相对同断点侧翼的 fold 多在 0.08–1.11，`frac_center_lt_flank` 多在 0.50–0.57；显著差异主要来自 TE 类间染色质环境差异与超大 N，写作时应强调"TE 类决定断点所在染色质背景"，而不是"断点即开放"。

## 十七、2026-12-17：转录本级 GTF 统一修复、纯数字 uid 修复与 GTF 全 feature 注释

### 17.1 背景与问题

1. **intron 丢失**：2026-12-13 起 9 个 `genome_key`（Arabidopsis、Beta、Cryptomeria、Daucus、Helianthus、Lycium、Oryza、Tragopogon hap1/hap2）的主注释用 `merge_gene_annos.py` 把 `gene/transcript/mRNA/ncRNA` 也当作 exon 区间发出，HOMER 几乎不产生 intron（旧主表 unique intron：Arabidopsis 1、Oryza 91、其余 0）；另 7 个 `genome_key` 本是转录本级、划分正常。
2. **纯数字 uid 被 HOMER 误判**：`uid = md5(chrom:start-end:strand)[:16]` 为 16 位十六进制，约 0.055% 恰为纯数字；HOMER `annotatePeaks.pl` 把纯数字 PeakID 当作 peakfile 格式解析，这些位点注释为空（旧 HOMER `NA` 行数 = Arabidopsis 829、Oryza 9,511、Triticum 474、Solanum 459、Lycium 379、Tragopogon hap1 42/hap2 41、Beta 37、Daucus 36、Artemisia 21、Nicotiana 18、Cryptomeria 19、Cynodon 6、Amaranthus 1；Helianthus 旧 36 条因窗口/注释问题全 NA）。全 16 物种 `n_pending_*` 因此约 1.2 万。
3. **GTF 中大量类型/字段从未注释**：HOMER 只输出 5 类（promoter-TSS / exon / intron / TTS / Intergenic），GTF/GFF 中的 5′UTR/3′UTR、CDS、start/stop codon、gene/transcript/mRNA、noncoding_exon、predicted_gene、tRNA/rRNA/lnc_RNA/snRNA/snoRNA/pre_miRNA/SRP_RNA/RNase_MRP_RNA、pseudogene/pseudogenic_transcript、cDNA_match、sequence_feature、biological_region、region、chromosome/scaffold/supercontig 等均未逐类注释。

### 17.2 全量 GTF feature 调研（原始注释文件全扫描）

原始注释 feature 并集 **31 类**与主要字段（详细文件级计数见计划文档 `.trae/documents/eccAnnotation_raw63转录本级注释整合与GTF全字段调研计划.md` 2.3 节）：

- **结构类**：`exon`、`noncoding_exon`、`CDS`、`five_prime_utr/UTR`、`three_prime_utr/UTR`（Ensembl GTF 用 `_utr`，GFF3 用 `_UTR`）、`start_codon`、`stop_codon`、`intron`（仅 Nicotiana GFF3 显式有；其余由相邻 exon 推导）
- **基因/转录本类**：`gene`、`transcript`、`mRNA`、`ncRNA_gene`、`ncRNA`、`lnc_RNA`、`tRNA`、`rRNA`、`snRNA`、`snoRNA`、`pre_miRNA`、`SRP_RNA`、`RNase_MRP_RNA`、`predicted_gene`
- **假基因/特殊结构**：`pseudogene`、`pseudogenic_transcript`、`cDNA_match`、`sequence_feature`、`biological_region`、`region`
- **组装区域（不参与主分类优先级，但保留 overlap_bp）**：`chromosome`、`scaffold`、`supercontig`

可用字段：GTF `gene_id/gene_name/gene_source/gene_biotype/transcript_id/transcript_name/transcript_source/transcript_biotype/exon_number/exon_id/protein_id/tag`；GFF3 `ID/Parent/Name/Alias/biotype/gene_biotype/transcript_id/gene_id/exon_id/rank/constitutive/protein_id/description/Dbxref/Ontology_term/Note/product/anticodon/pseudo` 等。主表 HOMER 目前仍保留 8 个核心字段（`Annotation`、`Detailed Annotation`、`Distance to TSS`、`Nearest PromoterID`、`Gene Name`、`Gene Alias`、`Gene Description`、`Gene Type`）；HOMER 本身无法区分 UTR/CDS/ncRNA 等，已用新增的 `10_gtf_feature_annotate.py` 补齐（17.3）。

### 17.3 本次改动（已写入流水线，后续重跑自动生效）

- `config/reference_map.tsv`：去重主注释层并采用字段更全的版本——Beta 用 `RefBeet-1.2.2.63.gtf.gz`、Cryptomeria 用 NCBI `.gtf.gz`、Lycium 用 `QHQ1.all.gff`、Oryza 用 `63.gtf.gz` + `RNAcentral27.gff3.gz`（去 62.gff3/62.gtf 重复）；Ath/Daucus/Helianthus 保留 63.gtf + RNAcentral27；Amaranthus、Nicotiana、Alopecurus、Artemisia、Cynodon、Solanum、Triticum 不变。本地副本已同步到 `02 萃取/eccAnnotation/config/reference_map.tsv`。
- `scripts/merge_gene_annos.py` **重写**：只把 exon 等价特征（`exon/noncoding_exon/pseudogenic_exon`）发给 HOMER；`gene/transcript/mRNA/ncRNA` 不再当 exon；GFF3 通过 `ID/Parent` 链还原 `gene->transcript->exon`（并兼容 Lycium QHQ1.all.gff 的 exon Parent 直接指 gene：自动挂到其子 mRNA）；无 exon 的 RNA 特征自身作为单 exon 兜底；多文件按 `(chrom,start,end,strand,transcript_id)` 去重、主注释层优先；输出属性写全 `gene_id/transcript_id/gene_name/transcript_name/gene_biotype/transcript_biotype`。
- `scripts/03_prepare_refs.py`：生成 `work/homer_refs_raw63/{genome_key}/genes.gtf` 并软链到 `work/refs/{genome_key}/genes.gtf`；新增 `peaks_homer.bed`（纯数字 uid 前加 `u`，其他 uid 原样）。旧 merged GTF/HOMER/out 整体归档 `work/_archive_merged_genelevel_20261216/`（7.8 GB）。
- `scripts/04_run_homer.sh`：改用 `peaks_homer.bed`；支持 `SKIP_SMOKE=1`；全 16 个 `genome_key` 已用新转录本级 GTF 重跑 HOMER（旧结果全部归档）。**Helianthus_annuus**（仅 36 位点）因全量 337,753 transcripts 的 RNAcentral+Ensembl 注释使 HOMER `assignGenomeAnnotation` 退化（>20 min），改用主注释 ±100 kb 窗口子集 `work/homer_refs_raw63/Helianthus_annuus/genes_subset_pm100kb.gtf`（494 transcripts，1 s 完成）重跑；结果含 Intergenic 32、intron 2、promoter-TSS 2、无 NA，最大 |Distance to TSS| 136 Mb 来自该子集的最近转录本（36 位点如此少、仅作存在性记录；不要用 Helianthus 的 Distance 做分布统计）。
- `scripts/06_merge_and_summary.py`：`load_homer()` 回连时剥掉纯数字 uid 的 `u` 前缀；输出 gzip 压缩等有提速（compresslevel=3）。
- `scripts/07_repeat_class_stream.py`：新增 `--join-only`（复用 `work/repeats/{key}.uid_classes.tsv.gz` 只回填 `repeat_classes`/`n_repeat_classes`，不重跑 intersect）。
- `scripts/10_gtf_feature_annotate.py`（新增）：从 config 的全部原始注释层（主 + extras，同套 `chrom_fix`）读取 **31 类 feature** 全部建区间并 union；intron 由同 transcript 相邻 exon 间隙推导（Nicotiana 显式 intron 一并合并）；对 `work/beds/{key}.bed` 逐位点用前缀覆盖函数精确算每类 `overlap_bp`；输出 `work/gtf_features/{key}.uid_features.tsv.gz` 并把 33 列追加进主表；同时输出 `out/gtf_feature_summary.d/{key}.tsv`（汇总为 `out/gtf_feature_summary.tsv`）。
- `scripts/09_aggregate_stats.py`：新增 `gtf_feature_main` 维度（unique/segment），支持统计新列。
- `scripts/run_pipeline.sh` full：`06 -> 07 --join-annotated -> 10 -> 09(RUN_STATS)`，以后重跑自动得到最全最新注释。
- 本地 `03 整合草稿/eccAnnotation/scripts/`：`06_plot_ecc_composition.R` 适配新 `status_class` 无 `pending` 列；新增 `07_plot_gtf_feature.R` 并加入 `run_plots.sh`；图件新增 `gtf_feature_composition_{unique,segment}`（png/svg/pdf）。

### 17.4 主表 schema（2026-12-18 起：有 RM 的 7 个 key 为 88 列，无 RM 的 9 个 key 为 86 列）

原列不变（有 RM = 26 列；无 RM = 24 列，无 `repeat_classes`/`n_repeat_classes`）：`genome_key, engine, sample, haplotype, parent_id, segment_index, n_segments, chrom, start, end, strand, source_type, uid, status, Annotation, Detailed Annotation, Distance to TSS, Nearest PromoterID, Gene Name, Gene Alias, Gene Description, Gene Type, repeat_hit, anno_status[, repeat_classes, n_repeat_classes]`

追加 33 列（feature 结构层，顺序固定）：
- 31 个 `GTF_ov_<feature>_bp`：`exon, noncoding_exon, CDS, five_prime_UTR, three_prime_UTR, start_codon, stop_codon, intron, gene, transcript, mRNA, ncRNA_gene, ncRNA, lnc_RNA, tRNA, rRNA, snRNA, snoRNA, pre_miRNA, SRP_RNA, RNase_MRP_RNA, predicted_gene, pseudogene, pseudogenic_transcript, cDNA_match, sequence_feature, biological_region, region, chromosome, scaffold, supercontig`（uid 与 feature union 的 overlap bp；未出现的类型为 0，但列在所有物种中齐全）
- `GTF_feature_main`：优先级 `five_prime_UTR > three_prime_UTR > start_codon > stop_codon > CDS > exon > noncoding_exon > intron > tRNA > rRNA > lnc_RNA > snRNA > snoRNA > pre_miRNA > SRP_RNA > RNase_MRP_RNA > ncRNA > ncRNA_gene > pseudogene > pseudogenic_transcript > cDNA_match > mRNA > transcript > predicted_gene > gene > sequence_feature > biological_region > region`；仅组装区域覆盖或无任何基因为 `intergenic`，细胞器行 `organelle`，无注释 scaffold `NA`。
- `GTF_feature_detail`：该位点所有 overlap_bp>0 的 `feature:bp`（按 bp 降序，不截断；仅 `chromosome`/`gene` 等同时出现时也全部列出）。

追加 29 列（2026-12-18：gene/transcript **biotype** 层）：
- 27 个 `GTF_ov_bt_<biotype>_bp`：`protein_coding, nontranslating_CDS, pseudogene, tRNA_pseudogene, transcribed_pseudogene, pre_miRNA, miRNA, lncRNA, sense_intronic, antisense_RNA, tRNA, rRNA, snRNA, snoRNA, SRP_RNA, RNase_MRP_RNA, misc_RNA, ribozyme, scaRNA, precursor_RNA, ncRNA, siRNA, sRNA, autocatalytically_spliced_intron, hammerhead_ribozyme, telomerase_RNA, other`
- `GTF_biotype_main`：上述 27 类中按优先级（列表顺序）命中的主 biotype；无任何 biotype 重叠为 `none`，细胞器行 `organelle`，无注释 scaffold `NA`
- `GTF_biotype_detail`：该位点所有 overlap_bp>0 的 `biotype:bp`（按 bp 降序，不截断）
- 对应汇总 `out/gtf_biotype_summary.tsv`（16 物种 × 27 类 = 432 行）与每物种 `out/gtf_biotype_summary.d/{key}.tsv`；`09_aggregate_stats.py` 新增 `gtf_biotype_main` 维度；`08_plot_gtf_biotype.R` 输出 `gtf_biotype_composition_{unique,segment}`（png/svg/pdf）。

### 17.4.1 关于 biotype（nontranslating_CDS / pre_miRNA / protein_coding / pseudogene / RNase_MRP_RNA / snoRNA / snRNA / SRP_RNA / tRNA 等，2026-12-18 补全）

这些值是原始注释表里的 **gene_biotype / transcript_biotype / GFF3 biotype / RNAcentral type** 字段（例如 Ath GTF `gene_biotype` 含 protein_coding、lncRNA、tRNA、ncRNA、miRNA、snoRNA、nontranslating_CDS、snRNA、rRNA；Beta GTF 另含 pre_miRNA、sense_intronic、SRP_RNA、antisense_RNA、RNase_MRP_RNA；Triticum/Oryza 含 nontranslating_CDS、tRNA_pseudogene、pseudogene、SRP_RNA、RNase_MRP_RNA；Cryptomeria 含 pseudogene、transcribed_pseudogene、misc_RNA；RNAcentral GFF3 `type=` 含 siRNA/sRNA/pre_miRNA/lncRNA/precursor_RNA/scaRNA/autocatalytically_spliced_intron/telomerase_RNA/hammerhead_ribozyme 等）。它们不是 feature 类型（所以不在 31 个 `GTF_ov_<feature>_bp` 里），此前主表未单独保留；2026-12-18 已新增 29 个 biotype 列与 27 个 `GTF_ov_bt_*` 列（覆盖全物种扫描到的全部 27 个值，无遗漏），并同步统计/绘图/汇总表。

### 17.5 新注释结果（unique 唯一位点，NA/pending 已清零，除注明）

| genome_key | promoter-TSS | exon | intron | TTS | Intergenic | NA | Organelle |
|---|---|---|---|---|---|---|---|
| Alopecurus_myosuroides | 26 | 19 | 51 | 25 | 963 | 0 | 0 |
| Amaranthus_palmeri_hap1 | 44 | 21 | 326 | 31 | 461 | 0 | 0 |
| Arabidopsis_thaliana | 731,613 | 283,601 | **145,370** | 260,355 | 59,362 | 0 | 510,584 |
| Artemisia_annua | 2,410 | 3,378 | 3,538 | 2,255 | 39,058 | 0 | 0 |
| Beta_vulgaris | 3,244 | 6,528 | **12,098** | 3,164 | 35,054 | 0 | 0 |
| Cryptomeria_japonica | 46 | 84 | **232** | 37 | 6,070 | 16 | 0 |
| Cynodon_dactylon | 778 | 1,428 | 5,682 | 1,254 | 4,397 | 0 | 0 |
| Daucus_carota | 14,637 | 8,313 | **5,715** | 8,715 | 28,755 | 0 | 0 |
| Helianthus_annuus | 2 | 0 | 2 | 0 | 32 | 0 | 0 |
| Lycium_ruthenicum | 16,977 | 18,851 | **42,072** | 12,980 | 591,681 | 0 | 0 |
| Nicotiana_benthamiana | 493 | 199 | 829 | 345 | 31,215 | 0 | 0 |
| Oryza_sativa | 3,024,594 | 1,954,468 | **1,388,862** | 1,472,087 | 9,964,032 | 0 | 357,272 |
| Solanum_lycopersicum | 43,685 | 78,240 | 61,975 | 40,609 | 644,993 | 0 | 0 |
| Tragopogon_porrifolius_hap1 | 4,055 | 1,994 | **2,137** | 2,942 | 55,422 | 0 | 0 |
| Tragopogon_porrifolius_hap2 | 4,822 | 2,229 | **2,164** | 3,695 | 56,941 | 0 | 0 |
| Triticum_aestivum | 12,115 | 10,230 | 16,450 | 12,209 | 835,193 | 0 | 0 |

- 纯数字 uid 修复后：16 个 `genome_key` 的 `n_pending_seg = n_pending_uniq = 0`（旧值如 Oryza 9,511、Arabidopsis 829 全部恢复注释）；`summary_species.tsv` 已恢复为完整 16 行。
- Cryptomeria 仅剩 16 个位点为 NA：位于 GTF 未收录的未挂载 scaffold（NW_026729410.1 等 3 个 NW_ 无任何基因记录），属真实无注释，不是 bug。
- Helianthus 注释来自 ±100 kb 窗口子集（见 17.3），其 Distance to TSS 不作统计；其余 15 物种为全基因组 GTF 注释。
- GTF feature 覆盖（unique，示例）：Arabidopsis exon 70.3%、CDS 60.8%、3′UTR 24.3%、5′UTR 23.3%、noncoding_exon 36.9%、intron 69.4%；Oryza exon 33.2%、CDS 25.8%、5′UTR 14.8%、3′UTR 15.2%、intron 27.5%；`gtf_feature_summary.tsv` 共 16 物种 × 31 类 = 496 行；`GTF_feature_main` 全物种合计前几类：intergenic 12,833,611、five_prime_UTR 3,168,056、CDS 2,371,754、three_prime_UTR 1,073,209、intron 974,045、exon 819,813、noncoding_exon 551,151、start_codon 195,694、stop_codon 88,830、predicted_gene 14,738（均按 unique 合并 hap1/hap2 前口径）。
- 统计聚合：`09_aggregate_stats.py` 全 16 物种重算完成（Oryza 548 s）；小表已同步本地 `02 萃取/eccAnnotation/work/annotation_stats/{annotation_stats_long.tsv,species_counts.tsv,group_length_stats.tsv,group_length_points.tsv,gtf_feature_summary.tsv,summary_species.tsv,summary_engine_species.tsv}`，旧统计归档 `.../archive/20261216_merged_genelevel/`；本地重跑 `run_plots.sh` 生成全部统计图（含新增 `gtf_feature_composition_unique/segment`）。

### 17.6 下游影响

主表 `Annotation`/`Distance to TSS`/`Nearest PromoterID` 等已变化（intron 恢复 + 纯数字 uid 补齐），依赖 eccAnnotation 的下游需同步刷新：`eccATAC`（4 物种 `10_annotate_merge.py`→`11`→`12`→`17/18`）、`eccDiff`（lab65 `s10_parse_annotation.py`→本地 `23_apply_annotation.R` 及基因集/富集/网络/断点图链路）、`eccEvolution`（`00_stage_inputs.sh`→`00b_join_ecc_annotation.py` 重建 `in/ecc_loci` → conservation/annotation_matched/ggpubr 等）、`04 最终文稿` 受影响图件。该同步属于下一步工作。

### 17.7 2026-12-18 补充：gene/transcript biotype 全量注释（nontranslating_CDS、pre_miRNA、protein_coding、pseudogene、RNase_MRP_RNA、snoRNA、snRNA、SRP_RNA、tRNA 等）

**问题**：原始注释表中 `gene_biotype` / `transcript_biotype` / GFF3 `biotype` / RNAcentral `type` 还带有 biotype 值（如 `nontranslating_CDS`、`pre_miRNA`、`protein_coding`、`pseudogene`、`RNase_MRP_RNA`、`snoRNA`、`snRNA`、`SRP_RNA`、`tRNA`、`miRNA`、`lncRNA`、`sense_intronic`、`antisense_RNA`、`tRNA_pseudogene`、`transcribed_pseudogene`、`misc_RNA`、`ribozyme`、`scaRNA`、`precursor_RNA`、`ncRNA`、`siRNA`、`sRNA`、`autocatalytically_spliced_intron`、`hammerhead_ribozyme`、`telomerase_RNA`、`other`）；这些不是 feature 类型（不在 31 个 feature 列里），此前主表未保留。

**已实施的修复**：
- `10_gtf_feature_annotate.py` 增加 `build_biotype_intervals()`：逐层解析 GTF 的 `gene_biotype/gene_type/transcript_biotype/transcript_type`（按 `gene_id/transcript_id` 映射传播到 exon/UTR/CDS 行）、GFF3 的 `biotype/gene_biotype/transcript_biotype/type`（跳过 SO:xxxx 本体编号；RNAcentral `type=` 的 RNA 类别全部保留；`lnc_RNA`→`lncRNA`、`miRNA`/`pre_miRNA` 分开保留、`SnoRNA`/`SnRNA` 统一为 `snoRNA`/`snRNA`、`nontranslating CDS`→`nontranslating_CDS`）。
- 全物种原始注释扫描得到 27 个 biotype 规范值，全部建 union 区间并逐位点计算 overlap_bp；主表追加 29 列：27 个 `GTF_ov_bt_<biotype>_bp` + `GTF_biotype_main`（按优先级：`protein_coding > nontranslating_CDS > pseudogene > tRNA_pseudogene > transcribed_pseudogene > pre_miRNA > miRNA > lncRNA > sense_intronic > antisense_RNA > tRNA > rRNA > snRNA > snoRNA > SRP_RNA > RNase_MRP_RNA > misc_RNA > ribozyme > scaRNA > precursor_RNA > ncRNA > siRNA > sRNA > autocatalytically_spliced_intron > hammerhead_ribozyme > telomerase_RNA > other`）+ `GTF_biotype_detail`（全部命中 `biotype:bp` 按 bp 降序不截断）。列数更新：有 RM 7 key **88 列**，无 RM 9 key **86 列**。
- 同时修复一个坐标 bug：`10_gtf_feature_annotate.py` 读取 `work/beds/{key}.bed` 时此前未对 `chrom_fix=strip_version` 物种套用去版本，导致 **Cryptomeria_japonica** 的 31 类 feature overlap 全为 0；现已对 bed 同样执行 `strip_version` 并重跑 Cryptomeria（feature/biotype 覆盖恢复：exon 1831、CDS 1829、intron 1822、protein_coding 1858、pseudogene 747、tRNA 725、rRNA 273、snRNA 585、snoRNA 615 等）。
- 产出：`out/gtf_biotype_summary.d/{key}.tsv` 合并为 `out/gtf_biotype_summary.tsv`（16 物种 × 27 类 = 432 行）；`out/gtf_feature_summary.tsv` 随 Cryptomeria 修复重新合并；`09_aggregate_stats.py` 新增 `gtf_biotype_main` 维度，全 16 物种重算（18:24 完成，Cryptomeria 单独 0.2 s 补齐）；`03 整合草稿/eccAnnotation/scripts/08_plot_gtf_biotype.R` 新增并加入 `run_plots.sh`，输出 `gtf_biotype_composition_unique/segment`（png/svg/pdf）。
- 结果示例（unique 位点有重叠的数量）：Arabidopsis 覆盖 19 类 biotype（protein_coding 989,150、nontranslating_CDS 9,703、pre_miRNA 62,225、miRNA 50,457、lncRNA 228,640、tRNA 27,688、rRNA 123,417、snRNA 216,448、snoRNA 43,663、SRP_RNA 2,933、RNase_MRP_RNA 677、misc_RNA 127,380、siRNA 303,542、sRNA 518,777、telomerase_RNA 765 等）；Oryza 覆盖 18 类（protein_coding 5,932,664、pre_miRNA 1,755,488、tRNA 1,483,668、rRNA 2,022,676、snRNA 1,118,548、snoRNA 1,528,218、SRP_RNA 238,621、RNase_MRP_RNA 123,324 等）；Triticum 11 类（protein_coding 66,734、nontranslating_CDS 16,268、pre_miRNA 12,409、tRNA 24,497、rRNA 23,235、snRNA 21,385、snoRNA 22,012、SRP_RNA 6,189、RNase_MRP_RNA 126 等）；Beta 10 类、Solanum 2 类（protein_coding、pseudogene）；Tragopogon hap1/hap2 仅 protein_coding 39,304/44,254；Alopecurus/Amaranthus/Artemisia/Cynodon/Lycium/Nicotiana 的原始注释无 biotype 字段（对应 `GTF_biotype_main=none`，相关列存在但为 0）。
- 本地统计与图件已同步：`02 萃取/eccAnnotation/work/annotation_stats/{gtf_biotype_summary.tsv,gtf_feature_summary.tsv,annotation_stats_long.tsv,...}`、`03 整合草稿/eccAnnotation/figures/gtf_biotype_composition_unique|segment.*`。

## 十八、2026-12-18：拟南芥 EDTA 版 TE 分类统计（lab65 → 本地出图）

### 18.1 数据源与口径

- **EDTA 结果**（lab65）：`/home/siyangming/PlanteccDNADB/eccDNA_Analysis/RepeatAnotation/edta_backfill/results/Arabidopsis_thaliana/`；同目录 `work/Arabidopsis_thaliana/genome.fa.repeatmasker.out` 解析出 BED（`Arabidopsis_thaliana.edta_te.bed`，81,244 条命中，23.81 Mb）。本地副本在 `02 萃取/eccAnnotation/work/te_atac_edta/`。
- **为何用 `repeatmasker.out` 而非 `genome.fa.mod.EDTA.TEanno.gff3`**：该 EDTA 运行 `combine_RMrows.pl` 有警告，GFF3 仅含 692 条结构性注释（覆盖 2.13% 基因组），不足以做全基因组背景；`repeatmasker.out` 保留全部逐条命中（TEanno.sum 报告 Total Length 119,481,543 bp = 5 条染色体 + Mt + Pt）。背景按 **119,481,543 bp** 计，nonTE 背景 = 基因组长 − TE 命中（95,669,117 bp，80.07%）。
- **TE 主类**：与 §16.2 相同的 `map_group` 归一为 13 类（LTR/Gypsy、LTR/Copia、LTR/other、DNA transposon、LINE、SINE、RC/Helitron、Simple repeat、Low complexity、Satellite、rRNA、Unknown/Other、nonTE）。每个 eccDNA 位点按与 EDTA TE hit 的 bp 重叠最大者指派主导类；`>1 Mb` 位点排除 **11,512** 个，有效位点 **N = 1,468,789**。
- **ATAC 断点**：4 个 ATAC bigWig 均值，断点 center = [pos−50, pos+50) 均值；每类×端点抽样 ≤2,000 位点（Satellite 仅 219，全量），共 **24,219** 位点 / **48,385** 断点；start/end 分开统计。背景：基因组随机 10,000 位点（seed 42，按长度加权），`bg_median_center = 0.761`、`bg_median_flank = 0.804`，`bg_frac_center_lt_flank = 0.556`。另做同断点 center vs ±250–500 bp 侧翼配对 Wilcoxon，以及与背景的效应量比较。

### 18.2 流程与输出

- 远端脚本（cmnode `conda eccATAC`）：`13_te_atac_breakpoint_profiles_edta.py`（profile）、`14_te_atac_breakpoint_stats_edta.py`（KW/配对/背景检验；`TE_CLASS_FILE` 环境变量指向 EDTA 版 `uid_te_class.tsv.gz`）。
- 本地脚本：`03 整合草稿/eccAnnotation/scripts/15_plot_edta_te_atac.R`（读 `work/te_atac_edta`，生成 `edta_te_class_composition_stats.tsv` 与 5 张图 × png/svg/pdf）。
- 数据表目录：`02 萃取/eccAnnotation/work/te_atac_edta/`：`Arabidopsis_thaliana.edta_te.bed`、`Arabidopsis_thaliana.composition.tsv`、`Arabidopsis_thaliana.uid_te_class.tsv.gz`、`te_atac_background.tsv`、`te_atac_sampling_summary.tsv`、`te_atac_breakpoint_profiles.tsv`、`te_atac_breakpoint_kw.tsv`、`te_atac_breakpoint_paired_tests.tsv`、`te_atac_breakpoint_pairwise.tsv`、`te_atac_class_vs_bg.tsv`、`te_atac_breakpoint_points.tsv.gz`、`edta_te_class_composition_stats.tsv`。
- 图件目录：`03 整合草稿/eccAnnotation/figures/`（均含 png/svg/pdf）：
  - `edta_te_class_composition`：eccDNA 位点主导 EDTA 类比例 vs 基因组分 bps 比例（13 类）。
  - `edta_te_class_enrichment`：eccDNA 位点相对基因组的 log2 fold 富集（二项检验 + BH FDR）。
  - `edta_te_class_atac_breakpoint_profile`：13 类断点 ±2 kb ATAC profile（start/end facet，黑色虚线 = ALL eccDNA，log10(median+0.01)）。
  - `edta_te_class_atac_breakpoint_signal`：断点中心 ATAC 信号箱线图 + KW 检验（facet start/end）。
  - `edta_te_class_atac_breakpoint_enrichment`：实心 = 类中位 vs 基因组随机背景；空心 = vs 同断点配对侧翼（pseudo-log y 轴，rRNA 标注 fold）。

### 18.3 主要结果（速览）

- **组成**（eccDNA 位点占比 vs 基因组 bp 占比）：nonTE 49.5% vs 80.1%；Unknown/Other 13.2% vs 6.6%；Simple repeat 11.2% vs 1.1%；rRNA 7.1% vs 0.03%；LTR/Gypsy 6.4% vs 5.0%；LTR/Copia 3.3% vs 1.6%；DNA transposon 2.8% vs 2.4%；Low complexity 2.7% vs 0.34%；LINE 2.2% vs 1.4%；RC/Helitron 0.8% vs 0.9%；LTR/other 0.6% vs 0.4%；SINE 0.24% vs 0.08%；Satellite 0.01% vs 0.02%。整体 TE vs nonTE：OR = 4.10，p ≈ 3e-323。
- **相对基因组富集**（二项检验，全部 BH FDR < 1e-9）：rRNA **279×**、Simple repeat **11.2×**、Low complexity **8.2×**、SINE **3.0×**、Unknown **2.16×**、LTR/Copia **2.06×**、LINE **1.65×**、LTR/other **1.37×**、LTR/Gypsy **1.29×**、DNA transposon **1.15×**；depleted：nonTE 0.244×、Satellite 0.67×、RC/Helitron 0.86×。eccDNA 明显富集 rRNA 阵列、简单重复/低复杂度与 Copia/Line 等在基因组占比很小的类。
- **断点 ATAC 按 13 类差异显著**：KW start H = 405,083.6、end H = 411,919.3（p 下溢为 0，k=13，N=1,468,789；ε² = 0.276 / 0.280，效应中等偏大）。
- **相对基因组随机背景**（start/end，log2 fold）：rRNA 断点极端开放（class_vs_bg fold **82.4× / 68.2×**，中位中心信号 62.65 / 51.86 vs bg 0.76；配对侧翼 fold ≈ 1.06 / 0.96）；其余类均接近或低于背景（fold 约 0.28–1.26）：LTR/Gypsy 0.28×、DNA transposon 0.39×、RC/Helitron 0.42×、Satellite 0.39×、LTR/Copia 0.44×、LINE 0.67×、nonTE 1.13×、SINE 1.23×、Low complexity 1.26×、Simple repeat 1.26×。
- **配对 center vs ±250–500 bp 侧翼**：start/end 各 **11/13** 类 FDR < 0.05，但 fold 多在 0.88–1.02（仅 rRNA 1.06 / 0.96，Simple repeat 0.94 / 0.93），`frac_center_lt_flank` 约 0.50–0.57（bg 0.556）；即**断点本身不普遍是强开放中心**，主要差异来自 TE 类所在染色质环境（rRNA 核仁 rDNA 高开放 vs LTR 异染色质低开放）。

### 18.4 限制

1. 背景为基因组随机位置而非“同 TE 类内随机”，`class_vs_bg` 同时反映类间染色质背景与断点局部效应，需结合 paired flank 解读（同 §16.8 口径）。
2. EDTA TE 注释只有 Arabidopsis 一个物种；`>1 Mb` 位点（11,512）未分类；`composition.tsv` 保留 raw class（可追溯），绘图前统一归一到 13 类。
3. 全量 N ≈ 1.47M，KW/Wilcoxon 的 p 值下溢且 Wilcoxon 统计量超出 32 位，显著性强但效应量（ε²、fold、frac_center_lt_flank）才是解读重点；profile 为抽样代表性曲线（每类每端点 ≤2,000）。
4. ATAC 均值使用 4 个 bigWig 平均；profile 采用中位 + log10 防极值主导；背景富集图中 rRNA 的极端 fold（82.4× / 68.2×）直接文字标注，y 轴采用 pseudo-log（asinh）以便同时看清其它 12 个类别的相对位置。

## 十八、2026-12-18：旧目录归档与 web 版流程包

### 18.1 归档 `eccdna_locus_annotation`

- 原路径 `/home/siyangming/PlanteccDNADB/eccdna_locus_annotation/` 已整体移入 `eccAnnotation/_archive_eccdna_locus_annotation_20261218/`（含旧的 `annotate_eccdna_loci.py`、`reference_catalog.py`、`web_display.py`、`species_catalog.tsv`、`chrom_maps/`、`examples/`、文档与 `_sync_backup_*`）。
- 归档目录新增 `README_ARCHIVE.md` 记录原路径/现路径/来源；`scripts/00_stage_external.sh` 的 `UPSTREAM_MAPS` 已改为 `${ROOT}/_archive_eccdna_locus_annotation_20261218/chrom_maps`。
- `eccAnnotation/` 根目录遗留的 36 个 HOMER 临时文件（`0.*.tmp/.pos/.gtf.tss/.clean.pos`，411 MB）也已移入归档目录下 `homer_tmp_20261217/`，根目录已清理。
- `eccAnnotation/config/chrom_maps/`、`config/organelle_manifest.tsv` 等小文件早已拷贝在 `eccAnnotation/config/`，不受归档影响。

### 18.2 web 版流程包：`eccAnnotation/ecc_locus_annotation_for_web/`

（本地镜像：`02 萃取/eccAnnotation/ecc_locus_annotation_for_web/`）

- **定位**：把 lab65 现行 `01`–`10` 注释流水线整理为可直接放到任意机器/网络服务运行的独立包，外部工具只依赖 **HOMER (`annotatePeaks.pl`)** 与 **bedtools**（Python 3.9+ 与 numpy 用于流式大表/区间 overlap）；不写死任何 lab65 绝对路径或 conda 环境。
- **目录**：
  - `README.md`：安装、环境变量、快速开始、各步骤与输出字段说明、与 lab65 原流程差异、常见问题
  - `INPUTS.md`：六引擎表字段、`reference_map.tsv` 列定义、FASTA/GTF/GFF3/RNAcentral/RepeatMasker 输入格式、主表 88/86 列 schema
  - `environment.yml`：conda 环境示例（python/numpy/bedtools）
  - `config/reference_map.template.tsv`、`config/organelle_manifest.template.tsv`、`config/chrom_maps/README.md`
  - `examples/engine_tables_schema.md`、`examples/loci.example.bed`
  - `scripts/`：`00_check_env.sh`、`run_pipeline.sh`，以及当前版 `01`–`10`、`lib_anno.py`、`merge_gene_annos.py`
- **适配改动**：
  - 路径基准改为包根（`ECC_ROOT` 可覆盖）；`reference_map.tsv` 路径支持相对包根/绝对（`lib_anno.resolve_input_path`）
  - `02_tsv_to_bed.py` 新增 `--input-dir` / `ECC_INPUT_DIR`（默认 `in/engine_tables/{ENGINE}.tsv.gz`，同时兼容 `.tsv`）
  - 04/05 去掉写死的 `ECC_ANNO_ENV`：HOMER 用 PATH 或 `HOMER_ENV`，bedtools 用 PATH 或 `BEDTOOLS`
  - 07/08 的 `ECC_BIN/bedtools` 改为 `BEDTOOLS` 环境变量/默认 `bedtools`；repeat_gff 相对路径自动按包根解析
  - `run_pipeline.sh` 移除 lab65 专用 `00_stage_external.sh`，新增 `check` 模式与 `10` 后 feature/biotype summary 合并步骤（`out/gtf_feature_summary.tsv`、`out/gtf_biotype_summary.tsv`）
  - web 版 `merge_gene_annos.py` 修正 `transcript_biotype` 回退：GTF 未提供 transcript_biotype 时优先继承 `gene_biotype`（避免 ncRNA 误标为 protein_coding）
- **验证**：在 lab65 `/tmp/web_test/` 构造 20 kb 合成基因组、2 基因（protein_coding + tRNA）GTF、RepeatMasker GFF 与 4 个位点引擎表，`RUN_STATS=1 bash scripts/run_pipeline.sh full Example_thaliana` 6 s 端到端通过（00/01/02/03/04 HOMER/05 bedtools/06/07/09/10 全链路），主表 88 列（含 31 feature + 27 biotype），feature/biotype main/detail 与预期一致（exon/intron/intergenic；protein_coding/tRNA/none）。
- **说明**：lab65 主流程 `scripts/run_pipeline.sh` 也已同步加入 `10` 后 summary 合并步骤；lab65 主目录 `scripts/` 仍为 lab65 运行版，web 包为可移植版（两者逻辑一致，仅路径/工具定位方式不同）。

## 十九、2026-12-22：网页开发反馈的两个解析问题修复

网页开发反馈：`10_gtf_feature_annotate.py` 缺 1-based→0-based 坐标转换；`merge_gene_annos.py` 读 GTF 正常但读 GFF3 有小问题。已核实并修复本地主脚本与本地 `ecc_locus_annotation_for_web` 镜像：

1. **`10_gtf_feature_annotate.py` 坐标转换**
   - 原代码把 GTF/GFF3 的 `start/end` 直接当 BED 坐标用（未减 1），导致所有 feature/biotype 区间相对 BED 位点产生 1 bp 偏移、边界位点可能误判 overlap。
   - 已改为读入时 `start = int(start) - 1; end = int(end)`（1-based closed → 0-based half-open），`build_feature_intervals()` 与 `build_biotype_intervals()` 两处同步修复；`merge_gene_annos.py` 写出的 HOMER 用 GTF 仍保持 GTF 规范的 1-based inclusive，不做偏移。
   - **影响**：需要重跑 `10_gtf_feature_annotate.py`（16 物种）→ `09_aggregate_stats.py` → 本地统计/绘图，才能让主表 `GTF_ov_*` / `GTF_feature_main` / `GTF_biotype_main` 与新坐标一致。2026-12-22 检查 lab65 时发现原路径 `/home/siyangming/PlanteccDNADB/eccAnnotation` 已不在（该目录当前为新 Nextflow/ciderseq 内容），故**尚未在 lab65 重跑**；旧目录恢复/提供新路径后需按 `10→09→plots` 重算。
2. **`merge_gene_annos.py` GFF3 解析**
   - 原代码在 GFF3 分支用 `_clean_id()` 去掉 `gene:`/`transcript:` 等前缀后再去 `id2parent`/`id2attrs` 查层级与属性，导致带冒号前缀的 GFF3（如 Ensembl 风格 `ID=gene:G1;Name=Gene1;biotype=protein_coding`）出现 `gene_id` 错成 transcript ID、`gene_name`/`biotype` 丢失。
   - 已改为层级与属性查找始终使用**原始 GFF3 ID**，只在写出 GTF 的 `gene_id`/`transcript_id` 时做 `_clean_id`；同时补齐 `transcript_biotype` 缺失时优先继承 `gene_biotype`（避免 tRNA/rRNA 等被标成 protein_coding）。
   - 本地已用带 `gene:`/`transcript:`/`exon:` 前缀的 GFF3 样例与普通 GTF 样例验证：GFF3 输出 `gene_id=G1; transcript_id=T1; gene_name=Gene1; gene_biotype=protein_coding; transcript_biotype=protein_coding`，无 exon 的 tRNA 输出 `gene_id=G2; transcript_id=T2; gene_name=Gene2; gene_biotype=tRNA`；GTF 输出保持正常。
3. **网页开发人的性能/部署改动**（fai 索引、预索引文件、多用户避免输出覆盖等）：属于其 web 部署版优化，lab65 单用户批处理版不依赖；如后续要合并回本仓库 web 包，需保留本次坐标/GFF3 修复并做一轮合成数据回归测试（GFF3 带前缀 ID + 边界位点 overlap）。

### 19.1 2026-12-22 合并优化与回归测试（本地 web 包）

由于本机/lab65/cmnode 未找到网页开发人员修改版文件，按用户确认在本仓库 `ecc_locus_annotation_for_web/` 内按描述实现同类优化并与坐标/GFF3 修复合并：

- **fai 索引**：`lib_anno.py` 新增 `ensure_fai()/fasta_names_from_fai()/fasta_sizes_from_fai()`，`fasta_seqids()` 优先读 `.fai`；`03_prepare_refs.py` 对 plain FASTA 直接 symlink 源文件并生成/复用共享 `.fai`，对 `.fa.gz`/需改名（Amaranthus）或 strip_version 只在共享缓存中解压一次，写出 `genome.fa.fai` 与 `chrom.sizes`。
- **预建索引/参考缓存**：新增 `cache/refs/<genome_key>/{genome.fa,genome.fa.fai,chrom.sizes,genes.gtf,manifest.json}`；`03_prepare_refs.py --prebuild-cache`（`run_pipeline.sh prebuild`）可预先构建；`manifest.json` 以源文件 path/size/mtime 判定有效性，后续作业 `ref_cache=reuse`。缓存构建用 `fcntl` 文件锁 + 临时文件原子 `os.replace`，多用户并发安全。
- **多用户输出隔离**：`lib_anno.py` 支持 `ECC_WORK_DIR/ECC_OUT_DIR/ECC_CACHE_DIR` 覆盖；`run_pipeline.sh` 默认按 `ECC_JOB_ID`（时间戳_PID）建立 `work/jobs/<job_id>`、`out/jobs/<job_id>`，各自独立；04/05 shell 改用 env 目录；06/07/10 主表写入均临时文件原子替换（`*.tmp.<pid>`）。输入/缓存只读共享，不再互相覆盖输出。
- **合并后的输出位置**：`run_pipeline.sh full` 输出在 `out/jobs/<job_id>/`（包含 `gtf_feature_summary.tsv`、`gtf_biotype_summary.tsv`、`anno_stats/` 等），`work/jobs/<job_id>/` 为中间结果；文档 README/INPUTS 已同步更新。
- **回归测试（lab65 `/tmp/web_reg`，20 kb 合成基因组）**：
  1. `run_pipeline.sh prebuild`：plain FASTA（Example_thaliana）cache 中 `genome.fa` 为源文件 symlink + `.fai`（`chr1 20000 6 60 61`）；gz FASTA（Example_sativa）解压一次进 cache 并生成 `.fai`；GFF3 主层 + RNAcentral 类 extra 层 `genes.gtf` 属性正确（`gene_id Gs1; transcript_id Ts1; gene_name SatGene1; gene_biotype protein_coding; transcript_biotype protein_coding` 与 `gene_id Gs2; transcript_id Ts2; gene_name SatNC1; gene_biotype tRNA`）。
  2. 边界坐标断言全部通过：`[999,1000)` 对 1-based exon 1000-1500 → `GTF_ov_exon_bp=1`；`[1500,1501)` → `exon=0,intron=1`；`[1600,1700)` → `intron=100`；GFF3 同断言通过（`protein_coding=1`）；tRNA 基因 `[5100,5300)` → `GTF_ov_bt_tRNA_bp=200`、`GTF_biotype_main=tRNA`；无遗漏 `unknown_types=[]`/`unknown_biotypes=[]`。
  3. HOMER/GFF3：Example_sativa（GFF3 带 `gene:/transcript:` 前缀）HOMER 输出 `promoter-TSS (Ts1)`、`Gene Name=SatGene1`、`Gene Type=protein_coding`；列数 Example_thaliana（有 RM）**88 列**、Example_sativa（无 RM）**86 列**。
  4. 多用户并发：同时跑 `ECC_JOB_ID=regA` / `regB` 两个 `full` 作业均成功，分别写入各自 `out/jobs/regA`、`out/jobs/regB`；缓存均 `ref_cache=reuse`；包根 `out/`/`work/` 下只有 `jobs/`，无混写。
  5. 统计维度：`annotation_stats_long.tsv` 含 `gtf_feature_main` 与 `gtf_biotype_main`；`gtf_feature_summary.tsv`/`gtf_biotype_summary.tsv`/`summary_species.tsv` 非空；重复类命中（位点 1100-1200 与 RM 1100-1300）输出 `repeat_hit=1, repeat_classes=LTR/Gypsy, n_repeat_classes=1`。
  6. 重复运行缓存复用：`chrom_check_report.tsv` 中 `ref_cache=reuse; built=none`。

### 19.2 2026-12-22 复查主 `eccAnnotation/scripts/` 与 web 包同源问题

逐项复查主脚本（`02 萃取/eccAnnotation/scripts/`）是否存在 web 包中的问题：

- **`10_gtf_feature_annotate.py` 坐标**：主脚本与 web 版一致，已修复为 `start=int(col3)-1, end=int(col4)`（`build_biotype_intervals` 第 344 行、`build_feature_intervals` 第 465 行）；同时确认主版已包含 2026-12-17 的 Cryptomeria `strip_version` BED 转换修复（第 673–686 行）。
- **`merge_gene_annos.py` GFF3**：主脚本与 web 版逐行一致，已含原始 GFF3 ID 层级查找（`_gene_of_gff` 返回原始 ID、`raw_tid/raw_gene` 查 `id2attrs`）与 `transcript_biotype` 继承 `gene_biotype` 的修复；用带 `gene:/transcript:` 前缀的 GFF3 与普通 GTF 回归通过。
- **其它脚本坐标/ GFF3 解析排查**：
  - `08_repeat_parallel.py` 将 RepeatMasker GFF3 转 BED4 已正确使用 `start0 = int(f[3]) - 1, end = int(f[4])`；
  - `05_run_repeats.sh` 与 `07_repeat_class_stream.py` 直接让 bedtools 读 GFF3（bedtools 内部按 1-based 处理），无手工坐标转换；
  - `03_prepare_refs.py` 写 HOMER 用 GTF 保持 1-based（正确），`02_tsv_to_bed.py`/`06`/`09` 只处理 BED(0-based) 坐标；未发现残留 1-based 误用或 GFF3 前缀 ID 丢属性问题。
- **主脚本与 web 版剩余差异**仅为 web 部署适配（`ECC_ROOT/ECC_WORK_DIR/ECC_OUT_DIR`、`BEDTOOLS`/fai 缓存、多用户 job 目录、原子写、输入目录 CLI 参数等），不影响 lab65 主流程正确性。
- **输出重跑提醒**：主脚本已修复，但已有本地/服务器统计与主表仍是坐标修复前的结果；由于 lab65 原 `eccAnnotation` 路径当前已不存在，暂未重跑 `10→09→plots`（cmnode 快照缺少 `/data1/.../PublicDB/reference` 原始注释访问权限）。待旧目录恢复/新路径就绪后需重跑 `10_gtf_feature_annotate.py`（16 物种）→ `09_aggregate_stats.py` → 本地统计/图件即可。

### 19.3 2026-12-22 cmnode 补齐参考文件并完成坐标修复补跑（10 → 09 → 本地绘图）

- **运行环境**：lab65 原 `/home/siyangming/PlanteccDNADB/eccAnnotation` 已不存在，改用 cmnode `/home/siyangming/PlanteccDNADB/eccAnnotation`（2026-12-18 完整快照，16 个 `genome_key`、out/work 齐全）；Python 使用 `/home/siyangming/miniforge3/bin/python3`（含 numpy），HOMER/bedtools 在 cmnode 上不执行（本步也不需要）。
- **参考文件补齐**：将 `config/reference_map.tsv` 中 `/home/siyangming/PublicDB/` 重写为 `/home/siyangming/PublicDB/`（备份 `config/reference_map.tsv.bak_lab65paths`）；cmnode `/home/siyangming/PublicDB/reference` 已有 16 个所需物种、48 个配置引用文件中 47 个一致，仅缺 `Oryza_sativa/osa1_r7.asm.repeat_masked.gff3.gz`，已从 lab65 `rsync` 补齐（7,843,409 B）；未做其余 18 个非配置物种/约 380 GB 的全量拷贝。
- **HOMER 无需重跑的证据**：用修复后的 `merge_gene_annos.py` 对比新旧 `work/homer_refs_raw63/<key>/genes.gtf`，13 个 key 完全一致；`Amaranthus_palmeri_hap2`、`Artemisia_annua` 仅 `transcript_name` 属性名不同（坐标/外显子/strand 相同，且 hap2 无旧 ref）；`Cryptomeria_japonica` 仅 pseudogene 的 `transcript_biotype` 由 `gene` 修正为 `pseudogene`，`gene_biotype` 与坐标不变；均不影响已有 HOMER 注释字段。
- **补跑执行**：备份旧脚本至 `scripts_archive_before_20261222/`，同步本地修复后主脚本；在 cmnode 串行/并行重跑 16 个 key 的 `10_gtf_feature_annotate.py`（15 个小物种并行 + Oryza 544.1 s，joined rows=20,144,468 matched=19,728,228），合并 `out/gtf_feature_summary.tsv` / `out/gtf_biotype_summary.tsv`，再跑 `09_aggregate_stats.py --anno-dir out --out out/anno_stats --jobs 4`（Oryza 915.8 s，总用时约 16 min；日志 `work/logs/rerun_coordfix_20261222.log`、`work/logs/09cf.log`，末行 `[cf] DONE 18:06:00`）。主表列数核查：`Arabidopsis_thaliana_annotated.tsv.gz` 88 列（尾部 `GTF_ov_bt_*`、`GTF_biotype_main`、`GTF_biotype_detail`）。
- **新统计已同步回本地 `work/annotation_stats/`**（`annotation_stats_long.tsv`、`species_counts.tsv`、`group_length_stats.tsv`、`group_length_points.tsv`、`run.log`、`gtf_feature_summary.tsv`、`gtf_biotype_summary.tsv`；旧值备份在 `work/annotation_stats/_old_20261218/`）。
- **新旧统计差异（均为 1-based→0-based 边界修正引起，量级很小）**：
  - `species_counts.tsv`、`group_length_stats.tsv`：完全一致；
  - `annotation_stats_long.tsv`：`gtf_feature_main` 117 处、`gtf_biotype_main` 75 处计数变化；`Solanum_lycopersicum` 与 `Triticum_aestivum` 的 `gtf_feature_main` 不再出现 `transcript` 主类（原为边界退化区间占总长的极少部分，修正后归入其它 feature/intergenic）；
  - `gtf_feature_summary.tsv`：49 个 key 的 `total_bp` 增大（每个区间 +1 bp，如 `Tragopogon_porrifolius_hap2` exon +719.7 Mb、`hap1` exon +586.8 Mb），`n_overlap` 仅少量变化；`gtf_biotype_summary.tsv`：67 个 key 的 `total_bp` 增大（`Tragopogon_porrifolius_hap2` protein_coding +55.4 Mb、`hap1` +50.7 Mb、`Triticum_aestivum` rRNA +4.5 Mb 等）。
  - 代表物种 `gtf_feature_main` 新值：`Arabidopsis_thaliana` organelle 510584 / CDS 372543 / five_prime_UTR 345933 / noncoding_exon 206031 / three_prime_UTR 204548 / intergenic 130617；`Oryza_sativa` intergenic 10716530 / five_prime_UTR 2662446 / CDS 1567598 / intron 827000 / three_prime_UTR 779649 / exon 749131。`gtf_biotype_main`：`Arabidopsis_thaliana` protein_coding 989240 / organelle 510584 / none 144196 / sRNA 93594 / lncRNA 83708 / rRNA 50037；`Oryza_sativa` none 10717670 / protein_coding 5933531 / rRNA 871810 / organelle 357272 / pre_miRNA 123238。
- **本地图件**：已用新统计重跑 `03 整合草稿/eccAnnotation/scripts/run_plots.sh`（全部 01–08，含 `gtf_feature_composition_*` 与 `gtf_biotype_composition_*`，图件已更新至 2026-12-22 18:10）。

## 二十、2026-12-24：合并表注释流程改造与代码迁移（cmnode）

### 20.1 目录与环境

- **代码目录（cmnode）**：`/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccAnnotation/`
  - `scripts/`：`00_check_env.sh`、`00_stage_external.sh`、`01_validate_reference.py`、`02_merged_to_bed.py`、`03_prepare_refs.py`、`04_run_homer.sh`、`05_run_repeats.sh`、`06_build_new_annotations.py`、`07_repeat_class_stream.py`、`08_repeat_parallel.py`、`10_gtf_feature_annotate.py`、`11_extract_old_annotations.py`、`12_assemble_merged_annotated.py`、`build_multiseg_segments.py`、`lib_anno.py`、`merge_gene_annos.py`、`run_pipeline.sh`
  - `environment.yml`：由 lab65 `ecc_anno` 导出（补 `python=3.11.13`、`numpy=2.2.6` 自包含），在 cmnode 创建环境 **`/home/siyangming/miniforge3/envs/eccAnnotation`**（homer 5.1、bedtools 2.31.1、numpy 2.2.6）；`00_check_env.sh` 校验通过，HOMER 小 BED smoke 正常输出 `promoter-TSS` 注释。
  - `ecc_locus_annotation_for_web/`：旧 web 版代码包一并迁入代码目录。
  - `legacy/`：旧流程 `02_tsv_to_bed.py`、`06_merge_and_summary.py`、`09_aggregate_stats.py` 等归档脚本；`09_aggregate_stats.py` 不再在新主流程中调用。
- **数据根（cmnode）**：`/home/siyangming/PlanteccDNADB/eccAnnotation/`
  - `in/dedup_cross_sample/`：`eccDNA_all_engines_dedup.tsv.gz`、`eccDNA_all_engines_multiseg_segments.tsv.gz`、`eccDNA_all_engines_dedup_summary.tsv`
  - `config/`：`reference_map.tsv`（cmnode `/home/siyangming/PublicDB/reference/...`）、`organelle_manifest.tsv`、`chrom_maps/`
  - `work/`：`reuse/`（旧注释缓存）、`beds/`（缺失位点 BED）、`missing/`、`refs/`、`homer/`、`repeats/`、`gtf_features/`、`new_annotations/`、`logs/`
  - `out/`：最终注释表与统计
- **旧数据归档**：`/home/siyangming/_archive/eccAnnotation_old_20261224/`
  - `raw_engine_inputs/`（旧 6 引擎 `*.tsv.gz`、`Flye_remap_qc.tsv.gz`）、`out/`（旧 16 个 `{genome_key}_annotated.tsv.gz` 等）、`work/`（旧 work 65 GB）、`scripts_old/`、`scripts_archive/`、`eccAnnotation.md.old`。

### 20.2 新注释口径与脚本

1. **只注释合并表**：输入为 8 引擎合并表 `eccDNA_all_engines_dedup.tsv.gz`（25,262,232 loci，19 列）与多段片段表 `eccDNA_all_engines_multiseg_segments.tsv.gz`（2,536 片段/1,069 事件，24 列）；不再读取原始 6 引擎过程表。多段解析逻辑 `build_multiseg_segments.py` 已随代码迁入，并保留 `run_pipeline.sh rebuild-multiseg` 重建入口。
2. **旧注释复用（`11_extract_old_annotations.py`）**：从归档的 `out/{genome_key}_annotated.tsv.gz` 提取 HOMER 8 列、repeat 3 列、GTF 62 列与 `anno_status`，按 `(chrom,start,end,strand)` 去重排序（同坐标多 strand 保留精确链向优先）写成 `work/reuse/{genome_key}.old_annotations.tsv.gz`；旧 organelle 行不进入缓存（新表按 organelle 规则单独标记）。共提取 17 个 key（`Amaranthus_palmeri_hap2` 无旧表）。
3. **缺失清单与 BED（`02_merged_to_bed.py`）**：按 `resolve_genome_key` 归到 17 个 `genome_key`；按 `(species,haplotype,chrom,start,end)` 与旧缓存流式归并，旧结果覆盖的行记 `reused_old`，其余写 `work/missing/{genome_key}.tsv.gz` 与 `work/beds/{genome_key}.bed`（BED6，0-based half-open，uid=`md5(chrom:start-end:strand)[:16]`）；`organelle_chroms`（Ath/Oryza 的 Mt/Pt）不生成 BED，记 `organelle`。
4. **参考准备（`03_prepare_refs.py`）**：按缺失 BED 重新生成 `work/refs/{genome_key}/`（`genome.fa`、`genes.gtf`、`peaks*.bed`）；`homer_refs_raw63` 转录本级 GTF 重建；`Helianthus_annuus` 保留 ±100kb 子集逻辑（本次实际沿用归档旧 494 转录本子集 `genes_subset_pm100kb.gtf` 的 5,774 行版本，避免 111,288 转录本 HOMER 过慢；新 3,775 位点中远离旧子集的位点 HOMER 列多为 Intergenic/距离偏差，这与 17.3 的口径限制一致）；`Amaranthus_palmeri_hap2` 无 `run_homer`，仅做 repeat/GTF feature。
5. **补注释（只跑缺失位点）**：
   - `04_run_homer.sh`：只对缺失 `peaks_homer.bed` 跑 HOMER（纯数字 uid 加 `u` 前缀由 03/06 处理）；除 `Helianthus` 使用旧子集外均使用转录本级 GTF；Oryza 2,950,381 / Triticum 1,269,417 按 200k 行分块并行。
   - `05_run_repeats.sh` + `07_repeat_class_stream.py` / `08_repeat_parallel.py`：只对缺失 BED 做重复命中与 class 明细；Oryza 走 `08_repeat_parallel.py`（class/family 口径），其余有 RM 物种走 `07`（Motif 名 + `Note=` 双明细）。`05` 的 Oryza `wb.tsv` 全量汇总因耗时过长中止，`hit/uid_hit` 已保留并用于 `06`。
   - `10_gtf_feature_annotate.py`：只写 `work/gtf_features/{genome_key}.uid_features.tsv.gz`（31 feature + 27 biotype），不再回写旧 `out/{genome_key}_annotated.tsv.gz`。
   - `06_build_new_annotations.py`：把 HOMER、repeat、GTF 合并成 `work/new_annotations/{genome_key}.uid_annotations.tsv.gz`（统一注释列 + `anno_status`）。
6. **最终合并（`12_assemble_merged_annotated.py`）**：流式读原始合并表 → 按坐标优先取 `new_annotations`，其次 `old_annotations`，organelle 按旧约定填充，否则 `unannotated`；输出原列保持不变 + 固定 75 列注释列（8 HOMER + 3 repeat + 31 feature bp + `GTF_feature_main/detail` + 27 biotype bp + `GTF_biotype_main/detail` + `anno_status` + `annotation_source`），临时文件原子写。

### 20.3 运行结果

- `out/eccDNA_all_engines_dedup_annotated.tsv.gz`：**25,262,232 行 × 94 列**（19 + 75），1.3 GB；`out/eccDNA_all_engines_multiseg_segments_annotated.tsv.gz`：**2,536 行 × 99 列**（24 + 75），283 KB。
- 原列守恒校验：dedup 原 19 列拼接 md5 与输入完全一致（`552d9707a6975d48c67cae6086143626`）；多段原 24 列拼接 md5 与输入完全一致（`d3d73a40a97c20dc532cdafe30053d17`）；`annotation_summary.tsv` 合计行数 25,264,768（=25,262,232+2,536）。
- 注释来源（`out/annotation_summary.tsv` 合计）：`reused_old` **19,814,477**、`new_supplement` **4,616,915**、`organelle` **833,376**、`unannotated` **0**。
- 多段片段表来源：`reused_old` 2,133、`new_supplement` 293、`organelle` 110；原 `segment_uid/event_uid/event_type/related_segment_uids` 等 24 列全部保留。
- 缺失补注释规模（`work/beds` 唯一位点）：Oryza 2,950,381、Triticum 1,269,417（含多段 293）、Arabidopsis 219,928、Lycium 60,455、Solanum 58,694、Amaranthus hap1 10,012、Amaranthus hap2 10,851、Beta 10,391、Nicotiana 7,434、Artemisia 4,574、Helianthus 3,775、Tragopogon hap1 3,140/hap2 3,183、Alopecurus 1,929、Cynodon 1,438、Daucus 822、Cryptomeria 423；全部 `06` 合并 `n_annotated == n_rows`、`n_pending=0`（`out/new_annotation_stats.tsv`）。
- 抽查旧复用：Alopecurus `Chr6:40109500-40117989(-)` 旧表 `Intergenic / ALOMY6G42626 / repeat_hit=NA / GTF_feature_main=intergenic / anno_status=annotated`，新表对应行同值且 `annotation_source=reused_old`。
- 新增/修改脚本已同步回本地镜像 `02 萃取/eccAnnotation/scripts/`，统计小表与日志下载到 `02 萃取/eccAnnotation/work/merged_annotation_20261224/`（`annotation_summary.tsv`、`target_stats.tsv`、`old_annotation_reuse_stats.tsv`、`new_annotation_stats.tsv`、`chrom_check_report.tsv`、`repeat_class_*_summary.tsv`、`logs/`）。
