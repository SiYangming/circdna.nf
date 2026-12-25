# eccDNA × ATAC-seq 关联分析任务说明

> eccDNA 位点数据：旧逐物种注释表在 `~/_archive/eccAnnotation_old_20261224/out/`；合并表注释在 `eccAnnotation/out/`
> ATAC-seq 数据（cmnode）：`/home/siyangming/PlanteccDNADB/ATACseq_results/`
> 代码与输出目录：`/Users/siyangming/Library/Mobile Documents/iCloud~md~obsidian/Documents/Atlas/01 项目（Project）/PlanteccDNADB/02 萃取/eccATAC`

## 一、任务目标

把 eccDNA 的**环化断点**（每段区间的起点与终点，1 bp）映射到 ATAC-seq 开放染色质信号上，回答三个问题：

1. eccDNA 形成位点是否偏好开放染色质（富集是否显著高于随机期望）；
2. eccDNA 起止点 / 断点附近是否呈核小体耗竭（NDR）与特定 TF motif 富集；
3. eccDNA 内部或邻近的开放区段对应哪些基因/调控元件。

汇总为可入库的筛选字段：ATAC 重叠状态、信号强度、富集倍数、重叠峰 ID。

**可分析物种仅 4 个**（ATAC 数据覆盖）：`Arabidopsis_thaliana`、`Oryza_sativa`、`Solanum_lycopersicum`、`Triticum_aestivum`。其余 12 个 `genome_key` 无 ATAC，相关字段记 `NA`。

## 二、工作目录与运行环境

### 2.1 目录总约定

**数据根统一为 `eccATAC/{in,config,work,out}`，代码独立放在 `eccdnaPipline/run_scripts/eccATAC/scripts/`**（运行机 cmnode）：

- 数据根：`/home/siyangming/PlanteccDNADB/eccATAC/`
- 代码目录：`/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccATAC/`（`scripts/`、`README.md`、`eccATAC.md`、`environment.yml`）

- 上游数据不散落在本目录之外取用：ATAC 大文件（bigWig/BAM/peaks）以**符号链接**收进 `in/atac/`，不复制实体；ecc 断点以**抽取后的小 BED** 拷入 `in/ecc_breakpoints/`（只 4 个有 ATAC 的物种）。
- 脚本只读写本目录内的相对路径；任何跨机/跨目录依赖都先落到 `in/` 再引用。

### 2.2 机器分工

| 机器 | 角色 | 关键指标（实测） |
|---|---|---|
| **cmnode** (`192.168.100.9`) | **主运行机** | 96 核 / 251 GB 内存 / `/home` 325T 仅用 13%（剩 272T）/ mamba 2.9.0 / 已有 ATAC 全部产物 |
| lab65 (`192.168.100.65`) | 仅抽 ecc 位点 BED | 128 核 / 503 GB 内存 / **`/data1` 已用 100%，仅剩 747 GB** / mamba 2.4.0 |

选 cmnode 的决定性原因是磁盘：Oryza 单物种约 1300 万区间，1000 次 shuffle 的 BED 加 computeMatrix 矩阵可达数百 GB，lab65 的 747 GB 余量不足；且 ATAC bigWig/BAM 本就在 cmnode，可省去大文件搬运。

### 2.3 运行环境

在 **cmnode** 新建 conda 环境 `eccATAC`（安装命令见第五节）：

```text
eccATAC    *   /home/siyangming/miniforge3/envs/eccATAC
```

lab65 的 `ecc_anno`（`/data1/users/siyangming/.caches/conda/envs/ecc_anno`）只有 bedtools 与 HOMER，且磁盘告急，**不作为本分析运行环境**，仅用于第 0 步抽 BED。

## 三、输入数据

### 3.1 eccDNA 断点（源：lab65）

**已有现成的物种级 BED，直接用，不要重新解压大表**：`eccAnnotation/work/beds/` 下已按 `genome_key` 出好 BED6（`chrom, start, end, uid, 0, strand`）。只取有 ATAC 的 4 个：

| genome_key | `work/beds/{genome_key}.bed` 大小 | 唯一区间数（= BED 行数） | 断点数（约，=2×区间） |
|---|---|---|---|
| `Arabidopsis_thaliana` | 59,043,732 B | 1,480,301 | ~2.96M |
| `Oryza_sativa` | 716,921,674 B | 17,804,043 | ~35.6M |
| `Solanum_lycopersicum` | 41,994,809 B | 869,502 | ~1.74M |
| `Triticum_aestivum` | 38,705,973 B | 886,197 | ~1.77M |

做法：`in/ecc_beds/{genome_key}.bed` 收这 4 个 BED（合计约 856 MB，直接拷入可接受）；断点由 BED 流式派生到 `in/ecc_breakpoints/{genome_key}.bed`，**不再读 552 MB 的 `*_annotated.tsv.gz`**。

配套汇总文件（留在 lab65 对账，不拷入）：`summary_species.tsv`（各物种段行数/唯一区间数/注释命中）、`tsv_to_bed_stats.tsv`、`chrom_check_report.tsv`。

**断点定义**：对每个唯一区间 `(chrom,start,end,strand)`，取 `(chrom, start, start+1)` 与 `(chrom, end-1, end)` 两条 1 bp BED，再全局去重（同一断点被多个位点共用时只保留一条，另记 `n_loci` 权重）。

### 3.2 坐标基准（已核实）

**结论：现有 BED 与归一化 TSV 全部是 0-based half-open，可直接喂 bedtools / deepTools / pyBigWig，不要再减 1。**

核实依据：

| 对象 | 基准 | 依据 |
|---|---|---|
| `eccAnnotation/work/beds/*.bed` | **0-based half-open** | BED6 标准格式；`01_tsv_to_bed.py` 写 `chrom/start/end/uid/0/strand` 时**未做任何 `±1` 位移** |
| `*_annotated.tsv.gz` | **0-based half-open** | 与 BED 同源同值：BED 行 `chr1 40 15177524` 与注释表 `start=40,end=15177524` 完全一致（按 `uid` 逐一比对） |
| `CIRCexplorer2.tsv.gz` | 0-based | 原生 BED 列，未位移 |
| `CircleFinder.tsv.gz` | 0-based | `start` 取源列 2 原值；`end` 引擎报 1-based，数值上等同 0-based 开区间末端，故未 `+1` |
| `CircleSeeker.tsv.gz` | 0-based | 2026-12-11 统一转换：所有 1-based inclusive 区间统一减 1（`start2/end2` 亦减 1） |
| `find_circ / FLEd / Flye` | 0-based | 转换时按 0-based 落盘；Flye `contig_loci` 亦为 0-based half-open |
| ATAC `*_peaks.narrowPeak` | **0-based**（BED 格式） | narrowPeak 即 BED6+4，无需位移；**只有 `*_peaks.xls` 是 1-based**，不要拿它做区间运算 |

注意区分：`region_idx`、`segment_index` 这类**序号**是 1-based，但它们不是坐标，不参与区间运算。

### 3.3 ATAC-seq 数据（cmnode）

上游由 **nf-core/atacseq** 完成，4 个物种、共 **26 个样本**：

| 物种目录 | 样本数 | 样本 ID |
|---|---|---|
| `arabidopsis` | 4 | SRR20242255、SRR20242256、SRR27317596、SRR27317597 |
| `rice` | 7 | SRR23699735、SRR23699736、SRR23699739、SRR23699740、SRR23699750、SRR23699798、SRR23699800 |
| `tomato` | 6 | SRR35261412、SRR35261413、SRR35261414、SRR35261415、SRR5829236、SRR5829237 |
| `wheat` | 9 | SRR24529309、SRR24529312、SRR24529313、SRR24529314、SRR24529315、SRR24529316、SRR24529318、SRR24529319、SRR24529320 |

**可用的关键产物**（`{sp}` = 物种目录名）：

| 产物 | 路径 | 说明 |
|---|---|---|
| 归一化 bigWig | `{sp}/bwa/merged_library/bigwig/{sample}.mLb.clN.bigWig` | 已按文库深度缩放，可直接做 deepTools 信号 |
| 缩放因子 | `{sp}/bwa/merged_library/bigwig/scale/{sample}.mLb.clN.scale_factor.txt` | 手算合并信号时用 |
| 单样本 narrowPeak | `{sp}/bwa/merged_library/macs2/narrow_peak/{sample}.mLb.clN_peaks.narrowPeak` | MACS2 narrow，`narrow_peak=True` |
| summit | `{sp}/bwa/merged_library/macs2/narrow_peak/{sample}.mLb.clN_summits.bed` | TF 足迹/中心定位 |
| 一致性 peaks | `{sp}/bwa/merged_library/macs2/narrow_peak/consensus/consensus_peaks.mLb.clN.bed` | 多样本合并，推荐作主 peak 集 |
| peak 计数矩阵 | `consensus_peaks.mLb.clN.featureCounts.txt` | 样本 × peak 计数 |
| 比对 BAM | `{sp}/samtools/{sample}_REP1_T1.bam`（wheat 为 `.csi` 索引） | 片段长度/信号重算 |
| flagstat/idxstats/stats | `{sp}/samtools/*.{flagstat,idxstats,stats}` | QC |
| Picard 指标 | `{sp}/merged/*.CollectMultipleMetrics.*` | 含 insert_size_metrics（核小体排布） |
| 流水线参数/版本 | `{sp}/pipeline_info/params_*.json`、`software_versions.yml` | 可复现 |

**ATAC 参考基因组**（cmnode，与 eccDNA 侧文件同名同版本）：

| 物种 | fasta | gtf | MACS2 gsize |
|---|---|---|---|
| Arabidopsis | `/public/siyangming/ecc_atac/obj/references/Arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.dna.fa.gz` | `...TAIR10.63.gtf.gz` | 118,504,138 |
| Rice | `/public/siyangming/ecc_atac/obj/references/Oryza_sativa/Oryza_sativa.IRGSP-1.0.dna.fa.gz` | `...IRGSP-1.0.63.gtf.gz` | 373,245,519 |
| Tomato | `/public/siyangming/ecc_atac/obj/references/Solanum_lycopersicum/Solanum_lycopersicum_gca000188115v5cm.SL4.0.dna.fa.gz` | `...SL4.0.63.gtf.gz` | 772,876,783 |
| Wheat | `/public/siyangming/ecc_atac/obj/references/Triticum_aestivum/Triticum_aestivum.IWGSC.dna.fa.gz` | `...IWGSC.63.gtf.gz` | 14,547,261,565 |

ATAC 样本表列：`sample,fastq_1,fastq_2,replicate,single_end,control`；原始 clean FASTQ 在 `/public/siyangming/ecc_atac/obj/fastq/clean_fastp_20250801/`。

**收纳方式**：`in/atac/` 下按物种建**符号链接**指向上述目录（如 `in/atac/wheat -> /home/siyangming/PlanteccDNADB/ATACseq_results/wheat`），不复制 bigWig/BAM。

### 3.4 上游 ecc 注释结果的可复用性（HOMER + bedtools）

> 时效提醒：`*_annotated.tsv.gz` 与 `repeat_class_summary.tsv` 在 12-12 夜间仍在被 `03_run_homer.sh` / `05_merge_and_summary.py` 重写（含 Arabidopsis、Oryza）。复用这些列前须确认该物种已定稿（见第八节「启动顺序」）。

`eccAnnotation/out/*_annotated.tsv.gz` 共 24 列：`genome_key, engine, sample, haplotype, parent_id, segment_index, n_segments, chrom, start, end, strand, source_type, uid, status, Annotation, Detailed Annotation, Distance to TSS, Nearest PromoterID, Gene Name, Gene Alias, Gene Description, Gene Type, repeat_hit, anno_status`。

**结论：部分可直接复用，但不能替代 ATAC 富集与信号计算。**

可直接复用（省去重跑）：

| 字段 | 在本分析中的用途 |
|---|---|
| `uid`、`genome_key`、`engine`、`sample`、`parent_id`、`segment_index`、`n_segments`、`chrom/start/end/strand` | 位点标识与 join 键，全部沿用 |
| `Annotation`、`Detailed Annotation` | 4.4 节的“分层”分析：promoter / exon / intron / intergenic 各层的开放度差异 |
| `Distance to TSS` | 按 TSS 距离分层看 ATAC 信号（promoter 邻近是否更开放） |
| `Nearest PromoterID` | **最可靠的基因关联键**（Oryza/Tomato/Wheat 的 `Gene Name` 多为空） |
| `repeat_hit` | **关键混杂控制**：eccDNA 富集于重复区，而 ATAC 在重复区比对差；按 `repeat_hit` 分层或作协变量，避免假富集 |
| `anno_status`、`status` | 质量过滤 |

**不能复用、需要补算的**：

| 需求 | 原因 |
|---|---|
| ATAC 重叠率、Fold enrichment、置换 P 值 | 上游注释不含任何 ATAC 信息 |
| 每区间内 ATAC 信号（均值/最大值） | 需读 bigWig（`pyBigWig`） |
| 逐位点的重复序列 class/family | `repeat_class_summary.tsv` 只有 `genome_key × repeat_class × n_overlaps` 的**汇总**，没有 per-locus 归类；需补一次 `bedtools intersect -wa -wb` |
| motif 富集 | HOMER 的 `annotatePeaks.pl` 只做基因/TSS 注释，不含 motif；motif 需另跑 `findMotifsGenome.pl` |

**已实测的数据质量限制**（影响“关联基因”解读）：

- `Gene Name` 覆盖不均：Arabidopsis 抽样 12,437 行中 12,161 行有值；Solanum 19,999 行仅 388 行；**Oryza 全为空**（只有 `Nearest PromoterID` 的 `Os01t…` 转录本 ID）；Triticum 抽样仅 1,001/19,999 有值。
- `Gene Type`：Oryza 全为空；Triticum 抽样以 `rRNA / tRNA / snoRNA / sense_intronic / antisense_RNA / pre_miRNA` 为主，**未见 protein_coding**——说明小麦这一版 HOMER 注释用的是 ncRNA 类 GTF，**小麦的蛋白编码基因关联不可直接采信**，需换完整 IWGSC 基因 GTF 重跑后再下结论。
- `anno_status` 有三类：`annotated`、`pending_homer`（Arab 1,196 / Oryza 10,520 / Solanum 489 / Triticum 479 行）、`skipped_organelle`（Arab 691,844 / Oryza 416,240 行）。`pending_homer` 行注释列全为空，关联前必须过滤。

## 四、分析设计（文献主流做法）

聚焦三类区间：**eccDNA 区段**（regions）、**环化断点/连接区**（junctions/breakpoints）、以及**区段内外 ±500 bp / ±1 kb 窗口**。

### 4.1 断点与区段的可及性富集检验

- **重叠比例**：ecc 区间（或窗口）与 ATAC peaks 取交集，得命中位点数与命中率。
- **折叠富集（Fold enrichment）**：`观测命中 / 随机期望`，随机期望用同染色体同长度的 shuffle 区间产生。
- **显著性**：置换检验（1000–10000 次 shuffle），或 `regioneR` 的 `permTest`。
- 断点单独算：以断点为中心取 ±100/±250/±500 bp，分别统计。

### 4.2 信号聚合曲线与热图

- `computeMatrix reference-point`：以 **ecc 起点、终点、断点中心** 为参考点，前后各 2 kb。
- `computeMatrix scale-regions`：以 **ecc 区段本体** 为 body，前后各 1–2 kb，按长度缩放。
- `plotProfile` / `plotHeatmap` 出图，比较开放区段与随机背景的均值信号。
- 输入用 `*.mLb.clN.bigWig`（已归一化）；多样本合并需先按 scale factor 平均。

### 4.3 核小体排布与 TF motif 富集

- **片段长度分布**：直接读 `CollectMultipleMetrics.insert_size_metrics`，判断单核小体/双核小体峰；无核小体区（<100 bp）比例作为开放度指标。
- **NDR 判定**：断点 ±500 bp 内 ATAC 信号相对两侧的凹陷/峰值特征。
- **motif 富集**：对断点窗口或高信号开放区段用 `findMotifsGenome.pl`（HOMER）做 de novo / known motif 扫描。

### 4.4 与基因及调控元件的联合解读

- 借用 `eccAnnotation` 已有的 `Annotation`、`Gene Name`、`Distance to TSS` 列，关联“开放 + eccDNA 富集”的基因。
- 输出可筛选字段（见第六节 schema），支持按“开放状态 / 富集倍数 / 关联基因”检索。

### 4.5 按 ecc 结构分成三类做分层分析

**要求**：把 ecc 分成「单来源」「多拷贝」「多来源成环」三类，各自单独统计开放度与富集。分类从 `eccAnnotation` 的 6 张归一化 TSV 派生，规则如下。

| 类别 | 定义 | 判定字段（优先级从上到下） |
|---|---|---|
| **多来源成环** `multi_source` | 一个环由 **≥2 个不同基因组区间** 拼接而成 | ① `n_segments ≥ 2`（FLEd `MulsegFullJunction` 的 `n_segments`；CircleSeeker `segment_count`/`Mecc`）；② Flye `contig_count ≥ 2` 且 `contig_loci` 指向**不同区间** |
| **多拷贝** `multi_copy` | 同一区间的**串联多拷贝**（concatemer / 多 contig 重复装配） | ① CircleSeeker `copy_number > 1`，或 `type = Cecc`；② Flye `contig_count ≥ 2` 且 `contig_loci` 指向**相互重叠的同一区间** |
| **单来源** `single_source` | 单区间、单拷贝 | 其余（`n_segments = 1` 且无上述多拷贝证据） |

实现要点：

- 分类依据列来自**稳定层**：`work/segments/{genome_key}.tsv`（含 `engine/sample/n_segments/source_type/uid`）与**原始引擎 TSV**（`Flye.tsv.gz` 的 `contig_count/contig_loci`、`CircleSeeker.tsv.gz` 的 `copy_number/type/segment_count`）。
- 注意：`*_annotated.tsv.gz` **不含** `contig_count` / `copy_number`，只有 `n_segments`；因此多拷贝判定必须回原始 TSV 取列。
- 每行的 `ecc_class` 在 `work/segments` 层确定，再带到断点与主表；同一区间被多引擎检出时按优先级 `multi_source > multi_copy > single_source` 合并。
- 分类只看**结构**，不看支持 reads；`support`（FLEd/find_circ）与 `n_full_pass`（FLEd）只作为证据强度列保留，不参与分类。

**必须说明的覆盖限制（实测）**：

| 类别 | 4 个 ATAC 物种的可判定性 |
|---|---|
| 单来源 | 全部可判定（所有引擎都产出单段记录） |
| 多来源 | 仅 `Arabidopsis_thaliana`、`Solanum_lycopersicum`、`Triticum_aestivum` 可判定（FLEd/Flye 有这两个物种）；**`Oryza_sativa` 无 FLEd/Flye 结果，只能记为单来源** |
| 多拷贝 | 主要依赖 CircleSeeker `copy_number`，而 **CircleSeeker 仅覆盖 Alopecurus（无 ATAC）**；因此 4 个物种里只有 Flye `contig_count ≥ 2` 能给出少量多拷贝候选，其余记 `NA` |

因此分层产出实际是「单来源 + 多来源（3 物种）」为主，多拷贝类别样本量很小；结论需标注 `n` 与不可判定物种，不可把 `NA` 当作“非多拷贝”。

## 五、运行环境与依赖

### 5.1 上游流水线版本（已跑完，记录备查）

来自 `{sp}/pipeline_info/software_versions.yml`：

| 环节 | 工具 | 版本 |
|---|---|---|
| 比对 | bwa | 0.7.17-r1188 |
| BAM 处理 | samtools | 1.15.1 / 1.16.1 / 1.17 |
| peak calling | MACS2 | 2.2.7.1 |
| 去重/指标 | picard | 3.0.0 |
| 覆盖度/FRiP | bedtools | 2.30.0 |
| peak 计数 | subread featureCounts | 2.0.1 |
| bigWig | UCSC bedGraphToBigWig | 见 yml |

### 5.2 本分析所需环境（按机器实测）

| 工具 | 用途 | 版本要求 | lab65 `ecc_anno` | cmnode |
|---|---|---|---|---|
| `bedtools` | intersect / shuffle / 区间运算 | 2.30.0 | ✅ 已有 | ❌ 缺 |
| `annotatePeaks.pl`（HOMER） | 基因/TSS 注释（已在上轮完成） | 4.11+ | ✅ 已有 | ❌ 缺 |
| `findMotifsGenome.pl`（HOMER） | motif 富集 | 4.11+ | ✅ 已有 | ❌ 缺 |
| `computeMatrix`/`plotHeatmap`/`plotProfile`（deepTools） | 信号聚合 | 3.5+ | ❌ 缺 | ❌ 缺 |
| `samtools` | BAM 片段长度/信号 | 1.17 | ❌ 缺 | ❌ 缺 |
| `R` + `regioneR` | 置换检验 | R 4.x | ❌ 缺 | ❌ 缺 |
| `python3` + pandas/numpy/pyBigWig | 汇总与作图 | 3.10+ | ⚠️ 系统 python | ✅ `/usr/bin/python3` |
| `MACS2` | 不需要重跑（产物已有） | 2.2.7.1 | — | — |

**结论**：cmnode 当前只有 `dcu-torch` 一个 env，PATH 内无任何分析工具；lab65 的 `ecc_anno` 只有 bedtools + HOMER 且磁盘告急。需在 **cmnode** 新建 `eccATAC`。

### 5.3 环境 `eccATAC`（cmnode，**已配置**）

环境已建在 `~/miniforge3/envs/eccATAC`，运行前先验证（若 `bin/` 为空说明安装未完成，需重跑下面的创建命令）：

```bash
conda activate eccATAC
for t in bedtools samtools computeMatrix plotHeatmap findMotifsGenome.pl; do command -v $t; done
Rscript -e 'cat(R.version.string, "\n"); for(p in c("ggplot2","regioneR","rtracklayer","GenomicRanges")) cat(p, packageVersion(p), "\n")'
```

如需重建（记录用）：

```bash
source ~/miniforge3/etc/profile.d/conda.sh
mamba create -y -n eccATAC \
  -c bioconda -c conda-forge \
  python=3.10 bedtools=2.30.0 samtools=1.17 deeptools=3.5.5 homer=4.11 \
  r-base=4.3 bioconductor-regioner bioconductor-genomicranges \
  bioconductor-rtracklayer pybigwig pandas numpy scipy matplotlib
```

注意：HOMER 首次使用若提示缺 `data/`，执行一次 `configureHomer.pl -install`；本流程只用自定义基因组 fasta，无需下载内置基因组包。

### 5.4 跨机数据流

ATAC 大文件在 cmnode、ecc 位点表在 lab65，二者不共享存储。约定：

- **只把小的 BED 从 lab65 拷入 `in/ecc_breakpoints/`**（在 lab65 用 `zcat | awk` 流式抽断点并去重）。
- 大文件（Oryza 552 MB gz）**不跨机搬运**；需要的注释列就地 `zcat | cut` 抽取。
- ATAC 侧只建符号链接到 `in/atac/`，不复制 bigWig/BAM。

## 六、输出设计

### 6.1 主表（一物种一张）

`out/{genome_key}_atac.tsv.gz`，以 ecc 区间为行（`loci` 层），左连 ATAC 结果：

| 列 | 含义 |
|---|---|
| `genome_key`、`engine`、`sample`、`parent_id`、`segment_index` | 沿用 eccAnnotation 的位点标识 |
| `chrom`、`start`、`end`、`strand` | 0-based half-open |
| `uid` | 与 `work/beds` 一致的稳定位点 ID |
| `ecc_class` | `single_source` / `multi_copy` / `multi_source` / `NA`（规则见 4.5） |
| `n_segments`、`contig_count`、`copy_number` | 分类依据，保留以便复核 |
| `Annotation`、`Detailed Annotation`、`Distance to TSS`、`Nearest PromoterID` | **直接复用**上游 HOMER 结果，用于分层 |
| `Gene Name`、`Gene Type` | 上游 HOMER 基因字段（`Gene Alias`/`Gene Description` 未纳入，控制宽表体积） |
| `repeat_hit` | **直接复用**上游 bedtools 重复命中标记，用于混杂控制 |
| `anno_status` | 上游状态（`annotated`/`pending_homer`/`skipped_organelle`），用于过滤 |
| `atac_peak_overlap` | `true` / `false` |
| `atac_peak_ids` | 命中的 consensus peak ID（多个用 `;`） |
| `atac_signal_mean` | 区段内 bigWig 平均信号（样本合并） |
| `atac_signal_max` | 区段内最大值 |
| `atac_open_state` | `open` / `closed` / `NA`（按信号分位阈值） |
| `atac_n_samples_open` | 在几个样本中为开放 |
| `breakpoint_fold_enrichment` | 断点 ±500 bp 的观测/期望比 |
| `breakpoint_p_value` | 置换检验 P 值 |
| `ndr_flag` | 断点是否为核小体耗竭区 |
| `motif_top` | HOMER 最显著 motif 及 P 值 |

> **阶段 B 回并后的列结构（2026-12-13）**：共 **34 列** = 16 列位点/结构 + 8 列注释 + 10 列 ATAC。回并使用 `scripts/10_annotate_merge.py` 的**按行位置对齐**（`work/segments` 与 `in/annotated/*_annotated.tsv.gz` 逐行同序，每 10 万行校验 `(engine,parent_id,segment_index)`），因为上游注释表与 segments 行数完全一致。
>
> 注意：回并后的主表**不再包含 `status`、`source_type`**；排除细胞器行（`skipped_organelle`，Arabidopsis 69.2 万行、Oryza 41.6 万行）需要按 `config/chrom_sizes/{genome_key}.sizes` 的染色体白名单过滤。所有汇总脚本（`11`/`14`）都按此执行。

### 6.2 汇总与图

| 文件 | 内容 |
|---|---|
| `out/summary_species_atac.tsv` | 按 genome_key：区间数、重叠率、平均信号、富集倍数、P 值 |
| `out/summary_class_atac.tsv` | 按 `genome_key × ecc_class`：各类位点数、重叠率、富集倍数、P 值（见 4.5） |
| `out/enrichment_stats.tsv` | 各窗口规格（±100/±250/±500/±1k）的富集与置换结果 |
| `out/figures/{genome_key}_profile_start.{png,svg,pdf}` | 断点/起点信号曲线（单物种，绝对 clN） |
| `out/figures/{genome_key}_profile_end.{png,svg,pdf}` | 终点信号曲线（单物种，绝对 clN） |
| `out/figures/{genome_key}_heatmap.{png,svg,pdf}` | ±2 kb 热图（单图） |
| `out/figures/{genome_key}_insert_size.{png,svg,pdf}` | 片段长度分布（单图） |
| `out/figures/eccATAC_across_spieces_profile_{start,end}.{png,svg,pdf}` | 四物种合并曲线（按物种窗口均值归一，线性相对刻度；图例只标物种名） |
| `out/figures/eccATAC_across_spieces_insert_size.{png,svg,pdf}` | 四物种片段长度分布合并图 |
| `out/figures/annotation_open_rate.{png,svg,pdf}` | 注释类别 × ATAC open/closed **堆积柱状图**（四物种分面） |
| `out/figures/bp_annotation_profile.{png,svg,pdf}` | 以 ecc 断点为中心 ±2 kb、按注释类别分色的 ATAC 曲线（四物种分面，类内自由 y 轴） |
| `out/figures/repeat_hit_openness.{png,svg,pdf}` | `repeat_hit` 0/1 的开放率（含 Wilson CI） |
| `out/figures/te_overall_openness.{png,svg,pdf}` | TE / TE_rRNA / nonTE 开放率（含 Wilson CI） |
| `out/annotation_class_summary.tsv` | 各 `anno_class` 的 segment/unique 组成（四物种合并，阶段 B） |
| `out/annotation_atac_summary.tsv` | unique loci 按 `anno_class` / `tss_bin` 的开放率与平均信号 |
| `out/class_annotation_summary.tsv` | `ecc_class × anno_class` 位点数（阶段 B） |
| `out/repeat_hit_atac.tsv` | `repeat_hit=0/1` 的开放率、平均信号、NDR 比例 |
| `out/te_class_atac.tsv` / `te_overall_atac.tsv` | TE 类别（RepeatMasker）分层开放度；TE vs nonTE vs rRNA（NA 已剔除） |
| `out/drought_region_annotation.tsv` | 3,256 个干旱区域的启动子/基因重叠数、最近基因与距离 |
| `out/drought_region_genes.tsv.gz` | 干旱区域 × 基因长表（1.24M 行），供基因家族统计复核 |

### 6.3 绘图规范（强制）

所有图**必须用 R 绘制**，风格统一继承项目主题文件 `00_theme.R`：

- 引入方式：`source("<项目根>/00_theme.R")`，使用其 `theme_ncs()`、`FONT`、`SP_COLORS`、`save_fig()`；不要另起主题。
- 字体：**Times New Roman**（`FONT` 已设为该值），所有 `geom_text`/`annotate` 显式 `family = FONT`。
- 输出：每张图**单独一个文件**，同时生成 **PNG + SVG + PDF** 三种格式，命名一致、仅扩展名不同；调用 `save_fig()` 即自动三格式。
- **不做拼图**：不使用 `patchwork` / `cowplot` 把多张图合成一个文件；多面板需求改为分别输出多个文件。
- 尺寸单位用 `mm`，默认 `120 × 90`，按需调整；如需期刊双栏图再单独指定。
- 图目录：`out/figures/`，文件名 `{genome_key}_{plot_type}`，不包含版本号与日期。

## 七、目录布局

**数据根（cmnode）**：`/home/siyangming/PlanteccDNADB/eccATAC/`（`in/ config/ work/ out/`）；**代码目录**：`/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccATAC/`（`scripts/`、`README.md`、`eccATAC.md`、`environment.yml`）。

```text
eccATAC/ 数据根
  in/                            # 所有输入的唯一入口
    ecc_beds/{genome_key}.bed
    ecc_breakpoints/{genome_key}.bed
    ecc_breakpoints/_meta/{genome_key}.tsv
    annotated/{genome_key}_annotated.tsv.gz   # 4 物种注释表（回并用的轻量列）
    atac/{arabidopsis,rice,tomato,wheat}      # 符号链接 → ATACseq_results/{sp}
  config/
    species_map.tsv  atac_samples.tsv  chrom_sizes/
  work/
    breakpoints/ windows/ points/ overlap/ perm/ signals/ matrix/ homer/
    refs/ repeats/ segments/ te_class/ te_atac_edta/ te_class_edta/ logs/
  out/                           # 唯一交付目录
    {genome_key}_atac.tsv.gz  summary_*  enrichment_stats.tsv  drought_*  te_*  figures/

代码目录（eccdnaPipline/run_scripts/eccATAC/）：
  scripts/                       # 现行流水线 03–18 + run_pipeline.sh（默认 FROM=03）
  README.md  eccATAC.md  environment.yml

归档（~/_archive/eccATAC_old_20261224/）：
  legacy/            # 旧编号脚本（00b–18，含旧绘图副本）
  lab65_scripts/     # 00_stage_inputs.sh、01_classify_ecc.py、02_sync_to_cmnode.sh
  trae_documents/    # 旧 .trae 文档
```

约定细则：

约定细则：

- `in/atac/` 只放**符号链接**，不复制 bigWig/BAM（避免 300T 级重复）。链接目标为 `/home/siyangming/PlanteccDNADB/ATACseq_results/{sp}`。
- `in/ecc_breakpoints/` 放**实体小 BED**（仅 4 物种）；上游大表（Oryza 552 MB）留在 lab65，不进入本目录。
- `work/` 全部可重建；`out/` 才是不重跑就能交付的内容。

## 八、分析流程

> 注：本章及后文引用的旧步骤编号（如 `00_stage_inputs.sh`、`00b_classify_ecc.py`、`01_make_windows.sh`…）对应旧编号脚本，已归档至 `~/_archive/eccATAC_old_20261224/legacy/` 与 `lab65_scripts/`；现行脚本编号为 `scripts/` 下 03–18，见 README.md。

### 启动顺序：分两阶段，不必等 eccAnnotation 全部跑完

`eccAnnotation` 的 HOMER/重复注释批次仍在运行（会重写 `*_annotated.tsv.gz`、`repeat_class_summary.tsv`，其中包含 Arabidopsis 与 Oryza）。但 `work/beds/`（16:14 生成）与 `work/segments/`（16:14）是更早的稳定产物，**不会被这一批覆盖**。因此：

| 阶段 | 内容 | 依赖 | 可否立即开始 |
|---|---|---|---|
| **A** | 拷 4 个 BED → 派生断点 → 窗口 → ATAC intersect/置换 → computeMatrix + 信号 → 出图；`ecc_class` 分类 | `work/beds`、`work/segments`、原始引擎 TSV、ATAC 数据 | ✅ **可以，现在就开工** |
| **B** | 回并注释列：`Annotation`、`Distance to TSS`、`Nearest PromoterID`、`repeat_hit`、`anno_status` | 对应的 `*_annotated.tsv.gz` 定稿 | ⏳ 等 eccAnnotation 该物种跑完 |

判定规则：**只读 `work/beds` 与 `work/segments` 的步骤不必等；要读 `*_annotated.tsv.gz` 的步骤必须等**。若某物种的 annotated 表还在被写（`ls -la` 时间戳在变，或有 `05_merge_and_summary.py` 在跑），先跳过该物种的阶段 B，其它物种不受影响。

另需注意：`repeat_hit` 与 `repeat_class_summary.tsv` 也在刷新（22:10 有更新），因此**重复序列相关的分层结论也归入阶段 B**。

```mermaid
flowchart TD
  ecc["4 物种 *_annotated.tsv.gz"] --> bp["in/ecc_breakpoints/genome_key.bed"]
  bp --> win["断点 ±100/±250/±500/±1k 窗口"]
  atac["ATAC peaks / bigWig"] --> overlap["bedtools intersect"]
  win --> overlap
  overlap --> perm["置换检验（子采样）"]
  win --> sig["pyBigWig 抽信号"]
  win --> matrix["computeMatrix reference-point"]
  bigwig["*.mLb.clN.bigWig"] --> matrix & sig
  matrix --> plot["R 绘图（00_theme.R）"]
  sig --> plot
  win --> homer["findMotifsGenome.pl"]
  overlap --> merge["左连回断点表"]
  perm --> merge
  homer --> merge
  merge --> out["out/genome_key_atac.tsv.gz"]
```

### 0. 输入归位（全部落到本目录）

**只处理 4 个有 ATAC 的物种**：`Arabidopsis_thaliana`、`Oryza_sativa`、`Solanum_lycopersicum`、`Triticum_aestivum`。

- **lab65**（现成 BED 直接用，不重解压大表）：
  1. 把 `eccAnnotation/work/beds/{4 物种}.bed` 拷成 `in/ecc_beds/`（合计约 856 MB，均为 0-based BED6）
  2. 流式派生断点 → `in/ecc_breakpoints/{genome_key}.bed`（起点 `start..start+1`、终点 `end-1..end`，去重并记 `n_loci`）
  3. 从 `*_annotated.tsv.gz` 只抽轻量列（`uid/Annotation/Distance to TSS/Nearest PromoterID/repeat_hit/anno_status`）+ 分类依据列（`n_segments/contig_count/copy_number`）→ `in/ecc_breakpoints/_meta/{genome_key}.tsv`
  4. `scp` 上述两类小文件到 cmnode（不传 552 MB 注释表）
- **cmnode**：建 `in/atac/{sp}` 符号链接指向 `ATACseq_results/{sp}`；确认 `consensus_peaks.mLb.clN.bed`、`*.bigWig` 可读；把 4 物种参考路径与 MACS2 gsize 写入 `in/atac/_meta/`。

### 1. 结构分类与断点窗口构建

- `ecc_class`：按 4.5 规则在 `work/segments` 层判定，写入 `_meta` 并带到主表。
- `breakpoints`：1 bp 断点（已去重，带 `n_loci` 权重）。
- `windows`：`bedtools slop` 扩展 ±100/±250/±500/±1000 bp，按染色体长度裁剪。

### 2. 可及性重叠与富集

```bash
bedtools intersect -u -a breakpoints.bed -b consensus_peaks.bed | wc -l   # 命中数
bedtools shuffle -i sub_breakpoints.bed -g chrom.sizes -chrom -seed 42 | \
  bedtools intersect -u -a - -b consensus_peaks.bed | wc -l               # 单次背景
```

- 全量只做**一次** intersect 得观测命中数；置换用**子采样**（每物种 10k–50k 断点）× 1000 次，得到 null 分布与经验 P 值。
- Oryza 断点约 3560 万，**不可**对全量做 1000 次 shuffle（3.5×10¹⁰ 次区间操作），必须子采样；报告时注明子采样规模。
- 也可用 `regioneR::permTest()`（R）在子采样集上做。

### 3. 信号聚合（computeMatrix + R 绘图）

```bash
# 每物种取子采样断点（建议 10k 条）做矩阵，避免百万级区间导致矩阵过大
computeMatrix reference-point -S merged.bigWig -R sub_breakpoints.bed \
  -b 2000 -a 2000 --referencePoint center -o matrix.gz
```

- `computeMatrix` 只负责出矩阵；**热图/曲线一律用 R 画**（读 `matrix.gz` 或用 `pyBigWig` 抽出的 `work/signals/*.tsv`）。
- 绘图统一 `source("00_theme.R")` + `save_fig()`，每图独立输出 PNG/SVG/PDF（见 6.3）。
- 多样本合并：先按 `*.scale_factor.txt` 加权平均成单一 bigWig，或逐样本各出一套图。

### 4. motif 与核小体

- `findMotifsGenome.pl breakpoints.bed genome.fa outdir -size 500 -mask`
- 片段长度：解析 `CollectMultipleMetrics.insert_size_metrics`，统计 <100 bp 与 ~200 bp 峰占比；分布图用 R 画。

### 5. 回并与汇总

以 `breakpoints` 为左表，依次左连 overlap / 富集 / motif / 信号 → `out/{genome_key}_atac.tsv.gz`；再按 genome_key 汇总 `summary_species_atac.tsv`。

## 九、运行前必查三件事

1. **染色体命名一致**：ecc 断点 BED 的 `chrom` 与 ATAC peaks/bigWig 的 `chrom` 必须完全一致（v1 版本号、`Chr1` vs `1` 等；Amaranthus 类 `1A`/`CM*` 问题本物种不涉及，但需逐物种核对）。
2. **版本匹配**：确认 ecc 位点与 ATAC 使用同一基因组版本（TAIR10 / IRGSP-1.0 / SL4.0 / IWGSC）。
3. **先抽样**：每个物种取前 500 个断点跑通 intersect + computeMatrix，确认命中率与信号曲线正常后再全量（Oryza/Wheat 数据量大）。

## 十、交付物

1. `scripts/00_stage_inputs.sh`：拷 4 个现成 BED + 派生断点 + 抽轻量/分类列（lab65 上跑）
2. `scripts/00b_classify_ecc.py`：按 4.5 规则给每个位点打 `ecc_class`
3. `scripts/01_make_windows.sh`：断点 ±100/±250/±500/±1k 窗口 BED
4. `scripts/02_overlap.sh`：全量 intersect 计数（按 `ecc_class` 分组）+ 子采样集生成
5. `scripts/03_permutation.R`：子采样置换检验（按 `ecc_class` 分层），输出 `enrichment_stats.tsv`
6. `scripts/04_deeptools.sh`：仅产 `computeMatrix` 矩阵（子采样 10k，按 `ecc_class` 分组）
7. `scripts/05_signal.py`：`pyBigWig` 逐断点抽均值/最大值 → `work/signals/{genome_key}.tsv`
8. `scripts/06_motif.sh`：`findMotifsGenome.pl` motif 富集
9. `scripts/07_plot.R`：**全部绘图**，`source("00_theme.R")`，每图输出 PNG/SVG/PDF
10. `scripts/08_merge_summary.py`：回并主表与汇总（含按 `ecc_class` 的分组汇总）
11. `config/species_map.tsv`、`config/atac_samples.tsv`
12. `scripts/run_pipeline.sh`：先小物种（Arabidopsis → Solanum → Triticum → Oryza），Oryza 最后

> 绘图脚本只有 `03_permutation.R` 与 `07_plot.R` 两处产图，且都走 `save_fig()` 三格式；Python/bash 脚本不产图。

## 十一、验证

- `in/ecc_beds/*.bed` 行数 = `summary_species.tsv` 的 `n_unique`（4 物种逐一相等）。
- `ecc_class` 三分类之和 + `NA` = 总位点数；`multi_source` 行必须满足 `n_segments ≥ 2` 或 `contig_count ≥ 2`。
- `Oryza_sativa` 的 `multi_source` / `multi_copy` 应为 0 或 `NA`（无 FLEd/Flye），若出现非空值说明分类逻辑串了引擎。
- 只产出 4 个物种的 `out/{genome_key}_atac.tsv.gz`；其余 12 个 genome_key 无输出。
- 置换检验零分布均值应与“随机断点命中率 × 断点数”同量级。
- 每张图确认三格式齐全：`out/figures/*.{png,svg,pdf}` 三件套数量应为图数 × 3，且无拼图文件。
- 抽样 10 个断点手工核对：bigWig 信号、命中 peak ID、基因注释三者自洽。

## 十二、风险与默认处理

- **只有 4/16 物种有 ATAC**：其余记 `NA`，不做外推。
- **小麦基因注释不可直接信**：现有 HOMER 结果所用 GTF 抽样只见 `rRNA/tRNA/snoRNA/antisense_RNA/pre_miRNA`，无 `protein_coding`；小麦的“关联基因”需换完整 IWGSC 基因 GTF 重跑后再用，或该物种只做开放度/重复序列层面结论。
- **Oryza 无 Gene Name**：只有转录本 ID（`Os01t…`），关联基因需用 `Nearest PromoterID` 前缀映射到基因。
- **`pending_homer` 行**：注释列全空，关联前按 `anno_status` 过滤；`skipped_organelle` 行不进 ATAC 统计。
- **重复序列只到汇总层**：`repeat_class_summary.tsv` 无 per-locus class，按 TE family 分层需补 `bedtools intersect -wa -wb`。
- **三分类覆盖不均**：`multi_source` 依赖 FLEd/Flye，Oryza 两者都无 → 只能记单来源；`multi_copy` 依赖 CircleSeeker `copy_number`（仅 Alopecurus，无 ATAC）与 Flye `contig_count`，4 物种中样本量很小。报告须标注每类 `n`，不可把 `NA` 当作“非多拷贝”。
- **Oryza 断点约 3560 万**：全量 shuffle 1000 次不可行（~3.5×10¹⁰ 次区间操作），置换与热图必须子采样；报告需写明子采样规模与随机种子。
- **数据跨机**：只搬小 BED 与结果，不搬 bigWig/BAM；Oryza 552 MB 注释表就地抽列。
- **peak 集口径**：主分析用 `consensus_peaks.mLb.clN.bed`；样本特异性分析才用单样本 `*_peaks.narrowPeak`。
- **信号归一化**：bigWig 已是 `clN`（按文库缩放），跨样本比较前仍需检查 scale factor 量级差异。
- **断点定义**：以区段起止点为中心 ±100 bp 为主，±500 bp 作敏感性分析。
- **无 ATAC 对照的物种**：不做富集结论，只保留位点表。

## 十三、命名与版本约定

- 物种键统一用 eccAnnotation 的 `genome_key`（如 `Triticum_aestivum`），ATAC 目录名（`wheat`）只在 `config/species_map.tsv` 做映射。
- 坐标统一 **0-based half-open BED**。现有 ecc BED、归一化 TSV、ATAC `narrowPeak`/`consensus_peaks.bed` 均为 0-based，**不需要 `±1`**；只有 ATAC `*_peaks.xls` 是 1-based，不要拿它做区间运算。
- `NA` 表示无数据或无 ATAC 覆盖，不可用其他物种/版本替代。

## 十四、阶段 A 结果对干旱 ecc 的解释与讨论（2026-12-13）

> 本节只使用阶段 A 已产出的 ATAC 指标，以及归档的 `~/_archive/eccDiff_old_20261224/archive_D50` 干旱差异结果；不把“干旱 ATAC”当作已有数据。所有数字可在 `out/summary_species_atac.tsv`、`out/summary_class_atac.tsv`、`out/enrichment_stats.tsv`、`out/drought_atac_summary.tsv` 复核。

### 14.1 先给出“能说 / 不能说”的边界

**能说的结论：**

1. **水稻 eccDNA 整体不偏好开放染色质，这是解释干旱 ecc 时必须先接受的基线。** 断点 ±500 bp 置换 1000 次：水稻 fold = **0.913**（p = 1），而番茄 **2.695**、小麦 **1.631**（p = 0.001）。因此“eccDNA 倾向开放染色质”不是普适前提，不能直接套到水稻干旱体系；水稻的干旱诱导 ecc 更可能来自 closed/heterochromatin 或重复区。
2. **结构分层对水稻不可用，但在其他物种是强效应修饰因子。** 水稻 2014 万 segment 行全部为 `single_source`（无 FLEd/Flye），无法评估“多来源/多拷贝是否更开放”；小麦 `multi_copy` 富集 **19.65×**、`multi_source` **8.72×**，拟南芥分别为 1.21×/1.29×（p = 0.001）。这提示结构复杂度会显著改变开放度，但**不能外推到水稻**。
3. **断点 NDR 是水稻的普遍特征，但不是干旱差异特征。** 水稻 1946 万断点中 **34.7%**（675 万）为 NDR；在归档的干旱诱导/丢失区域之间，NDR 比例无显著差异（叶 ≤100 kb：0.316 vs 0.349，p = 0.247；叶 >100 kb：0.339 vs 0.343，p = 0.093；根均不显著）。即“断点核小体耗竭”不能区分干旱诱导与丢失。
4. **叶小区域有一个方向正确但未达显著的开放度信号。** 叶 ≤100 kb 的干旱诱导区域 ATAC 均值约为丢失区域的 2 倍（**3.17 vs 1.54**，p = 0.081，n = 245/99）；但在根（p = 0.356）与 >100 kb 区域（p = 0.218）不复现，且叶 >100 kb 的诱导区域 peak 覆盖率反而略低（0.111 vs 0.122，p = 0.015，效应量很小）。因此只能作为**假设**：干旱诱导 ecc 可能偏向相对开放的叶染色质区域，不能作为结论。
5. **水稻断点 de novo motif 为 `GCCAATAT`（P = 1e-67），含 CCAAT-box（NF-Y）核心。** CCAAT-box/NF-Y 是已知干旱相关顺式元件，但这是**全断点** motif，不是干旱特异 motif；只能作为后续验证的线索，不能直接当作干旱机制证据。

**不能说的结论：**

- **不能用现有 ATAC 推断“干旱导致染色质开放变化”**：`ATACseq_results` 的 26 个样本不是 DT4/CT 干旱处理样本，缺少处理前后配对。
- **不能把 per-segment 的 CT/DT 有无当作诱导/丢失**：水稻 156.6 万个干旱相关 uid 中，叶仅 **4,165** 个、根仅 **2,901** 个在 CT 与 DT4 同时出现；绝大多数是“单样本检出”，受测序深度支配（叶 DT-only 483,903、CT-only 418,977；根 329,231/335,493）。正式差异分析必须用归档的 L2 合并区域（877 个可检验区域），而不是 per-segment 计数。
- **不能用当前 ATAC 均值直接比较诱导/丢失区域而不控制长度与重复类别**：归档干旱区域普遍很大（叶/根均长 3.8–5.4 Mb），且“丢失”区域 ecc 断点密度更高（叶 ≤100 kb：2,508 vs 1,480 断点/区域），会同时影响 ATAC 均值与 NDR 比例。

### 14.2 当前可写入的解释框架

- **把“开放染色质”当作待检验变量，而不是先验。** 水稻基线 fold 0.913 与“平均区间 937 kb、145 万个区间 >1 Mb、29.6% 位点命中 consensus peak”并存，说明水稻 eccDNA 的形成更受重复序列/结构约束，而不是简单地追随开放区。
- **水稻干旱差异应转向四类协变量**：区间长度、重复类别（阶段 B 的 `repeat_hit`/`repeat_classes`）、基因/TSS 邻近（`Annotation`、`Distance to TSS`）、ATAC 信号强度；而不是“多拷贝/多来源”结构分类（水稻全部 single_source）。
- **NDR 不作为干旱分层的首选指标**：诱导/丢失区域 NDR 比例无差异；若要讲核小体机制，应比较“断点 ±500 bp 的 ATAC 信号变化（DT4 − CT）”，这需要干旱 ATAC 数据。
- **motif 需要按诱导/丢失分层重跑**：当前 `GCCAATAT` 来自全部断点；只有分别对 induced 与 lost 断点跑 `findMotifsGenome.pl`，才能判断 CCAAT-box/NF-Y 是否真的与干旱诱导相关。

### 14.3 与归档干旱差异结果的衔接（非本阶段产出）

- 归档 `~/_archive/eccDiff_old_20261224/archive_D50`（CircleMap，8 样本）：叶 DT4 vs CT 有 877 个可检验区域，**300 个显著**（188 induced / 112 lost）；根 **264 个**（105 / 159）。
- 归档 `T07_convergence_layers.tsv`：叶 ≥3 层证据 478 个（期望 405，p = 0.002，fold 1.18）；根 534 个（p = 0.130）。说明叶的 eccDNA 差异与 promoter ATAC/DMR/siRNA 存在弱但可检测的收敛。
- 本次新增的 `out/drought_atac_regions.tsv` 已把叶/根各 1,628 个区域的 ATAC peak 覆盖、跨 7 个水稻 ATAC 样本的均值、NDR 比例算好；可直接与上述 877 个区域及后续基因表连接，无需重跑 ATAC。

### 14.4 下一步（按优先级）

1. **用 877 个可检验区域做正式统计**：以 induced/lost 为响应，ATAC 均值、peak 覆盖、NDR 比例为自变量，控制区间长度与重复类别（阶段 B 的 `repeat_hit`），避免本轮“全区域、未控制混杂”的局限。
2. **补干旱 ATAC 或同组织 ATAC**：只有拿到 DT4/CT 叶/根的 ATAC（或至少同组织对照），才能计算 DT4 − CT 的信号变化，回答“干旱是否改变染色质开放性”。
3. **阶段 B 回并注释后做基因层验证**：检查 induced ecc 是否富集干旱相关基因（LEA、DREB/CBF、NCED、ABA 受体等）及 CCAAT-box/NF-Y 靶基因；这一步依赖 `Nearest PromoterID`/`Annotation`。
4. **motif 分层重跑**：对 induced 与 lost 断点分别做 de novo motif，验证 `GCCAATAT`/CCAAT-box 是否与干旱诱导特异相关。

### 14.5 本节相关产物

| 文件 | 内容 |
|---|---|
| `out/drought_atac_regions.tsv` | 3,256 行（叶/根各 1,628 区域）：长度、peak 覆盖、ATAC 均值、NDR 断点数与比例 |
| `out/drought_atac_summary.tsv` | 按组织 × 长度层 × 干旱状态的均值，以及 Induced vs Lost 的 Mann-Whitney/Fisher 检验 |
| `scripts/09_drought_atac.py` | 上述两表的可复现脚本（依赖归档 `~/_archive/eccDiff_old_20261224/archive_D50/differential/CircleMap_{Leaf,Root}_drought.tsv`） |

> 结论一句话：**阶段 A 支持“水稻 eccDNA 的形成不依赖开放染色质、NDR 不区分干旱诱导/丢失”，只给出“叶小区域诱导 ecc 可能略偏开放”的弱假设；要解释干旱 ecc，必须补干旱 ATAC 与阶段 B 基因/重复注释，不能仅凭现有 ATAC 下因果结论。**

## 十五、四物种 ecc–ATAC 关联的跨物种结论与讨论（2026-12-13）

> 本节把四个物种放在同一套口径下比较：断点 ±500 bp、1000 次长度匹配置换、seed 42；描述性重叠率与富集倍数分开报告。数据源为 `out/summary_species_atac.tsv`、`out/summary_class_atac.tsv`、`out/enrichment_stats.tsv`、`out/ndr_peak_overlap.tsv`。

### 15.1 物种级格局：关联强度是物种特异的

| 物种 | 基因组 | nuclear loci | 区间均长 | peaks 覆盖基因组 | loci 重叠 peak | 断点 ±500 bp fold | p | NDR 比例 |
|---|---|---|---|---|---|---|---|---|
| Arabidopsis_thaliana | 119 Mb | 1,480,301 | 54.7 kb | 15.76% | 26.6% | 0.949 | 1 | 27.1% |
| Solanum_lycopersicum | 773 Mb | 869,502 | 885 kb | 1.41% | 41.5% | **2.695** | 0.001 | 33.7% |
| Triticum_aestivum | 14.5 Gb | 886,197 | 6.35 Mb | 1.03% | 7.3% | **1.631** | 0.001 | 39.2% |
| Oryza_sativa | 373 Mb | 17,804,043 | 937 kb | 13.54% | 29.6% | **0.913** | 1 | 34.7% |

**结论 1：关联强度不能用 peak 集合宽度或区间长度解释。** 番茄 peak 只覆盖 1.41% 基因组却得到 2.70×；水稻覆盖 13.54% 却只有 0.913×；拟南芥覆盖 15.76% 为 0.949×；小麦覆盖 1.03% 为 1.63×。四者与 peak 覆盖度、基因组大小、区间均长都不呈单调关系，说明是**物种特异的 ecc 形成机制**，不是 ATAC 技术差异。

**结论 2：“重叠率高”不等于“富集”。** 水稻 29.6% 的 loci 与 peak 有重叠，但断点富集 fold < 1；番茄 41.5% 且 fold = 2.70。原因是水稻区间极长（均长 937 kb，145 万个 >1 Mb），大区间更容易“碰巧”覆盖 peak。**跨物种比较必须以长度匹配的断点置换为准，不能只看 loci 重叠率。**

**结论 3：NDR 比例（27–39%）与物种 fold 也不相关**（水稻 34.7% 却 fold 0.913；小麦 39.2% 但 fold 1.63），NDR 不是开放度的替代指标（见 15.3）。

### 15.2 结构分层：有 FLEd/Flye 的物种里，多拷贝/多来源是强效应修饰因子

| 物种 | ecc_class | n_loci | loci 重叠 peak | 断点 ±500 fold | 平均 ATAC 信号 |
|---|---|---|---|---|---|
| Arabidopsis | single_source | 1,477,978 | 26.6% | 0.958 | 6.03 |
| Arabidopsis | multi_copy | 1,532 | 45.2% | **1.206** | 3.95 |
| Arabidopsis | multi_source | 791 | 27.4% | **1.289** | 9.38 |
| Triticum | single_source | 883,579 | 7.3% | 1.688 | 0.159 |
| Triticum | multi_copy | 1,429 | 41.5% | **19.650** | 5.42 |
| Triticum | multi_source | 1,189 | 20.2% | **8.722** | 2.61 |
| Solanum | single_source | 869,500 | 41.5% | **2.711** | 24.78 |
| Oryza | single_source | 17,804,043 | 29.6% | 0.914 | 2.58 |

**结论 4：结构复杂度显著放大开放偏好，但方向并非“越复杂越开放”。** 小麦 multi_copy 19.65×、multi_source 8.72×，远高于 single_source 的 1.69×；且 multi 类平均信号是 single 的 16–34 倍。拟南芥 multi_copy 的 loci 重叠率更高（45.2% vs 26.6%），但平均信号反而低于 single（3.95 vs 6.03）；multi_source 才最高（9.38）。因此“多来源/多拷贝”改变的是**形成位置偏好**，不是简单的“信号更高”。

**重要混杂：引擎不可比。** 小麦的 multi 类只能来自 FLEd/Flye，水稻这两种引擎都没有；番茄 multi_copy 仅 2 个位点。因此“物种间结构差异”部分来自**检测引擎差异**，不能直接当作生物学差异。需要在同一引擎内比较 single vs multi（见 15.5）。

### 15.3 NDR 与开放染色质：四物种一致的反相关（本轮新增的稳健结果）

| 物种 | NDR+ 断点 | NDR+ 命中 peak | NDR− 断点 | NDR− 命中 peak | Fisher OR | p |
|---|---|---|---|---|---|---|
| Arabidopsis | 632,041 | 6.81% | 1,700,768 | 18.46% | 0.323 | ≈0 |
| Solanum | 339,699 | 1.59% | 668,284 | 9.97% | 0.146 | ≈0 |
| Triticum | 658,832 | 1.24% | 1,021,206 | 2.91% | 0.420 | ≈0 |
| Oryza | 6,747,667 | 8.57% | 12,709,194 | 17.82% | 0.432 | ≈0 |

**结论 5：本流程定义的 NDR 断点系统性地避开 ATAC peak。** 四个物种方向完全一致：NDR+ 断点落在 peak 内的比例只有 NDR− 的 1/2–1/7（OR 0.15–0.43，p≈0）。这说明 `ndr_flag` 度量的是“断点中心相对两侧的信号凹陷”，**不能等同于开放染色质**；它更可能标记 peak 之间的低谷、peak 边缘或异染色质边界。该结果也解释了为什么 NDR 比例与物种 fold 不相关。

### 15.4 一个可检验的二分模型

- **路径 A（开放染色质相关成环）**：番茄（2.70×）与小麦 multi_copy/multi_source（19.7×/8.7×）更符合“转录/复制活跃区成环”，multi 类高信号也支持这一点。
- **路径 B（重复/异染色质相关成环）**：水稻（0.913×）与拟南芥 single_source（0.958×）更符合“重复序列间的异常重组/修复成环”；水稻区间极长、重复占比高，符合这一路径。
- 目前**不能**把两条路径归因于基因组大小或重复含量：四物种基因组从 119 Mb 到 14.5 Gb，fold 与大小无单调关系；需要阶段 B 的 `repeat_hit/repeat_classes` 做长度与重复匹配后再检验。
- 引擎混杂仍是最大替代解释：路径 A 的物种恰好有 FLEd/Flye，路径 B 的水稻只有基于 split-read/soft-clip 的引擎。**先做引擎匹配，才能谈物种机制。**

### 15.5 下一步（跨物种，按优先级）

1. **引擎匹配比较**：只取四物种共有的 `CIRCexplorer2/CircleFinder/find_circ` 位点，重算 fold；若水稻/拟南芥仍 <1、番茄/小麦仍 >1，则物种差异不是引擎造成。
2. **长度分层**：按区间长度十分位分层重算富集，确认水稻的 0.913 不是“长区间稀释”造成；同时对番茄/小麦做长度匹配抽样。
3. **重复匹配**：阶段 B 回并 `repeat_hit/repeat_classes` 后，按重复类别分层，检验“路径 B”是否由重复序列驱动。
4. **同引擎内 single vs multi**：在小麦/拟南芥内只用 FLEd 或只用 Flye，比较 single 与 multi；避免跨引擎混杂。
5. **验证小麦 19.65×**：检查是否由少数染色体/位点簇驱动（按染色体分层置换、逐位点检查 Flye `contig_count` 与 read support）。
6. **NDR 改为距离指标**：计算 NDR+ 断点到最近 peak 边缘的距离分布，而不是二值重叠；验证“NDR 位于 peak 间低谷/边界”的假说。

### 15.6 本节相关产物

| 文件 | 内容 |
|---|---|
| `out/ndr_peak_overlap.tsv` | 四物种 NDR+/NDR− 断点的 peak 命中数与 Fisher 检验 |
| `out/summary_species_atac.tsv` / `summary_class_atac.tsv` | 物种级/类别级重叠率、fold、p、平均信号 |
| `out/enrichment_stats.tsv` | 4 物种 × 类别 × ±100/250/500/1000 bp 的置换结果 |

> 结论一句话：**四物种对比给出的最有价值结论不是“eccDNA 是否偏好开放染色质”，而是“这种偏好由物种与结构类别共同决定，且本流程的 NDR 断点反而系统性地避开 ATAC peak”；下一步必须做引擎匹配、长度/重复匹配，才能把物种差异从检测偏差中分离出来。**

## 十六、阶段 B：注释回并后的更新结果与下一步（2026-12-13）

> 触发条件：lab65 的 `eccAnnotation` 已完成。本节数字全部来自回并后的 34 列主表与新增汇总表，脚本 `scripts/10_annotate_merge.py`、`11_annotation_tables.py`、`12_annotation_plots.R`、`13_drought_annotation.py`、`14_te_atac.py`、`15_te_plots.R`。

### 16.1 回并规模与口径

| 物种 | segment 行 | nuclear unique loci | 主表体积 | 回并状态 |
|---|---|---|---|---|
| Arabidopsis_thaliana | 2,770,871 | 1,480,301 | 107 MB | 完成 |
| Solanum_lycopersicum | 929,829 | 869,502 | 32 MB | 完成 |
| Triticum_aestivum | 896,788 | 886,197 | 36 MB | 完成 |
| Oryza_sativa | 20,144,468 | 17,804,043 | 516 MB | 完成 |

- 回并按**行位置对齐**（先验证首末行与行数一致、前 100 万行无重复键），每 10 万行校验 `(engine,parent_id,segment_index)`，全部通过。
- 主表新增 8 列注释、去掉 `status/source_type`；细胞器行（`skipped_organelle`：Arabidopsis 691,844、Oryza 416,240）按 `config/chrom_sizes` 白名单剔除。**这是本次修复的一个统计坑**：早前把 `atp4`、`psaJ` 等细胞器基因算进基因表，导致开放率 1.0 的假信号，现已从所有汇总中排除。

### 16.2 注释组成（unique loci，%）

| 物种 | promoter-TSS | exon | intron | TTS | Intergenic |
|---|---|---|---|---|---|
| Arabidopsis | **48.2** | **29.9** | ~0 | 17.7 | 4.3 |
| Solanum | 5.0 | 9.0 | 7.1 | 4.7 | **74.2** |
| Triticum | 1.4 | 1.2 | 1.9 | 1.4 | **94.2** |
| Oryza | 16.8 | 19.1 | ~0 | 8.2 | **56.0** |

（注释为 `NA` 的位点已从组成统计中剔除，各物种约 0.05%。）

**必须注意的解释边界**：四种基因组的基因密度差异极大（Arabidopsis 基因区占基因组近一半，小麦基因稀疏），所以“promoter 48% / intergenic 4%”**不能直接读作 eccDNA 偏好启动子**。要定量偏好，需要用同长度随机区间做同样的注释，这一步尚未做（见 16.11）。

### 16.3 注释分层开放度（unique loci，open 比例 / 平均信号）

| 物种 | promoter-TSS | exon | TTS | intergenic |
|---|---|---|---|---|
| Arabidopsis | **35.9%** / 11.10 | 10.8% / 0.87 | 20.2% / 1.05 | 21.1% / 1.00 |
| Solanum | 44.7% / 27.29 | **73.7%** / 93.38 | 57.3% / 72.12 | 16.3% / 14.75 |
| Triticum | 83.0% / 1.78 | **85.1%** / 0.30 | 81.0% / 2.51 | 21.5% / 0.12 |
| Oryza | **38.5%** / 2.74 | 26.6% / 2.68 | 31.7% / 2.69 | 20.3% / 2.72 |

- **Arabidopsis 与 Oryza 呈“启动子 > 基因体/基因间”的梯度**（Oryza 38.5% vs 20.3%），符合预期。
- **番茄与小麦的基因区开放率异常高（57–85%）**：番茄 consensus peak 本身是**基因中心**的（exon 位点 81.2% 命中 peak、promoter 52.6%、intergenic 30.2%），小麦同向（exon 27.9% vs intergenic 5.8%）。因此这里的“开放”部分是 **peak 集合的基因偏向**，不是独立的生物学证据。
- **水稻现在也呈“启动子 > TTS > 基因体 > 基因间”的梯度（38.5% > 31.7% > 26.6% > 20.3%）**：这是剔除 `atac_open_state = NA` 之后的结果，此前把 NA 计入分母把水稻启动子开放率压到 30.6%。
- **长度是最大混杂**：番茄/小麦的 intergenic 位点大量是 Flye 长跨度装配（番茄 38,274 个 >1 Mb），信号被长区间稀释；跨类别比较必须做长度匹配。

### 16.4 TSS 距离梯度（open 比例）

| 物种 | ≤1 kb | 1–5 kb | 5–10 kb | 10–50 kb | >50 kb |
|---|---|---|---|---|---|
| Arabidopsis | 31.2% | 12.6% | 2.8% | 0 | — |
| Solanum | 46.2% | 43.9% | 47.9% | 7.3% | 1.0% |
| Triticum | **83.9%** | 68.7% | 44.4% | 23.5% | 16.4% |
| Oryza | 36.6% | 23.8% | 18.5% | 17.6% | 23.0% |

- **小麦给出四物种中最干净的单调梯度**（84% → 16%），说明小麦的开放信号确实随远离 TSS 而衰减。
- 番茄在 1–10 kb 平台不降（44–48%），与 16.3 的“基因中心 peak”一致。
- 水稻 ≤1 kb 最高（36.6%），但 >50 kb 回升到 23.0%，提示长跨度装配位点（Flye 合并区间）混入，不能按单调梯度解读。

### 16.5 结构类别 × 注释

- **拟南芥**：`single_source` 与 `multi_copy` 的注释组成几乎相同（promoter 48.1% vs 46.6%），`multi_source` 略偏基因区（promoter 53.1%、intergenic 7.0%）。结构类别不改变“落在哪类元件”的分布。
- **小麦**：`multi_copy` 只有 73.1% intergenic（single 为 94.2%），promoter 12.3%、TTS 10.8%；`multi_source` 为 86.4% intergenic。这解释了 15.2 中小麦 multi_copy 的 **19.65×** 富集——它们本就更多落在基因/启动子区。
- **番茄**：`multi_copy` 仅 2 个位点，无法比较；**水稻**全部 `single_source`，结构分析不适用。

### 16.6 repeat_hit 与 TE 类别：rDNA 是关键混杂

`repeat_hit=1` 的位点**整体更开放**（Arabidopsis 28.8% vs 21.1%；Solanum 25.4% vs 15.9%；Oryza 26.9% vs 22.0%），平均信号高 4–15 倍。但按 RepeatMasker 类别拆开后方向反转：

| 物种 | 分组 | n_loci | open 比例 | 平均信号 |
|---|---|---|---|---|
| Arabidopsis | TE（不含 rRNA） | 619,983 | 18.7% | 1.08 |
| Arabidopsis | nonTE | 735,165 | 21.1% | 1.11 |
| Arabidopsis | **rRNA（rDNA 阵列）** | 113,641 | **86.7%** | **62.80** |
| Solanum | TE（不含 rRNA） | 527,272 | **4.1%** | 1.30 |
| Solanum | nonTE | 32,967 | 15.9% | 5.85 |
| Solanum | **rRNA** | 270,989 | **69.4%** | **76.36** |

- **结论：`repeat_hit` 的正相关几乎完全由 rDNA 阵列驱动**。剔除 rRNA 后，TE 位点比非 TE 更封闭（番茄 4.1% vs 15.9%，差 4 倍；拟南芥 18.7% vs 21.1%，方向一致但幅度小）。
- 类别内部也高度异质：拟南芥 LTR/Gypsy 2.5%、LTR/Copia 12.6%、LINE/L1 7.8%、DNA/MULE 1.6%，而 Simple_repeat 31.5%、Low_complexity 34.0%；番茄 LTR/Gypsy 1.5%、LINE/L1 0.2%、SINE 88.3%（n=1,329）、LINE/L1-Tx1 30.2%（n=992）。
- **rDNA 阵列的高开放率（69–87%、信号 63–76）需要单独验证**：rDNA 是多拷贝高相似阵列，eccDNA 断点在此处可能有比对/装配伪影，不能直接当作“rDNA 参与 eccDNA 形成”的证据。建议先做 mappability/多比对过滤再下结论。
- 覆盖范围限制：Triticum 无 RepeatMasker GFF（`repeat_hit` 全为 `NA`），已从 `repeat_hit_openness` 图中剔除（该图现为 3 物种）；Oryza 的 RepeatMasker 仍在运行，暂未纳入。

### 16.7 干旱区域注释扩展（水稻，877 可检验区域）

- 区域表：叶 518 induced / 283 lost / 818 absent / 9 shared；根 329 / 492 / 799 / 8。
- **区域长度高度不对称，且两组织方向相反**：叶 induced 中位 **167 kb** vs lost **1.31 Mb**（p = 3.8e-4）；根 induced **1.02 Mb** vs lost **101 kb**（p = 2.3e-5）。
- 启动子/基因覆盖比例 76–83%（叶/根、诱导/丢失都接近），但这是长度驱动：按密度看，启动子 **63.5–64.6 个/Mb**、基因 **65.4–68.4 个/Mb**，**induced 与 lost 无差异**（p = 0.50–1.00）。
- 按基因家族密度（每 Mb，Mann-Whitney）：
  - **叶**：induced 区域 LEA、ERF/AP2、bZIP、WRKY 密度**更低**（LEA p = 1.1e-4；ERF p = 1.2e-3；WRKY p = 2.8e-3），HSP 反而更高（p = 0.013）。
  - **根**：induced 区域 LEA、PP2C、ERF/AP2、bZIP、WRKY、NCED、HSP 密度**全面更高**（PP2C p = 2.6e-6，LEA p = 8.3e-3，NCED p = 0.024）。
- 解释时必须保留两条限制：① 两组织 region 长度分布相反，家族密度差异可能是长度/合并方式的副产物，需要按长度分层或切成 100 kb 窗口后复算；② 家族识别依赖基因符号（水稻大量基因只有 `OsXXgXXXXXXX` 系统名），只覆盖有 symbol 的子集。

### 16.8 基因层与 GO 现状

- `out/gene_level_summary.tsv` 已按最近基因聚合（每物种前 5,000 个），`Gene Name = NA` 的行已剔除；但可用性仍有限：`atp4`、`matK`、`rps14` 等细胞器基因名来自**核内细胞器插入片段（NUPT/NUMT）**，不是残留污染，需在解读时标注。
- **GO 富集暂未做**：`eccATAC` 环境没有 `org.Osativa.eg.db`，也没有 `clusterProfiler`（`requireNamespace` 均为 FALSE）。要跑 GO 需先安装（conda/bioconductor），本次未改动运行环境。

### 16.9 对十四、十五节结论的修订

1. **“NDR 断点避开 ATAC peak”（15.3）保持不变**，且与重复注释一致：`repeat_hit=1` 的位点 NDR 比例更高（Arabidopsis 52.3% vs 42.1%；Oryza 57.9% vs 48.7%）。
2. **15.4 的“路径 B（重复/异染色质成环）”得到部分支持**：剔除 rRNA 后，番茄 TE 位点开放率只有非 TE 的 1/4，拟南芥小幅更低；但**整体 repeat_hit 正相关是 rDNA 造成的**，不能笼统说“重复区更开放”或“更封闭”，必须按 TE 类别分层。
3. **14.2 提出的四类协变量现在可落地**：`repeat_hit` 已知受 rDNA 驱动，干旱分析应改用 **TE 类别（rRNA 单列）** 作为协变量，而不是二值 `repeat_hit`。
4. **注释组成不能当作富集证据**：四物种基因密度差异太大，必须补“同长度随机区间注释”作为背景（16.11 第 1 项）。
5. **NA 一律不纳入统计（本轮统一口径）**：`Annotation` 缺失、`Distance to TSS` 缺失、TE 无法判定（>1 Mb 跨度）、`atac_open_state = NA` 的位点，全部从汇总与图中剔除；开放率分母改为 **open + closed**。影响最大的两处：Oryza 启动子开放率 30.6% → **38.5%**（剔除 20.3% 的 NA），`repeat_hit_openness` 图因小麦全为 NA 而只剩 3 个物种。

### 16.10 本轮新增图表

| 图（`out/figures/`，PNG/SVG/PDF 三格式） | 内容 |
|---|---|
| `annotation_composition` | 四物种 unique loci 的注释组成堆叠图 |
| `annotation_open_rate` | 按 `anno_class` 的开放率（Wilson 95% CI） |
| `tss_distance_open` | 按 TSS 距离分箱的开放率 |
| `class_annotation_composition` | `ecc_class × anno_class` 组成（分面） |
| `repeat_hit_openness` | `repeat_hit=0/1` 的开放率 |
| `te_overall_openness` | TE / TE_rRNA / nonTE 开放率（unclassified 已剔除） |
| `te_class_openness` | 主要 TE 类别的开放率（n ≥ 500） |

### 16.11 下一步（按优先级）

1. **补同长度随机背景注释**：用现有 shuffle 流程生成 10 万条长度匹配随机区间，走同一套 HOMER 注释口径，得到每个 `anno_class` 的期望比例，才能把“组成”变成“富集/缺失”。
2. **rDNA 位点可靠性核查**：对 rRNA 类位点做多比对/mappability 过滤（BWA `-q`、`samtools flagstat` 的 MAPQ 分布），确认 69–87% 的开放率不是阵列伪影。
3. **等 Oryza RepeatMasker 完成**：补齐水稻 TE 类别；小麦若要做 TE，需要另找 Triticeae repeat library（现有流程无 GFF）。
4. **干旱区域长度匹配**：把 induced/lost 按长度分层（或统一切成 100 kb 窗口）后重算基因家族密度，验证 16.7 的组织特异性方向是否稳健。
5. **安装 GO 环境**：`bioconductor-org.osativa.eg.db` + `clusterProfiler`，对“开放 + 干旱 induced”基因集做 GO/KEGG；在此之前不做基因功能富集结论。
6. **引擎匹配 + 注释协变量**：把 15.5 的引擎匹配比较与本章的 `anno_class`、TE 类别、长度一起放进同一模型（logistic：open ~ species + engine + ecc_class + anno_class + TE_class + length）。

> 本章一句话：**注释回并把“eccDNA 落在哪类元件”变成了可量化变量，也暴露了两个必须先处理的混杂——基因密度/区间长度，以及 rDNA 阵列；在控制这两者之前，只能报告分层描述，不能把注释组成或 repeat_hit 直接当作机制证据。**

## 十七、图件调整与注释统计迁出（2026-12-14）

### 17.1 四物种合并图（`scripts/16_combined_plots.R`）

| 文件（每张 png + svg + pdf） | 内容 |
|---|---|
| `out/figures/eccATAC_across_spieces_profile_start` | 四物种 ATAC 曲线叠加（ecc 起点） |
| `out/figures/eccATAC_across_spieces_profile_end` | 四物种 ATAC 曲线叠加（ecc 终点） |
| `out/figures/eccATAC_across_spieces_insert_size` | 四物种片段长度密度曲线 |

- 曲线按**各物种自身 ±1 kb 窗口均值归一**（纵向为相对信号、线性刻度，物种均值 = 1；形状与单物种分图一致，不受约 100 倍量级差与 log 压缩影响）；纵轴标题 `Relative ATAC signal (species mean = 1)`，各物种**绝对窗口均值**写在底部图注（当前 ±1 kb：A. thaliana 5.16、S. lycopersicum 22.68、T. aestivum 0.13、O. sativa 0.27）；图例只标物种名。
- 曾尝试的两版：① 线性绝对 clN → 小麦被压平；② log10 绝对 clN（刻度 0.1–30）→ 量级可分但相对变化被压缩（小麦 3 倍峰只剩 0.5 个 log 单位），趋势与单物种图观感不符，已弃用。
- 单物种绝对信号图（`{genome_key}_profile_start/end`）保留，作附表的绝对值来源。
- 三张合并图的字体大小与样式对齐 `eccDatabase/out/figures/breakpoint_support`（`Figure2_ecc_breakpoint_support_profile.R`）：标题 10 pt bold、坐标轴标题 10 pt bold、刻度与图例 9 pt bold、图例标题 "Species" 9.5 pt bold、横向灰色网格 `grey90`、虚线 `grey45`/0.3、线宽 0.45、输出尺寸 200 × 115 mm。
- `insert_size` 的含义：`config/atac_samples.tsv` 的 `insert_stats`（samtools stats 的 `IS` 段，片段长度计数），每物种把全部样本合并计数、只取 ≤1000 bp 后按该区间总和归一为密度；曲线反映 ATAC 文库的染色质开放背景（<100 bp 为核小体耗竭 NFR 片段、~200 bp 为单核小体），是文库层面的 QC/背景图，不是 ecc 位点特异性信号。
- 原文件名 `combined_*` 已废弃并删除，不要再用旧名引用。
- 横轴与 `eccDatabase/out/figures/breakpoint_support` 同尺度：**±1 kb、20 bp bin、单位 bp**（刻度 `-1K / -500 / 0 / 500 / 1K`，标题 `Distance to breakpoint (bp)`）；矩阵由 `scripts/16_make_matrix_1k.sh` 生成（`work/matrix/{genome_key}_{start,end}_all_1k.tab.gz`，100 bins × 10,000 点）；`insert_size` 横轴刻度同风格（`0 / 500 / 1K`）。单物种分图仍为 ±2 kb / 50 bp / kb 轴，二者尺度不同，不要混读。
- `eccDatabase/scripts/Figure2_ecc_breakpoint_support_profile.R` 的两张图标题已同步改为 `eccDNA starts` / `eccDNA ends`。
- 每物种断点均取自 `work/points/{genome_key}_{start,end}_sub10000.bed` 的 1 万点。

### 17.2 注释组成图迁至 eccAnnotation

`annotation_composition`（唯一位点的注释区域组成）与 `class_annotation_composition`（`ecc_class × 注释组成`）**不含任何 ATAC 信息**，已从本目录移出，改由 `02 萃取/eccAnnotation/scripts/annotation_stats/06_plot_ecc_composition.R` 生成：

| 图 | 位置 | 内容 |
|---|---|---|
| `S16_unique_anno_class_composition` | `eccAnnotation/out/figures/annotation_stats/supplementary/` | 15 个物种唯一位点的注释组成（含 Intergenic；`NA`/`pending` 剔除） |
| `S17_class_anno_composition` | 同上 | 4 个物种 `ecc_class × 注释组成`（ecc_class 来自本目录阶段 A 分类） |

- 本目录 `12_annotation_plots.R` 不再绘制这两张图；`out/annotation_class_summary.tsv` 与 `out/class_annotation_summary.tsv` 仍保留（小表，供溯源与迁出脚本引用）。
- 迁出脚本的输入：`eccAnnotation/work/annotation_stats/annotation_stats_long.tsv`（全部物种）与 `eccAnnotation/work/annotation_stats/class_annotation_summary.tsv`（由本目录 `out/` 复制）。

### 17.3 `annotation_open_rate` 改为堆积柱状图

- 由“点 + 95% Wilson CI”改为**堆积柱状图**：`open / closed` 两段，四物种分面，纵轴为占该注释类别唯一位点的比例。
- 只保留 `n_loci ≥ 100` 的类别；`open + closed = 1`（`atac_open_state = NA` 不进分母）。
- 保留该图的原因：它是“ecc 落在哪类元件 → 是否开放”的直接分层证据（Arabidopsis/Oryza 启动子 > 基因间；番茄/小麦受 gene-centric peak 影响反向），对解释 ecc–ATAC 关联有意义。

### 17.4 删除 `te_class_openness`

- `te_class_openness`（24 个 TE family × 2 物种）**不再绘制**：TE family 过细、仅 2 个物种、多数类别 n 偏小，且“rDNA 阵列超开放、TE 低于 nonTE”的核心信息已由 `te_overall_openness` 完整表达；逐 family 图不增加对 ecc–ATAC 关联的解释力。
- `te_overall_openness`（TE / TE_rRNA / nonTE）保留：它是控制“重复序列混杂”的关键证据（A. thaliana TE_rRNA 86.7% vs TE 18.7%；S. lycopersicum 69.4% vs 4.1%）。

### 17.5 `tss_distance_open` 替换为 `bp_annotation_profile`

原图（横轴 = 距最近 TSS 分箱，纵轴 = 开放比例）不再输出，改为**以 ecc 断点为中心、按注释类别分色的 ATAC 信号曲线**：

- 脚本：`scripts/17_make_class_points.py`（每类水塘抽样 ≤5,000 个 1 bp 断点，seed 42）→ `scripts/17_class_profiles.sh`（`computeMatrix reference-point`，±2 kb，bin 50）→ `scripts/18_class_profiles.R`（绘图）。
- 曲线类别：`promoter-TSS / exon / intron / TTS / Intergenic`，另加灰色的 **All breakpoints** 参考线；`5' UTR`、`3' UTR` 在当前注释中无位点，不出现。
- 四物种分面、**类内自由 y 轴**（Solanum ≈24 vs Triticum ≈0.1，不能共用刻度）；纵轴 `Mean ATAC signal (clN)`，横轴 `Distance to eccDNA breakpoint (kb)`。
- 显示时对 80 个 50 bp 分箱做 **3-bin 滑动平均**以降低抽样噪声；位点数 <500 的类别（当前水稻 intron n=182）曲线噪声过大，不出图。
- `work/bpclass/{genome_key}_{tag}.bed` 与 `work/matrix/{genome_key}_bpc_{tag}.tab.gz` 为中间产物，可重建；旧图 `tss_distance_open.*` 已删除。
