# ecc_locus_annotation_for_web

eccDNA 位点（locus）注释与统计流程，面向 web 服务/批处理部署整理。核心外部依赖只有：

- **HOMER**：`annotatePeaks.pl`（基因/转录本级注释：promoter-TSS / exon / intron / TTS / Intergenic、Distance to TSS、Nearest PromoterID、Gene Name、Gene Type 等）
- **bedtools**：`bedtools intersect`（RepeatMasker 重复序列交集）
- **Python 3.9+**（标准库 + `numpy`，用于流式处理大表和区间 overlap 统计）
- 可选：`zcat`（`.gz` 参考/重复文件）

> 本流程由 lab65 `/data1/users/siyangming/PlanteccDNADB/eccAnnotation/scripts/` 的现行流程整理而来（2026-12-18），去掉了 lab65 专用绝对路径/conda 写死路径，改为包内相对路径与 CLI/环境变量配置，可直接拷贝到任意机器或服务目录运行。

## 1. 目录结构

```
ecc_locus_annotation_for_web/
├── README.md                    # 本文件：总览、安装、快速开始、流程/输出说明
├── INPUTS.md                    # 输入文件格式详解（引擎表/参考注释/reference_map/RepeatMasker/示例）
├── environment.yml              # conda 环境示例（python/numpy/bedtools；HOMER 单独安装）
├── config/
│   ├── reference_map.template.tsv     # 物种→参考/注释/重复/开关配置模板
│   ├── organelle_manifest.template.tsv# 细胞器参考清单模板（可选）
│   └── chrom_maps/README.md           # 染色体同义词映射说明（按需放 *.tsv）
├── examples/
│   ├── engine_tables_schema.md        # 6 个引擎表字段与最小样例
│   └── loci.example.bed               # 标准 BED6 示例
├── scripts/
│   ├── 00_check_env.sh          # 检查 HOMER/bedtools/python/numpy/配置
│   ├── 01_validate_reference.py # 校验 reference_map 中路径是否存在
│   ├── 02_tsv_to_bed.py         # 引擎表→拆多段→按 genome_key 合并唯一 BED/segment TSV
│   ├── 03_prepare_refs.py       # 参考准备：FASTA、转录本级 GTF、peaks_homer.bed、peaks_for_rm.bed
│   ├── 04_run_homer.sh          # HOMER annotatePeaks.pl（smoke + full；大表自动分块并行）
│   ├── 05_run_repeats.sh        # bedtools intersect vs RepeatMasker（简版汇总）
│   ├── 06_merge_and_summary.py  # HOMER + repeat_hit 回并主表 + summary
│   ├── 07_repeat_class_stream.py# 流式 bedtools 重复类（Motif/class）汇总 + 回填 annotated 表
│   ├── 08_repeat_parallel.py    # 超大物种按染色体并行的 bedtools intersect（可选）
│   ├── 09_aggregate_stats.py    # 主表→统计长表/物种统计/长度统计
│   ├── 10_gtf_feature_annotate.py # 31 类 GTF feature + 27 类 biotype 逐位点 overlap 注释
│   ├── lib_anno.py              # 公共路径/配置/UID/解析函数
│   ├── merge_gene_annos.py      # GTF/GFF3 → 转录本级 exon-only GTF 合并（保留 intron）
│   └── run_pipeline.sh          # 流程入口
└── (运行后生成)
    ├── inputs/engine_tables/    # 放 {ENGINE}.tsv.gz（或 .tsv）引擎表
    ├── inputs/reference/        # 参考 FASTA/GTF/GFF3/RepeatMasker（也可放任意绝对路径）
    ├── work/                    # 中间结果（beds/segments/refs/homer/repeats/gtf_features/...）
    └── out/                     # 最终 {genome_key}_annotated.tsv.gz、summary、统计小表
```

## 2. 安装与环境

```bash
# 1) Python + bedtools（可选）
conda env create -f environment.yml
conda activate ecc_locus_annotation_web

# 2) HOMER（二选一）
#    a) 官方安装后把含 annotatePeaks.pl 的目录加入 PATH
#    b) conda install -c bioconda homer
#    如需 libstdc++ 兼容：export HOMER_ENV=/path/to/homer（脚本会加 $HOMER_ENV/bin 与 $HOMER_ENV/lib）

# 3) 自检
bash scripts/00_check_env.sh
# 或
bash scripts/run_pipeline.sh check
```

环境变量（都可不设，默认按包根目录和 PATH）：

| 变量 | 作用 | 默认 |
|---|---|---|
| `ECC_ROOT` | 流程根目录（config/work/out 的基准） | 本包根目录 |
| `ECC_INPUT_DIR` | 引擎表目录（`{ENGINE}.tsv.gz` 或 `.tsv`） | `inputs/engine_tables` |
| `HOMER_ENV` | HOMER 前缀（加 `bin` 到 PATH、`lib` 到 LD_LIBRARY_PATH） | 空（用当前 PATH 的 `annotatePeaks.pl`） |
| `BEDTOOLS` | bedtools 可执行文件 | `bedtools` |
| `JOBS` | HOMER 分块 / 08 并行进程数 | `4` |
| `CHUNK_LINES` | HOMER 大表分块行数 | `200000` |
| `SMOKE_N` / `SKIP_SMOKE` | HOMER smoke 行数 / `1` 跳过 smoke | `500` / `0` |
| `RUN_STATS` | `full` 末尾是否运行 09 统计 | `0`（设为 `1` 运行） |

## 3. 输入准备（详见 INPUTS.md）

1. 把 6 个检测引擎表放到 `inputs/engine_tables/`，命名 `{ENGINE}.tsv.gz`（或 `.tsv`）：
   `CIRCexplorer2`、`CircleFinder`、`CircleSeeker`、`FLEd`、`Flye`、`find_circ`。
2. 复制并修改 `config/reference_map.tsv`：
   ```bash
   cp config/reference_map.template.tsv config/reference_map.tsv
   # 每行一个 genome_key：fasta/gene_anno/extra_annos/repeat_gff/chrom_fix/chrom_map_path/organelle_chroms/run_homer/run_repeat
   ```
   路径可写绝对路径，也可写相对本包根目录的路径。
3. 若使用 RepeatMasker 重复注释，放好 `repeat_gff`（GFF/GFF3，`.gz` 可接受；属性需含 `Motif=` 或 `class=`/`family=`/`Name=`）。
4. （可选）`config/organelle_manifest.tsv` 与 `config/chrom_maps/*.tsv`：分别记录细胞器参考清单、染色体命名映射（`chrom_fix=map_file` 时需要）。

最小参考要求：
- 基因组 FASTA（`.fa`/`.fa.gz`；脚本会解压/建 `work/refs/{key}/genome.fa`，plain FASTA 优先 symlink 节省磁盘）
- 基因注释 GTF/GFF3（原样转录本级，带 exon；可附带 `extra_annos` 多条分号分隔的 ncRNA/补充层）；脚本用 `merge_gene_annos.py` 合并为 **exon-only 转录本级 GTF**（保留 intron 与 gene/transcript biotype）
- RepeatMasker GFF3（可选，`run_repeat=1`）

## 4. 快速开始

```bash
# 0) 环境自检 & 配置校验
bash scripts/run_pipeline.sh check
python3 scripts/01_validate_reference.py

# 1) 小样本冒烟：展开少量引擎行 → 准备参考 → smoke/full HOMER → repeat → merge
bash scripts/run_pipeline.sh smoke

# 2) 全流程（01..10 + 可选统计）
RUN_STATS=1 bash scripts/run_pipeline.sh full
#   或指定部分 genome_key：
bash scripts/run_pipeline.sh full Arabidopsis_thaliana Oryza_sativa

# 3) 也可以分步运行
bash scripts/run_pipeline.sh beds
bash scripts/run_pipeline.sh prepare GenomeKeyA GenomeKeyB
bash scripts/run_pipeline.sh homer GenomeKeyA GenomeKeyB
bash scripts/run_pipeline.sh repeats GenomeKeyA GenomeKeyB
bash scripts/run_pipeline.sh merge GenomeKeyA GenomeKeyB
python3 scripts/07_repeat_class_stream.py --genome-key GenomeKeyA --join-annotated
python3 scripts/10_gtf_feature_annotate.py --genome-key GenomeKeyA
python3 scripts/09_aggregate_stats.py --anno-dir out --out out/anno_stats --jobs 4
```

> 大物种（如 1,700 万+ 唯一位点）建议：`JOBS=8~16 CHUNK_LINES=200000`；HOMER 会对超过 `CHUNK_LINES` 的 BED 自动 `split` 分块并行并合并；`08_repeat_parallel.py` 可按染色体并行跑 bedtools（`python3 scripts/08_repeat_parallel.py --help` 查看参数）。

## 5. 各步骤说明

| 步骤 | 脚本 | 作用 | 关键输入→输出 |
|---|---|---|---|
| 0 | `00_check_env.sh` / `01_validate_reference.py` | 工具/依赖/配置路径检查 | `config/reference_map.tsv` |
| 1 | `02_tsv_to_bed.py` | 解析 6 个引擎表，展开多段（CircleSeeker Cecc/Mecc、FLEd MulsegFullJunction、Flye contig_loci）；按 genome_key 生成唯一 BED6（`uid=md5(chrom:start-end:strand)[:16]`）与 segment 表；细胞器位点单列；无效行记 `work/invalid/` | `inputs/engine_tables/*` → `work/segments/{key}.tsv`、`work/beds/{key}.bed`、`out/tsv_to_bed_stats.tsv` |
| 2 | `03_prepare_refs.py` | 染色体命名一致性检查；生成 HOMER 所需 `work/homer_refs_raw63/{key}/genes.gtf`（转录本级 exon-only，合并 extra 层并按 `(chrom,start,end,strand,transcript_id)` 去重）与 `work/refs/{key}/peaks_homer.bed`（纯数字 uid 前加 `u` 防 HOMER 误判 peakfile）；生成 `peaks_for_rm.bed`（按物种做 1A↔CM / Chr 等映射）与 `genome.fa` | `work/beds/{key}.bed` + 参考 → `work/refs/{key}/...`、`work/chrom_check_report.tsv` |
| 3 | `04_run_homer.sh` | `annotatePeaks.pl peaks_homer.bed genome.fa -gtf genes.gtf`；先 smoke（默认 500 行），再全量或按 `CHUNK_LINES` 分块并行再合并到 `work/homer/{key}.txt` | `work/refs/{key}/...` → `work/homer/{key}.txt` |
| 4 | `05_run_repeats.sh` / `07_repeat_class_stream.py` / `08_repeat_parallel.py` | `bedtools intersect` 位点 vs RepeatMasker GFF3：`05` 出简单 `repeat_class_summary.tsv` 与 `uid_hit.txt`；`07` 流式输出 `repeat_class_summary.tsv`、`repeat_class_taxonomy_summary.tsv` 与每 uid 的 class 明细并回填 annotated 表；`08` 超大物种按染色体并行 intersect | `work/refs/{key}/peaks_for_rm.bed` + `repeat_gff` → `work/repeats/{key}.*`、`out/repeat_class_*.tsv` |
| 5 | `06_merge_and_summary.py` | 以 segment 表为底左连 HOMER 8 列 + `repeat_hit`/`anno_status`，写主表 `out/{genome_key}_annotated.tsv.gz`；汇总 `summary_species.tsv`、`summary_engine_species.tsv` | `work/segments` + `work/homer` + `work/repeats` → `out/*` |
| 6 | `07_repeat_class_stream.py --join-annotated` | 将 RepeatMasker class/family 明细按 uid 回填主表 `repeat_classes`、`n_repeat_classes`（`--join-only` 可复用已有明细只回填） | `out/{key}_annotated.tsv.gz` |
| 7 | `10_gtf_feature_annotate.py` | 读取原始注释层（主 + extra）全部 **31 类 GTF feature**（exon/CDS/UTR/intron/gene/transcript/ncRNA 各类/pseudogene/region/chromosome/scaffold 等）与 **27 类 gene/transcript biotype**（protein_coding/nontranslating_CDS/pre_miRNA/pseudogene/tRNA/rRNA/snRNA/snoRNA/SRP_RNA/RNase_MRP_RNA 等），给每个唯一 uid 计算每类 `overlap_bp`，输出 `GTF_ov_<feature>_bp`×31、`GTF_feature_main/detail`、`GTF_ov_bt_<biotype>_bp`×27、`GTF_biotype_main/detail` 并追加到主表 | `work/beds/{key}.bed` + 原始注释 → `work/gtf_features/{key}.uid_features.tsv.gz`、`out/gtf_feature_summary.tsv`、`out/gtf_biotype_summary.tsv`、主表追加列 |
| 8 | `09_aggregate_stats.py` | 流式聚合主表：注释类别、TSS 距离、长度、重复命中、multiseg、`gtf_feature_main`、`gtf_biotype_main` 等长表 + 物种计数表 | `out/*_annotated.tsv.gz` → `out/anno_stats/*` |

> 说明：`07` 的 `repeat_classes` 列依赖 `run_repeat=1` 且 `repeat_gff` 存在；无 RepeatMasker 的物种主表列数会少 2 列（`repeat_classes/n_repeat_classes`）。

## 6. 输出文件说明

### 6.1 主表 `out/{genome_key}_annotated.tsv.gz`

行 = 拆段后的 segment（一段一行，`uid` 相同表示同一唯一区间）；列：

**基础与注释列**（有 RM 时 26 列；无 RM 时 24 列）：

| 列 | 说明 |
|---|---|
| `genome_key, engine, sample, haplotype, parent_id, segment_index, n_segments, chrom, start, end, strand, source_type, uid, status` | 位点/拆段基础信息（`uid=md5(chrom:start-end:strand)[:16]`；`status=ok/organelle/invalid...`） |
| `Annotation` | HOMER 5 类主注释：`promoter-TSS / exon / intron / TTS / Intergenic`（细胞器行在扩展列中为 `organelle`） |
| `Detailed Annotation` | HOMER 详细注释（含转录本、exon/intron 序号等） |
| `Distance to TSS` | 距最近 TSS 距离（bp，带符号） |
| `Nearest PromoterID` | 最近转录本/启动子 ID |
| `Gene Name` | 最近基因名称（来自 GTF `gene_name`/`Name`/`gene` 回退） |
| `Gene Alias` | HOMER 别名列（通常为 transcript ID） |
| `Gene Description` | 描述（若有） |
| `Gene Type` | 基因 biotype（来自 GTF `gene_biotype` 等） |
| `repeat_hit` | 是否与 RepeatMasker 重叠（`TRUE/FALSE/NA`） |
| `anno_status` | `ok`（HOMER 已注释）/ `pending_homer`（run_homer=1 但无 HOMER 结果）/ `no_homer`（run_homer=0）/ `organelle` 等 |
| `repeat_classes, n_repeat_classes` | 仅 `run_repeat=1` 且有 RepeatMasker 的物种：重叠的 RM class/family 列表及个数 |

**GTF feature 列（33 列，所有物种都有）**：
- `GTF_ov_<feature>_bp` ×31：`exon, noncoding_exon, CDS, five_prime_UTR, three_prime_UTR, start_codon, stop_codon, intron, gene, transcript, mRNA, ncRNA_gene, ncRNA, lnc_RNA, tRNA, rRNA, snRNA, snoRNA, pre_miRNA, SRP_RNA, RNase_MRP_RNA, predicted_gene, pseudogene, pseudogenic_transcript, cDNA_match, sequence_feature, biological_region, region, chromosome, scaffold, supercontig`
- `GTF_feature_main`：按优先级命中的主 feature（仅组装区域覆盖时为 `intergenic`；细胞器 `organelle`；无注释 scaffold `NA`）
- `GTF_feature_detail`：全部 overlap>0 的 `feature:bp`（按 bp 降序，不截断）

**biotype 列（29 列，2026-12-18 新增，所有物种都有）**：
- `GTF_ov_bt_<biotype>_bp` ×27：`protein_coding, nontranslating_CDS, pseudogene, tRNA_pseudogene, transcribed_pseudogene, pre_miRNA, miRNA, lncRNA, sense_intronic, antisense_RNA, tRNA, rRNA, snRNA, snoRNA, SRP_RNA, RNase_MRP_RNA, misc_RNA, ribozyme, scaRNA, precursor_RNA, ncRNA, siRNA, sRNA, autocatalytically_spliced_intron, hammerhead_ribozyme, telomerase_RNA, other`
- `GTF_biotype_main`：上述优先级主 biotype（无重叠 `none`；细胞器 `organelle`；无注释 scaffold `NA`）
- `GTF_biotype_detail`：全部 overlap>0 的 `biotype:bp`（按 bp 降序，不截断）

总列数：有 RM 的物种 **88 列**（26+33+29），无 RM 的物种 **86 列**（24+33+29）。

### 6.2 其它输出

- `out/tsv_to_bed_stats.tsv`：每个 genome_key 的 segment 行数/唯一区间/细胞器/无效行统计
- `work/chrom_check_report.tsv`：BED ∩ FASTA ∩ GTF 染色体一致性报告
- `out/summary_species.tsv`、`out/summary_engine_species.tsv`：物种级/引擎级汇总
- `out/gtf_feature_summary.tsv`（16×31 样式，任意物种数×31）、`out/gtf_biotype_summary.tsv`（×27）：每物种每类 feature/biotype 覆盖位点数与 bp
- `out/repeat_class_summary.tsv`、`out/repeat_class_taxonomy_summary.tsv`：Motif/class 级重复汇总
- `out/anno_stats/{annotation_stats_long.tsv,species_counts.tsv,group_length_stats.tsv,group_length_points.tsv,run.log}`：09 统计长表与汇总

## 7. 与 lab65 原流程的差异（web 适配）

- 所有路径基准为包根目录（`ECC_ROOT` 可覆盖），`reference_map.tsv` 内路径支持相对包根或绝对路径
- 去掉了 lab65 写死的 `ECC_ANNO_ENV` / `ECC_BIN` 路径；HOMER 通过 PATH 或 `HOMER_ENV`，bedtools 通过 PATH 或 `BEDTOOLS`
- `02_tsv_to_bed.py` 新增 `--input-dir` / `ECC_INPUT_DIR`（默认 `inputs/engine_tables`），并同时兼容 `{ENGINE}.tsv.gz` 与 `{ENGINE}.tsv`
- `run_pipeline.sh` 移除了 lab65 专用的 `00_stage_external.sh`（外部小文件不再从实验室目录拉取，直接在 `config/` 提供）
- 所有功能（数字 uid 前缀修复、转录本级 GTF 合并、31 feature + 27 biotype 注释、统计）与 lab65 现行脚本一致

## 8. 常见问题

- **HOMER 找不到 `annotatePeaks.pl`**：`export HOMER_ENV=/path/to/homer` 或把 HOMER `bin` 加入 PATH；确保 `perl` 可执行。
- **HOMER 报 "peakfile format" 或大量行缺失**：`03_prepare_refs.py` 已对纯数字 uid 自动加 `u` 前缀并在 `06` 回连时剥除，无需手工处理；不要把 `work/beds/{key}.bed` 直接喂给 HOMER，请用 `work/refs/{key}/peaks_homer.bed`。
- **GTF intron 为 0 / 注释全是 exon**：输入的 gene annotation 不能把 gene/transcript 当成 exon；请直接使用原始 GTF/GFF3 作为 `gene_anno`，`merge_gene_annos.py` 会只提取 exon 行并保留转录本级结构。
- **染色体名不匹配（BED chr 与 FASTA/GTF 不一致）**：`chrom_fix=strip_version` 会去掉版本号；如为 1A↔CM 或 1↔Chr1 这类，用 `chrom_fix=map_file` + `chrom_map_path` 或在 `03_prepare_refs.py` 增加映射规则（参考脚本中的 `Oryza_sativa`、`Amaranthus_palmeri_hap1` 分支）。
- **大表跑不动**：`JOBS=8~16`、`CHUNK_LINES=200000`；Oryza 级（~1,780 万位点）建议预留 >20 GB 内存给 10 的 uid 查找表、HOMER 分块并发与 09 统计（可用 `--jobs` 控制）。
- **biotype 列为 0**：原始注释没有 `gene_biotype`/`transcript_biotype` 或 GFF3 `biotype`/`type`（如只含 gene/transcript/exon/CDS 的简单 GFF3），对应 `GTF_biotype_main=none` 属正常。

## 9. 相关说明文档

- 输入字段逐列说明：见 `INPUTS.md`
- 各引擎表最小字段样例：见 `examples/engine_tables_schema.md`
- 本流程打包来源：lab65 `/data1/users/siyangming/PlanteccDNADB/eccAnnotation/`（2026-12-18 版）
