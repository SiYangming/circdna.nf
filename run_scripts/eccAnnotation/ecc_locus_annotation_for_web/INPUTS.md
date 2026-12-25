# 输入文件说明（INPUTS）

本流程所有输入均可放在包目录内（相对路径），也可写绝对路径。运行前请先 `bash scripts/00_check_env.sh` 与 `python3 scripts/01_validate_reference.py`。

## 1. 引擎位点表：`inputs/engine_tables/{ENGINE}.tsv.gz`（或 `.tsv`）

- 文件名即引擎名，支持：`CIRCexplorer2`、`CircleFinder`、`CircleSeeker`、`FLEd`、`Flye`、`find_circ`（可用 `--engines` 指定子集）
- 格式：制表符分隔，带表头；坐标 0-based half-open（BED 风格：`start < end`）
- 通用字段（所有引擎）：
  - `species`：学名（如 `Arabidopsis thaliana`；与 `reference_map.tsv` 的 `species` 一致，用于推导 `genome_key`）
  - `sample`：样本/文库名（写入主表 `sample`）
  - `haplotype`：`NA` / `hap1` / `hap2`（见 `resolve_genome_key()`：Tragopogon 需 hap1/hap2；Amaranthus 缺省按 hap1 并可依据 `1A..17A` 染色体推导）
  - `chrom`：染色体/contig 名（与参考 FASTA/GTF 命名一致；`multi` 表示需拆多段）
  - `start`、`end`：整数坐标
  - `strand`：`+` / `-` / `.`
- 各引擎附加字段：

| ENGINE | 额外必需/可选字段 | 多段/特殊处理 |
|---|---|---|
| `CircleSeeker` | `type`（如 `Cecc`/`Mecc`/其他）、`Regions` 或 `location`（当 type 为 Cecc/Mecc 或 `chrom=multi`） | `Regions`/`location` 解析 `chrom:start-end[:strand]`，分号 `;`、竖线 `|`、逗号 `,` 可分隔多段 |
| `FLEd` | `source_type`（`MulsegFullJunction` 时用 `regions` 拆多段）、`regions` | 普通行直接用 `chrom/start/end/strand` |
| `Flye` | `contig_count`、`contig_loci` | `contig_count>=2` 且 `contig_loci` 非空时拆段（`source_type=Flye_multi`） |
| `CIRCexplorer2`、`CircleFinder`、`find_circ` | 无 | `chrom=multi` 行记为 invalid，不拆 |

- 拆段后每条 segment 写入 `work/segments/{genome_key}.tsv`（列：`genome_key,engine,sample,haplotype,parent_id,segment_index,n_segments,chrom,start,end,strand,source_type,uid,status`）；同一 `(chrom,start,end,strand)` 唯一区间合并为一个 BED6 行 `work/beds/{genome_key}.bed`（`uid=md5("chrom:start-end:strand")[:16]`）
- 解析失败/不合法行记录到 `work/invalid/` 与 `out/tsv_to_bed_stats.tsv`（`n_invalid`）
- 细胞器：若 `chrom` 在 `reference_map.tsv` 的 `organelle_chroms`（逗号分隔）中，该 segment 写入 `work/organelle/`，不送 HOMER/bedtools，`status=organelle`

最小示例（普通引擎，`CIRCexplorer2.tsv.gz` 解压后）：

```tsv
species	sample	haplotype	chrom	start	end	strand
Arabidopsis thaliana	Col0_1	NA	1	12345	13567	+
Arabidopsis thaliana	Col0_1	NA	1	23456	24678	-
```

`CircleSeeker` 多段示例：

```tsv
species	sample	haplotype	chrom	start	end	strand	type	Regions	location
Alopecurus myosuroides	sampleA	NA	multi	NA	NA	.	Cecc	Chr1:1000-2000;Chr2:5000-6000	NA
```

## 2. 参考配置：`config/reference_map.tsv`

制表符分隔，**一行一个 genome_key**（同物种不同单倍型拆多行，如 `Tragopogon_porrifolius_hap1/hap2`、`Amaranthus_palmeri_hap1/hap2`）。模板见 `config/reference_map.template.tsv`，列说明：

| 列 | 必填 | 说明 |
|---|---|---|
| `genome_key` | 是 | 物种/单倍型唯一键，决定 `work/*/{genome_key}*` 与 `out/{genome_key}_annotated.tsv.gz` 命名 |
| `species` | 是 | 学名（空格分隔），与引擎表 `species` 对应 |
| `haplotype` | 是 | `NA`/`hap1`/`hap2` |
| `fasta` | 是 | 基因组 FASTA（`.fa` 或 `.fa.gz`）；可为绝对路径或相对包根目录 |
| `gene_anno` | run_homer=1 必填 | 主基因注释 GTF/GTF.GZ/GFF3/GFF3.GZ；应为**原始转录本级**（含 exon 与 gene/transcript 结构），不要用已压平 exon-only 的旧文件 |
| `gene_flag` | 是 | HOMER 注释格式参数，通常 `-gtf`（本流程的 `merge_gene_annos.py` 会把 GFF3/GTF 统一转成 exon-only GTF，因此统一用 `-gtf`） |
| `extra_annos` | 否 | 额外注释层（如 ncRNA/RNAcentral 的 GFF3/GTF），多条用 `;` 分隔；会与 `gene_anno` 合并去重，保留转录本级 exon 与 biotype |
| `repeat_gff` | run_repeat=1 必填 | RepeatMasker GFF/GFF3（可 `.gz`）；`05`/`07`/`08` 用 bedtools 与位点求交 |
| `chrom_fix` | 否 | `none`（默认）/ `strip_version`（去掉染色体名 `.1` 版本号，如 NC_001.1→NC_001）/ `map_file`（需要 `chrom_map_path`，如 1A↔CM） |
| `chrom_map_path` | map_file 时需要 | 染色体映射表（相对包根或绝对路径），两列 `result_chrom->ann_chrom`（也支持表头） |
| `organelle_chroms` | 否 | 细胞器染色体名，逗号分隔（如 `Pt,Mt` 或 `ChrC,ChrM`）；这些染色体的位点只记 `organelle`，不注释 |
| `run_homer` | 是 | `1`=跑 HOMER 基因注释；`0`=跳过（例如只做重复统计的单倍型） |
| `run_repeat` | 是 | `1`=跑 RepeatMasker 交集；`0`=跳过（无 repeat_gff 时） |
| `note` | 否 | 备注（不影响流程） |

注意：
- 路径中建议不要含空格；若为相对路径，均相对 `ECC_ROOT`（默认包根目录）
- `chrom_fix=strip_version` 时，FASTA 头、基因注释、BED 三处都会被统一去版本；`map_file` 物种需在 `config/chrom_maps/` 提供映射
- `run_homer=1` 但缺 `fasta`/`gene_anno` 会在 01/03 报错退出
- 若输入是 GFF3（无 biotype 字段），`10` 的 27 个 biotype 列仍会生成，但值为 0；若 GFF3 带 `biotype=`/`type=`（如 RNAcentral）会自动识别

## 3. 其它小配置/参考

### 3.1 `config/organelle_manifest.tsv`（可选）
遗传/记录细胞器参考用，不影响主注释流程。模板列：

| 列 | 说明 |
|---|---|
| `species` | 学名 |
| `kind` | `plastid`/`mitochondrion` 等 |
| `accession` | 登录号 |
| `length` | 长度 bp |
| `source_organism` | 来源物种 |
| `title` | 描述 |
| `path` | FASTA 路径 |

### 3.2 `config/chrom_maps/*.tsv`
两列 TSV（表头可 `result_chrom\tann_chrom` 或 `chrom\tfrom` 等），第一列→第二列映射；脚本同时会保留恒等映射与反向映射用于 `peaks_for_rm.bed` 生成（见 `03_prepare_refs.py` 中 Amaranthus/Oryza 分支）。

### 3.3 基因注释格式要求（`gene_anno` + `extra_annos`）
支持 **GTF**（`gene_id "..."` / `transcript_id "..."` / `gene_biotype "..."` 等）与 **GFF3**（`ID=`/`Parent=`/`biotype=`/`Name=` 等）。`merge_gene_annos.py` 处理：
- 只把 `exon`/`noncoding_exon`/`pseudogenic_exon` 写入 HOMER 用 GTF；不会把 `gene`/`transcript`/`mRNA` 当 exon（否则 intron 会丢失）
- GFF3 通过 `ID/Parent` 还原 `gene→transcript→exon`（兼容 exon Parent 直接指 gene 的 GFF3，如 QHQ1.all.gff：自动挂到其子 mRNA）
- 没有 exon 子特征的 RNA 特征（tRNA/rRNA/ncRNA/lncRNA/snRNA/snoRNA/pre_miRNA 等）自身作为单 exon 兜底
- 属性写全 `gene_id/transcript_id/gene_name/transcript_name/gene_biotype/transcript_biotype`，供 HOMER 输出 `Gene Name`/`Gene Type` 等
- 多文件按 `(chrom,start,end,strand,transcript_id)` 去重，主 `gene_anno` 层优先

### 3.4 RepeatMasker GFF/GFF3（`repeat_gff`）
标准 9 列 GFF，属性第 9 列需含 `Motif=` 或 `class=`/`family=`/`Name=`（用于 `05`/`07` 归类）；`.gz` 可接受（`05` 会 `zcat` 流式，`07` 通过 `bedtools intersect -b stdin` 流式读取）。`03_prepare_refs.py` 会生成 `work/refs/{key}/peaks_for_rm.bed`，必要时按物种做染色体名映射（Amaranthus 1A→CM、Oryza 1→Chr1）。

## 4. 输出主表字段汇总

`out/{genome_key}_annotated.tsv.gz`：
- 基础/注释 14 位点列 + 8 HOMER 列 + `repeat_hit`, `anno_status`（+ 有 RM 时 `repeat_classes`, `n_repeat_classes`）
- 31 个 `GTF_ov_<feature>_bp` + `GTF_feature_main` + `GTF_feature_detail`
  - feature 列表：`exon, noncoding_exon, CDS, five_prime_UTR, three_prime_UTR, start_codon, stop_codon, intron, gene, transcript, mRNA, ncRNA_gene, ncRNA, lnc_RNA, tRNA, rRNA, snRNA, snoRNA, pre_miRNA, SRP_RNA, RNase_MRP_RNA, predicted_gene, pseudogene, pseudogenic_transcript, cDNA_match, sequence_feature, biological_region, region, chromosome, scaffold, supercontig`
- 27 个 `GTF_ov_bt_<biotype>_bp` + `GTF_biotype_main` + `GTF_biotype_detail`
  - biotype 列表：`protein_coding, nontranslating_CDS, pseudogene, tRNA_pseudogene, transcribed_pseudogene, pre_miRNA, miRNA, lncRNA, sense_intronic, antisense_RNA, tRNA, rRNA, snRNA, snoRNA, SRP_RNA, RNase_MRP_RNA, misc_RNA, ribozyme, scaRNA, precursor_RNA, ncRNA, siRNA, sRNA, autocatalytically_spliced_intron, hammerhead_ribozyme, telomerase_RNA, other`
- 若有 `organelle_chroms`：对应行的 `GTF_feature_main`/`GTF_biotype_main` 填 `organelle`；其余 feature/biotype `*_bp` 为 0

## 5. 最小示例文件

`examples/loci.example.bed` 展示标准 BED6（`chrom start end uid score strand`）；`examples/engine_tables_schema.md` 展示 6 个引擎表的最小表头与示例行；`config/reference_map.template.tsv` 给出配置示例。按上述说明替换为你的真实参考与引擎表即可运行。
