# 六个引擎位点表最小字段与示例

所有表以 `tab` 分隔、带表头、放 `inputs/engine_tables/{ENGINE}.tsv.gz`（也支持 `.tsv`）；坐标 0-based，要求 `start < end`。

## 1. CIRCexplorer2 / CircleFinder / find_circ

必需列：`species, sample, haplotype, chrom, start, end, strand`

```tsv
species	sample	haplotype	chrom	start	end	strand
Arabidopsis thaliana	Col0_1	NA	1	12345	13567	+
Oryza sativa	Rice_1	NA	3	500000	503210	-
```

## 2. CircleSeeker

必需列：`species, sample, haplotype, chrom, start, end, strand, type`
多段字段：`Regions`（首选）或 `location`

单段示例：
```tsv
species	sample	haplotype	chrom	start	end	strand	type	Regions	location
Alopecurus myosuroides	A1	NA	Chr1	1000	2000	+	single	NA	NA
```
多段示例（`type` 为 Cecc/Mecc 或 `chrom=multi` 时解析 `Regions`）：
```tsv
species	sample	haplotype	chrom	start	end	strand	type	Regions	location
Alopecurus myosuroides	A1	NA	multi	NA	NA	.	Cecc	Chr1:1000-2000;Chr2:5000-6000	NA
```

## 3. FLEd

必需列：`species, sample, haplotype, chrom, start, end, strand, source_type`
多段字段：`regions`（当 `source_type=MulsegFullJunction` 或 `chrom=multi`）

```tsv
species	sample	haplotype	chrom	start	end	strand	source_type	regions
Triticum aestivum	W1	NA	1A	100000	101200	+	normal	NA
Triticum aestivum	W1	NA	multi	NA	NA	.	MulsegFullJunction	1A:100000-101200;1B:200000-201500
```

## 4. Flye

必需列：`species, sample, haplotype, chrom, start, end, strand, contig_count, contig_loci`
当 `contig_count >= 2` 且 `contig_loci` 非空时按 `contig_loci` 拆段（每段 `chrom:start-end[:strand]` 用 `;`/`|`/`,` 分隔）

```tsv
species	sample	haplotype	chrom	start	end	strand	contig_count	contig_loci
Arabidopsis thaliana	F1	NA	1	10000	10500	.	1	NA
Arabidopsis thaliana	F1	NA	multi	NA	NA	.	2	1:10000-10500:.;2:200000-201000:.
```

## 5. 错误与统计

- 缺坐标/`end<=start`/多段无法解析/`chrom=multi`（对非多段引擎）等行进入 `work/invalid/*.tsv` 并在 `out/tsv_to_bed_stats.tsv` 的 `n_invalid` 中计数
- 唯一区间以 `(chrom,start,end,strand)` 去重，`uid = md5("chrom:start-end:strand")[:16]`
