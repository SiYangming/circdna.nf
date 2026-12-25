# chrom_maps/

存放物种染色体同义词映射表（TSV，两列，第一行表头可为 `result_chrom\tann_chrom` 或 `chrom\tfrom` 等）。

- 用途 1：`chrom_fix = map_file` 物种（如 Amaranthus_palmeri_hap1）需要将注释/结果中的 1A…17A 与 RepeatMasker/FASTA 中的 CM 编号映射。
- 用途 2：可在 `reference_map.tsv` 的 `chrom_map_path` 列写相对路径（相对包根目录），如 `config/chrom_maps/Example_sativa.tsv`。
- 若不需要映射可以留空或写 `NA`。
