#!/usr/bin/env python3
"""Build legacy/exception archive tables for Circle-Map."""
import csv, gzip, hashlib, os

ROOT = '/home/siyangming/PlanteccDNADB/eccDNA_results'
OUT = '/home/siyangming/PlanteccDNADB/eccDatabase/out/circlemap_legacy_20261219'
MANIFEST = '/home/siyangming/PlanteccDNADB/eccDatabase/config/circlemap_sample_manifest.tsv'
HEADER = ['dataset', 'species', 'sample', 'haplotype', 'row_index', 'chrom', 'start', 'end',
          'discordants', 'soft_clipped', 'score', 'mean', 'std', 'start_ratio', 'end_ratio', 'continuity']


def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def write_table(out_path, items, manifest_rows, group):
    with gzip.open(out_path, 'wt', compresslevel=6, newline='\n') as out:
        out.write('\t'.join(HEADER) + '\n')
        for dataset, species, sample, hap, path in items:
            rows = 0
            with open(path) as f:
                for line in f:
                    if not line.strip():
                        continue
                    rows += 1
                    a = line.rstrip('\n').split('\t')
                    if len(a) != 11:
                        raise ValueError(f'{path}: expected 11 cols, got {len(a)}')
                    out.write('\t'.join([dataset, species, sample, hap, str(rows)] + a) + '\n')
            manifest_rows.append([group, dataset, sample, path, os.path.getsize(path), rows, sha256(path)])
            print(group, dataset, sample, rows, flush=True)


def main():
    os.makedirs(OUT, exist_ok=True)
    with open(MANIFEST) as f:
        mrows = list(csv.DictReader(f, delimiter='\t'))
    # old repeats 119
    old_items = []
    for r in sorted(mrows, key=lambda x: (x['species'], x['haplotype'], x['sample'])):
        ds, sp, s, hap = r['dataset'], r['species'], r['sample'], r['haplotype']
        p = os.path.join(ROOT, ds, 'circlemap', '_old_repeats_20261209', f'{s}_circularDNA_repeats_coordinates.bed')
        if not os.path.exists(p):
            raise FileNotFoundError(p)
        old_items.append((ds, sp, s, hap, p))
    manifest_rows = []
    write_table(os.path.join(OUT, 'legacy_repeats.tsv.gz'), old_items, manifest_rows, 'legacy_repeats_20261209')

    # excluded Beta dedup compare 1
    bd_dir = os.path.join(ROOT, 'Beta_vulgaris_dedup_compare', 'circlemap', 'repeats')
    bd_items = []
    for fn in sorted(os.listdir(bd_dir)):
        if not fn.endswith('.bed'):
            continue
        s = fn.split('_circularDNA')[0]
        bd_items.append(('Beta_vulgaris_dedup_compare', 'Beta vulgaris', s, 'NA', os.path.join(bd_dir, fn)))
    write_table(os.path.join(OUT, 'excluded_beta_dedup_compare_repeats.tsv.gz'), bd_items, manifest_rows, 'excluded_beta_dedup_compare')

    with open(os.path.join(OUT, 'manifest.tsv'), 'w', newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(['group', 'dataset', 'sample', 'source_path', 'bytes', 'rows', 'sha256'])
        w.writerows(manifest_rows)
    print('done manifest rows', len(manifest_rows))


if __name__ == '__main__':
    main()
