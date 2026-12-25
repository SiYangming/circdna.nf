#!/usr/bin/env python3
"""Merge Circle-Map Repeats + Realign native BEDs into CircleMap.tsv.gz (17 cols)."""
import argparse
import csv
import gzip
import hashlib
import os
import sys
import time

HEADER = ['species', 'sample', 'haplotype', 'source_type', 'row_index', 'chrom', 'start', 'end',
          'support', 'discordants', 'soft_clipped', 'score', 'mean', 'std', 'start_ratio',
          'end_ratio', 'continuity']
REMOVED_HEADER = ['dataset', 'species', 'sample', 'haplotype', 'source_type', 'row_index',
                  'raw_chrom', 'mapped_chrom', 'start', 'end', 'discordants', 'soft_clipped',
                  'score', 'mean', 'std', 'start_ratio', 'end_ratio', 'continuity', 'reason']
SRC_HEADER = ['dataset', 'species', 'sample', 'haplotype', 'source_type', 'path', 'bytes', 'rows', 'sha256']
SUMMARY_HEADER = ['dataset', 'species', 'sample', 'haplotype', 'repeats_rows', 'realign_rows',
                  'merged_rows', 'removed_rows', 'repeats_empty', 'realign_empty',
                  'repeats_dup_coord_extra', 'realign_dup_coord_extra', 'realign_exact_dup_rows',
                  'old_repeats_rows', 'repeats_bytes', 'realign_bytes']

NICOTIANA_DATASET = 'Nicotiana_benthamiana'
CRYPTO_DATASET = 'Cryptomeria_japonica'


def norm(v):
    if v == '' or v.lower() == 'nan':
        return 'NA'
    return v


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def load_config(config_dir):
    allowed = {}
    with open(os.path.join(config_dir, 'gff_seqids.tsv')) as f:
        next(f)
        for line in f:
            g, ids = line.rstrip('\n').split('\t')
            allowed[g] = set(ids.split(','))
    maps = {}
    for fn in ['Nicotiana_benthamiana.tsv', 'Cryptomeria_japonica.tsv']:
        m = {}
        with open(os.path.join(config_dir, fn)) as f:
            for line in f:
                if line.startswith('#') or line.startswith('result_chrom'):
                    continue
                a = line.rstrip('\n').split('\t')
                if len(a) >= 2:
                    m[a[0]] = a[1]
        maps[fn] = m
    return allowed, maps


def map_chrom(dataset, raw, allowed, maps):
    """return (mapped_chrom_or_None, reason_or_None)"""
    if dataset == NICOTIANA_DATASET:
        m = maps['Nicotiana_benthamiana.tsv']
        if raw not in m:
            return None, 'no_chrom_map'
        mapped = m[raw]
        if mapped not in allowed['Nicotiana_benthamiana']:
            return mapped, 'mapped_not_in_gff_seqids'
        return mapped, None
    if dataset == CRYPTO_DATASET:
        m = maps['Cryptomeria_japonica.tsv']
        if raw not in m:
            raise ValueError(f'Cryptomeria chrom not in map: {raw}')
        return m[raw], None
    return raw, None


def process_branch(kind, dataset, species, sample, hap, base, manifest_row,
                   allowed, maps, tsv_out, removed_out, src_rows):
    fname = (f'{sample}_circularDNA_repeats_coordinates.bed' if kind == 'Repeats'
             else f'{sample}_circularDNA_coordinates.bed')
    sub = 'repeats' if kind == 'Repeats' else 'realign'
    path = os.path.join(base, sub, fname)
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    size = os.path.getsize(path)
    n_rows = 0
    n_kept = 0
    n_removed = 0
    dup_coord_extra = 0
    exact_dup = 0
    seen_coord = set()
    seen_line = set()
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            n_rows += 1
            row_index = n_rows
            a = line.rstrip('\n').split('\t')
            if len(a) != 11:
                raise ValueError(f'{path}:{row_index} expected 11 cols got {len(a)}')
            raw_chrom = a[0]
            try:
                st = int(a[1]); en = int(a[2]); disc = int(a[3])
                if kind == 'Realign':
                    sc = int(a[4])
                else:
                    if a[4] != '.':
                        raise ValueError(f'{path}:{row_index} Repeats soft_clipped not ".": {a[4]!r}')
                    sc = None
            except ValueError as e:
                raise ValueError(f'{path}:{row_index} bad numeric: {e}')
            if st < 0 or en <= st or disc < 0 or (sc is not None and sc < 0):
                raise ValueError(f'{path}:{row_index} numeric bounds: {a[:5]}')
            key = (raw_chrom, st, en)
            if key in seen_coord:
                dup_coord_extra += 1
            else:
                seen_coord.add(key)
            if line in seen_line:
                exact_dup += 1
            else:
                seen_line.add(line)
            normalized = [raw_chrom, str(st), str(en), str(disc),
                          'NA' if sc is None else str(sc),
                          norm(a[5]), norm(a[6]), norm(a[7]), norm(a[8]), norm(a[9]), norm(a[10])]
            mapped, reason = map_chrom(dataset, raw_chrom, allowed, maps)
            if reason is not None:
                n_removed += 1
                removed_out.write('\t'.join([
                    dataset, species, sample, hap, kind, str(row_index), raw_chrom,
                    mapped if mapped else 'NA', normalized[1], normalized[2], normalized[3],
                    normalized[4], normalized[5], normalized[6], normalized[7], normalized[8],
                    normalized[9], normalized[10], reason]) + '\n')
                continue
            n_kept += 1
            support = disc if kind == 'Repeats' else disc + sc
            tsv_out.write('\t'.join([
                species, sample, hap, kind, str(row_index), mapped, normalized[1], normalized[2],
                str(support), normalized[3], normalized[4], normalized[5], normalized[6],
                normalized[7], normalized[8], normalized[9], normalized[10]]) + '\n')
    src_rows.append([dataset, species, sample, hap, kind, path, size, n_rows, sha256_file(path)])
    return dict(rows=n_rows, kept=n_kept, removed=n_removed,
                dup_coord_extra=dup_coord_extra, exact_dup=exact_dup, bytes=size)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--config-dir', required=True)
    ap.add_argument('--results-root', default='/home/siyangming/PlanteccDNADB/eccDNA_results')
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--compresslevel', type=int, default=6)
    args = ap.parse_args()

    allowed, maps = load_config(args.config_dir)
    with open(args.manifest) as f:
        manifest = list(csv.DictReader(f, delimiter='\t'))
    for r in manifest:
        assert r['dataset'] and r['species'] and r['sample'] and r['haplotype'] in ('NA', 'hap1', 'hap2'), r
    # deterministic ordering by species, haplotype, sample
    manifest.sort(key=lambda r: (r['species'], r['haplotype'], r['sample'], r['dataset']))

    os.makedirs(args.out_dir, exist_ok=True)
    tsv_path = os.path.join(args.out_dir, 'CircleMap.tsv.gz')
    rem_path = os.path.join(args.out_dir, 'removed_rows.tsv.gz')
    src_path = os.path.join(args.out_dir, 'CircleMap_source_files.tsv.gz')
    sum_path = os.path.join(args.out_dir, 'merge_summary.tsv')

    t0 = time.time()
    summaries = []
    src_rows = []
    with gzip.open(tsv_path, 'wt', compresslevel=args.compresslevel, newline='\n') as tsv_out, \
         gzip.open(rem_path, 'wt', compresslevel=args.compresslevel, newline='\n') as rem_out:
        tsv_out.write('\t'.join(HEADER) + '\n')
        rem_out.write('\t'.join(REMOVED_HEADER) + '\n')
        for r in manifest:
            ds = r['dataset']; sp = r['species']; s = r['sample']; hap = r['haplotype']
            base = os.path.join(args.results_root, ds, 'circlemap')
            rep = process_branch('Repeats', ds, sp, s, hap, base, r, allowed, maps, tsv_out, rem_out, src_rows)
            real = process_branch('Realign', ds, sp, s, hap, base, r, allowed, maps, tsv_out, rem_out, src_rows)
            old_path = os.path.join(base, '_old_repeats_20261209', f'{s}_circularDNA_repeats_coordinates.bed')
            old_rows = 0
            if os.path.exists(old_path):
                with open(old_path, 'rb') as f:
                    old_rows = sum(1 for line in f if line.strip())
            summaries.append({
                'dataset': ds, 'species': sp, 'sample': s, 'haplotype': hap,
                'repeats_rows': rep['rows'], 'realign_rows': real['rows'],
                'merged_rows': rep['kept'] + real['kept'],
                'removed_rows': rep['removed'] + real['removed'],
                'repeats_empty': int(rep['rows'] == 0), 'realign_empty': int(real['rows'] == 0),
                'repeats_dup_coord_extra': rep['dup_coord_extra'],
                'realign_dup_coord_extra': real['dup_coord_extra'],
                'realign_exact_dup_rows': real['exact_dup'],
                'old_repeats_rows': old_rows,
                'repeats_bytes': rep['bytes'], 'realign_bytes': real['bytes'],
            })
            print(f'[{ds}] {s} rep={rep["rows"]} real={real["rows"]} kept={rep["kept"]+real["kept"]} '
                  f'rem={rep["removed"]+real["removed"]} t={time.time()-t0:.0f}s', flush=True)
    with gzip.open(src_path, 'wt', compresslevel=args.compresslevel, newline='\n') as f:
        f.write('\t'.join(SRC_HEADER) + '\n')
        for row in src_rows:
            f.write('\t'.join(str(x) for x in row) + '\n')
    with open(sum_path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=SUMMARY_HEADER, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(summaries)
    tot_src = sum(x['repeats_rows'] + x['realign_rows'] for x in summaries)
    tot_keep = sum(x['merged_rows'] for x in summaries)
    tot_rem = sum(x['removed_rows'] for x in summaries)
    print(f'TOTAL samples={len(summaries)} source={tot_src} kept={tot_keep} removed={tot_rem} '
          f't={time.time()-t0:.1f}s', flush=True)
    assert tot_keep + tot_rem == tot_src


if __name__ == '__main__':
    main()
