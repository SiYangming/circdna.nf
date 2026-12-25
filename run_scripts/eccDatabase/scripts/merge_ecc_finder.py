#!/usr/bin/env python3
"""Merge repaired ecc_finder ONT outputs into the eccDNA database engine table.

Input : <results_root>/<dataset>/ecc_finder_slim/ont/ont_merge/{sample}.csv|.fasta
        (official 6-column CSV: refID, rstart, rend, read_number, repeat_unit, ecc_len)
Output: ecc_finder.tsv.gz   (9 columns, header line)
        ecc_finder.fasta.gz (header >{chrom}:{start}-{end}\t{sample}\tlength={ecc_len})
        merge_summary.tsv   (per sample counts)
        removed_rows.tsv.gz (rows removed by chromosome mapping / GFF seqid filter)
"""
import argparse
import csv
import gzip
import os
import sys
import time

DATASETS = {
    'Alopecurus_myosuroides_longread': ('Alopecurus_myosuroides', 'Alopecurus_myosuroides.tsv'),
    'Amaranthus_palmeri_longread': ('Amaranthus_palmeri_hap1', 'Amaranthus_palmeri.tsv'),
    'Amaranthus_palmeri_longread_hap2': ('Amaranthus_palmeri_hap2', 'Amaranthus_palmeri.tsv'),
    'Arabidopsis_thaliana_longread': ('Arabidopsis_thaliana', None),
    'Helianthus_annuus_longread': ('Helianthus_annuus', None),
    'Nicotiana_benthamiana_longread': ('Nicotiana_benthamiana', 'Nicotiana_benthamiana.tsv'),
    'Solanum_lycopersicum_longread': ('Solanum_lycopersicum', None),
    'Triticum_aestivum_longread': ('Triticum_aestivum', None),
}

HEADER = ['species', 'sample', 'haplotype', 'chrom', 'start', 'end', 'support', 'repeat_unit', 'ecc_len']
REMOVED_HEADER = ['dataset', 'species', 'sample', 'haplotype', 'chrom', 'start', 'end',
                  'support', 'repeat_unit', 'ecc_len', 'reason']


def load_config(config_dir):
    allowed = {}
    with open(os.path.join(config_dir, 'gff_seqids.tsv')) as f:
        next(f)
        for line in f:
            g, ids = line.rstrip('\n').split('\t')
            allowed[g] = set(ids.split(','))
    maps = {}
    for fn in os.listdir(config_dir):
        if fn.endswith('.tsv') and fn != 'gff_seqids.tsv':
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


def read_manifest(path):
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    for r in rows:
        assert r['dataset'] in DATASETS, r['dataset']
    rows.sort(key=lambda r: (r['species'], r['haplotype'], r['sample'], r['dataset']))
    return rows


def process_sample(row, args, allowed, maps, tsv_out, fasta_out, removed_out):
    ds = row['dataset']
    species = row['species']
    sample = row['sample']
    hap = row['haplotype']
    genome_key, map_fn = DATASETS[ds]
    base = os.path.join(args.results_root, ds, 'ecc_finder_slim', 'ont', 'ont_merge')
    csv_path = os.path.join(base, sample + '.csv')
    fa_path = os.path.join(base, sample + '.fasta')
    if not os.path.exists(csv_path) or not os.path.exists(fa_path):
        raise FileNotFoundError(f'{csv_path} / {fa_path}')

    allowed_set = allowed[genome_key]
    chrom_map = maps.get(map_fn, {}) if map_fn else {}

    raws = []
    keys = []
    mapped_chroms = []
    retained = []
    n_removed = 0
    dup_keys = set()
    seen_keys = set()
    with open(csv_path) as f:
        for i, line in enumerate(f, 1):
            if not line.strip():
                continue
            a = line.rstrip('\n').split('\t')
            if len(a) != 6:
                raise ValueError(f'{csv_path}:{i} expected 6 columns, got {len(a)}')
            ref, st, en, rn, ru, le = a[0], int(a[1]), int(a[2]), int(a[3]), int(a[4]), int(a[5])
            if st < 0 or en <= st or rn <= 0 or ru < 0 or le != en - st:
                raise ValueError(f'{csv_path}:{i} bad numeric row {a}')
            key = f'{ref}:{st}-{en}'
            if key in seen_keys:
                dup_keys.add(key)
            seen_keys.add(key)
            mapped = chrom_map.get(ref, ref)
            keep = mapped in allowed_set
            raws.append((ref, st, en, rn, ru, le))
            keys.append(key)
            mapped_chroms.append(mapped)
            retained.append(keep)
            if keep:
                tsv_out.write(f'{species}\t{sample}\t{hap}\t{mapped}\t{st}\t{en}\t{rn}\t{ru}\t{le}\n')
            else:
                n_removed += 1
                removed_out.write(f'{ds}\t{species}\t{sample}\t{hap}\t{ref}\t{st}\t{en}\t{rn}\t{ru}\t{le}\tnot_in_annotation_seqids\n')

    n_rows = len(raws)
    n_retained = n_rows - n_removed
    dup_extra = n_rows - len(seen_keys)
    if n_rows == 0:
        # still consume/verify empty fasta
        if os.path.getsize(fa_path) != 0:
            raise ValueError(f'{fa_path} non-empty for empty csv')
        return dict(dataset=ds, species=species, sample=sample, haplotype=hap,
                    source_rows=0, retained=0, removed=0, duplicates=0, fasta_records=0,
                    total_len=0)

    # stream source FASTA (records are a subset of CSV rows, in the same order)
    next_i = 0
    fa_records = 0
    total_len = 0
    cur_key = None
    cur_len = 0
    with open(fa_path) as fa:
        def close_record():
            nonlocal next_i, fa_records, total_len
            if cur_key is None:
                return
            while next_i < n_rows and keys[next_i] != cur_key:
                if retained[next_i]:
                    raise ValueError(f'{fa_path}: missing FASTA for retained row {keys[next_i]}')
                next_i += 1
            if next_i >= n_rows:
                raise ValueError(f'{fa_path}: unexpected FASTA record {cur_key}')
            if cur_len != raws[next_i][5]:
                raise ValueError(f'{fa_path}: length mismatch for {cur_key}: {cur_len} != {raws[next_i][5]}')
            if retained[next_i]:
                st, en, le = raws[next_i][1], raws[next_i][2], raws[next_i][5]
                fasta_out.write(f'>{mapped_chroms[next_i]}:{st}-{en}\t{sample}\tlength={le}\n')
                for seqline in cur_seq_lines:
                    fasta_out.write(seqline)
                fa_records += 1
                total_len += cur_len
            next_i += 1

        cur_seq_lines = []
        for line in fa:
            if line.startswith('>'):
                if cur_key is not None:
                    close_record()
                    cur_key = None
                cur_key = line[1:].rstrip('\n')
                cur_len = 0
                cur_seq_lines = []
            else:
                if cur_key is None:
                    raise ValueError(f'{fa_path}: sequence before header')
                s = line.strip()
                cur_len += len(s)
                cur_seq_lines.append(line if line.endswith('\n') else line + '\n')
        close_record()
    while next_i < n_rows:
        if retained[next_i]:
            raise ValueError(f'{fa_path}: missing FASTA for retained row {keys[next_i]}')
        next_i += 1
    if fa_records != n_retained:
        raise ValueError(f'{sample}: fasta_records {fa_records} != retained {n_retained}')

    return dict(dataset=ds, species=species, sample=sample, haplotype=hap,
                source_rows=n_rows, retained=n_retained, removed=n_removed,
                duplicates=dup_extra, fasta_records=fa_records, total_len=total_len)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--repair-summary', required=True)
    ap.add_argument('--results-root', default='/home/siyangming/PlanteccDNADB/eccDNA_results')
    ap.add_argument('--config-dir', default='/home/siyangming/PlanteccDNADB/eccDatabase/config')
    ap.add_argument('--out-dir', default='/home/siyangming/PlanteccDNADB/eccDatabase/work/ecc_finder_merge_20261217')
    ap.add_argument('--compresslevel', type=int, default=6)
    args = ap.parse_args()

    allowed, maps = load_config(args.config_dir)
    manifest = read_manifest(args.manifest)

    # every manifest sample must have status=ok in the repair summary
    repair = {}
    with open(args.repair_summary) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            repair[(r['dataset'], r['sample'])] = r['status']
    for r in manifest:
        st = repair.get((r['dataset'], r['sample']))
        if st != 'ok':
            raise ValueError(f"repair status for {r['dataset']}/{r['sample']} is {st}")

    os.makedirs(args.out_dir, exist_ok=True)
    tsv_path = os.path.join(args.out_dir, 'ecc_finder.tsv.gz')
    fa_gz_path = os.path.join(args.out_dir, 'ecc_finder.fasta.gz')
    sum_path = os.path.join(args.out_dir, 'merge_summary.tsv')
    rem_gz_path = os.path.join(args.out_dir, 'removed_rows.tsv.gz')

    t0 = time.time()
    results = []
    with gzip.open(tsv_path, 'wt', compresslevel=args.compresslevel, newline='\n') as tsv_out, \
         gzip.open(fa_gz_path, 'wt', compresslevel=args.compresslevel, newline='\n') as fasta_out, \
         gzip.open(rem_gz_path, 'wt', compresslevel=args.compresslevel, newline='\n') as rem_out:
        tsv_out.write('\t'.join(HEADER) + '\n')
        rem_out.write('\t'.join(REMOVED_HEADER) + '\n')
        for r in manifest:
            res = process_sample(r, args, allowed, maps, tsv_out, fasta_out, rem_out)
            results.append(res)
            print(f"[{res['dataset']}] {res['sample']} {res['haplotype']} "
                  f"rows={res['source_rows']} kept={res['retained']} removed={res['removed']} "
                  f"dup={res['duplicates']} fasta={res['fasta_records']} "
                  f"len={res['total_len']} t={time.time()-t0:.0f}s", flush=True)

    with open(sum_path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['dataset', 'species', 'sample', 'haplotype', 'source_rows',
                                          'retained', 'removed', 'duplicates', 'fasta_records', 'total_len'],
                           delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(results)

    tot_src = sum(r['source_rows'] for r in results)
    tot_keep = sum(r['retained'] for r in results)
    tot_rem = sum(r['removed'] for r in results)
    tot_fa = sum(r['fasta_records'] for r in results)
    print(f'TOTAL samples={len(results)} source_rows={tot_src} retained={tot_keep} '
          f'removed={tot_rem} fasta_records={tot_fa} elapsed={time.time()-t0:.1f}s', flush=True)
    if tot_keep != tot_fa or tot_keep + tot_rem != tot_src:
        raise AssertionError('row/fasta accounting mismatch')


if __name__ == '__main__':
    main()
