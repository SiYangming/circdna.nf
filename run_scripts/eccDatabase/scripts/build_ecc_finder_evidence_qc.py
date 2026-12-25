#!/usr/bin/env python3
"""Build ecc_finder companion evidence and QC tables for the 2026-12-17 delivery.

Outputs (staging dir):
  ecc_finder_evidence.tsv.gz     one row per delivered locus, Genrich narrowPeak evidence + raw refID
  ecc_finder_support_reads.tsv.gz one row per delivered locus supporting read (bedtools -f 0.8 semantics)
  ecc_finder_qc.tsv.gz           127 rows, per-sample QC summary
Uses the repaired 2026-12-17 ont_merge CSV/FASTA, genrich narrowPeak, paf_filter paf.bed and
distribution PNG on cmnode.  The bedtools intersect is wrapped in the same apptainer image as
the repair run to keep semantics identical to bin/ont_merge.py.
"""
import argparse
import concurrent.futures
import csv
import gzip
import os
import shutil
import statistics
import subprocess
import sys
import time

IMAGE = 'docker://quay.io/bioinfortools/ecc_finder_slim:1.0.0'
RESULTS_ROOT = '/home/siyangming/PlanteccDNADB/eccDNA_results'
STAGING = '/home/siyangming/PlanteccDNADB/eccDatabase/work/ecc_finder_evidence_20261217'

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

EVIDENCE_HEADER = ['species', 'sample', 'haplotype', 'refID', 'chrom', 'start', 'end',
                   'peak_name', 'peak_score', 'peak_strand', 'signal_value', 'p_value',
                   'q_value', 'peak_offset', 'support', 'repeat_unit', 'ecc_len']
SUPPORT_HEADER = ['species', 'sample', 'haplotype', 'chrom', 'start', 'end', 'read_id',
                  'qlen', 'direction', 'max_overlap_bp', 'n_supporting_alignments']
QC_HEADER = ['dataset', 'species', 'sample', 'haplotype', 'genrich_peak_rows', 'ont_merge_rows',
             'peaks_dropped_before_merge', 'paf_filter_rows', 'delivered_rows', 'removed_rows',
             'fasta_records', 'support_reads_rows', 'min_ecc_len', 'median_ecc_len',
             'max_ecc_len', 'mean_ecc_len', 'total_len', 'distribution_png_bytes', 'repair_status']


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
    rows.sort(key=lambda r: (r['species'], r['haplotype'], r['sample'], r['dataset']))
    return rows


def count_lines(path):
    n = 0
    with open(path, 'rb') as f:
        while True:
            b = f.read(8 * 1024 * 1024)
            if not b:
                break
            n += b.count(b'\n')
    return n


def process_sample(row, allowed, maps, staging):
    ds = row['dataset']
    species = row['species']
    sample = row['sample']
    hap = row['haplotype']
    genome_key, map_fn = DATASETS[ds]
    base = os.path.join(RESULTS_ROOT, ds, 'ecc_finder_slim', 'ont')
    peak_path = os.path.join(base, 'genrich', sample + '.narrowPeak')
    csv_path = os.path.join(base, 'ont_merge', sample + '.csv')
    paf_path = os.path.join(base, 'paf_filter', sample + '.paf.bed')
    png_path = os.path.join(base, 'distribution', sample + '.distribution.png')
    allowed_set = allowed[genome_key]
    chrom_map = maps.get(map_fn, {}) if map_fn else {}

    # narrowPeak evidence
    peaks = {}
    n_peak_rows = 0
    strand_values = set()
    with open(peak_path) as f:
        for line in f:
            if not line.strip():
                continue
            a = line.rstrip('\n').split('\t')
            if len(a) != 10:
                raise ValueError(f'{peak_path}: expected 10 narrowPeak columns, got {len(a)}')
            key = (a[0], a[1], a[2])
            if key in peaks:
                raise ValueError(f'{peak_path}: duplicate peak coordinate {key}')
            peaks[key] = a
            n_peak_rows += 1
            strand_values.add(a[5])

    ev_path = os.path.join(staging, 'evidence', f'{ds}__{sample}.tsv.gz')
    sp_path = os.path.join(staging, 'support_reads', f'{ds}__{sample}.tsv.gz')
    work = os.path.join(staging, 'work', f'{ds}__{sample}')
    os.makedirs(work, exist_ok=True)
    os.makedirs(os.path.dirname(ev_path), exist_ok=True)
    os.makedirs(os.path.dirname(sp_path), exist_ok=True)
    sites_bed = os.path.join(work, 'sites.bed')

    n_source = 0
    n_removed = 0
    retained = []  # (raw_ref, mapped_chrom, st, en, support, repeat_unit, ecc_len)
    site_key_to_idx = {}
    lens = []
    support_sum = 0
    repeat_unit_sum = 0
    with gzip.open(ev_path, 'wt', compresslevel=6, newline='\n') as ev_out, \
         open(sites_bed, 'w', newline='\n') as sb, \
         open(csv_path) as f:
        for line in f:
            if not line.strip():
                continue
            a = line.rstrip('\n').split('\t')
            if len(a) != 6:
                raise ValueError(f'{csv_path}: expected 6 columns, got {len(a)}')
            ref, st, en, rn, ru, le = a[0], int(a[1]), int(a[2]), int(a[3]), int(a[4]), int(a[5])
            if st < 0 or en <= st or rn <= 0 or ru < 0 or le != en - st:
                raise ValueError(f'{csv_path}: bad numeric row {a}')
            n_source += 1
            pkey = (ref, str(st), str(en))
            peak = peaks.get(pkey)
            if peak is None:
                raise ValueError(f'{csv_path}: no narrowPeak match for {pkey}')
            mapped = chrom_map.get(ref, ref)
            if mapped not in allowed_set:
                n_removed += 1
                continue
            idx = len(retained)
            retained.append((ref, mapped, st, en, rn, ru, le))
            site_key_to_idx[pkey] = idx
            sb.write(f'{ref}\t{st}\t{en}\n')
            ev_out.write(f'{species}\t{sample}\t{hap}\t{ref}\t{mapped}\t{st}\t{en}\t'
                         f'{peak[3]}\t{peak[4]}\t{peak[5]}\t{peak[6]}\t{peak[7]}\t{peak[8]}\t{peak[9]}\t'
                         f'{rn}\t{ru}\t{le}\n')
            lens.append(le)
            support_sum += rn
            repeat_unit_sum += ru

    n_delivered = len(retained)
    if n_delivered == 0:
        open(sp_path, 'wb').write(gzip.compress(b''))
    else:
        # bedtools intersect with -f 0.8 -wo, exactly like ont_merge.py's site.intersect(paf, wao=True, f=0.8)
        cmd = ['apptainer', 'exec', '--bind', '/home/siyangming:/home/siyangming',
               '--bind', f'{work}:{work}', IMAGE,
               'bedtools', 'intersect', '-a', sites_bed, '-b', paf_path, '-f', '0.8', '-wo']
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                text=True, bufsize=1)
        per_site = [dict() for _ in range(n_delivered)]
        for line in proc.stdout:
            a = line.rstrip('\n').split('\t')
            if len(a) != 10:
                raise ValueError(f'{sample}: bad bedtools output line {a[:3]}')
            pkey = (a[0], a[1], a[2])
            idx = site_key_to_idx.get(pkey)
            if idx is None:
                raise ValueError(f'{sample}: unexpected site {pkey}')
            rid = a[6]
            qlen = a[7]
            direction = a[8]
            overlap = int(a[9])
            entry = per_site[idx].get(rid)
            if entry is None:
                per_site[idx][rid] = [qlen, {direction}, overlap, 1]
            else:
                entry[1].add(direction)
                if overlap > entry[2]:
                    entry[2] = overlap
                entry[3] += 1
        err = proc.stderr.read()
        rc = proc.wait()
        if rc != 0:
            raise RuntimeError(f'{sample}: bedtools failed rc={rc}: {err[-1000:]}')
        support_rows = 0
        with gzip.open(sp_path, 'wt', compresslevel=6, newline='\n') as sp_out:
            for idx, (_ref, mapped, st, en, rn, _ru, _le) in enumerate(retained):
                agg = per_site[idx]
                if len(agg) != rn:
                    raise ValueError(f'{sample}: support mismatch at {mapped}:{st}-{en}: '
                                     f'csv={rn} bedtools_reads={len(agg)}')
                for rid in sorted(agg):
                    qlen, dirs, maxov, nsup = agg[rid]
                    sp_out.write(f'{species}\t{sample}\t{hap}\t{mapped}\t{st}\t{en}\t{rid}\t'
                                 f'{qlen}\t{",".join(sorted(dirs))}\t{maxov}\t{nsup}\n')
                    support_rows += 1
        if support_rows != support_sum:
            raise ValueError(f'{sample}: support rows {support_rows} != support sum {support_sum}')

    paf_rows = count_lines(paf_path)
    png_bytes = os.path.getsize(png_path) if os.path.exists(png_path) else -1
    shutil.rmtree(work, ignore_errors=True)
    qc = {
        'dataset': ds, 'species': species, 'sample': sample, 'haplotype': hap,
        'genrich_peak_rows': n_peak_rows, 'ont_merge_rows': n_source,
        'peaks_dropped_before_merge': n_peak_rows - n_source,
        'paf_filter_rows': paf_rows, 'delivered_rows': n_delivered,
        'removed_rows': n_removed, 'fasta_records': n_delivered,
        'support_reads_rows': support_sum,
        'min_ecc_len': min(lens) if lens else 0,
        'median_ecc_len': int(statistics.median(lens)) if lens else 0,
        'max_ecc_len': max(lens) if lens else 0,
        'mean_ecc_len': round(sum(lens) / len(lens), 2) if lens else 0,
        'total_len': sum(lens), 'distribution_png_bytes': png_bytes,
    }
    return qc, n_source, n_peak_rows, support_sum, repeat_unit_sum, sorted(strand_values)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--repair-summary', required=True)
    ap.add_argument('--config-dir', default='/home/siyangming/PlanteccDNADB/eccDatabase/config')
    ap.add_argument('--staging', default=STAGING)
    ap.add_argument('--workers', type=int, default=12)
    args = ap.parse_args()

    allowed, maps = load_config(args.config_dir)
    manifest = read_manifest(args.manifest)
    repair = {}
    with open(args.repair_summary) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            repair[(r['dataset'], r['sample'])] = r['status']
    for r in manifest:
        if repair.get((r['dataset'], r['sample'])) != 'ok':
            raise ValueError(f"repair status not ok for {r['dataset']}/{r['sample']}")

    os.makedirs(args.staging, exist_ok=True)
    t0 = time.time()
    results = {}
    strand_all = {}
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(process_sample, r, allowed, maps, args.staging): r for r in manifest}
        for fut in concurrent.futures.as_completed(futs):
            r = futs[fut]
            try:
                qc, n_source, n_peak_rows, sup_sum, ru_sum, strands = fut.result()
                qc['repair_status'] = repair[(r['dataset'], r['sample'])]
                qc['_support_sum'] = sup_sum
                qc['_repeat_unit_sum'] = ru_sum
                results[(r['dataset'], r['sample'])] = qc
                strand_all[(r['dataset'], r['sample'])] = strands
                print(f"[{r['dataset']}] {r['sample']} peaks={n_peak_rows} csv={n_source} "
                      f"delivered={qc['delivered_rows']} support_rows={sup_sum} t={time.time()-t0:.0f}s",
                      flush=True)
            except Exception as e:
                failures.append((r, repr(e)))
                print(f"[{r['dataset']}] {r['sample']} FAILED {e}", flush=True)

    if failures:
        for r, e in failures:
            sys.stderr.write(f'FAILED {r["dataset"]}/{r["sample"]}: {e}\n')
        sys.exit(3)

    # combine per-sample outputs in manifest order; add headers
    ev_final = os.path.join(args.staging, 'ecc_finder_evidence.tsv.gz')
    sp_final = os.path.join(args.staging, 'ecc_finder_support_reads.tsv.gz')
    qc_final = os.path.join(args.staging, 'ecc_finder_qc.tsv.gz')
    ev_rows = 0
    sp_rows = 0
    with gzip.open(ev_final, 'wt', compresslevel=6, newline='\n') as ev_out, \
         gzip.open(sp_final, 'wt', compresslevel=6, newline='\n') as sp_out:
        ev_out.write('\t'.join(EVIDENCE_HEADER) + '\n')
        sp_out.write('\t'.join(SUPPORT_HEADER) + '\n')
        for r in manifest:
            ds, sample = r['dataset'], r['sample']
            for key, dst, cnt_name in ((os.path.join(args.staging, 'evidence', f'{ds}__{sample}.tsv.gz'), ev_out, 'ev'),
                                       (os.path.join(args.staging, 'support_reads', f'{ds}__{sample}.tsv.gz'), sp_out, 'sp')):
                with gzip.open(key, 'rt') as src:
                    for line in src:
                        dst.write(line)
                        if cnt_name == 'ev':
                            ev_rows += 1
                        else:
                            sp_rows += 1
    with gzip.open(qc_final, 'wt', compresslevel=6, newline='\n') as qc_out:
        w = csv.DictWriter(qc_out, fieldnames=QC_HEADER, delimiter='\t', lineterminator='\n')
        w.writeheader()
        for r in manifest:
            q = results[(r['dataset'], r['sample'])]
            w.writerow({k: q[k] for k in QC_HEADER})

    deliv_total = sum(q['delivered_rows'] for q in results.values())
    support_total = sum(q['_support_sum'] for q in results.values())
    if ev_rows != deliv_total or sp_rows != support_total:
        raise AssertionError(f'count mismatch ev={ev_rows} vs {deliv_total}; sp={sp_rows} vs {support_total}')
    all_strands = sorted({s for v in strand_all.values() for s in v})
    print(f'DONE samples={len(manifest)} evidence_rows={ev_rows} support_rows={sp_rows} '
          f'peak_strand_values={all_strands} elapsed={time.time()-t0:.1f}s')


if __name__ == '__main__':
    main()
