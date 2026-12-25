#!/usr/bin/env python3
"""Repair/re-run ECC_FINDER_ONT_MERGE for all long-read datasets using the
meta.id-matched sample pairing and the repository 6-column bin/ont_merge.py
explicitly mounted into the apptainer container.

Outputs for each sample:
  <ecc_base>/ont_merge/{sample}.csv   (6 columns, official layout)
  <ecc_base>/ont_merge/{sample}.fasta (headers >ref:start-end)
  <ecc_base>/distribution/{sample}.distribution.png
"""
import argparse
import concurrent.futures
import os
import shutil
import subprocess
import sys
import time

IMAGE = 'docker://quay.io/bioinfortools/ecc_finder_slim:1.0.0'
REPO_BIN = '/home/siyangming/PlanteccDNADB/eccdnaPipline/bin'
DB_TOOLS = '/home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDatabase/scripts'
CONFIG_DIR = '/home/siyangming/PlanteccDNADB/eccDatabase/config'
RESULTS_ROOT = '/home/siyangming/PlanteccDNADB/eccDNA_results'
REF_ROOT = '/home/siyangming/PublicDB/reference'
WORK_ROOT = '/home/siyangming/PlanteccDNADB/eccDNA_results/_repair_work_20261217'

# dataset -> (host ref path, container ref path, genome_key)
DATASETS = {
    'Alopecurus_myosuroides_longread': (
        REF_ROOT + '/Alopecurus_myosuroides/Alopecurus_myosuroides_CM.fasta',
        '/refbase/Alopecurus_myosuroides/Alopecurus_myosuroides_CM.fasta',
        'Alopecurus_myosuroides', 'Alopecurus_myosuroides.tsv'),
    'Amaranthus_palmeri_longread': (
        REF_ROOT + '/Amaranthus_palmeri/Amaranthus_palmeri_hap1_v01.fa.gz',
        '/refbase/Amaranthus_palmeri/Amaranthus_palmeri_hap1_v01.fa.gz',
        'Amaranthus_palmeri_hap1', 'Amaranthus_palmeri.tsv'),
    'Amaranthus_palmeri_longread_hap2': (
        REF_ROOT + '/Amaranthus_palmeri/Amaranthus_palmeri_hap2_v01.fa.gz',
        '/refbase/Amaranthus_palmeri/Amaranthus_palmeri_hap2_v01.fa.gz',
        'Amaranthus_palmeri_hap2', 'Amaranthus_palmeri.tsv'),
    'Arabidopsis_thaliana_longread': (
        REF_ROOT + '/Arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.dna.fa.gz',
        '/refbase/Arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.dna.fa.gz',
        'Arabidopsis_thaliana', None),
    'Helianthus_annuus_longread': (
        REF_ROOT + '/Helianthus_annuus/Helianthus_annuus.HanXRQr2.0-SUNRISE.dna.fa.gz',
        '/refbase/Helianthus_annuus/Helianthus_annuus.HanXRQr2.0-SUNRISE.dna.fa.gz',
        'Helianthus_annuus', None),
    'Nicotiana_benthamiana_longread': (
        REF_ROOT + '/Nicotiana_benthamiana/Nicotiana_benthamiana_NbKLAB_CM/Nicotiana_benthamiana_CM.fasta',
        '/refbase/Nicotiana_benthamiana/Nicotiana_benthamiana_NbKLAB_CM/Nicotiana_benthamiana_CM.fasta',
        'Nicotiana_benthamiana', 'Nicotiana_benthamiana.tsv'),
    'Solanum_lycopersicum_longread': (
        REF_ROOT + '/Solanum_lycopersicum/Solanum_lycopersicum_gca000188115v5cm.SL4.0.dna.fa.gz',
        '/refbase/Solanum_lycopersicum/Solanum_lycopersicum_gca000188115v5cm.SL4.0.dna.fa.gz',
        'Solanum_lycopersicum', None),
    'Triticum_aestivum_longread': (
        REF_ROOT + '/Triticum_aestivum/Triticum_aestivum.IWGSC.dna.fa.gz',
        '/refbase/Triticum_aestivum/Triticum_aestivum.IWGSC.dna.fa.gz',
        'Triticum_aestivum', None),
}


def load_allowed():
    allowed = {}
    with open(os.path.join(CONFIG_DIR, 'gff_seqids.tsv')) as f:
        header = True
        for line in f:
            if header:
                header = False
                continue
            g, ids = line.rstrip('\n').split('\t')
            allowed[g] = set(ids.split(','))
    maps = {}
    for fn in os.listdir(CONFIG_DIR):
        if fn.endswith('.tsv') and fn not in ('gff_seqids.tsv',):
            m = {}
            with open(os.path.join(CONFIG_DIR, fn)) as f:
                for line in f:
                    if line.startswith('#') or line.startswith('result_chrom'):
                        continue
                    a = line.rstrip('\n').split('\t')
                    if len(a) >= 2:
                        m[a[0]] = a[1]
            maps[fn] = m
    return allowed, maps


def validate_sample(base, sample, allowed_set, chrom_map):
    csv_path = os.path.join(base, 'ont_merge', f'{sample}.csv')
    fa_path = os.path.join(base, 'ont_merge', f'{sample}.fasta')
    rows = []
    with open(csv_path) as f:
        for i, l in enumerate(f, 1):
            if not l.strip():
                continue
            a = l.rstrip('\n').split('\t')
            if len(a) != 6:
                return f'bad_ncol_line{i}'
            try:
                st, en, rn, ru, le = map(int, a[1:])
            except ValueError:
                return f'non_int_line{i}'
            if st < 0 or en <= st or rn <= 0 or ru < 0 or le != en - st:
                return f'bad_value_line{i}'
            rows.append((a[0], st, en, le))
    fa_hdr = {}
    cur = None
    seq_len = 0
    with open(fa_path) as f:
        for l in f:
            if l.startswith('>'):
                if cur is not None:
                    fa_hdr[cur] = seq_len
                cur = l[1:].strip()
                seq_len = 0
            else:
                seq_len += len(l.strip())
    if cur is not None:
        fa_hdr[cur] = seq_len
    if not rows:
        return 'empty_csv' if fa_hdr else 'ok'
    row_keys = set()
    retained = 0
    for chrom, st, en, le in rows:
        mapped = chrom_map.get(chrom, chrom) if chrom_map else chrom
        key = f'{chrom}:{st}-{en}'
        row_keys.add(key)
        if mapped in allowed_set:
            retained += 1
            if key not in fa_hdr:
                return f'missing_retained_fasta:{key}'
            if fa_hdr[key] != le:
                return f'seqlen_mismatch:{key}'
    extra = set(fa_hdr) - row_keys
    if extra:
        return f'extra_fasta:{next(iter(extra))}'
    if not os.path.exists(os.path.join(base, 'distribution', f'{sample}.distribution.png')):
        return 'missing_distribution'
    return 'ok'


def run_sample(dataset, sample, ref_host, ref_container, genome_key, map_fn,
               allowed, maps):
    base = os.path.join(RESULTS_ROOT, dataset, 'ecc_finder_slim', 'ont')
    work = os.path.join(WORK_ROOT, dataset, sample)
    logdir = os.path.join(WORK_ROOT, 'logs', dataset)
    os.makedirs(work, exist_ok=True)
    os.makedirs(logdir, exist_ok=True)
    for d in ('ont_merge', 'distribution'):
        os.makedirs(os.path.join(base, d), exist_ok=True)

    script = f'''set -euo pipefail
cut -f1-3 "{base}/genrich/{sample}.narrowPeak" > /work/enrich_sites.bed
python3 /opt/eccbin/ont_merge.py \\
  --site /work/enrich_sites.bed \\
  --paf-bed "{base}/paf_filter/{sample}.paf.bed" \\
  --ref "{ref_container}" \\
  --prefix "{base}/ont_merge/{sample}" \\
  --min-bound 0.8
python3 /opt/dbtools/make_distribution.py \\
  "{base}/ont_merge/{sample}.csv" \\
  "{base}/distribution/{sample}.distribution.png"
'''
    binds = [
        f'{REPO_BIN}:/opt/eccbin',
        f'{DB_TOOLS}:/opt/dbtools',
        f'{base}:{base}',
        f'{work}:/work',
        f'{REF_ROOT}:/refbase',
    ]
    cmd = ['apptainer', 'exec']
    for b in binds:
        cmd += ['--bind', b]
    cmd += [IMAGE, 'bash', '-c', script]

    t0 = time.time()
    log_path = os.path.join(logdir, f'{sample}.log')
    with open(log_path, 'w') as logf:
        proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        logf.write(proc.stdout or '')
    elapsed = time.time() - t0
    status = 'ok' if proc.returncode == 0 else f'failed({proc.returncode})'
    rows = 0
    if status == 'ok':
        with open(os.path.join(base, 'ont_merge', f'{sample}.csv')) as f:
            rows = sum(1 for l in f if l.strip())
        map_fn = DATASETS[dataset][3]
        chrom_map = maps.get(map_fn, {}) if map_fn else {}
        vstat = validate_sample(base, sample, allowed[genome_key], chrom_map)
        if vstat != 'ok':
            status = vstat
    if status == 'ok':
        shutil.rmtree(work, ignore_errors=True)
    else:
        with open(log_path, 'a') as logf:
            logf.write(f'\n[driver] status={status} elapsed={elapsed:.1f}s\n')
    return dict(dataset=dataset, sample=sample, status=status, rows=rows,
                seconds=round(elapsed, 1), log=log_path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dataset', default=None)
    ap.add_argument('--sample', default=None)
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--summary', default='/home/siyangming/PlanteccDNADB/eccDatabase/out/ecc_finder_repair_run_20261217.tsv')
    args = ap.parse_args()

    allowed, maps = load_allowed()
    jobs = []
    for ds, (ref_host, ref_c, genome_key, map_fn) in DATASETS.items():
        if args.dataset and ds != args.dataset:
            continue
        base = os.path.join(RESULTS_ROOT, ds, 'ecc_finder_slim', 'ont')
        peaks = sorted(x[:-len('.narrowPeak')] for x in os.listdir(os.path.join(base, 'genrich'))
                       if x.endswith('.narrowPeak'))
        pafs = sorted(x[:-len('.paf.bed')] for x in os.listdir(os.path.join(base, 'paf_filter'))
                      if x.endswith('.paf.bed'))
        if peaks != pafs:
            sys.stderr.write(f'{ds}: peak/paf sample sets differ: only_peak={set(peaks)-set(pafs)} only_paf={set(pafs)-set(peaks)}\n')
            sys.exit(2)
        for s in peaks:
            if args.sample and s != args.sample:
                continue
            jobs.append((ds, s, ref_host, ref_c, genome_key, map_fn))

    if not jobs:
        sys.stderr.write('no jobs selected\n')
        sys.exit(1)

    results = []
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(run_sample, *j, allowed, maps): j for j in jobs}
        for fut in concurrent.futures.as_completed(futs):
            j = futs[fut]
            try:
                r = fut.result()
            except Exception as e:
                r = dict(dataset=j[0], sample=j[1], status=f'exception:{e}', rows=0, seconds=0, log='')
            results.append(r)
            if not r['status'].startswith('ok'):
                failures.append(r)
            print(f"[{r['dataset']}] {r['sample']} {r['status']} rows={r['rows']} {r['seconds']}s", flush=True)

    results.sort(key=lambda r: (r['dataset'], r['sample']))
    os.makedirs(os.path.dirname(args.summary), exist_ok=True)
    write_header = (args.dataset or args.sample) is not None or not os.path.exists(args.summary)
    with open(args.summary, 'w' if (args.dataset or args.sample) else 'a') as f:
        if write_header:
            f.write('dataset\tsample\tstatus\trows\tseconds\tlog\n')
        for r in results:
            f.write(f"{r['dataset']}\t{r['sample']}\t{r['status']}\t{r['rows']}\t{r['seconds']}\t{r['log']}\n")
    if failures:
        sys.stderr.write(f'{len(failures)} failure(s)\n')
        sys.exit(3)
    print(f'ALL DONE: {len(results)} samples')


if __name__ == '__main__':
    main()
