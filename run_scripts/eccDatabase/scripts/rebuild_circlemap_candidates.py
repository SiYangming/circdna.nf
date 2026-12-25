#!/usr/bin/env python3
"""Rebuild Circle-Map ReadExtractor candidate BAMs for the 119 Circle-Map samples on cmnode."""
import argparse
import concurrent.futures
import csv
import hashlib
import os
import shutil
import subprocess
import threading
import time

ROOT = '/home/siyangming/PlanteccDNADB/eccDNA_results'
MANIFEST = '/home/siyangming/PlanteccDNADB/eccDatabase/config/circlemap_sample_manifest.tsv'
STAGE = os.path.join(ROOT, '_circlemap_candidates_20261219')
CMBIN = '/home/siyangming/PlanteccDNADB/eccdnaPipline/bin'
CM_IMG = '/home/siyangming/containers/circle-map.sif'
ST_IMG = '/home/siyangming/containers/samtools.sif'
SUMMARY_HEADER = ['dataset', 'sample', 'status', 'elapsed_s', 'md_bam_bytes', 'qname_bam_bytes',
                  'cand_bam_bytes', 'cand_sorted_bytes', 'cand_reads', 'sha256_cand',
                  'sha256_sorted', 'log_path', 'note']
WRITE_LOCK = threading.Lock()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def run(cmd, log):
    log.write('$ ' + ' '.join(cmd) + '\n')
    log.flush()
    p = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, text=True)
    log.write(f'# rc={p.returncode}\n')
    log.flush()
    if p.returncode != 0:
        raise RuntimeError(f'command failed rc={p.returncode}: {cmd[:4]}')


def append_summary(summary_path, row):
    with WRITE_LOCK:
        new = not os.path.exists(summary_path)
        with open(summary_path, 'a', newline='') as f:
            w = csv.DictWriter(f, fieldnames=SUMMARY_HEADER, delimiter='\t', lineterminator='\n')
            if new:
                w.writeheader()
            w.writerow(row)


def load_done(summary_path):
    done = {}
    if not os.path.exists(summary_path):
        return done
    with open(summary_path) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r.get('status') in ('ok', 'skipped_existing'):
                done[(r['dataset'], r['sample'])] = r
    return done


def process_one(row, args, summary_path):
    ds, sample = row['dataset'], row['sample']
    t0 = time.time()
    bam_dir = os.path.join(ROOT, ds, 'markduplicates', 'bam')
    input_bam = os.path.join(bam_dir, sample + '.md.bam')
    final_dir = os.path.join(ROOT, ds, 'circlemap', 'readextractor')
    os.makedirs(final_dir, exist_ok=True)
    f_qname = os.path.join(final_dir, f'{sample}.qname.sorted.circular_read_candidates.bam')
    f_sorted = os.path.join(final_dir, f'{sample}.circular_read_candidates.sorted.bam')
    f_bai = f_sorted + '.csi'
    log_dir = os.path.join(STAGE, 'logs', ds)
    os.makedirs(log_dir, exist_ok=True)
    log_path = os.path.join(log_dir, sample + '.log')
    work = os.path.join(STAGE, 'work', ds, sample)

    if not args.force and os.path.exists(f_qname) and os.path.exists(f_sorted) and os.path.exists(f_bai) \
            and os.path.getsize(f_qname) > 0 and os.path.getsize(f_sorted) > 0:
        # quick validity check
        with open(log_path, 'a') as log:
            try:
                run(['apptainer', 'exec', '--cleanenv', '--bind', final_dir + ':/out:ro', ST_IMG,
                     'samtools', 'quickcheck', '-v', f'/out/{os.path.basename(f_qname)}',
                     f'/out/{os.path.basename(f_sorted)}'], log)
                out = subprocess.run(['apptainer', 'exec', '--cleanenv', '--bind', final_dir + ':/out:ro',
                                      ST_IMG, 'samtools', 'view', '-c', f'/out/{os.path.basename(f_sorted)}'],
                                     capture_output=True, text=True)
                nreads = int(out.stdout.strip())
                row_update = dict(dataset=ds, sample=sample, status='skipped_existing',
                                  elapsed_s=round(time.time() - t0, 1),
                                  md_bam_bytes=os.path.getsize(input_bam),
                                  qname_bam_bytes=os.path.getsize(f_qname),
                                  cand_bam_bytes=os.path.getsize(f_qname),
                                  cand_sorted_bytes=os.path.getsize(f_sorted),
                                  cand_reads=nreads,
                                  sha256_cand=sha256_file(f_qname), sha256_sorted=sha256_file(f_sorted),
                                  log_path=log_path, note='')
                append_summary(summary_path, row_update)
                return row_update
            except Exception:
                pass  # fall through to rebuild

    if os.path.exists(work):
        shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work, exist_ok=True)
    md_size = os.path.getsize(input_bam)
    try:
        with open(log_path, 'w') as log:
            log.write(f'## {ds}/{sample} workers={args.workers} threads={args.threads} mem={args.sort_mem}\n')
            # step1 qname sort: bind input dir read-only and scratch at /data
            run(['apptainer', 'exec', '--cleanenv',
                 '--bind', bam_dir + ':/in:ro', '--bind', work + ':/data', ST_IMG,
                 'samtools', 'sort', '-n', '-@', str(args.threads), '-m', args.sort_mem,
                 '-T', '/data/tmp1', '-o', '/data/qname.bam', f'/in/{sample}.md.bam'], log)
            # write qname.bam path cleanup later
            # step2 ReadExtractor
            run(['apptainer', 'exec', '--cleanenv',
                 '--bind', work + ':/data', '--bind', CMBIN + ':/cmbin:ro', CM_IMG,
                 'bash', '-c', 'export PATH=/cmbin:$PATH; cd /data && Circle-Map ReadExtractor -i qname.bam -o cand.bam'], log)
            # step3 sort + index
            run(['apptainer', 'exec', '--cleanenv', '--bind', work + ':/data', ST_IMG,
                 'samtools', 'sort', '-@', str(args.threads), '-m', args.sort_mem,
                 '-T', '/data/tmp2', '-o', '/data/cand.sorted.bam', '/data/cand.bam'], log)
            run(['apptainer', 'exec', '--cleanenv', '--bind', work + ':/data', ST_IMG,
                 'samtools', 'index', '-c', '/data/cand.sorted.bam'], log)
            # validation in work
            run(['apptainer', 'exec', '--cleanenv', '--bind', work + ':/data', ST_IMG,
                 'samtools', 'quickcheck', '-v', '/data/cand.bam', '/data/cand.sorted.bam'], log)
            c1 = subprocess.run(['apptainer', 'exec', '--cleanenv', '--bind', work + ':/data', ST_IMG,
                                 'samtools', 'view', '-c', '/data/cand.bam'], capture_output=True, text=True)
            c2 = subprocess.run(['apptainer', 'exec', '--cleanenv', '--bind', work + ':/data', ST_IMG,
                                 'samtools', 'view', '-c', '/data/cand.sorted.bam'], capture_output=True, text=True)
            n1, n2 = int(c1.stdout.strip()), int(c2.stdout.strip())
            log.write(f'cand_reads_qname={n1} cand_reads_sorted={n2}\n')
            if n1 != n2:
                raise RuntimeError(f'candidate read counts invalid: qname={n1} sorted={n2}')
            if not os.path.exists(os.path.join(work, 'cand.sorted.bam.csi')):
                raise RuntimeError('missing cand.sorted.bam.bai')
            # copy to final (atomic rename via temp name)
            tmp_q = f_qname + '.tmp'
            tmp_s = f_sorted + '.tmp'
            tmp_b = f_bai + '.tmp'
            shutil.copyfile(os.path.join(work, 'cand.bam'), tmp_q)
            shutil.copyfile(os.path.join(work, 'cand.sorted.bam'), tmp_s)
            shutil.copyfile(os.path.join(work, 'cand.sorted.bam.csi'), tmp_b)
            os.replace(tmp_q, f_qname); os.replace(tmp_s, f_sorted); os.replace(tmp_b, f_bai)
            sha_q = sha256_file(f_qname); sha_s = sha256_file(f_sorted)
        # cleanup work after success
        shutil.rmtree(work, ignore_errors=True)
        row_update = dict(dataset=ds, sample=sample, status='ok', elapsed_s=round(time.time() - t0, 1),
                          md_bam_bytes=md_size, qname_bam_bytes=os.path.getsize(f_qname),
                          cand_bam_bytes=os.path.getsize(f_qname),
                          cand_sorted_bytes=os.path.getsize(f_sorted), cand_reads=n1,
                          sha256_cand=sha_q, sha256_sorted=sha_s, log_path=log_path, note='')
        append_summary(summary_path, row_update)
        return row_update
    except Exception as e:
        with open(log_path, 'a') as log:
            log.write(f'## FAILED: {e}\n')
        row_update = dict(dataset=ds, sample=sample, status='failed', elapsed_s=round(time.time() - t0, 1),
                          md_bam_bytes=md_size, qname_bam_bytes='NA', cand_bam_bytes='NA',
                          cand_sorted_bytes='NA', cand_reads='NA', sha256_cand='NA', sha256_sorted='NA',
                          log_path=log_path, note=str(e).replace('\t', ' '))
        append_summary(summary_path, row_update)
        return row_update


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', default=MANIFEST)
    ap.add_argument('--stage', default=STAGE)
    ap.add_argument('--workers', type=int, default=3)
    ap.add_argument('--threads', type=int, default=12)
    ap.add_argument('--sort-mem', default='512M')
    ap.add_argument('--only', default='', help='comma-separated dataset/sample pairs')
    ap.add_argument('--force', action='store_true')
    args = ap.parse_args()
    os.makedirs(args.stage, exist_ok=True)
    with open(args.manifest) as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    rows.sort(key=lambda r: (r['species'], r['haplotype'], r['sample']))
    if args.only:
        wanted = set(args.only.split(','))
        rows = [r for r in rows if f"{r['dataset']}/{r['sample']}" in wanted]
    summary_path = os.path.join(args.stage, 'readextractor_summary.tsv')
    done = load_done(summary_path) if not args.force else {}
    todo = [r for r in rows if (r['dataset'], r['sample']) not in done]
    print(f'total={len(rows)} already_done={len(rows)-len(todo)} todo={len(todo)}', flush=True)
    t0 = time.time()
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(process_one, r, args, summary_path): r for r in todo}
        for i, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            r = futs[fut]
            try:
                res = fut.result()
                st = res['status']
                if st == 'failed':
                    failures.append((r['dataset'], r['sample'], res['note']))
                print(f"[{i}/{len(todo)}] {r['dataset']}/{r['sample']} {st} reads={res['cand_reads']} "
                      f"elapsed={res['elapsed_s']}s total_t={time.time()-t0:.0f}s", flush=True)
            except Exception as e:
                failures.append((r['dataset'], r['sample'], repr(e)))
                print(f"[{i}/{len(todo)}] {r['dataset']}/{r['sample']} EXC {e}", flush=True)
    print(f'DONE todo={len(todo)} failures={len(failures)} elapsed={time.time()-t0:.1f}s', flush=True)
    for f in failures[:20]:
        print('FAILED', f)


if __name__ == '__main__':
    main()
