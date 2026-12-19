#!/usr/bin/env python
"""CIDER-Seq2 'separate' step wrapper: BLASTn-based read binning.

Calls cider.separate.separate() per read and joins the per-read outputs into
{prefix}.{genome}.fa files (one per BLAST hit genome, 'nohit' for non-hits),
mirroring the file_summary() behaviour of ciderseq.py.

The per-read blastn calls are independent, so they are run in parallel with a
thread pool (--threads, typically set to task.cpus).  Per-read outputs already
present in --outdir (or in $CIDERSEQ_SEPARATE_REUSE, e.g. from an interrupted
run) are reused instead of being recomputed.
"""
import argparse
import glob
import os
import shutil
import sys
import threading
import time

from Bio import SeqIO

import ciderseq_common as common


def _seed_reuse_dir(outdir):
    """Copy per-read *.separate.fa from an earlier partial run into outdir."""
    reuse = os.environ.get('CIDERSEQ_SEPARATE_REUSE', '').strip()
    if not reuse or not os.path.isdir(reuse):
        return 0
    n = 0
    for src in glob.glob(os.path.join(reuse, '*.separate.fa')):
        dst = os.path.join(outdir, os.path.basename(src))
        if not os.path.exists(dst):
            shutil.copyfile(src, dst)
            n += 1
    return n


def _scan_existing(outdir):
    """Map read id -> (genome, filebase) for per-read outputs already in outdir."""
    existing = {}
    for path in glob.glob(os.path.join(outdir, '*.separate.fa')):
        stem = os.path.basename(path)[:-len('.fa')]
        if not stem.endswith('.separate'):
            continue
        id_genome = stem[:-len('.separate')]
        rid, _, genome = id_genome.rpartition('.')
        if rid and genome:
            existing[rid] = (genome, os.path.join(outdir, stem))
    return existing


def main():
    ap = argparse.ArgumentParser(description='CIDER-Seq2 separate step (BLASTn read binning)')
    ap.add_argument('--config', required=True, help='ciderseq_config.json')
    ap.add_argument('--blastdb', required=True, help='directory (or db file) of the blastn database')
    ap.add_argument('--outdir', required=True, help='output directory')
    ap.add_argument('--prefix', required=True, help='output prefix (sample id)')
    ap.add_argument('--threads', type=int, default=1, help='number of parallel blastn workers')
    ap.add_argument('--reuse', default=None, help='directory with per-read *.separate.fa from a partial run')
    ap.add_argument('input', help='input FASTQ/FASTA file')
    args = ap.parse_args()

    if args.reuse:
        os.environ.setdefault('CIDERSEQ_SEPARATE_REUSE', args.reuse)

    common.ensure_cider_importable()
    from cider.separate import separate

    os.makedirs(args.outdir, exist_ok=True)
    logger = common.get_logger()

    cfg = common.load_config(args.config)
    settings = cfg['separate']
    settings['outputdir'] = os.path.abspath(args.outdir)
    settings['blastndb'] = common.resolve_in_dir(settings['blastndb'], [args.blastdb])
    settings['blastndb'] = common.ensure_blastdb(settings, 'blastndb', 'nucl')

    seeded = _seed_reuse_dir(args.outdir)
    if seeded:
        sys.stderr.write('[ciderseq_separate] reused %d per-read output(s) from %s\n'
                         % (seeded, os.environ.get('CIDERSEQ_SEPARATE_REUSE')))
    existing = _scan_existing(args.outdir)

    results = {}   # read index -> (genome, filebase)
    todo = []      # (read index, record) still to be processed
    skipped = 0
    for idx, record in enumerate(SeqIO.parse(common.open_read(args.input), common.guess_format(args.input))):
        record = common.clean_id(record)
        hit = existing.get(str(record.id))
        if hit is not None:
            results[idx] = hit
            skipped += 1
        else:
            todo.append((idx, record))

    if skipped:
        sys.stderr.write('[ciderseq_separate] skipping %d already-processed read(s)\n' % skipped)

    if todo:
        threads = max(1, int(args.threads or 1))
        sys.stderr.write('[ciderseq_separate] processing %d read(s) with %d thread(s)\n'
                         % (len(todo), threads))
        lock = threading.Lock()
        progress = [0]
        t0 = time.time()

        def work(item):
            idx, record = item
            genome, filebase = separate(settings, record, logger)
            with lock:
                progress[0] += 1
                n = progress[0]
                if n % 50 == 0 or n == len(todo):
                    elapsed = time.time() - t0
                    rate = n / elapsed if elapsed > 0 else 0.0
                    eta = (len(todo) - n) / rate / 3600.0 if rate > 0 else 0.0
                    sys.stderr.write(
                        '[ciderseq_separate] %d/%d done (%d skipped, %.2f read/s, ETA %.1f h)\n'
                        % (n, len(todo), skipped, rate, eta))
                    sys.stderr.flush()
            return idx, genome, filebase

        if threads == 1:
            for item in todo:
                idx, genome, filebase = work(item)
                results[idx] = (genome, filebase)
        else:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=threads) as pool:
                for idx, genome, filebase in pool.map(work, todo):
                    results[idx] = (genome, filebase)

    genomes = {}   # genome -> list of per-read output file bases (input order)
    for idx in range(len(results)):
        genome, filebase = results[idx]
        genomes.setdefault(genome, []).append(filebase)

    # Join the per-read files into {prefix}.{genome}.fa (file_summary of ciderseq.py)
    for genome, bases in genomes.items():
        out = os.path.join(args.outdir, '%s.%s.fa' % (args.prefix, genome))
        with open(out, 'wt') as fout:
            for base in bases:
                fa = base + '.fa'
                if os.path.isfile(fa):
                    for r in SeqIO.parse(fa, 'fasta'):
                        SeqIO.write(r, fout, 'fasta')
                    os.remove(fa)
        sys.stderr.write('[ciderseq_separate] %s: %d read(s) -> %s\n' % (args.prefix, len(bases), out))


if __name__ == '__main__':
    main()
