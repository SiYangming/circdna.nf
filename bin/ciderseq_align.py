#!/usr/bin/env python
"""CIDER-Seq2 'align' step wrapper: trim reads to the target-homologous region.

Two backends are provided:
  --method blastn (default, fast): BLASTn each read against a doubled copy of
      the target genome (to allow alignments spanning the circular origin).
      All significant HSPs are merged and the read is trimmed to the covered
      query interval [min(qstart), max(qend)], which keeps tandem genome copies
      while removing non-genomic flanks/adapters.
  --method muscle: original CIDER-Seq2 MUSCLE-based end trimming (very slow on
      large target genomes such as chloroplast/mitochondrial references).

The trimmed reads ({prefix}.fa) are consumed by the downstream deconcat step.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

import ciderseq_common as common


def _muscle_align(args, settings, logger):
    from cider.align import align

    tmpdir = tempfile.mkdtemp()
    settings['outputdir'] = tmpdir
    try:
        trimmed = []
        for record in SeqIO.parse(common.open_read(args.input), 'fasta'):
            record = common.clean_id(record)
            rec, _ = align(settings, record, args.genome, logger)
            trimmed.append(rec)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    return trimmed


def _blastn_align(args, settings, logger):
    target_fa = settings['targets'][args.genome]
    tmpdir = tempfile.mkdtemp()
    try:
        records = []
        for r in SeqIO.parse(common.open_read(args.input), 'fasta'):
            records.append(common.clean_id(r))

        reads_fa = os.path.join(tmpdir, 'reads.fa')
        with open(reads_fa, 'wt') as fh:
            SeqIO.write(records, fh, 'fasta')

        # doubled target: reads crossing the circular origin (or tandem copies)
        # can still align without being cut at the linear end of the reference
        db_fa = os.path.join(tmpdir, 'target_doubled.fa')
        n_target = 0
        with open(db_fa, 'wt') as fh:
            for trec in SeqIO.parse(common.open_read(target_fa), 'fasta'):
                n_target += 1
                s = str(trec.seq)
                fh.write('>%s\n%s%s\n' % (trec.id, s, s))
        if n_target == 0:
            sys.exit('[ciderseq_align] empty align target: %s' % target_fa)

        subprocess.run(
            ['makeblastdb', '-in', db_fa, '-dbtype', 'nucl'],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        hits_tsv = os.path.join(tmpdir, 'hits.tsv')
        evalue = str(settings.get('evalue', '1e-5'))
        cmd = [
            'blastn', '-query', reads_fa, '-db', db_fa, '-out', hits_tsv,
            '-outfmt', '6 qseqid qstart qend length bitscore evalue',
            '-max_hsps', '100', '-max_target_seqs', '1',
            '-evalue', evalue,
            '-num_threads', str(max(1, args.threads)),
        ]
        logger.debug(' '.join(cmd))
        subprocess.run(cmd, check=True)

        # collect all HSPs per query
        hsp_all = {}
        with open(hits_tsv) as fh:
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if len(p) < 6:
                    continue
                qid = p[0]
                qs, qe = int(p[1]), int(p[2])
                alen = int(p[3])
                score = float(p[4])
                hsp_all.setdefault(qid, []).append((qs, qe, alen, score))

        trimmed = []
        n_trim = n_weak = n_nohit = 0
        len_before = 0
        len_after = 0
        for r in records:
            hsps = hsp_all.get(r.id)
            if not hsps:
                n_nohit += 1
                trimmed.append(SeqRecord(r.seq, id=r.id, description=''))
                len_before += len(r.seq)
                len_after += len(r.seq)
                continue
            # ignore very short spurious HSPs, unless nothing else is available
            good = [h for h in hsps if h[2] >= 40]
            if not good:
                n_weak += 1
                good = hsps
            s = min(min(h[0], h[1]) for h in good) - 1
            e = max(max(h[0], h[1]) for h in good)
            sub = r.seq[s:e]
            len_before += len(r.seq)
            if len(sub) > 0:
                n_trim += 1
                len_after += len(sub)
                trimmed.append(SeqRecord(sub, id=r.id, description=''))
            else:
                len_after += len(r.seq)
                trimmed.append(SeqRecord(r.seq, id=r.id, description=''))

        sys.stderr.write(
            '[ciderseq_align] blastn %s: reads=%d trimmed=%d weak=%d nohit=%d '
            'mean_len %.0f -> %.0f\n' % (
                args.genome, len(records), n_trim, n_weak, n_nohit,
                (len_before / len(records) if records else 0),
                (len_after / len(records) if records else 0)))
        return trimmed
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def _minimap2_align(args, settings, logger):
    target_fa = settings['targets'][args.genome]
    tmpdir = tempfile.mkdtemp()
    try:
        records = [common.clean_id(r)
                   for r in SeqIO.parse(common.open_read(args.input), 'fasta')]
        reads_fa = os.path.join(tmpdir, 'reads.fa')
        with open(reads_fa, 'wt') as fh:
            SeqIO.write(records, fh, 'fasta')

        # doubled target: keeps alignments crossing the circular origin
        db_fa = os.path.join(tmpdir, 'target_doubled.fa')
        n_target = 0
        with open(db_fa, 'wt') as fh:
            for trec in SeqIO.parse(common.open_read(target_fa), 'fasta'):
                n_target += 1
                s = str(trec.seq)
                fh.write('>%s\n%s%s\n' % (trec.id, s, s))
        if n_target == 0:
            sys.exit('[ciderseq_align] empty align target: %s' % target_fa)

        paf = os.path.join(tmpdir, 'aln.paf')
        exe = shutil.which('minimap2') or 'minimap2'
        cmd = [exe, '-x', 'map-ont', '-t', str(max(1, args.threads)),
               '-N', '100', '-o', paf, db_fa, reads_fa]
        logger.debug(' '.join(cmd))
        subprocess.run(cmd, check=True)

        hits = {}
        with open(paf) as fh:
            for line in fh:
                p = line.rstrip('\n').split('\t')
                if len(p) < 12:
                    continue
                qs, qe = int(p[2]) + 1, int(p[3])  # 1-based inclusive
                nmatch, alen = int(p[9]), int(p[10])
                hits.setdefault(p[0], []).append((qs, qe, nmatch, alen))

        min_alen = int(settings.get('min_align_len', 100))
        min_ident = float(settings.get('min_align_identity', 0.70))
        keep_unmapped = str(settings.get('keep_unmapped', False)).lower() in ('1', 'true', 'yes')
        trimmed = []
        n_trim = n_kept = n_drop = n_weak = 0
        len_before = len_after = 0
        for r in records:
            len_before += len(r.seq)
            hs = hits.get(r.id, [])
            good = [h for h in hs
                    if h[3] >= min_alen and h[3] > 0 and h[2] / float(h[3]) >= min_ident]
            if not good:
                if keep_unmapped:
                    # retain the full original read (no confident alignment to trim to)
                    n_kept += 1
                    len_after += len(r.seq)
                    trimmed.append(SeqRecord(r.seq, id=r.id, description=''))
                elif hs:
                    n_weak += 1
                else:
                    n_drop += 1
                continue
            s = max(0, min(min(h[0], h[1]) for h in good) - 1)
            e = min(len(r.seq), max(max(h[0], h[1]) for h in good))
            sub = r.seq[s:e]
            if len(sub) > 0:
                n_trim += 1
                len_after += len(sub)
                trimmed.append(SeqRecord(sub, id=r.id, description=''))
        n_out = n_trim + n_kept
        sys.stderr.write(
            '[ciderseq_align] minimap2 %s: reads=%d trimmed=%d kept_original=%d '
            'dropped_nohit=%d dropped_weak=%d mean_len %.0f -> %.0f\n' % (
                args.genome, len(records), n_trim, n_kept, n_drop, n_weak,
                (len_before / len(records) if records else 0),
                (len_after / n_out if n_out else 0)))
        return trimmed
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(description='CIDER-Seq2 align step (end trimming)')
    ap.add_argument('--config', required=True, help='ciderseq_config.json')
    ap.add_argument('--targets', required=True, help='directory containing the align target fasta files')
    ap.add_argument('--genome', required=True, help='target genome name (key of align.targets)')
    ap.add_argument('--outdir', required=True, help='output directory')
    ap.add_argument('--prefix', required=True, help='output prefix (sample.genome)')
    ap.add_argument('--method', default='minimap2', choices=['minimap2', 'blastn', 'muscle'],
                    help='trimming backend (default: minimap2)')
    ap.add_argument('--threads', type=int, default=1, help='threads for blastn fast-trim')
    ap.add_argument('input', help='input FASTA file (reads binned to --genome)')
    args = ap.parse_args()

    common.ensure_cider_importable()
    os.makedirs(args.outdir, exist_ok=True)
    logger = common.get_logger()

    cfg = common.load_config(args.config)
    settings = cfg['align']

    if args.genome not in settings.get('targets', {}):
        sys.exit('[ciderseq_align] genome %s not found in config align.targets' % args.genome)
    settings['targets'][args.genome] = common.resolve_in_dir(
        settings['targets'][args.genome], [args.targets])

    if args.method == 'muscle':
        common.rewrite_muscle(settings)
        trimmed = _muscle_align(args, settings, logger)
    elif args.method == 'blastn':
        trimmed = _blastn_align(args, settings, logger)
    else:
        trimmed = _minimap2_align(args, settings, logger)

    out = os.path.join(args.outdir, '%s.fa' % args.prefix)
    with open(out, 'wt') as fout:
        SeqIO.write(trimmed, fout, 'fasta')
    sys.stderr.write('[ciderseq_align] %s: %d trimmed read(s) -> %s\n'
                     % (args.prefix, len(trimmed), out))


if __name__ == '__main__':
    main()
