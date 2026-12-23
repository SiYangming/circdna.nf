#!/usr/bin/env python
"""CIDER-Seq2 'annotate' step wrapper: tBLASTn / BLASTx ORF annotation.

Default backend calls cider.annotate.annotate() (tblastn, query=protein DB,
subject=read) and renames the resulting JSON to {prefix}.json.

For large nuclear proteomes, annotate.method=blastx is supported: blastx
(query=read, database=protein DB) yields the same hit/strand/coordinate
information much faster than tblastn querying thousands of proteins against a
single read, and is mapped back onto the CIDER-Seq JSON schema. BLASTx
annotation can be parallelised across reads with --threads.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import uuid
from concurrent.futures import ProcessPoolExecutor

from Bio import SeqIO
from Bio.Blast import NCBIXML

import ciderseq_common as common


def _evaluate_hits(seq_len, aligns):
    """Replicate cider.annotate's per-protein HSP evaluation."""
    out = {}
    for key in sorted(aligns):
        entry = {'hsps': aligns[key]}
        minprotpos = seq_len + 99
        maxprotpos = 1
        minnucpos = -1
        maxnucpos = -1
        strand = 0
        for i in range(len(aligns[key])):
            f2_frame, f2_start, f2_end, q2_start, q2_end, _evalue = aligns[key][i]
            if f2_frame < 0 and strand == 0:
                strand = -1
            elif f2_frame > 0 and strand == 0:
                strand = 1
            elif f2_frame > 0 and strand > 0:
                pass
            elif f2_frame < 0 and strand < 0:
                pass
            else:
                strand = -99
                break
            if f2_frame < 0:
                f2_start, f2_end = f2_end, f2_start
            if q2_start < minprotpos:
                minprotpos = q2_start
                minnucpos = f2_start
            if q2_end > maxprotpos:
                maxprotpos = q2_end
                maxnucpos = f2_end

        entry['strand'] = strand
        entry['minprotpos'] = minprotpos
        entry['maxprotpos'] = maxprotpos
        if strand < 0:
            entry['minnucpos'] = maxnucpos
            if minnucpos > maxnucpos:
                entry['case'] = 'ok reverse'
                entry['maxnucpos'] = minnucpos
            else:
                entry['case'] = 'over breakpoint reverse'
                entry['maxnucpos'] = seq_len + minnucpos
        else:
            entry['minnucpos'] = minnucpos
            if minnucpos > maxnucpos:
                entry['case'] = 'over breakpoint forward'
                entry['maxnucpos'] = seq_len + maxnucpos
            else:
                entry['case'] = 'ok forward'
                entry['maxnucpos'] = maxnucpos
        out[key] = entry
    return out


def _blastx_one(payload):
    """Process-pool worker: BLASTx one read and evaluate hits."""
    rid, seq, evalue, db = payload
    tmpdir = tempfile.mkdtemp()
    try:
        base = os.path.join(tmpdir, str(uuid.uuid4()))
        in_file = base + '.in.fa'
        out_file = base + '.xml'
        with open(in_file, 'wt') as fh:
            fh.write('>%s\n' % rid)
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + '\n')
        cmd = ['blastx', '-query', in_file, '-db', db, '-evalue', evalue,
               '-outfmt', '5', '-out', out_file]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
        aligns = {}
        with open(out_file) as fh:
            for b_record in NCBIXML.parse(fh):
                for alignment in b_record.alignments:
                    pkey = alignment.hit_def.split()[0]
                    hsps = aligns.setdefault(pkey, [])
                    for hsp in alignment.hsps:
                        # blastx: query = read (nucleotide), subject = protein
                        qframe, _sframe = hsp.frame
                        hsps.append([
                            qframe,
                            hsp.query_start, hsp.query_end,
                            hsp.sbjct_start, hsp.sbjct_end,
                            hsp.expect,
                        ])
        return rid, {'length': len(seq), 'proteins': _evaluate_hits(len(seq), aligns)}
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def _annotate_blastx(settings, inputfile, logger, threads=1):
    records = []
    for record in SeqIO.parse(inputfile, 'fasta'):
        logger.debug('annotate(blastx) > ' + str(record.id))
        records.append((str(record.id), str(record.seq)))
    evalue = str(settings.get('evalue', 0.01))
    db = settings['tblastndb']
    payloads = [(rid, seq, evalue, db) for rid, seq in records]
    if threads > 1 and len(payloads) > 1:
        with ProcessPoolExecutor(max_workers=threads) as pool:
            results = list(pool.map(_blastx_one, payloads))
    else:
        results = [_blastx_one(p) for p in payloads]
    rdata = {rid: entry for rid, entry in results}
    outbase = os.path.join(settings['outputdir'],
                           os.path.splitext(os.path.basename(inputfile))[0])
    with open(outbase + '.json', 'w') as fout:
        json.dump(rdata, fout)
    return outbase


def main():
    ap = argparse.ArgumentParser(description='CIDER-Seq2 annotate step (tBLASTn/BLASTx ORF annotation)')
    ap.add_argument('--config', required=True, help='ciderseq_config.json')
    ap.add_argument('--protein_db', required=True, help='directory (or db file) of the protein database')
    ap.add_argument('--outdir', required=True, help='output directory')
    ap.add_argument('--prefix', required=True, help='output prefix (sample.genome)')
    ap.add_argument('--threads', type=int, default=1, help='parallel worker processes (blastx only)')
    ap.add_argument('input', help='input FASTA file (deconcatenated reads)')
    args = ap.parse_args()

    common.ensure_cider_importable()

    os.makedirs(args.outdir, exist_ok=True)
    logger = common.get_logger()

    cfg = common.load_config(args.config)
    settings = cfg['annotate']
    settings['outputdir'] = os.path.abspath(args.outdir)
    settings['tblastndb'] = common.resolve_in_dir(settings['tblastndb'], [args.protein_db])
    settings['tblastndb'] = common.ensure_blastdb(settings, 'tblastndb', 'prot')

    method = str(settings.get('method', 'tblastn')).lower()
    if method == 'blastx':
        base = _annotate_blastx(settings, os.path.abspath(args.input), logger, args.threads)
    else:
        from cider.annotate import annotate
        base = annotate(settings, os.path.abspath(args.input), logger)
    src = base + '.json'
    dst = os.path.join(args.outdir, '%s.json' % args.prefix)
    if not os.path.isfile(src):
        sys.exit('[ciderseq_annotate] expected output not found: %s' % src)
    if os.path.abspath(src) != os.path.abspath(dst):
        os.rename(src, dst)
    sys.stderr.write('[ciderseq_annotate] %s -> %s\n' % (args.prefix, dst))


if __name__ == '__main__':
    main()
