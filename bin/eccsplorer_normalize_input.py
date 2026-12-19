#!/usr/bin/env python3
"""Aggregate ECCsplorer per-candidate per-base coverage profiles into the
region-coverage table expected by normalize.R (--mode region), and resolve the
TR/CO mapped-base counts from samtools stats files.

Input coverage TSVs (one per candidate, from coverage_profile.py) contain
per-base rows with the columns:
    chr  start  end  pos  TR_all  TR_SR  TR_DR  [CO_all ...]

For each candidate we take the mean coverage over all positions and emit one
row with the columns expected by normalize.R:
    chr  start  end  TR.all  TR.SR  TR.DR  CO.all  CO.SR  CO.DR
Missing columns are written as NA.

Also writes the mapped-base string ("TR_BASES" or "TR_BASES,CO_BASES") to
--mapped-bases-out so normalize.R gets real mapped base counts.
"""
import argparse
import os
import re
import sys

COLS = ["TR.all", "TR.SR", "TR.DR", "CO.all", "CO.SR", "CO.DR"]


def parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument('--coverage', nargs='+', required=True, help='per-candidate *_coverage.tsv files')
    ap.add_argument('--stats', nargs='*', default=[], help='samtools stats files (TR and CO)')
    ap.add_argument('--sample-id', required=True, help='treatment sample id (e.g. ecc-dt4-L2)')
    ap.add_argument('--pair', default='', help='pair id shared by treatment and control (e.g. L2)')
    ap.add_argument('--out', required=True, help='combined region-coverage TSV')
    ap.add_argument('--mapped-bases-out', required=True, help='file to write TR[,CO] mapped bases')
    return ap.parse_args()


def aggregate_candidate(path):
    """Return (chr, start, end, {col: mean}) for one per-base coverage TSV."""
    with open(path) as fh:
        lines = [ln.rstrip('\n') for ln in fh if ln.strip()]
    if len(lines) < 2:
        sys.stderr.write('[eccsplorer_normalize_input] WARNING: empty coverage file %s\n' % path)
        return None
    header = lines[0].split('\t')
    idx_by_name = {}
    for i, name in enumerate(header):
        idx_by_name[name.replace('_', '.')] = i
    # fallback for headerless files: chr start end pos TR_all TR_SR TR_DR [CO_all]
    if 'TR.all' not in idx_by_name:
        fixed = ['chr', 'start', 'end', 'pos', 'TR.all', 'TR.SR', 'TR.DR', 'CO.all']
        idx_by_name = {name: i for i, name in enumerate(fixed) if i < len(header)}
    sums = {c: 0.0 for c in COLS}
    counts = {c: 0 for c in COLS}
    first = None
    for ln in lines[1:]:
        parts = ln.split('\t')
        if len(parts) < 3:
            continue
        if first is None:
            first = parts[:3]
        for c in COLS:
            i = idx_by_name.get(c)
            if i is None or i >= len(parts):
                continue
            try:
                v = float(parts[i])
            except ValueError:
                continue
            sums[c] += v
            counts[c] += 1
    if first is None:
        return None
    means = {}
    for c in COLS:
        means[c] = (sums[c] / counts[c]) if counts[c] else None
    return first[0], first[1], first[2], means


def fmt(v):
    if v is None:
        return 'NA'
    return ('%.6f' % v).rstrip('0').rstrip('.') if v != int(v) else str(int(v))


def find_mapped_bases(path):
    rx = re.compile(r'bases mapped \(cigar\):\s*(\d+)')
    with open(path) as fh:
        for line in fh:
            m = rx.search(line)
            if m:
                return int(m.group(1))
    return None


def pick_stats(stats, sample_id, pair):
    by_stem = {}
    for p in stats or []:
        stem = os.path.basename(p)
        if stem.endswith('.stats'):
            stem = stem[:-len('.stats')]
        by_stem[stem] = p
    tr = by_stem.get(sample_id)
    co = None
    if pair:
        cand = [s for s in by_stem if s != sample_id and
                (s.endswith('-' + pair) or s.endswith('_' + pair) or s == pair)]
        if cand:
            co = by_stem[sorted(cand)[0]]
    if tr is None and len(by_stem) == 1:
        tr = list(by_stem.values())[0]
    if co is None and len(by_stem) == 2 and tr is not None:
        others = [p for k, p in by_stem.items() if p != tr]
        if others:
            co = others[0]
    return tr, co


def main():
    args = parse_args()
    rows = []
    for path in args.coverage:
        res = aggregate_candidate(path)
        if res is not None:
            rows.append(res)
    rows.sort(key=lambda r: (r[0], int(r[1]) if r[1].isdigit() else 0))

    with open(args.out, 'wt') as fout:
        fout.write('\t'.join(['chr', 'start', 'end'] + COLS) + '\n')
        for chrom, start, end, means in rows:
            fout.write('\t'.join([chrom, start, end] + [fmt(means[c]) for c in COLS]) + '\n')
    sys.stderr.write('[eccsplorer_normalize_input] %d candidate region(s) -> %s\n'
                     % (len(rows), args.out))

    tr_stats, co_stats = pick_stats(args.stats, args.sample_id, args.pair)
    tr_bases = find_mapped_bases(tr_stats) if tr_stats else None
    co_bases = find_mapped_bases(co_stats) if co_stats else None
    if tr_bases is None:
        sys.stderr.write('[eccsplorer_normalize_input] WARNING: TR stats not found/parsable '
                         '(sample-id=%s), falling back to 1000000\n' % args.sample_id)
        tr_bases = 1000000
    if co_bases is None:
        sys.stderr.write('[eccsplorer_normalize_input] NOTE: no CO mapped bases found '
                         '(sample-id=%s, pair=%s); CO will not be RPM-normalized\n'
                         % (args.sample_id, args.pair))
        mb = str(tr_bases)
    else:
        mb = '%d,%d' % (tr_bases, co_bases)
    with open(args.mapped_bases_out, 'wt') as fh:
        fh.write(mb)
    sys.stderr.write('[eccsplorer_normalize_input] TR stats=%s (%s), CO stats=%s (%s) -> mapped_bases=%s\n'
                     % (tr_stats, tr_bases, co_stats, co_bases, mb))


if __name__ == '__main__':
    main()
