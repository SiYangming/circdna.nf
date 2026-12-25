#!/usr/bin/env python3
"""Build CircleMap_qc.tsv.gz and CircleMap_candidate_bam.tsv.gz."""
import argparse, csv, gzip, os

QC_HEADER = ['dataset', 'species', 'sample', 'haplotype', 'repeats_rows', 'realign_rows',
             'merged_rows', 'removed_rows', 'repeats_empty', 'realign_empty',
             'repeats_dup_coord_extra', 'realign_dup_coord_extra', 'realign_exact_dup_rows',
             'old_repeats_rows', 'repeats_bytes', 'realign_bytes', 'candidate_reads',
             'candidate_bam_qname_bytes', 'candidate_bam_sorted_bytes', 'log_present', 'status']
CAND_HEADER = ['dataset', 'species', 'sample', 'haplotype', 'qname_bam', 'qname_bam_bytes',
               'qname_bam_sha256', 'sorted_bam', 'sorted_bam_bytes', 'sorted_bam_sha256',
               'csi', 'csi_bytes', 'candidate_reads', 'status']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--manifest', default='/home/siyangming/PlanteccDNADB/eccDatabase/config/circlemap_sample_manifest.tsv')
    ap.add_argument('--merge-summary', default='/home/siyangming/_archive/eccDatabase__archive/_circlemap_merge_20261219/merge_summary.tsv')
    ap.add_argument('--candidate-stage', default='/home/siyangming/PlanteccDNADB/eccDNA_results/_circlemap_candidates_20261219')
    ap.add_argument('--results-root', default='/home/siyangming/PlanteccDNADB/eccDNA_results')
    ap.add_argument('--out-dir', required=True)
    args = ap.parse_args()

    with open(args.manifest) as f:
        manifest = list(csv.DictReader(f, delimiter='\t'))
    manifest.sort(key=lambda r: (r['species'], r['haplotype'], r['sample']))
    with open(args.merge_summary) as f:
        msum = {(r['dataset'], r['sample']): r for r in csv.DictReader(f, delimiter='\t')}
    csum = {}
    cpath = os.path.join(args.candidate_stage, 'readextractor_summary.tsv')
    if os.path.exists(cpath):
        with open(cpath) as f:
            for r in csv.DictReader(f, delimiter='\t'):
                if r.get('status') in ('ok', 'skipped_existing'):
                    csum[(r['dataset'], r['sample'])] = r

    os.makedirs(args.out_dir, exist_ok=True)
    qc_rows = []
    cand_rows = []
    for r in manifest:
        ds, sp, s, hap = r['dataset'], r['species'], r['sample'], r['haplotype']
        m = msum[(ds, s)]
        c = csum.get((ds, s))
        old_log = os.path.join(args.results_root, ds, 'circlemap', '_tmp_rerun', 'logs', s + '.log')
        log_present = int(os.path.exists(old_log))
        final_dir = os.path.join(args.results_root, ds, 'circlemap', 'readextractor')
        fq = os.path.join(final_dir, f'{s}.qname.sorted.circular_read_candidates.bam')
        fs = os.path.join(final_dir, f'{s}.circular_read_candidates.sorted.bam')
        fc = fs + '.csi'
        if c is not None and os.path.exists(fq) and os.path.exists(fs) and os.path.exists(fc):
            cand_status = 'ok'
            q_bytes = str(os.path.getsize(fq)); s_bytes = str(os.path.getsize(fs)); c_bytes = str(os.path.getsize(fc))
            cand_reads = c['cand_reads']
            cand_rows.append([ds, sp, s, hap, fq, q_bytes, c['sha256_cand'],
                              fs, s_bytes, c['sha256_sorted'], fc, c_bytes, cand_reads, cand_status])
        else:
            cand_status = 'pending'
            q_bytes = s_bytes = c_bytes = cand_reads = 'NA'
        if cand_status == 'ok':
            status = 'empty_both' if int(m['merged_rows']) == 0 else 'ok'
        else:
            status = 'pending_candidate'
        qc_rows.append([ds, sp, s, hap, m['repeats_rows'], m['realign_rows'], m['merged_rows'],
                        m['removed_rows'], m['repeats_empty'], m['realign_empty'],
                        m['repeats_dup_coord_extra'], m['realign_dup_coord_extra'],
                        m['realign_exact_dup_rows'], m['old_repeats_rows'], m['repeats_bytes'],
                        m['realign_bytes'], cand_reads, q_bytes, s_bytes, str(log_present), status])

    with gzip.open(os.path.join(args.out_dir, 'CircleMap_qc.tsv.gz'), 'wt', compresslevel=6, newline='\n') as f:
        f.write('\t'.join(QC_HEADER) + '\n')
        for row in qc_rows:
            f.write('\t'.join(str(x) for x in row) + '\n')
    with gzip.open(os.path.join(args.out_dir, 'CircleMap_candidate_bam.tsv.gz'), 'wt', compresslevel=6, newline='\n') as f:
        f.write('\t'.join(CAND_HEADER) + '\n')
        for row in cand_rows:
            f.write('\t'.join(str(x) for x in row) + '\n')
    print(f'qc_rows={len(qc_rows)} cand_rows={len(cand_rows)} statuses=',
          {x: sum(1 for r in qc_rows if r[-1] == x) for x in set(r[-1] for r in qc_rows)})


if __name__ == '__main__':
    main()
