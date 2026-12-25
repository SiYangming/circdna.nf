#!/usr/bin/env python3
import os
import shutil


def make_ref(src, out, rename_map):
    os.makedirs(os.path.dirname(out), exist_ok=True)
    tmp = out + '.tmp'
    with open(src, 'rb') as fi, open(tmp, 'wb') as fo:
        for line in fi:
            if line.startswith(b'>'):
                raw = line[1:].strip().split()[0].decode()
                new = rename_map.get(raw, raw)
                fo.write(b'>' + new.encode() + b'\n')
            else:
                fo.write(line)
    os.replace(tmp, out)
    with open(out, 'rb') as f, open(out + '.fai', 'w') as ff:
        cur = None
        length = 0
        offset = 0
        lb = None
        lw = None
        for line in f:
            if line.startswith(b'>'):
                if cur is not None:
                    ff.write(f'{cur}\t{length}\t{offset}\t{lb}\t{lw}\n')
                cur = line[1:].strip().split()[0].decode()
                offset = f.tell()
                length = 0
                lb = None
                lw = None
            else:
                L = len(line.rstrip(b'\n'))
                if lb is None:
                    lb = L
                    lw = len(line)
                length += L
        if cur is not None:
            ff.write(f'{cur}\t{length}\t{offset}\t{lb}\t{lw}\n')


home = os.path.expanduser('~/')
# Alopecurus: Chr1-7 -> CM054057-63
al_src = os.path.join(home, 'PublicDB/reference/Alopecurus_myosuroides/Alopecurus_myosuroides_v1/Alopecurus_myosuroides_v01.fasta')
al_out = os.path.join(home, 'PublicDB/reference/Alopecurus_myosuroides/Alopecurus_myosuroides_CM.fasta')
al_map = {f'Chr{i}': f'CM{54056+i:06d}' for i in range(1, 8)}
al_map['Chr0'] = 'Chr0'
make_ref(al_src, al_out, al_map)
print('alopecurus done')

# Nicotiana: reverse map preferring non-identity result_chrom
rev = {}
map_path = os.path.join(home, 'PlanteccDNADB/eccDatabase/config/Nicotiana_benthamiana.tsv')
with open(map_path) as f:
    for l in f:
        if l.startswith('#') or l.startswith('result_chrom'):
            continue
        a = l.rstrip('\n').split('\t')
        if len(a) < 2:
            continue
        res, ann = a[0], a[1]
        if ann not in rev or (rev[ann] == ann and res != ann):
            rev[ann] = res
print('nicotiana reverse entries', len(rev), rev.get('Chr1'), rev.get('HiC_scaffold_100'))
ni_src = os.path.join(home, 'PublicDB/reference/Nicotiana_benthamiana/Nicotiana_benthamiana_NbKLAB/Nb_KLAB_exceptN.fasta')
ni_out = os.path.join(home, 'PublicDB/reference/Nicotiana_benthamiana/Nicotiana_benthamiana_NbKLAB_CM/Nicotiana_benthamiana_CM.fasta')
make_ref(ni_src, ni_out, rev)
print('nicotiana done')
