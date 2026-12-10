#!/usr/bin/env python
"""Anchors from unmapped BAM for find_circ (PlanteccDNADB local override).

Stock find_circ unmapped2anchors embeds the *full* read into the A-anchor
FASTQ name: ``@{qname}_A__{seq}``. SAM QNAME max is 254, so long reads
make bowtie2/find_circ fail with ``query name too long``.

This override never puts the full sequence in QNAME when ``--seqmap`` is
set (the pipeline always does):
  * A-anchor name is ``@{prefix}_A__MAP`` (short, SAM-safe);
  * B-anchor name is ``@{prefix}_B``;
  * full read sequence goes to ``prefix\\tseq`` lines in the seqmap TSV;
  * matching local ``find_circ.py --seqmap`` looks the sequence up by prefix.
"""
from __future__ import print_function

import hashlib
import multiprocessing
import random
import sys
from optparse import OptionParser

import numpy
import pysam

COMPLEMENT = {
    "a": "t", "t": "a", "c": "g", "g": "c", "k": "m", "m": "k",
    "r": "y", "y": "r", "s": "s", "w": "w", "b": "v", "v": "b",
    "h": "d", "d": "h", "n": "n",
    "A": "T", "T": "A", "C": "G", "G": "C", "K": "M", "M": "K",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "B": "V", "V": "B",
    "H": "D", "D": "H", "N": "N",
}

MAX_QNAME = 254
A_INFIX = "_A__"
HASH_LEN = 12
MAP_TOKEN = "MAP"


def complement(s):
    return "".join([COMPLEMENT[x] for x in s])


def rev_comp(seq):
    return complement(seq)[::-1]


_BASE2BITS = {"A": 0, "C": 1, "G": 2, "T": 3, "N": 0,
              "a": 0, "c": 1, "g": 2, "t": 3, "n": 0}


def encode_seq_payload(seq):
    """Legacy compact payload (kept for --seqmap-less fallback)."""
    length = len(seq)
    packed = bytearray()
    acc = 0
    nbits = 0
    for ch in seq:
        acc = (acc << 2) | _BASE2BITS.get(ch, 0)
        nbits += 2
        if nbits == 8:
            packed.append(acc & 0xFF)
            acc = 0
            nbits = 0
    if nbits:
        packed.append((acc << (8 - nbits)) & 0xFF)
    return "E.%d.%s" % (length, "".join("%02x" % b for b in packed))


def safe_prefix(qname):
    qname = qname.replace("__", "_")
    if len(qname) <= HASH_LEN:
        return qname
    return hashlib.md5(qname.encode("utf-8", "replace")).hexdigest()[:HASH_LEN]


def unique_prefix(qname, seen):
    """Stable short prefix; disambiguate rare MD5 collisions."""
    base = safe_prefix(qname)
    if base not in seen:
        seen.add(base)
        return base
    for i in range(1, 100000):
        cand = hashlib.md5(("%s#%d" % (qname, i)).encode("utf-8", "replace")).hexdigest()[:HASH_LEN]
        if cand not in seen:
            seen.add(cand)
            return cand
    raise ValueError("could not allocate unique prefix for %r" % qname)


def embed_a_name(prefix, seq):
    """Fallback when --seqmap is not used: embed seq / 2-bit payload in QNAME."""
    raw = "%s%s%s" % (prefix, A_INFIX, seq)
    if len(raw) <= MAX_QNAME:
        return raw
    payload = encode_seq_payload(seq)
    enc = "%s%s%s" % (prefix, A_INFIX, payload)
    if len(enc) > MAX_QNAME:
        room = MAX_QNAME - len(A_INFIX) - len(payload)
        if room < 4:
            raise ValueError(
                "read too long for SAM QNAME even when encoded (len=%d); "
                "pass --seqmap" % len(seq)
            )
        prefix = hashlib.md5(prefix.encode("utf-8")).hexdigest()[:room]
        enc = "%s%s%s" % (prefix, A_INFIX, payload)
    return enc


usage = """

  %prog [--seqmap out.tsv] <alignments.bam> > unmapped_anchors.qfa

Extract anchor sequences from unmapped reads. Optionally permute.
(PlanteccDNADB: use --seqmap so full read sequence is not put in QNAME.)
"""

parser = OptionParser(usage=usage)
parser.add_option("-a", "--anchor", dest="asize", type=int, default=20, help="anchor size")
parser.add_option("-q", "--minqual", dest="minqual", type=int, default=5, help="min avg. qual along both anchors (default=5)")
parser.add_option("-r", "--rev", dest="rev", type="choice", choices=["A", "B", "R", "N", "C", "P"], default="N", help="P-ermute read parts or reverse A,B,R,C,N for control")
parser.add_option("-R", "--reads", dest="reads", action="store_true", default=False, help="instead of unmapped reads from BAM, input is sites.reads from find_circ.py")
parser.add_option("-F", "--fasta", dest="fasta", action="store_true", default=False, help="instead of unmapped reads from BAM, input is FASTA file")
parser.add_option(
    "",
    "--seqmap",
    dest="seqmap",
    default=None,
    help="write prefix\\tfull_sequence TSV; A QNAME becomes prefix_A__MAP (SAM-safe)",
)
parser.add_option(
    "-t",
    "--threads",
    dest="threads",
    type=int,
    default=1,
    help="parallel worker processes for BAM input (default: 1)",
)

options, args = parser.parse_args()

perm_A = []
perm_I = []
perm_B = []
perm_burn_in = []
N_perm = 100
_seen_prefixes = set()
_seqmap_fh = open(options.seqmap, "w") if options.seqmap else None


def randomchoice(l):
    return l.pop(random.randint(0, len(l) - 1))


def passthru(x):
    return x


def reverse(x):
    return x[::-1]


funcs = {
    "A": (passthru, reverse, passthru),
    "B": (passthru, passthru, reverse),
    "R": (reverse, passthru, passthru),
    "N": (passthru, passthru, passthru),
    "P": (passthru, passthru, passthru),
    "C": (passthru, passthru, passthru),
}

read_f, A_f, B_f = funcs[options.rev]


def handle_read(read):
    if not read.is_unmapped:
        return

    seq, qual = read_f(read.seq), read_f(read.qual)

    nq = numpy.fromstring(qual, dtype=numpy.uint8) - 35
    if nq[: options.asize].mean() < options.minqual or nq[-options.asize :].mean() < options.minqual:
        return

    if options.rev == "P":
        perm_A.append((seq[: options.asize], qual[: options.asize]))
        perm_B.append((seq[-options.asize :], qual[-options.asize :]))
        perm_I.append((seq[options.asize : -options.asize :], qual[options.asize : -options.asize :]))

        if len(perm_burn_in) < N_perm:
            perm_burn_in.append(read)
            return

        A_seq, A_qual = randomchoice(perm_A)
        B_seq, B_qual = randomchoice(perm_B)
        I_seq, I_qual = randomchoice(perm_I)

        seq, qual = A_seq + I_seq + B_seq, A_qual + I_qual + B_qual

    if options.rev == "C":
        seq = rev_comp(seq)
        qual = reverse(qual)

    prefix = unique_prefix(read.qname, _seen_prefixes)
    if _seqmap_fh is not None:
        _seqmap_fh.write("%s\t%s\n" % (prefix, seq))
        a_name = "%s%s%s" % (prefix, A_INFIX, MAP_TOKEN)
    else:
        a_name = embed_a_name(prefix, seq)

    print("@%s" % a_name)
    print(A_f(seq[: options.asize]))
    print("+")
    print(A_f(qual[: options.asize]))

    print("@%s_B" % prefix)
    print(B_f(seq[-options.asize :]))
    print("+")
    print(B_f(qual[-options.asize :]))


def process_parallel_record(record):
    ordinal, qname, seq, qual, is_unmapped = record
    if not is_unmapped:
        return "", ""

    seq, qual = read_f(seq), read_f(qual)
    nq = numpy.fromstring(qual, dtype=numpy.uint8) - 35
    if nq[: options.asize].mean() < options.minqual or nq[-options.asize :].mean() < options.minqual:
        return "", ""

    if options.rev == "C":
        seq = rev_comp(seq)
        qual = reverse(qual)

    # Include the input ordinal so duplicate hashes across worker batches
    # cannot collide while preserving deterministic output order.
    key = "%d:%s" % (ordinal, qname)
    prefix = hashlib.md5(key.encode("utf-8", "replace")).hexdigest()[:HASH_LEN]
    if options.seqmap is not None:
        seqmap_line = "%s\t%s\n" % (prefix, seq)
        a_name = "%s%s%s" % (prefix, A_INFIX, MAP_TOKEN)
    else:
        seqmap_line = ""
        a_name = embed_a_name(prefix, seq)

    qfa_lines = [
        "@%s" % a_name,
        A_f(seq[: options.asize]),
        "+",
        A_f(qual[: options.asize]),
        "@%s_B" % prefix,
        B_f(seq[-options.asize :]),
        "+",
        B_f(qual[-options.asize :]),
    ]
    return seqmap_line, "\n".join(qfa_lines) + "\n"


def process_parallel_batch(batch):
    seqmap_parts = []
    qfa_parts = []
    for record in batch:
        seqmap_line, qfa_text = process_parallel_record(record)
        if qfa_text:
            seqmap_parts.append(seqmap_line)
            qfa_parts.append(qfa_text)
    return "".join(seqmap_parts), "".join(qfa_parts)


def parallel_bam_records(path, batch_size):
    batch = []
    ordinal = 0
    for read in pysam.Samfile(path, "rb"):
        batch.append((ordinal, read.qname, read.seq, read.qual, read.is_unmapped))
        ordinal += 1
        if len(batch) >= batch_size:
            yield batch
            batch = []
    if batch:
        yield batch


if options.reads:
    N = 0
    for line in file(args[0]):
        name, seq = line.rstrip().split("\t").replace(" ", "_")
        N += 1

        class Item(object):
            pass

        read = Item()
        read.qname = "%s_%d" % (name, N)
        read.is_unmapped = True
        read.seq = seq
        read.qual = "b" * len(seq)
        handle_read(read)

elif options.fasta:
    from sequence_data.io import fasta_chunks

    N = 0
    for name, seq in fasta_chunks(file(args[0])):
        N += 1
        name = name.replace(" ", "_")

        class Item(object):
            pass

        read = Item()
        read.qname = "%s_%d" % (name, N)
        read.is_unmapped = True
        read.seq = seq
        read.qual = "b" * len(seq)
        handle_read(read)

elif options.threads > 1 and options.rev != "P":
    pool = multiprocessing.Pool(processes=options.threads)
    try:
        for seqmap_chunk, qfa_chunk in pool.imap(
            process_parallel_batch,
            parallel_bam_records(args[0], 4000),
            chunksize=1,
        ):
            if _seqmap_fh is not None and seqmap_chunk:
                _seqmap_fh.write(seqmap_chunk)
            if qfa_chunk:
                sys.stdout.write(qfa_chunk)
    finally:
        pool.close()
        pool.join()
else:
    for read in pysam.Samfile(args[0], "rb"):
        handle_read(read)

for read in perm_burn_in:
    handle_read(read)

if _seqmap_fh is not None:
    _seqmap_fh.close()
