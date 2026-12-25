#!/usr/bin/env python3
"""Shared helpers for eccAnnotation pipeline."""
from __future__ import annotations

import csv
import gzip
import hashlib
import os
import re
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

CODE_ROOT = Path(__file__).resolve().parents[1]
_DEFAULT_DATA_ROOT = Path("/home/siyangming/PlanteccDNADB/eccAnnotation")
if os.environ.get("ECC_DATA_ROOT"):
    DATA_ROOT = Path(os.environ["ECC_DATA_ROOT"]).expanduser()
elif _DEFAULT_DATA_ROOT.exists():
    DATA_ROOT = _DEFAULT_DATA_ROOT
else:
    DATA_ROOT = CODE_ROOT
ROOT = DATA_ROOT  # compatibility alias
CONFIG = Path(os.environ.get("ECC_CONFIG", str(DATA_ROOT / "config")))
WORK = Path(os.environ.get("ECC_WORK_DIR", str(DATA_ROOT / "work")))
OUT = Path(os.environ.get("ECC_OUT_DIR", str(DATA_ROOT / "out")))
INPUT_DIR = Path(os.environ.get("ECC_INPUT_DIR", str(DATA_ROOT / "in" / "dedup_cross_sample")))
OLD_OUT = Path(
    os.environ.get("ECC_OLD_OUT", str(Path.home() / "_archive" / "eccAnnotation_old_20261224" / "out"))
)
REF_MAP = CONFIG / "reference_map.tsv"
ECC_ENV_DIR = Path(
    os.environ.get("ECC_ENV_DIR", str(Path.home() / "miniforge3" / "envs" / "eccAnnotation"))
)
BEDTOOLS = os.environ.get("BEDTOOLS", str(ECC_ENV_DIR / "bin" / "bedtools"))
HOMER_BIN = os.environ.get("HOMER_BIN", str(ECC_ENV_DIR / "bin" / "annotatePeaks.pl"))

VER_RE = re.compile(r"(\.\d+)+$")
ENGINES = [
    "CIRCexplorer2",
    "CircleFinder",
    "CircleSeeker",
    "FLEd",
    "Flye",
    "find_circ",
]

# Canonical annotation column layout shared by old cache / new cache / merged outputs.
HOMER_COLS = [
    "Annotation",
    "Detailed Annotation",
    "Distance to TSS",
    "Nearest PromoterID",
    "Gene Name",
    "Gene Aliases",
    "Gene Description",
    "Gene Type",
]
# Old pipeline used "Gene Alias"; keep the exact legacy spelling for column reuse.
HOMER_COLS[5] = "Gene Alias"
REPEAT_COLS = ["repeat_hit", "repeat_classes", "n_repeat_classes"]
GTF_FEATURES = [
    "exon", "noncoding_exon", "CDS", "five_prime_UTR", "three_prime_UTR",
    "start_codon", "stop_codon", "intron", "gene", "transcript", "mRNA",
    "ncRNA_gene", "ncRNA", "lnc_RNA", "tRNA", "rRNA", "snRNA", "snoRNA",
    "pre_miRNA", "SRP_RNA", "RNase_MRP_RNA", "predicted_gene", "pseudogene",
    "pseudogenic_transcript", "cDNA_match", "sequence_feature", "biological_region",
    "region", "chromosome", "scaffold", "supercontig",
]
GTF_BIOTYPES = [
    "protein_coding", "nontranslating_CDS", "pseudogene", "tRNA_pseudogene",
    "transcribed_pseudogene", "pre_miRNA", "miRNA", "lncRNA", "sense_intronic",
    "antisense_RNA", "tRNA", "rRNA", "snRNA", "snoRNA", "SRP_RNA",
    "RNase_MRP_RNA", "misc_RNA", "ribozyme", "scaRNA", "precursor_RNA", "ncRNA",
    "siRNA", "sRNA", "autocatalytically_spliced_intron", "hammerhead_ribozyme",
    "telomerase_RNA", "other",
]
GTF_COLS = (
    [f"GTF_ov_{f}_bp" for f in GTF_FEATURES]
    + ["GTF_feature_main", "GTF_feature_detail"]
    + [f"GTF_ov_bt_{b}_bp" for b in GTF_BIOTYPES]
    + ["GTF_biotype_main", "GTF_biotype_detail"]
)
ANNOTATION_COLS = HOMER_COLS + REPEAT_COLS + GTF_COLS + ["anno_status", "annotation_source"]
CACHE_COLS = HOMER_COLS + REPEAT_COLS + GTF_COLS + ["anno_status"]


def open_maybe_gz(path: str | Path, mode: str = "rt"):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def strip_version(seq: str) -> str:
    return VER_RE.sub("", seq)


def load_reference_map(path: Path = REF_MAP) -> Dict[str, dict]:
    rows: Dict[str, dict] = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rows[row["genome_key"]] = row
    return rows


def resolve_genome_key(species: str, haplotype: str, chrom: str = "") -> Optional[str]:
    hap = (haplotype or "NA").strip()
    if hap in ("", ".", "None", "none"):
        hap = "NA"

    if species == "Tragopogon porrifolius":
        if hap in ("hap1", "hap2"):
            return f"Tragopogon_porrifolius_{hap}"
        return None

    if species == "Amaranthus palmeri":
        if hap in ("hap1", "hap2"):
            return f"Amaranthus_palmeri_{hap}"
        # haplotype NA + chromosome style 1A/2A → hap1
        if re.fullmatch(r"\d+A", chrom or "") or chrom == "A":
            return "Amaranthus_palmeri_hap1"
        return "Amaranthus_palmeri_hap1"

    key = species.replace(" ", "_")
    return key


def load_chrom_map(path: Optional[str], root: Path = ROOT) -> Dict[str, str]:
    """Load result_chrom -> ann_chrom map (and identity rows)."""
    if not path:
        return {}
    p = Path(path)
    if not p.is_absolute():
        p = root / path
    mapping: Dict[str, str] = {}
    with open(p) as fh:
        header = None
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None and parts[0] in ("result_chrom", "chrom", "from"):
                header = parts
                continue
            if len(parts) < 2:
                continue
            a, b = parts[0], parts[1]
            mapping[a] = b
            # also keep identity
            mapping.setdefault(b, b)
    return mapping


def invert_chrom_map(mapping: Dict[str, str]) -> Dict[str, str]:
    """ann_chrom -> result_chrom (first wins)."""
    inv: Dict[str, str] = {}
    for src, dst in mapping.items():
        if src == dst:
            continue
        inv.setdefault(dst, src)
    return inv


def locus_uid(chrom: str, start: str | int, end: str | int, strand: str = ".") -> str:
    raw = f"{chrom}:{start}-{end}:{strand}"
    return hashlib.md5(raw.encode()).hexdigest()[:16]


def parse_organelle_chroms(spec: str) -> set:
    if not spec or not str(spec).strip():
        return set()
    return {x.strip() for x in str(spec).split(",") if x.strip()}


def fasta_seqids(path: str | Path, limit: Optional[int] = None) -> List[str]:
    ids: List[str] = []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
                if limit is not None and len(ids) >= limit:
                    break
    return ids


def gff_seqids(path: str | Path, limit: Optional[int] = None) -> List[str]:
    ids: List[str] = []
    seen = set()
    with open_maybe_gz(path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            chrom = line.split("\t", 1)[0]
            if chrom not in seen:
                seen.add(chrom)
                ids.append(chrom)
                if limit is not None and len(ids) >= limit:
                    break
    return ids


# chrom:start-end or chrom:start-end:strand or chrom:start-end(+)/(-)
_REGION_RE = re.compile(
    r"^(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+)"
    r"(?::(?P<strand1>[+-])|\((?P<strand2>[+-])\))?$"
)


def parse_region_token(token: str) -> Optional[Tuple[str, int, int, str]]:
    """Parse one region token into (chrom, start, end, strand)."""
    tok = (token or "").strip()
    if not tok or tok in ("NA", ".", "None"):
        return None
    m = _REGION_RE.match(tok)
    if not m:
        return None
    chrom = m.group("chrom")
    start = int(m.group("start"))
    end = int(m.group("end"))
    strand = m.group("strand1") or m.group("strand2") or "."
    if end <= start:
        return None
    return chrom, start, end, strand


def split_region_string(text: str) -> List[str]:
    """Split Regions/regions/contig_loci on ; | or ,."""
    if not text or text in ("NA", ".", "None"):
        return []
    parts = re.split(r"[;|,]", text)
    return [p.strip() for p in parts if p.strip()]


def parse_regions_field(text: str) -> List[Tuple[str, int, int, str]]:
    out: List[Tuple[str, int, int, str]] = []
    for tok in split_region_string(text):
        parsed = parse_region_token(tok)
        if parsed:
            out.append(parsed)
    return out


def ensure_dirs():
    for d in (
        WORK / "beds",
        WORK / "segments",
        WORK / "refs",
        WORK / "organelle",
        WORK / "invalid",
        WORK / "homer",
        WORK / "repeats",
        WORK / "smoke",
        OUT,
    ):
        d.mkdir(parents=True, exist_ok=True)
