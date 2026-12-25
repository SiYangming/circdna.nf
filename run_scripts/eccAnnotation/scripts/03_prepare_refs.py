#!/usr/bin/env python3
"""Prepare per-genome refs for HOMER/bedtools: unzip, chrom normalize, chrom-check."""
from __future__ import annotations

import argparse
import csv
import re
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import (
    OUT,
    ROOT,
    WORK,
    ensure_dirs,
    fasta_seqids,
    gff_seqids,
    invert_chrom_map,
    load_chrom_map,
    load_reference_map,
    open_maybe_gz,
    strip_version,
)
from merge_gene_annos import merge_annos


def parse_extra_annos(spec: str) -> list[Path]:
    paths: list[Path] = []
    for part in (spec or "").split(";"):
        p = part.strip()
        if not p or p in ("NA", "—", "-"):
            continue
        paths.append(Path(p))
    return paths


def bed_chroms(path: Path) -> set:
    chroms = set()
    if not path.exists():
        return chroms
    with open(path) as fh:
        for line in fh:
            if not line.strip():
                continue
            chroms.add(line.split("\t", 1)[0])
    return chroms


def write_plain_copy(src: Path, dst: Path, chrom_transform=None):
    """Copy/gunzip text file; optionally transform first column of non-header GFF/GTF."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    with open_maybe_gz(src) as inf, open(dst, "w") as out:
        for line in inf:
            if not line.endswith("\n"):
                line = line + "\n"
            if chrom_transform is None or line.startswith("#") or not line.strip():
                out.write(line)
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                out.write(line)
                continue
            parts[0] = chrom_transform(parts[0])
            out.write("\t".join(parts))


def rewrite_fasta_headers_v2(src: Path, dst: Path, rename: dict) -> int:
    dst.parent.mkdir(parents=True, exist_ok=True)
    n_renamed = 0
    with open_maybe_gz(src) as inf, open(dst, "w") as out:
        for line in inf:
            if line.startswith(">"):
                body = line[1:].rstrip("\n")
                name, *rest = body.split(None, 1)
                new = rename.get(name, name)
                if new != name:
                    n_renamed += 1
                if rest:
                    out.write(f">{new} {rest[0]}\n")
                else:
                    out.write(f">{new}\n")
            else:
                out.write(line)
    return n_renamed


def normalize_bed(src: Path, dst: Path, transform) -> int:
    dst.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with open(src) as inf, open(dst, "w") as out:
        for line in inf:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            old = parts[0]
            parts[0] = transform(old)
            if parts[0] != old:
                n += 1
            out.write("\t".join(parts) + "\n")
    return n


def subset_gtf_for_bed(bed_path: Path, gene_path: Path, out_path: Path, pad: int = 100000) -> int:
    """Build a +/-pad window transcript subset of a merged GTF around BED loci."""
    from collections import defaultdict
    import bisect
    windows = defaultdict(list)
    with open(bed_path) as fh:
        for line in fh:
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            try:
                s, e = int(p[1]), int(p[2])
            except ValueError:
                continue
            windows[p[0]].append((max(0, s - pad), e + pad))
    merged = {}
    for chrom, ivs in windows.items():
        ivs.sort()
        cur = []
        for s, e in ivs:
            if cur and s <= cur[-1][1]:
                cur[-1] = (cur[-1][0], max(cur[-1][1], e))
            else:
                cur.append((s, e))
        merged[chrom] = ([x[0] for x in cur], cur)

    def overlaps(chrom, s, e):
        hit = merged.get(chrom)
        if not hit:
            return False
        starts, ivs = hit
        i = bisect.bisect_right(starts, e) - 1
        if i < 0:
            return False
        return ivs[i][1] >= s

    tid_re = re.compile(r'transcript_id\s+"([^"]+)"')
    kept = set()
    with open_maybe_gz(gene_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            try:
                s, e = int(p[3]), int(p[4])
            except ValueError:
                continue
            if overlaps(p[0], s, e):
                m = tid_re.search(p[8])
                if m:
                    kept.add(m.group(1))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open_maybe_gz(gene_path) as fh, open(out_path, "w") as out:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            m = tid_re.search(line)
            if m and m.group(1) in kept:
                out.write(line if line.endswith("\n") else line + "\n")
    return len(kept)


def prepare_genome(gkey: str, row: dict, force: bool = False) -> dict:
    ref_dir = WORK / "refs" / gkey
    ref_dir.mkdir(parents=True, exist_ok=True)
    unique_bed = WORK / "beds" / f"{gkey}.bed"
    report = {
        "genome_key": gkey,
        "status": "ok",
        "fasta_out": "",
        "gene_out": "",
        "bed_out": "",
        "n_bed_chroms": 0,
        "n_fa_chroms": 0,
        "n_gene_chroms": 0,
        "n_bed_in_fa": 0,
        "n_bed_missing_fa": 0,
        "note": "",
    }

    if not unique_bed.exists():
        report["status"] = "skip_no_bed"
        report["note"] = f"missing {unique_bed}"
        return report

    chrom_fix = (row.get("chrom_fix") or "none").strip()
    gene_anno = (row.get("gene_anno") or "").strip()
    fasta = (row.get("fasta") or "").strip()
    run_homer = row.get("run_homer") == "1"

    # --- BED for HOMER (nuclear gene annotation namespace) ---
    bed_out = ref_dir / "peaks.bed"
    if chrom_fix == "strip_version":
        normalize_bed(unique_bed, bed_out, strip_version)
        bed_xform = strip_version
    else:
        # default: keep locus chrom names (Amaranthus already 1A)
        shutil.copyfile(unique_bed, bed_out)
        bed_xform = lambda x: x

    # BED for repeats (may need reverse map to FA/RM namespace)
    bed_rm = ref_dir / "peaks_for_rm.bed"
    if gkey.startswith("Amaranthus_palmeri"):
        cmap = load_chrom_map(row.get("chrom_map_path") or "")
        # map file: CM -> 1A; invert for 1A -> CM
        inv = invert_chrom_map(cmap)
        # also identity for CM already
        def to_cm(c):
            return inv.get(c, cmap.get(c, c) if c.startswith("CM") else inv.get(c, c))

        # Prefer ann(1A)->CM
        def ann_to_fa(c):
            if c in inv:
                return inv[c]
            return c

        normalize_bed(unique_bed, bed_rm, ann_to_fa)
    elif gkey == "Oryza_sativa":
        # IRGSP loci use 1..12; osa1_r7 RepeatMasker GFF uses Chr1..Chr12
        def irgsp_to_osa1_rm(c: str) -> str:
            if c.isdigit():
                return f"Chr{c}"
            return c

        normalize_bed(unique_bed, bed_rm, irgsp_to_osa1_rm)
    elif chrom_fix == "strip_version":
        normalize_bed(unique_bed, bed_rm, strip_version)
    else:
        shutil.copyfile(unique_bed, bed_rm)

    # --- HOMER input BED: prefix 'u' to purely numeric uid (HOMER peakfile bug) ---
    homer_bed = ref_dir / "peaks_homer.bed"
    n_num = 0
    with open(bed_out) as fi, open(homer_bed, "w") as fo:
        for line in fi:
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 4 and p[3].isdigit():
                p[3] = "u" + p[3]
                n_num += 1
            fo.write("\t".join(p) + "\n")
    report["note"] = (report["note"] + f"; homer_bed_numeric_prefixed={n_num}").strip("; ")

    # --- gene annotation: transcript-level raw63 GTF (primary + dedup extra layers) ---
    gene_out = ""
    if run_homer and gene_anno and gene_anno not in ("NA", "—"):
        raw63_dir = WORK / "homer_refs_raw63" / gkey
        raw63_dir.mkdir(parents=True, exist_ok=True)
        gene_path = raw63_dir / "genes.gtf"
        gene_out = str(gene_path)
        extras = parse_extra_annos(row.get("extra_annos") or "")
        missing = [p for p in extras if not p.exists()]
        if missing:
            report["status"] = "missing_extra_anno"
            report["note"] = f"missing extras: {missing}"
            return report
        chrom_xform = strip_version if chrom_fix == "strip_version" else None
        layers = [Path(gene_anno)] + extras
        stats = merge_annos(layers, gene_path, chrom_xform=chrom_xform)
        report["note"] = (
            report["note"]
            + f"; transcript_level_layers={len(layers)}; merged_exons="
            + ",".join(str(v) for v in stats.values())
        ).strip("; ")
        # keep work/refs/{key}/genes.gtf as symlink to raw63 GTF
        link = ref_dir / "genes.gtf"
        if gkey == "Helianthus_annuus":
            subset = raw63_dir / "genes_subset_pm100kb.gtf"
            n_tx = subset_gtf_for_bed(unique_bed, gene_path, subset, pad=100000)
            report["note"] = (report["note"] + f"; helianthus_subset_tx={n_tx}").strip("; ")
            gene_path = subset
            gene_out = str(subset)
        if link.exists() or link.is_symlink():
            link.unlink()
        try:
            link.symlink_to(gene_path.resolve())
        except OSError:
            shutil.copyfile(gene_path, link)

    # --- FASTA for HOMER ---
    fa_out = ref_dir / "genome.fa"
    if run_homer and fasta:
        if fa_out.exists() and not force:
            report["note"] = (report["note"] + "; reuse_existing_fa").strip("; ")
        elif gkey == "Amaranthus_palmeri_hap1":
            cmap = load_chrom_map(row.get("chrom_map_path") or "")
            # CM -> 1A
            n = rewrite_fasta_headers_v2(Path(fasta), fa_out, cmap)
            report["note"] = (report["note"] + f"; renamed_fa_headers={n}").strip("; ")
        elif chrom_fix == "strip_version":
            # FA already without version; just decompress/copy
            rewrite_fasta_headers_v2(Path(fasta), fa_out, {})
        else:
            # If already plain uncompressed and names match, symlink when possible
            src = Path(fasta)
            if src.suffix == ".gz" or str(src).endswith(".fa.gz") or str(src).endswith(".dna.fa.gz"):
                rewrite_fasta_headers_v2(src, fa_out, {})
            else:
                # prefer symlink to avoid huge copies
                if fa_out.exists() or fa_out.is_symlink():
                    fa_out.unlink()
                try:
                    fa_out.symlink_to(src.resolve())
                except OSError:
                    shutil.copyfile(src, fa_out)

    report["fasta_out"] = str(fa_out) if fa_out.exists() else ""
    report["gene_out"] = gene_out
    report["bed_out"] = str(bed_out)

    # chrom check
    bset = bed_chroms(bed_out)
    report["n_bed_chroms"] = len(bset)
    if report["fasta_out"]:
        fset = set(fasta_seqids(report["fasta_out"]))
        report["n_fa_chroms"] = len(fset)
        missing = sorted(bset - fset)
        report["n_bed_in_fa"] = len(bset & fset)
        report["n_bed_missing_fa"] = len(missing)
        if missing:
            report["note"] = (report["note"] + f"; bed_not_in_fa={missing[:10]}").strip("; ")
    if gene_out:
        gset = set(gff_seqids(gene_out, limit=50000))
        report["n_gene_chroms"] = len(gset)
        if bset:
            report["note"] = (
                report["note"] + f"; bed_gene_overlap={len(bset & gset)}"
            ).strip("; ")

    # marker
    (ref_dir / "PREPARED").write_text("ok\n")
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome-key", nargs="*", default=None)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    ensure_dirs()
    refmap = load_reference_map()
    keys = list(args.genome_key) if args.genome_key else sorted(
        {p.stem for p in (WORK / "beds").glob("*.bed")}
    )
    reports = []
    for gkey in keys:
        if gkey not in refmap:
            reports.append(
                {
                    "genome_key": gkey,
                    "status": "missing_in_map",
                    "fasta_out": "",
                    "gene_out": "",
                    "bed_out": "",
                    "n_bed_chroms": 0,
                    "n_fa_chroms": 0,
                    "n_gene_chroms": 0,
                    "n_bed_in_fa": 0,
                    "n_bed_missing_fa": 0,
                    "note": "",
                }
            )
            continue
        print(f"[02] prepare {gkey}")
        reports.append(prepare_genome(gkey, refmap[gkey], force=args.force))

    out = OUT / "chrom_check_report.tsv"
    fields = [
        "genome_key",
        "status",
        "fasta_out",
        "gene_out",
        "bed_out",
        "n_bed_chroms",
        "n_fa_chroms",
        "n_gene_chroms",
        "n_bed_in_fa",
        "n_bed_missing_fa",
        "note",
    ]
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in reports:
            w.writerow({k: r.get(k, "") for k in fields})
    print(f"[02] wrote {out}")


if __name__ == "__main__":
    main()
