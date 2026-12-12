#!/usr/bin/env python3
"""Backfill the official ecc_finder ONT output layout for existing results.

Stage-A backfill (no re-alignment, no locus change):

  1. ont_merge/{s}.csv    -> 6 columns: refID, rstart, rend, read_number, repeat_unit, ecc_len
                             (repeat_unit stays "." because the historical PAF BEDs
                             were regenerated after the CSVs were produced)
  2. ont_merge/{s}.fasta  -> headers `>{refID}:{rstart}-{rend}` (sequence untouched)
  3. ont/site_bed/{s}.eccfinder_ont.bed   <- copied from intermediate ECC_FINDER_ONT_CSV_TO_BED
  4. ont/distribution/{s}.distribution.png

Existing CSV/FASTA are rewritten atomically (tmp + rename); sequence lines are
verified byte-identical before replacing the FASTA.

Usage:
    python3 devtools/backfill_ecc_finder_official_outputs.py \
        --results-root /data1/users/siyangming/PlanteccDNADB/eccDNA_results \
        --outdir /data1/users/siyangming/PlanteccDNADB/eccDNA_Database
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

CONTAINER = "quay.io/bioinfortools/ecc_finder_slim:1.0.0"
INTERMEDIATE_REL = os.path.join(
    "intermediate", "NFCORE_CIRCDNA", "CIRCDNA", "ECC_FINDER_ONT_SLIM",
    "ECC_FINDER_ONT_CSV_TO_BED")


def discover(results_root):
    out = []
    for dataset in sorted(os.listdir(results_root)):
        merge_dir = os.path.join(results_root, dataset, "ecc_finder_slim", "ont", "ont_merge")
        if not os.path.isdir(merge_dir):
            continue
        for name in sorted(os.listdir(merge_dir)):
            # skip AppleDouble / hidden files (._SRRxxxx.csv)
            if name.startswith(".") or not name.endswith(".csv"):
                continue
            out.append((dataset, name[:-4]))
    return out


def rewrite_csv(csv_path):
    """4-col -> 6-col. Returns (status, rows)."""
    with open(csv_path) as f:
        rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    if not rows:
        return "empty", 0
    if len(rows[0]) >= 6:
        return "already6", len(rows)
    out = []
    for r in rows:
        if len(r) < 4:
            raise ValueError("unexpected column count in {}: {}".format(csv_path, len(r)))
        start, end = int(r[1]), int(r[2])
        out.append([r[0], r[1], r[2], r[3], ".", str(end - start)])
    fd, tmp = tempfile.mkstemp(dir=os.path.dirname(csv_path), prefix=".csv6.", suffix=".tmp")
    with os.fdopen(fd, "w") as f:
        for r in out:
            f.write("\t".join(r) + "\n")
    os.replace(tmp, csv_path)
    return "rewritten", len(out)


def rewrite_fasta(fasta_path, csv_path):
    """Replace headers with {refID}:{rstart}-{rend}; verify sequences unchanged."""
    with open(csv_path) as f:
        rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    if not rows:
        return "empty"
    if not os.path.exists(fasta_path):
        return "no_fasta"

    index = 0
    seq_before = hashlib.md5()
    seq_after = hashlib.md5()
    fd, tmp = tempfile.mkstemp(dir=os.path.dirname(fasta_path), prefix=".fasta.", suffix=".tmp")
    with open(fasta_path) as fin, os.fdopen(fd, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                if index >= len(rows):
                    raise ValueError("FASTA has more records than CSV rows: " + fasta_path)
                r = rows[index]
                index += 1
                fout.write(">{}:{}-{}\n".format(r[0], r[1], r[2]))
            else:
                seq_before.update(line.encode())
                seq_after.update(line.encode())
                fout.write(line)
    if index != len(rows):
        os.remove(tmp)
        raise ValueError("FASTA/CSV record mismatch: {} fasta={} csv={}".format(
            fasta_path, index, len(rows)))
    if seq_before.hexdigest() != seq_after.hexdigest():
        os.remove(tmp)
        raise ValueError("sequence checksum changed unexpectedly: " + fasta_path)
    os.replace(tmp, fasta_path)
    return "rewritten"


def copy_site_bed(results_root, dataset, sample):
    src = os.path.join(results_root, dataset, INTERMEDIATE_REL,
                       sample + ".eccfinder_ont.bed")
    dst_dir = os.path.join(results_root, dataset, "ecc_finder_slim", "ont", "site_bed")
    os.makedirs(dst_dir, exist_ok=True)
    dst = os.path.join(dst_dir, sample + ".eccfinder_ont.bed")
    if not os.path.exists(src):
        return "missing_intermediate"
    tmp = dst + ".tmp"
    shutil.copyfile(src, tmp)
    os.replace(tmp, dst)
    return "copied"


PNG_CODE = r"""
import json, sys
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

pairs = json.load(open(sys.argv[1]))
for csv_path, png_path in pairs:
    try:
        df = pd.read_csv(csv_path, sep='\t', header=None)
    except pd.errors.EmptyDataError:
        df = pd.DataFrame()
    if df.empty:
        lengths = pd.Series(dtype=float)
    elif df.shape[1] >= 6:
        lengths = pd.to_numeric(df.iloc[:, 5], errors='coerce')
    else:
        lengths = (pd.to_numeric(df.iloc[:, 2], errors='coerce')
                   - pd.to_numeric(df.iloc[:, 1], errors='coerce'))
    lengths = lengths[lengths.notna() & (lengths > 0)]
    fig, ax = plt.subplots(figsize=(8, 5))
    if len(lengths):
        ax.hist(lengths, bins=50, color='steelblue', edgecolor='white')
        ax.set_xlabel('eccDNA length (bp)')
        ax.set_ylabel('count')
        ax.set_title('eccDNA size distribution (n = {})'.format(len(lengths)))
    else:
        ax.text(0.5, 0.5, 'no candidates', ha='center', va='center')
        ax.set_axis_off()
    fig.tight_layout()
    fig.savefig(png_path, dpi=150)
    plt.close(fig)
print('png written: {}'.format(len(pairs)))
"""


def pick_engine(preferred):
    """Return a usable container engine (docker/apptainer/singularity)."""
    candidates = [preferred] if preferred and preferred != "auto" else ["docker", "apptainer", "singularity"]
    for eng in candidates:
        if not shutil.which(eng):
            continue
        if eng == "docker":
            r = subprocess.run(["docker", "image", "inspect", CONTAINER],
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            if r.returncode == 0:
                return eng
            continue
        return eng
    return None


def render_pngs(pairs, host_root, engine, apptainer_image):
    if not pairs:
        return 0
    stage = tempfile.mkdtemp(prefix="eccfinder_png_", dir="/tmp")
    manifest = os.path.join(stage, "manifest.json")
    rel_pairs = [[os.path.relpath(c, host_root), os.path.relpath(p, host_root)] for c, p in pairs]
    with open(manifest, "w") as f:
        json.dump(rel_pairs, f)
    with open(os.path.join(stage, "render.py"), "w") as f:
        f.write(PNG_CODE)
    if engine == "docker":
        uid, gid = os.getuid(), os.getgid()
        cmd = ["docker", "run", "--rm",
               "-u", "{}:{}".format(uid, gid),
               "-e", "MPLCONFIGDIR=/tmp/mplconfig",
               "-v", "{}:/data".format(host_root),
               "-v", "{}:/stage".format(stage),
               "-w", "/data",
               "--entrypoint", "python", CONTAINER,
               "/stage/render.py", "/stage/manifest.json"]
    else:
        image = apptainer_image
        if not image:
            image = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                 ".apptainer-cache", "quay.io-bioinfortools-ecc_finder_slim-1.0.0.img")
        if not os.path.exists(image):
            raise SystemExit("apptainer image not found: " + image)
        cmd = [engine, "exec", "--cleanenv",
               "--env", "MPLCONFIGDIR=/tmp/mplconfig",
               "--bind", "{}:/data".format(host_root),
               "--bind", "{}:/stage".format(stage),
               "--pwd", "/data",
               image, "python", "/stage/render.py", "/stage/manifest.json"]
    subprocess.run(cmd, check=True)
    shutil.rmtree(stage)
    return len(pairs)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-root", required=True)
    ap.add_argument("--outdir", default=None, help="Where to write the manifest TSV")
    ap.add_argument("--datasets", default="", help="Comma separated dataset whitelist")
    ap.add_argument("--skip-png", action="store_true")
    ap.add_argument("--container-engine", default="auto",
                    choices=["auto", "docker", "apptainer", "singularity"],
                    help="Engine used to render distribution.png [auto]")
    ap.add_argument("--apptainer-image", default=None,
                    help="Apptainer image path (default: <repo>/.apptainer-cache/quay.io-bioinfortools-ecc_finder_slim-1.0.0.img)")
    args = ap.parse_args()

    root = os.path.abspath(args.results_root)
    whitelist = {d for d in args.datasets.split(",") if d}
    samples = [x for x in discover(root) if not whitelist or x[0] in whitelist]
    if not samples:
        sys.exit("no ecc_finder outputs found under " + root)
    print("samples: {}".format(len(samples)))

    manifest_rows = []
    png_pairs = []
    for dataset, sample in samples:
        base = os.path.join(root, dataset, "ecc_finder_slim", "ont")
        csv_path = os.path.join(base, "ont_merge", sample + ".csv")
        fasta_path = os.path.join(base, "ont_merge", sample + ".fasta")
        csv_status, n_rows = rewrite_csv(csv_path)
        fasta_status = rewrite_fasta(fasta_path, csv_path)
        bed_status = copy_site_bed(root, dataset, sample)
        png_dir = os.path.join(base, "distribution")
        os.makedirs(png_dir, exist_ok=True)
        png_path = os.path.join(png_dir, sample + ".distribution.png")
        png_pairs.append((csv_path, png_path))
        manifest_rows.append([dataset, sample, n_rows, csv_status, fasta_status, bed_status])

    n_png = 0
    if not args.skip_png:
        engine = pick_engine(args.container_engine)
        if engine is None:
            sys.exit("no usable container engine (docker image missing and apptainer/singularity not found)")
        print("container engine: {}".format(engine))
        n_png = render_pngs(png_pairs, root, engine, args.apptainer_image)

    header = ["dataset", "sample", "loci", "csv", "fasta", "site_bed"]
    for row in manifest_rows:
        print("\t".join(str(x) for x in row))
    if args.outdir:
        os.makedirs(args.outdir, exist_ok=True)
        out = os.path.join(args.outdir, "ecc_finder_official_backfill_20261212.tsv")
        with open(out, "w") as f:
            f.write("\t".join(header) + "\n")
            for row in manifest_rows:
                f.write("\t".join(str(x) for x in row) + "\n")
        print("manifest: " + out)
    print("png: {}".format(n_png))

    bad = [r for r in manifest_rows if r[3] not in ("rewritten", "already6")
           or r[4] not in ("rewritten",) or r[5] != "copied"]
    if bad:
        print("WARNING: {} sample(s) need manual review".format(len(bad)), file=sys.stderr)
        for r in bad:
            print("  " + "\t".join(str(x) for x in r), file=sys.stderr)


if __name__ == "__main__":
    main()
