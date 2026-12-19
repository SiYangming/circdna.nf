#!/usr/bin/env python3
"""Patch AmpliconSuite-pipeline (installed in the container) so that it accepts
custom (non human/mouse) reference names such as Amaranthus_palmeri_hap1.

Run inside the AMPLICONSUITE container with CWD = task work dir.

Usage: python3 patch_aa_custom_ref.py --ref <ref_name>

What it does (all inside the task work dir, never modifies the container image):
  1. copies the installed `paalib` package to ./paalib and patches:
     - paalib/argument_parser.py: drops the `choices=[...]` whitelist on `--ref`
     - paalib/check_reference.py: removes the human chromosome-name filter so that
       plant contig names (1A..17A, CM1220xx ...) are matched against the .fai
  2. copies AmpliconSuite-pipeline.py to ./AmpliconSuite-pipeline.py and patches:
     - refFnames: additionally scans every ref name given in AA_CUSTOM_REFS
       (comma separated env var, set by the module from --reference_build)
     - get_ref_centromeres(): for custom refs read <ref>_centromere.bed, and
       tolerate a missing/empty centromere file
  3. prints `PATCH_OK` and the patched script path.
"""

import argparse
import os
import re
import shutil
import sys


def must_replace(text, old, new, what):
    if old not in text:
        raise SystemExit(f"[patch_aa_custom_ref] pattern not found for {what}: {old[:80]!r}")
    return text.replace(old, new, 1)


def patch_argument_parser(path):
    s = open(path).read()
    key = 'add_argument("--ref"'
    i = s.find(key)
    if i < 0:
        raise SystemExit("[patch_aa_custom_ref] --ref argument not found in argument_parser.py")
    j = s.find("choices=[", i)
    if 0 <= j < i + 600:
        k = s.find("],", j)
        if k < 0:
            raise SystemExit("[patch_aa_custom_ref] cannot find end of choices list")
        s = s[:j] + s[k + 2:]
    open(path, "w").write(s)


def patch_check_reference(path):
    s = open(path).read()
    if "if fields[0] in chrom_range:" in s:
        s = must_replace(s, "if fields[0] in chrom_range:", "if True:  # patched: accept custom genome contig names",
                         "check_reference chrom_range filter")
    elif "if True:  # patched" not in s:
        raise SystemExit("[patch_aa_custom_ref] chrom_range filter not found in check_reference.py")
    open(path, "w").write(s)


def _relax_choices(path, patterns):
    s = open(path).read()
    changed = False
    for old in patterns:
        if old in s:
            s = s.replace(old, "")
            changed = True
    if changed:
        open(path, "w").write(s)
        print("[patch_aa_custom_ref] relaxed --ref choices in", path)
    return changed


def patch_container_whitelists(workdir):
    """Copy AA/AC scripts into the task work dir and relax their --ref choices.

    The container filesystem may be read-only, so instead of editing
    site-packages we stage patched copies under the task work dir and write
    aa_src_override.txt / ac_src_override.txt (the module points AA_SRC /
    AC_SRC env vars at them before running AmpliconSuite-pipeline.py).
    """
    import ampliconarchitectlib
    aa_src = os.environ.get("AA_SRC") or os.path.dirname(ampliconarchitectlib.__file__)
    aa_dst = os.path.join(workdir, "aa_src_patched")
    if os.path.isdir(aa_dst):
        shutil.rmtree(aa_dst)
    shutil.copytree(aa_src, aa_dst, ignore=shutil.ignore_patterns("__pycache__"))
    old_aa = ', choices=["hg19", "GRCh37", "GRCh38", "GRCh38_viral", "mm10", "GRCm38"]'
    for name in ("AmpliconArchitect.py", "amplified_intervals.py"):
        _relax_choices(os.path.join(aa_dst, name), [old_aa])
    with open(os.path.join(workdir, "aa_src_override.txt"), "w") as fh:
        fh.write(aa_dst)

    ac_src = os.environ.get("AC_SRC")
    if not ac_src:
        w = shutil.which("amplicon_classifier.py")
        ac_src = os.path.dirname(w) if w else None
    if ac_src and os.path.isdir(ac_src):
        ac_dst = os.path.join(workdir, "ac_src_patched")
        if os.path.isdir(ac_dst):
            shutil.rmtree(ac_dst)
        os.makedirs(ac_dst)
        for entry in os.listdir(ac_src):
            srcp = os.path.join(ac_src, entry)
            dstp = os.path.join(ac_dst, entry)
            try:
                os.symlink(srcp, dstp)
            except OSError:
                pass
        ac_patterns = [
            'choices=["hg19", "GRCh37", "hg38", "GRCh38", "GRCh38_viral", "mm10", "GRCm38"]',
            'choices=["hg19", "GRCh37", "GRCh38", "GRCh38_viral", "mm10"]',
        ]
        for name in ("amplicon_classifier.py", "make_results_table.py"):
            srcp = os.path.join(ac_src, name)
            if not os.path.isfile(srcp):
                continue
            dstp = os.path.join(ac_dst, name)
            if os.path.lexists(dstp):
                os.remove(dstp)
            s = open(srcp).read()
            for pat in ac_patterns:
                s = s.replace(pat, "")
            with open(dstp, "w") as fh:
                fh.write(s)
            os.chmod(dstp, 0o755)
            print("[patch_aa_custom_ref] staged patched", name, "->", dstp)
        with open(os.path.join(workdir, "ac_src_override.txt"), "w") as fh:
            fh.write(ac_dst)


def patch_cnv_plots(path):
    """Tolerate an empty custom <ref>_centromere.bed (pandas EmptyDataError)."""
    s = open(path).read()
    old = ("    if os.path.exists(file_path):\n"
           "        centromeres_raw = pd.read_csv(file_path, sep='\\t', header=None)\n")
    new = ("    if os.path.exists(file_path):\n"
           "        try:\n"
           "            centromeres_raw = pd.read_csv(file_path, sep='\\t', header=None)\n"
           "        except pd.errors.EmptyDataError:  # patched: empty custom centromere bed\n"
           "            return None\n")
    if old in s:
        s = s.replace(old, new, 1)
    elif "patched: empty custom centromere bed" not in s:
        raise SystemExit("[patch_aa_custom_ref] load_centromere_file pattern not found in cnv_plots.py")
    open(path, "w").write(s)


def patch_asp(asp_src, dst, custom_refs):
    s = open(asp_src).read()
    # 1) refFnames: add custom refs from AA_CUSTOM_REFS
    m = re.search(r'refFnames\s*=\s*\{x:\s*None\s+for\s+x\s+in\s+\[[^\]]*\]\}', s)
    if not m:
        raise SystemExit("[patch_aa_custom_ref] refFnames definition not found in AmpliconSuite-pipeline.py")
    repl = ('refFnames = {x: None for x in ["hg19", "GRCh37", "GRCh38", "GRCh38_viral", "mm10"] '
            '+ [y.strip() for y in os.environ.get("AA_CUSTOM_REFS", "").split(",") if y.strip()]}')
    s = s[:m.start()] + repl + s[m.end():]

    # 2) get_ref_centromeres: custom refs read <ref>_centromere.bed, tolerate missing file
    marker = "def get_ref_centromeres(ref_name):\n"
    i = s.find(marker)
    if i < 0:
        raise SystemExit("[patch_aa_custom_ref] get_ref_centromeres not found")
    inject = (
        'def get_ref_centromeres(ref_name):\n'
        '    if ref_name in [y.strip() for y in os.environ.get("AA_CUSTOM_REFS", "").split(",") if y.strip()]:\n'
        '        _cd = {}\n'
        '        try:\n'
        '            with open(AA_REPO + ref_name + "/" + ref_name + "_centromere.bed") as _fh:\n'
        '                for _line in _fh:\n'
        '                    _f = _line.split()\n'
        '                    if len(_f) >= 3:\n'
        '                        _cd.setdefault(_f[0], (int(_f[1]), int(_f[2])))\n'
        '        except OSError:\n'
        '            pass\n'
        '        return _cd\n'
    )
    s = s[:i] + inject + s[i + len(marker):]

    # 3) accept an existing .csi index (large plant contigs >512Mb cannot use .bai)
    old_idx = '        baiExists = os.path.isfile(args.bam + ".bai") or os.path.isfile(bamBaiNoExt)\n'
    new_idx = ('        baiExists = os.path.isfile(args.bam + ".bai") or os.path.isfile(bamBaiNoExt) '
               'or os.path.isfile(args.bam + ".csi")\n')
    if old_idx in s:
        s = s.replace(old_idx, new_idx, 1)
    elif new_idx not in s:
        raise SystemExit("[patch_aa_custom_ref] baiExists check not found in AmpliconSuite-pipeline.py")
    open(dst, "w").write(s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    args = ap.parse_args()
    os.environ["AA_CUSTOM_REFS"] = args.ref

    import paalib
    pkg_src = os.path.dirname(paalib.__file__)
    pkg_dst = os.path.join(os.getcwd(), "paalib")
    if not os.path.exists(pkg_dst):
        shutil.copytree(pkg_src, pkg_dst)
    patch_argument_parser(os.path.join(pkg_dst, "argument_parser.py"))
    patch_check_reference(os.path.join(pkg_dst, "check_reference.py"))
    patch_cnv_plots(os.path.join(pkg_dst, "cnv_plots.py"))
    patch_container_whitelists(os.getcwd())

    asp_src = shutil.which("AmpliconSuite-pipeline.py")
    if not asp_src:
        raise SystemExit("[patch_aa_custom_ref] AmpliconSuite-pipeline.py not found on PATH")
    asp_dst = os.path.join(os.getcwd(), "AmpliconSuite-pipeline.py")
    patch_asp(asp_src, asp_dst, args.ref)
    os.chmod(asp_dst, 0o755)
    print("[patch_aa_custom_ref] PATCH_OK", asp_dst)


if __name__ == "__main__":
    main()
