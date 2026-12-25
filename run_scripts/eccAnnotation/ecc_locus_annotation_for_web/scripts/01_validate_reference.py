#!/usr/bin/env python3
"""Validate config/reference_map.tsv paths and local chrom maps."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import ROOT, load_reference_map


def main() -> int:
    rows = load_reference_map()
    missing = []
    ok = 0
    for key, r in rows.items():
        for col in ("fasta", "gene_anno", "repeat_gff", "chrom_map_path"):
            p = (r.get(col) or "").strip()
            if not p or p in ("NA", "—", "-"):
                continue
            path = Path(p) if Path(p).is_absolute() else ROOT / p
            if not path.exists():
                missing.append((key, col, str(path)))
            else:
                ok += 1
        for part in (r.get("extra_annos") or "").split(";"):
            p = part.strip()
            if not p or p in ("NA", "—", "-"):
                continue
            path = Path(p) if Path(p).is_absolute() else ROOT / p
            if not path.exists():
                missing.append((key, "extra_annos", str(path)))
            else:
                ok += 1
        if r.get("run_homer") == "1" and not (r.get("gene_anno") or "").strip():
            missing.append((key, "gene_anno", "<required for HOMER>"))
    print(f"checked_ok_paths={ok}")
    if missing:
        print("MISSING:")
        for m in missing:
            print("\t".join(m))
        return 1
    print("all_required_paths_ok")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
