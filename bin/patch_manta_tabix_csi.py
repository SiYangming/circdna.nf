#!/usr/bin/env python
"""Force Manta's tabix indexing steps to build CSI (-C) indexes.

tabix's default .tbi index cannot address positions beyond 512 Mb, so Manta's
tabix steps fail on plant genomes with chromosomes/contigs > 512 Mb
("[E::hts_idx_push] Region ... cannot be stored in a tbi index").
This script (run after configManta.py) creates a tabix wrapper that always adds
-C (CSI) and also copies the resulting .csi to .tbi so the pipeline module's
`mv ...tbi` still works.
"""
from __future__ import print_function

import os
import pickle
import stat
import sys

WRAPPER = """#!/bin/bash
/opt/conda/libexec/tabix -C "$@"
rc=$?
for a in "$@"; do
  case "$a" in
    *.gz) [ -f "$a.csi" ] && cp -f "$a.csi" "$a.tbi" ;;
  esac
done
exit $rc
"""


def main():
    p = sys.argv[1]
    wrapper = os.path.abspath("tabix_csi.sh")
    with open(wrapper, "w") as f:
        f.write(WRAPPER)
    os.chmod(wrapper, stat.S_IRWXU | stat.S_IRGRP | stat.S_IXGRP | stat.S_IROTH | stat.S_IXOTH)
    with open(p, "rb") as f:
        d = pickle.load(f)
    d["manta"]["tabixBin"] = wrapper
    with open(p, "wb") as f:
        pickle.dump(d, f, protocol=2)
    print("patched manta tabixBin -> %s (-C CSI)" % wrapper)


if __name__ == "__main__":
    main()
