# FLED 1.7.0 `import os` fix

Upstream `quay.io/bioinfortools/fled:1.7.0` is missing `import os` in
`longreadscircDNAdetection.py`, causing `NameError` on `default=os.getcwd()`.

The Apptainer cache image `quay.io-bioinfortools-fled-1.7.0.img` was rebuilt
from this patched file (see also `fled-1.7.0-osfix.sif`). Original backed up as
`quay.io-bioinfortools-fled-1.7.0.img.bak-osbug`.
