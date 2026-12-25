#!/usr/bin/env bash
set -euo pipefail

ENV_DIR="${ECC_ENV_DIR:-${HOME}/miniforge3/envs/eccAnnotation}"
export PATH="${ENV_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${ENV_DIR}/lib:${LD_LIBRARY_PATH:-}"
PY="${ECC_PY:-${ENV_DIR}/bin/python3}"
[[ -x "${PY}" ]] || PY="$(command -v python3)"
echo "[check] env=${ENV_DIR}"
echo "[check] python=${PY}"
"${PY}" -c "import numpy; print('[check] numpy', numpy.__version__)"
test -x "${ENV_DIR}/bin/bedtools" || { echo "[check] missing bedtools in ${ENV_DIR}/bin"; exit 1; }
"${ENV_DIR}/bin/bedtools" --version | head -1
test -x "${ENV_DIR}/bin/annotatePeaks.pl" || { echo "[check] missing annotatePeaks.pl in ${ENV_DIR}/bin"; exit 1; }
"${ENV_DIR}/bin/annotatePeaks.pl" 2>&1 | head -1 || true
command -v gzip >/dev/null
command -v sort >/dev/null
echo "[check] OK"
