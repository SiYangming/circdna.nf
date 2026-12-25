#!/usr/bin/env bash
# 检查 web 版 ecc_locus_annotation 流程运行环境与最小输入配置
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "${ROOT}"
if [[ -n "${HOMER_ENV:-}" && -d "${HOMER_ENV}" ]]; then
  export PATH="${HOMER_ENV}/bin:${PATH:-}"
  export LD_LIBRARY_PATH="${HOMER_ENV}/lib:${LD_LIBRARY_PATH:-}"
fi

ok=1
need_cmd() {
  if command -v "$1" >/dev/null 2>&1; then
    echo "[ok] $1 -> $(command -v "$1")"
  else
    echo "[MISSING] $1${2:+ ($2)}" >&2
    ok=0
  fi
}

echo "== 检查外部工具 =="
BEDTOOLS="${BEDTOOLS:-bedtools}"
if command -v "${BEDTOOLS}" >/dev/null 2>&1; then
  echo "[ok] bedtools -> $(command -v "${BEDTOOLS}")"
else
  echo "[MISSING] bedtools（可设置 BEDTOOLS=/path/to/bedtools）" >&2
  ok=0
fi
need_cmd annotatePeaks.pl "HOMER；需在 PATH 中，或 export HOMER_ENV=/path/to/homer 后重试"
need_cmd python3
need_cmd gzip
need_cmd zcat

echo "== 检查 Python 依赖 =="
if python3 - <<'PY'
try:
    import numpy
    print("[ok] python3 numpy", numpy.__version__)
except Exception as e:
    print("[MISSING] python3 numpy:", e)
    raise SystemExit(1)
PY
then :; else ok=0; fi

echo "== 检查最小输入/配置 =="
if [[ -s "config/reference_map.tsv" ]]; then
  echo "[ok] config/reference_map.tsv"
else
  echo "[MISSING] config/reference_map.tsv（可从 config/reference_map.template.tsv 复制修改）" >&2
  ok=0
fi
if [[ -d "inputs/engine_tables" ]]; then
  echo "[ok] inputs/engine_tables/"
else
  echo "[WARN] inputs/engine_tables/ 不存在；请放入 {ENGINE}.tsv.gz 或用 ECC_INPUT_DIR / --input-dir 指定" >&2
fi

if [[ "${ok}" != "1" ]]; then
  echo "环境检查未通过。" >&2
  exit 1
fi
echo "环境检查通过。"
