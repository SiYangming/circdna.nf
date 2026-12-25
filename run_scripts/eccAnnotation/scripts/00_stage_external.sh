#!/usr/bin/env bash
# Check that staged config files exist in the data root (no copying from lab65).
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
DATA_ROOT="${ECC_DATA_ROOT:-/home/siyangming/PlanteccDNADB/eccAnnotation}"
if [[ ! -d "${DATA_ROOT}" ]]; then DATA_ROOT="$(cd "${HERE}/.." && pwd)"; fi
CONFIG="${ECC_CONFIG:-${DATA_ROOT}/config}"
CHROM_MAPS="${CONFIG}/chrom_maps"

test -s "${CONFIG}/reference_map.tsv" || { echo "[00] missing ${CONFIG}/reference_map.tsv" >&2; exit 1; }
test -s "${CONFIG}/organelle_manifest.tsv" || { echo "[00] missing ${CONFIG}/organelle_manifest.tsv" >&2; exit 1; }
test -d "${CHROM_MAPS}" || { echo "[00] missing ${CHROM_MAPS}" >&2; exit 1; }
echo "[00] config OK: ${CONFIG}"
ls -1 "${CHROM_MAPS}"/*.tsv 2>/dev/null | sed 's/^/  /' || true
