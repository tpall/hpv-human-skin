#!/usr/bin/env bash
# Unpack the per-library workflow outputs into analysis/data/aggregated_outputs/.
#
# The archive is part of the data deposit (https://doi.org/10.5281/zenodo.25490192).
# A locally built copy (analysis/build_zenodo_package.sh) is used when present;
# otherwise the archive is downloaded from Zenodo.
#
# Usage: bash analysis/get_aggregated_outputs.sh [archive.tar.gz]
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DEST="${ROOT}/analysis/data"
LOCAL="${ROOT}/analysis/zenodo/hpv_human_skin_data/aggregated_outputs.tar.gz"
URL="https://zenodo.org/records/25490192/files/aggregated_outputs.tar.gz"
ARCHIVE="${1:-}"

if [[ -z "${ARCHIVE}" ]]; then
    if [[ -f "${LOCAL}" ]]; then
        ARCHIVE="${LOCAL}"
    else
        ARCHIVE="${DEST}/aggregated_outputs.tar.gz"
        [[ -f "${ARCHIVE}" ]] || curl -fL --retry 3 -o "${ARCHIVE}" "${URL}"
    fi
fi

rm -rf "${DEST}/aggregated_outputs"
tar -xzf "${ARCHIVE}" -C "${DEST}"
for run in "${DEST}"/aggregated_outputs/*/; do
    echo "$(basename "${run}"): $(find "${run}" -type f | wc -l | tr -d ' ') files"
done
