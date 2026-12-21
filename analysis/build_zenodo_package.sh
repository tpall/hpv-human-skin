#!/usr/bin/env bash
# Build the Zenodo data deposit: the three supplementary data tables, a README and
# one archive of the per-library aggregated outputs of the runs the manuscript uses.
# Per-chunk folders, reports and Nextflow work directories are left out on purpose.
#
# Usage: bash analysis/build_zenodo_package.sh
# Output: analysis/zenodo/hpv_human_skin_data/ (git-ignored)
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="${ROOT}/analysis/zenodo/hpv_human_skin_data"
STAGE="${ROOT}/analysis/zenodo/stage/aggregated_outputs"
RUNS="full_v2 lesions_csc lesions_wide lesions cervix_graded"

rm -rf "${ROOT}/analysis/zenodo"
mkdir -p "${OUT}" "${STAGE}"

for run in ${RUNS}; do
    src="${ROOT}/results_${run}/aggregated"
    [[ -d "${src}" ]] || { echo "missing ${src}" >&2; exit 1; }
    mkdir -p "${STAGE}/${run}"
    rsync -a --exclude '.DS_Store' "${src}/" "${STAGE}/${run}/"
    echo "${run}: $(find "${STAGE}/${run}" -type f | wc -l | tr -d ' ') files"
done

COPYFILE_DISABLE=1 tar -czf "${OUT}/aggregated_outputs.tar.gz" \
    -C "${ROOT}/analysis/zenodo/stage" aggregated_outputs
cp "${ROOT}"/analysis/data/supplementary_data_*.tsv "${OUT}/"
cp "${ROOT}/analysis/zenodo_README.md" "${OUT}/README.md"
rm -rf "${ROOT}/analysis/zenodo/stage"

( cd "${OUT}" && shasum -a 256 aggregated_outputs.tar.gz supplementary_data_*.tsv > SHA256SUMS )
ls -lh "${OUT}"
