#!/usr/bin/env bash
# Copy the workflow-derived tables that the analysis reads into analysis/data/.
#
# The analysis scripts read only analysis/data/ (and the per-library outputs,
# see get_aggregated_outputs.sh), so that the analysis can be repeated without
# the workflow result directories. Run this after any step that rewrites one of
# the sources below; bin/rebuild_reframe_fixed.sh calls it.
#
# Usage: bash analysis/freeze_inputs.sh           copy
#        bash analysis/freeze_inputs.sh --check   report differences, copy nothing
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${ROOT}"
DATA=analysis/data
MODE="${1:-copy}"
TMP="$(mktemp -d)"
trap 'rm -rf "${TMP}"' EXIT
status=0

# source -> name in analysis/data
PAIRS="
results_reframe_fixed/hpv_rpm_per_sample.tsv:hpv_rpm_per_sample.tsv
results_reframe_fixed/type_catalogue_by_tier.tsv:type_catalogue_by_tier.tsv
results_reframe_fixed/library_chemistry.tsv:library_chemistry.tsv
results_reframe_fixed/library_selection.tsv:library_selection.tsv
results_reframe_nooverride/hpv_rpm_per_sample.tsv:hpv_rpm_per_sample_nooverride.tsv
results_full_v2/metadata/samplesheet_enriched.csv:samplesheet_enriched.csv
results_full_v2/metadata/cell_line_flags_curated.tsv:cell_line_flags_curated.tsv
results_full_v2/metadata/hpv_status.tsv:hpv_status.tsv
results_e1e2/e1e2_by_library.tsv:e1e2_by_library.tsv
results_e1e2/e1e2_by_tier.tsv:e1e2_by_tier.tsv
results_e1e2/e1e2_discordant.tsv:e1e2_discordant.tsv
results_cervix_graded_e1e2/e1e2_by_library.tsv:cervix_graded_e1e2_by_library.tsv
results_cervix_graded_e1e2/e1e2_by_tier.tsv:cervix_graded_e1e2_by_tier.tsv
results_junction/junction_summary.tsv:junction_summary.tsv
"

put() {  # put <file> <name>
    if [[ "${MODE}" == "--check" ]]; then
        if cmp -s "$1" "${DATA}/$2"; then echo "same     $2"; else echo "DIFFERS  $2"; status=1; fi
    else
        cp "$1" "${DATA}/$2"; echo "froze    $2"
    fi
}

for p in ${PAIRS}; do
    src="${p%%:*}"; name="${p##*:}"
    [[ -f "${src}" ]] || { echo "missing source ${src}" >&2; exit 1; }
    put "${src}" "${name}"
done

# Libraries for which fastp wrote a report, i.e. that were downloaded.
find results_full_v2/chunks -name '*_fastp.json' -exec basename {} _fastp.json \; \
    | LC_ALL=C sort -u > "${TMP}/fastp_report_ids.txt"
put "${TMP}/fastp_report_ids.txt" fastp_report_ids.txt

# Run titles of the targeted lesion libraries (first occurrence of a run wins).
python3 - "${TMP}/lesion_run_titles.tsv" <<'PY'
import csv, sys
seen = {}
for d in ("results_lesions_csc", "results_lesions_wide", "results_lesions_wide2"):
    try:
        fh = open(d + "/lesions_raw.csv", newline="")
    except FileNotFoundError:
        continue
    for r in csv.DictReader(fh):
        seen.setdefault(r["srr_id"], r.get("title", ""))
with open(sys.argv[1], "w", newline="") as out:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(["srr_id", "title"])
    w.writerows(seen.items())
PY
put "${TMP}/lesion_run_titles.tsv" lesion_run_titles.tsv

exit ${status}
