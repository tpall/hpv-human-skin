#!/usr/bin/env bash
# Rebuild results_reframe_fixed/, the sample-group table the analysis reads
# (frozen into analysis/data/ at the end).
#
# The lesion cohort is NOT one results dir. The published table has 987 lesion
# libraries, which is the union of results_lesions_csc/aggregated (757) and
# results_lesions_wide/aggregated (230); results_lesions/aggregated (53) is a
# subset of those. hpv_rpm_contrast.R takes a single --lesion-agg, so the union
# has to be staged first. Running the script on any one dir silently produces a
# different cohort (csc alone loses every wart/EV control; the built-in default
# loses 413 neoplasia libraries), so always go through this script.
#
#   bin/rebuild_reframe_fixed.sh [outdir]
#
# The uncorrected assignment, which the manuscript compares the curated one
# against, is the same run with the override table disabled:
#
#   TIER_OVERRIDES= bin/rebuild_reframe_fixed.sh results_reframe_nooverride
#
# Acceptance check: 10,826 rows = 964 lesion + 9,862 null. (11,282 before the
# three exclusions in tier_overrides.csv: 433 16S-amplicon libraries from
# SRP572392, the 15 condyloma-adjacent CON_* libraries of SRP314958/SRP314961,
# and the 8 libraries of the animal study SRP495320.)
set -euo pipefail

cd "$(dirname "$0")/.."
OUTDIR="${1:-results_reframe_fixed}"
STAGE="$(mktemp -d)"
trap 'rm -rf "$STAGE"' EXIT

mkdir -p "$STAGE/aggregated"
for d in results_lesions_csc results_lesions_wide results_lesions; do
  [ -d "$d/aggregated" ] || continue
  for f in "$PWD/$d"/aggregated/*; do ln -sf "$f" "$STAGE/aggregated/"; done
done

# Merged samplesheet, csc winning ties (it is the deeper curation).
python3 - "$STAGE/lesions_samplesheet_full.csv" <<'PY'
import csv, sys
rows = {}
for p in ("results_lesions_csc/lesions_samplesheet_full.csv",
          "results_lesions_wide/lesions_samplesheet_full.csv"):
    for r in csv.DictReader(open(p)):
        rows.setdefault(r["srr_id"], r)
cols = list(next(iter(rows.values())).keys())
with open(sys.argv[1], "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols)
    w.writeheader()
    for r in rows.values():
        w.writerow({c: r.get(c, "") for c in cols})
print(f"merged lesion samplesheet: {len(rows)} rows", file=sys.stderr)
PY

Rscript bin/hpv_rpm_contrast.R \
  --lesion-agg   "$STAGE/aggregated" \
  --lesion-sheet "$STAGE/lesions_samplesheet_full.csv" \
  --tier-overrides "${TIER_OVERRIDES-assets/tier_overrides.csv}" \
  --outdir       "$OUTDIR"

n=$(( $(wc -l < "$OUTDIR/hpv_rpm_per_sample.tsv") - 1 ))
echo "rows: $n (expected 10826)"
[ "$n" -eq 10826 ] || echo "WARNING: row count differs from the published cohort" >&2

# Freeze the tables the analysis reads into analysis/data/ (it reads nothing
# from the results directories).
bash analysis/freeze_inputs.sh >/dev/null && echo "froze analysis/data/"

# Everything downstream of the tier table. These are NOT rebuilt by the
# manuscript render: figure2/figureS1 are copies of this script's plots,
# figure4 and figureS3 come from separate scripts, and bayes_summary.rds is read from disk by
# manuscript_short.qmd, so a stale one silently keeps the old posteriors.
if [ "$OUTDIR" = "results_reframe_fixed" ]; then
  F=analysis/figures; mkdir -p "$F"
  cp "$OUTDIR/hpv_rpm_contrast.png"        "$F/figure2.png"
  cp "$OUTDIR/hpv_rpm_contrast.pdf"        "$F/figure2.pdf"
  cp "$OUTDIR/depth_matched_detection.png" "$F/figureS1.png"
  cp "$OUTDIR/depth_matched_detection.pdf" "$F/figureS1.pdf"
  echo "refreshed $F/figure2.{png,pdf}, figureS1.{png,pdf}"
  Rscript analysis/figure_genus.R >/dev/null && echo "refreshed figure4.{png,pdf}"
  Rscript analysis/figure_type_grid.R >/dev/null && echo "refreshed figureS3.{png,pdf}"
  Rscript analysis/bayesian_models.R >/dev/null && echo "refit analysis/data/bayes_summary.{rds,tsv}"
  Rscript analysis/figure_bayes.R >/dev/null &&
    echo "refreshed figureS5.{png,pdf}"
  # figureS2 reads the per-sample table and calibrates its own floor from it, and
  # figure5/figureS4 reach it through the type catalogue, so both go stale on a
  # cohort change exactly as silently as bayes_summary.rds does.
  python3 analysis/decompose_trace.py >/dev/null &&
    Rscript analysis/figure_trace_decomposition.R >/dev/null &&
    echo "refreshed figureS2.{png,pdf} + trace_numbers.tsv"
  Rscript analysis/shen_skin_dna_vs_rna.R >/dev/null 2>&1 &&
    Rscript analysis/skin_dna_vs_rna_corrected.R >/dev/null 2>&1 &&
    Rscript analysis/figure_reservoir.R >/dev/null &&
    echo "refreshed figure5.{png,pdf}, figureS4.{png,pdf} + reservoir_numbers.tsv"
  echo "figures and tables refreshed; re-render any document that quotes them"
fi
