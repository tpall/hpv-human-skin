# Paths used by every analysis script.
#
# analysis/data/ holds the inputs of the statistical analysis: small tables
# derived from the workflow outputs (frozen there by analysis/freeze_inputs.sh)
# and tables written by the analysis scripts themselves. The per-library
# workflow outputs are too numerous to track; they are read either from the
# unpacked data deposit (analysis/data/aggregated_outputs/<run>/, see
# analysis/get_aggregated_outputs.sh) or, in a working checkout that holds the
# workflow results, from results_<run>/aggregated/.
data_path <- function(...) here::here("analysis", "data", ...)
fig_path <- function(...) {
  d <- here::here("analysis", "figures")
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  file.path(d, ...)
}
agg_dir <- function(run) {
  cand <- c(data_path("aggregated_outputs", run),
            here::here(paste0("results_", run), "aggregated"))
  hit <- cand[dir.exists(cand)]
  if (!length(hit))
    stop("Per-library outputs of run '", run, "' not found. Run ",
         "analysis/get_aggregated_outputs.sh to unpack the data deposit.", call. = FALSE)
  hit[1]
}
# The four runs whose libraries enter the analysis.
RUNS <- c("full_v2", "lesions", "lesions_csc", "lesions_wide")

# The depth-normalised burden table (one row per library, with its sample group)
# and the type catalogue are the output of bin/hpv_rpm_contrast.R run with the
# curated corrections in assets/tier_overrides.csv, via
# bin/rebuild_reframe_fixed.sh.
rpm_per_sample_tsv <- function() data_path("hpv_rpm_per_sample.tsv")
type_catalogue_tsv <- function() data_path("type_catalogue_by_tier.tsv")

# The same curated is_cell_line corrections that bin/hpv_rpm_contrast.R applies
# to the tier table must also reach Model 1, which classifies libraries by that
# flag. Study-level rules are expanded to run accessions via the null-sweep
# samplesheet; lesion-cohort accessions simply do not match and are ignored.
cellline_overrides <- function() {
  ov <- readr::read_csv(here::here("assets/tier_overrides.csv"),
                        comment = "#", show_col_types = FALSE) %>%
    dplyr::filter(field == "is_cell_line")
  if (!nrow(ov)) return(dplyr::tibble(srr_id = character(), ovr = logical()))
  ss <- readr::read_csv(data_path("samplesheet_enriched.csv"),
                        show_col_types = FALSE) %>% dplyr::select(srr_id, study)
  dplyr::bind_rows(
    ov %>% dplyr::filter(scope == "study") %>%
      dplyr::inner_join(ss, by = c("id" = "study")) %>% dplyr::select(srr_id, value),
    ov %>% dplyr::filter(scope == "sample") %>% dplyr::transmute(srr_id = id, value)) %>%
    dplyr::distinct(srr_id, .keep_all = TRUE) %>%
    dplyr::transmute(srr_id, ovr = toupper(value) == "TRUE")
}
apply_cellline_overrides <- function(fl) {
  fl %>% dplyr::left_join(cellline_overrides(), by = "srr_id") %>%
    dplyr::mutate(is_cell_line = dplyr::coalesce(ovr, is_cell_line)) %>% dplyr::select(-ovr)
}

# Libraries whose Kraken2 report file is empty produced no screening result at
# all. Two causes, measured 2026-11-03: fastp discarded every read (410 in the
# sweep, all "too_short_reads", because params.fastp_min_length = 36 meets an R1
# of 26 to 33 bp, the barcode mate of 10x-style chemistry, and fastp in paired
# mode drops the pair when either mate fails), or the library was never
# downloaded (851, scattered 10 to 22 per 100-library chunk across 85 chunks,
# i.e. per-accession download failures rather than failed chunks).
#
# The screening status table (hpv_status.tsv) records all of them as "HPV-" with a
# read count of 0, so leaving them in counts a library that was never screened
# as a negative observation and deflates every positivity rate. They are
# therefore dropped from the positivity denominator. The depth-normalized burden
# analysis never had the problem: bin/hpv_rpm_contrast.R reads the report files
# themselves, and an empty one yields no RPM row.
unscreened_ids <- function(run = "full_v2") {
  f <- list.files(agg_dir(run), pattern = "_kraken2_report\\.txt$", full.names = TRUE)
  sub("_kraken2_report\\.txt$", "", basename(f[file.size(f) == 0]))
}

# Read geometry behind the droplet exclusion, written by
# bin/build_read_geometry_summary.py. Quoted in the supplementary Methods so the
# claim that the exclusion is exact (every sub-36 nt first mate unscreened, none
# screened) carries its own evidence rather than an assertion.
geom <- function(key) {
  g <- readr::read_tsv(data_path("read_geometry_summary.tsv"),
                       show_col_types = FALSE)
  g$value[g$key == key]
}
