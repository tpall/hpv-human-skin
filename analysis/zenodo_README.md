# Per-library outputs: cutaneous HPV transcription in public human RNA-seq

Data deposit for the manuscript "Cutaneous HPV is transcriptionally inactive in skin
and carcinoma but productive in warts" (Päll T, Piirsoo A, Piirsoo M).

The raw sequencing reads are not included. They are public in the NCBI Sequence Read
Archive under the run accessions listed in `supplementary_data_accessions.tsv`. This
deposit holds what the analysis workflow produced from them, one set of files per
library.

Code: <https://github.com/tpall/hpv-human-skin>

## Files

| File | Contents |
|---|---|
| `supplementary_data_accessions.tsv` | Data S1. Every library, with its study, sample group and screening outcome |
| `supplementary_data_unscreened_libraries.tsv` | Data S2. Libraries that returned no screening result, with the cause |
| `supplementary_data_ethics_provenance.tsv` | Data S3. Publication, approval and consent record of each lesion study |
| `aggregated_outputs.tar.gz` | Per-library workflow outputs, one folder per run (below) |

## Runs in `aggregated_outputs.tar.gz`

| Folder | Libraries | What it is |
|---|---:|---|
| `full_v2/` | 11,556 | The unselected sweep (cohort `sweep` in Data S1) |
| `lesions_csc/` | 1,070 | Broadened cutaneous squamous cell carcinoma and actinic keratosis pull (cohort `lesion`) |
| `lesions_wide/` | 234 | Widened lesion pull (cohort `lesion`) |
| `lesions/` | 53 | Targeted wart and epidermodysplasia verruciformis pull (cohort `lesion`) |
| `cervix_graded/` | 24 | Graded cervical series used for the E1:E2 comparison; not listed in Data S1 |

A library can appear in more than one lesion folder.

## Files in each run folder

| File | For which libraries | Contents |
|---|---|---|
| `hpv_status.tsv` | all, one row each | `srr_id`, `tissue_category`, `diagnosis`, `hpv_status` (`HPV+` at 10 or more papillomavirus reads), `hpv_read_count` |
| `<run>_kraken2_report.txt` | all | Standard Kraken2 report against a combined human (GRCh38) and papillomavirus database |
| `<run>_hpv_coverage.tsv` | HPV-positive | One row per reference genome: `ref_length`, `read_count`, `covered_bases`, `coverage_breadth`, `mean_depth` |
| `<run>_hpv_types.tsv` | HPV-positive | The rows of the coverage table that meet the assignment thresholds (breadth of 0.10 or more and mean depth of 2 or more) |
| `<run>_transcript_classes.tsv` | HPV-positive | Reads per viral gene (`gene`, `read_count`) with `class` `early` or `late` |

`<run>` is the SRA run accession (for example `SRR21205032`).

`tissue_category` in `hpv_status.tsv` carries the workflow's own labels, which are
Estonian: `nahk` (skin), `anogenitaal` (anogenital), `suuoos` (oral) and `muu` (other,
meaning no site keyword was found). Data S1 gives the same field in English.

Reference genomes are from the Papillomavirus Episteme (PaVE,
<https://pave.niaid.nih.gov>) and NCBI RefSeq.

## Licence

Creative Commons Attribution 4.0 International (CC BY 4.0). The sequencing data
themselves remain under the terms of the Sequence Read Archive and of the
investigators who submitted them.
