# HPV in human skin: a workflow for reanalysis of public RNA-seq data

This repository contains a Nextflow DSL2 workflow that identifies human papillomavirus (HPV) types and estimates their prevalence across human tissues from public RNA sequencing data in the NCBI Sequence Read Archive (SRA). It also contains the analysis code of the manuscript based on that workflow, "Cutaneous HPV is transcriptionally inactive in skin and carcinoma but productive in warts" (Päll T, Piirsoo A, Piirsoo M).

## Research questions

1. Which HPV types are prevalent in healthy skin?
2. Which HPV types are prevalent in skin pathologies?
3. In which tissues other than skin, the anogenital tract and the oral cavity are HPV transcripts found?
4. In which transcriptomes is the productive phase of infection, marked by late transcripts, detectable?

## Repository map

**Workflow**

| Path | Contents |
|---|---|
| `main.nf`, `workflows/`, `modules/`, `conf/`, `nextflow.config` | The Nextflow workflow and its configuration |
| `bin/` | Scripts called by the workflow, the chunked driver (`run_chunked.sh`), reference builders, and the scripts that derive tables from the workflow outputs |
| `envs/`, `setup.sh` | Environments and the one-time reference build |
| `assets/` | Curation tables (`tissue_categories.csv`, `tier_overrides.csv`) and the locally built references (not tracked) |
| `hpc/` | SLURM submission script for junction calling |
| `discover_lesions.sh`, `refetch_metadata.sh`, `run_contamination.sh` | SLURM scripts that must remain in the repository root, because they take their own location as the root |

**Statistical analysis** (`analysis/`)

| Path | Contents |
|---|---|
| `analysis/results_models.R`, `bayesian_models.R` | The statistical models; every number quoted in the manuscript is computed here |
| `analysis/figure_*.R`, `decompose_trace.py` | One script per figure (see below) |
| `analysis/shen_*.R`, `skin_dna_vs_rna_corrected.R`, `build_skin_run_exclusions.py` | Comparison of the skin DNA reservoir with RNA activity |
| `analysis/_paths.R`, `_helpers.R`, `_palette.R`, `_type_norm.R` | Shared paths, table builders and colours |
| `analysis/data/` | Every table the analysis reads or writes, including the supplementary data tables (Data S1 to S3) |
| `analysis/ethics_audit/` | The study-level provenance audit behind Data S3 |
| `analysis/freeze_inputs.sh`, `get_aggregated_outputs.sh`, `build_zenodo_package.sh` | Data handling: copying derived tables from the workflow results, unpacking the data deposit, and building it |

Workflow outputs (`results_*/`, `work/`) are large and are not tracked.

## Reproducing the analysis

The statistical analysis does not require the workflow to be run again. It reads the tables in `analysis/data/` and the per-library workflow outputs, which are deposited at Zenodo (<https://doi.org/10.5281/zenodo.25490192>).

```bash
bash analysis/get_aggregated_outputs.sh      # download and unpack the per-library outputs
Rscript analysis/results_models.R            # models and all quoted statistics
Rscript analysis/figure_integration.R        # Figure 1
Rscript analysis/figure_orf.R                # Figure 3
Rscript analysis/figure_genus.R              # Figure 4
Rscript analysis/figure_reservoir.R          # Figures 5 and S4
python3 analysis/decompose_trace.py && Rscript analysis/figure_trace_decomposition.R   # Figure S2
Rscript analysis/figure_type_grid.R          # Figure S3
Rscript analysis/bayesian_models.R && Rscript analysis/figure_bayes.R                  # Figure S5
Rscript analysis/figure_cohort_flow.R        # Figure S6
```

Figures are written to `analysis/figures/`. Figures 2 and S1 are drawn by `bin/hpv_rpm_contrast.R` at the step that assigns libraries to sample groups from the workflow outputs (`bin/rebuild_reframe_fixed.sh`); its result is the table `analysis/data/hpv_rpm_per_sample.tsv`. The scripts require R with the tidyverse, here, cowplot, patchwork, ggrepel, jsonlite and, for the Bayesian models, rstanarm.

## Workflow overview

```
NCBI SRA → metadata and FASTQ download → quality control (fastp) → Kraken2 HPV screen
  → HPV-positive libraries: STAR alignment → HPV typing → early/late transcript classification
  → HPV-negative libraries: counted for the HPV-negative rate per tissue
  → report: summary tables and figures
```

## Prerequisites

- Nextflow 23.04 or later
- One of Conda/Mamba, Singularity or Docker
- A SLURM cluster, or a local machine

Each process runs in its own isolated environment, defined in `modules/local/*/environment.yml`, and Nextflow resolves the dependencies of each process separately. No single project-wide environment is required. The stand-alone preparation scripts have their own environments in `envs/`.

## Setup

```bash
# 1. Install Nextflow, if it is not already available
curl -s https://get.nextflow.io | bash

# 2. Build the reference databases (the conda environments are created automatically)
sbatch setup.sh          # submit to SLURM (8 CPUs, 64 GB, 24 h)
# or: bash setup.sh 8    # run interactively
```

## Usage

Combine one software profile (`conda`, `singularity` or `docker`) with an optional executor profile (`slurm` or `local`):

```bash
# SLURM cluster, conda environments (created per process)
nextflow run main.nf -profile conda,slurm --outdir results

# SLURM cluster, Singularity containers (no root access required)
nextflow run main.nf -profile singularity,slurm --outdir results

# Local machine, Docker containers
nextflow run main.nf -profile docker --samplesheet my_samples.csv --outdir results

# Local machine, conda environments
nextflow run main.nf -profile conda --samplesheet my_samples.csv --outdir results

# Test run on a small dataset
nextflow run main.nf -profile test,conda,slurm

# Preview without execution
nextflow run main.nf -profile conda,slurm -preview
```

## Large runs (chunked execution)

A single Nextflow run is unsuitable for several thousand libraries, such as the full SRA query, because the intermediate FASTQ files in `work/` can reach tens of terabytes. The chunked driver processes the samplesheet in batches of fixed size, removes the work directory of each chunk once its summaries have been aggregated, and produces one combined report at the end.

```bash
# 1. Build the samplesheet once, without downloading reads
nextflow run main.nf -profile conda,slurm --entry SRA_DISCOVERY_ONLY --outdir results_full

# 2. Run in chunks (default: 100 libraries per chunk)
sbatch bin/run_chunked.sh results_full/metadata/samplesheet_enriched.csv 100 results_full work_full
```

Driver signature:

```
sbatch bin/run_chunked.sh <samplesheet.csv> [chunk_size=100] [outdir=./results] [workdir=./work]
```

A failed chunk is not rerun automatically. Its work directory is retained for inspection, and a rerun of the driver resumes at that chunk. Failures of individual libraries within a chunk, for example a withdrawn run accession or a transient network error, are tolerated by the `errorStrategy` of `SRA_DOWNLOAD`, `FASTP` and `KRAKEN2_SCREEN`.

### Validation on a small batch

Before a run of several thousand libraries, the workflow should be validated end to end on a small subset. This confirms that the Kraken2 database is correctly configured, that the selected runs yield reads classifiable as HPV, and that the typing thresholds behave as expected. The chunked driver is suitable for this purpose, because its per-chunk `.done` sentinels allow the run to be extended later without repeating the validated subset.

```bash
# 1. Validation subset: the first 10 libraries as a single chunk
head -n 11 results_full/metadata/samplesheet_enriched.csv > samples_smoke.csv   # header + 10
sbatch bin/run_chunked.sh samples_smoke.csv 10 results_smoke work_smoke

# 2. Inspect the Kraken2 HPV classifications
column -t -s $'\t' results_smoke/aggregated/hpv_status.tsv
ls results_smoke/aggregated/*.kraken2.report.txt

# 3. If the subset is satisfactory, run the full samplesheet
sbatch bin/run_chunked.sh results_full/metadata/samplesheet_enriched.csv 100 results_full work_full
```

If the validation subset yields no HPV reads in any library, the following should be checked, in this order, before the run is extended:

1. That `assets/kraken2_db/` exists and that `setup.sh` ran to completion.
2. The raw Kraken2 counts in `results_smoke/aggregated/*.kraken2.report.txt`, to determine whether HPV taxa are absent or whether the threshold (`--hpv_min_reads`, default 10) excludes low-level signal.
3. The library type of the selected runs. Poly-A-selected libraries retain HPV mRNA, and total RNA libraries with rRNA depletion may also do so, whereas some capture or targeted protocols remove viral reads before deposition.

## Samplesheet format

A CSV file with the columns `srr_id, srx_id, study, tissue_category, diagnosis, layout`:

```csv
srr_id,srx_id,study,tissue_category,diagnosis,layout
SRR1234567,SRX123456,SRP123456,nahk,normal,PAIRED
SRR2345678,SRX234567,SRP234567,nahk,wart,SINGLE
```

`tissue_category` takes one of four literal values, which the keyword classifier in `bin/parse_metadata.py` writes in Estonian: `nahk` (skin), `anogenitaal` (anogenital), `suuoos` (oral) and `muu` (other). `muu` is the default and indicates that no site keyword was found, not that the site lies outside the other three. The values must be written exactly as shown, because the workflow and the analysis scripts match on these strings.

## Key parameters

| Parameter | Default | Description |
|---|---|---|
| `--samplesheet` | null | Samplesheet supplied by the user (discovery is skipped) |
| `--sra_query_terms` | "skin RNA-seq Homo sapiens" | Search terms for SRA discovery |
| `--hpv_min_reads` | 10 | Minimum number of Kraken2 HPV reads for an HPV-positive call |
| `--hpv_min_coverage` | 0.10 | Minimum coverage breadth for type assignment |
| `--hpv_min_depth` | 2 | Minimum mean depth for type assignment |
| `--late_transcript_min_reads` | 3 | Minimum number of L1/L2 reads for productive infection |
| `--max_samples` | 0 | Maximum number of libraries (0 = all) |
| `--outdir` | results | Output directory |

## Output

```
results/
├── metadata/                  # Samplesheet and metadata
├── qc/fastp/                  # Quality-control reports
├── kraken2/                   # Kraken2 classification reports
├── alignments/                # HPV-aligned BAM files
├── hpv_typing/                # HPV type assignments per library
├── transcript_classification/ # Early and late transcript counts
├── report/
│   ├── hpv_skin_report.html   # Main HTML report
│   └── summary_tables/
│       ├── table1_hpv_healthy_skin.tsv
│       ├── table2_hpv_skin_pathology.tsv
│       ├── table3_hpv_nontraditional_tissues.tsv
│       ├── table4_productive_infection.tsv
│       ├── table5_hpv_negative_rates.tsv
│       ├── heatmap_hpv_tissue.png
│       └── barplot_hpv_status.png
└── pipeline_info/             # Nextflow execution reports
```

## Interpretation

**HeLa cross-contamination (HPV18).** HeLa cells carry integrated HPV18 and are known to contaminate public sequencing datasets (Cantalupo et al., 2015). A fraction of RNA-seq runs in the SRA, including libraries with no biological reason to carry HPV, therefore show low to moderate HPV18 signal. HPV18 calls in cell-line datasets, and HPV18 calls of low coverage breadth in general, should be treated as suspect until they have been checked against the experimental context of the study. The workflow does not remove such calls. It reports the signal as observed, and the downstream analysis flags it.

## Design notes

### Host genome in the screening database

The Kraken2 screening database combines the human genome (GRCh38) with the HPV reference panel (`bin/build_kraken2_db.sh`). The human genome serves as a competitive decoy. Kraken2 assigns each read to its best-supported taxon, with ties resolved to the lowest common ancestor. A human read that shares k-mers with an HPV reference, through low-complexity or repetitive sequence, conserved motifs, or host sequence present in a reference deposit, is therefore assigned to human and does not contribute to the HPV count.

The decoy matters because the HPV-positive call rests on the Kraken2 read count alone (`--hpv_min_reads`, default 10), with no further filter. At a true positive rate of approximately 2 to 3%, even a low rate of misassigned host reads would inflate the positivity estimate.

Inclusion of the host genome does not affect two quantities. The first is the denominator used for depth normalization (unclassified reads plus reads assigned to the root), which equals the library size whatever the database contains; without the host genome, human reads would be counted as unclassified, and the total would be unchanged. The second is the typing and productivity results, which pass a second specificity criterion (STAR coverage breadth of at least `hpv_min_coverage` and mean depth of at least `hpv_min_depth`) that spurious host reads cannot meet.

The computational cost of the screen is determined almost entirely by the host genome. The HPV panel occupies a few megabytes, whereas GRCh38 accounts for the multi-hour, 64 GB database build in `setup.sh`, the size of the database files, and the memory required per task, which limits the number of screens that can run in parallel. A two-stage design would be more economical: a host-free first pass to identify candidate viral reads, followed by the host-decoy screen on that candidate set alone.

## Background

Which HPV types are present in human skin, and at what frequency, cannot be determined from most published transcriptome analyses, because non-human reads are discarded at the outset. This project therefore returns to the raw sequencing data.

## License

The code is released under the MIT licence (`LICENSE`). The data tables are released under CC BY 4.0 (`LICENSE-DATA.md`). 
