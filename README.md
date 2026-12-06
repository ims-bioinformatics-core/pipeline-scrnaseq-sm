# pipeline-scrnaseq-sm

Single-cell RNA-seq (10x Genomics) pipeline in Snakemake, built the same way as `pipeline-bulkrnaseq-sm`
(same `run.sh` / `config.yml` / `inputs/` / `scripts/` layout, same `filepaths.csv` and `metadata.csv`).

![Pipeline overview](docs/pipeline_overview.svg)

*Printable version: [docs/pipeline_overview.pdf](docs/pipeline_overview.pdf). Redraw with `python docs/make_overview.py docs/pipeline_overview.pdf` (and `.svg`).*

## Workflow

| # | Rule | Tool | Env | Produces |
|---|------|------|-----|----------|
| 1 | `fastqc` | FastQC | `pipeline-bulkrnaseq-sm_env` | `fastq-raw/{sample}.r_{1,2}_fastqc.{html,zip}` |
| 2 | `multiqc` | MultiQC | `pipeline-bulkrnaseq-sm_env` | `multiqc-raw/multiqc_report.html` |
| 2b | `qc_check` | R (`plot_barplot_qc.R`) | `dge_env` | `qc_check/`: FastQC metrics per sample (lanes combined) + per lane; per-sample figure by sequencing run and lane; all metrics (R1 and R2 side by side) across the `qc_check_cat` groups |
| 3 | `cellranger_count` | Cell Ranger 10.1.0 | none (full path in `cellranger_bin`) | `cellranger/{sample}/outs/` |
| 4 | `cellranger_check` | Python (`plot_cellranger_metrics.py`) | `pipeline-bulkrnaseq-sm_env` | `cellranger_check/`: merged metrics table + per-sample QC barplots, grouped by `cellranger_check_cat` |
| 5 | `merge_counts` | Python (`make_pseudobulk.py`) | `pipeline-bulkrnaseq-sm_env` | `merged-counts/merged_counts.csv`: pseudobulk (UMIs summed over cells) gene x sample, same layout as bulk; `n_cells.csv` |
| 6 | `sex_check` | R (`plot_sex.R`, from bulk) | `dge_env` | `sample_check/heatmap_sex.png`: Xist vs Y-gene expression per sample, annotated with metadata sex |
| 7 | `sc_qc`, `sc_qc_check` | scanpy, Scrublet | `pipeline-scrnaseq-sm_env` | `<sc_analysis>/01_sc_qc/`, `02_sc_qc_check/`: per-cell QC and doublets; summary plots (gate for clustering) |
| 8 | `sc_cluster` | scanpy, Harmony | `pipeline-scrnaseq-sm_env` | `<sc_analysis>/03_sc_cluster/`: integrated data, PCA, UMAP |
| 8b | `sc_resolution` | Leiden | `pipeline-scrnaseq-sm_env` | `<sc_analysis>/04_sc_resolution/`: lowest resolution that still finds every cell type (read `resolution_report.txt`); cluster UMAP, barplots and markers for the final clusters |
| 9 | `sc_annotate` | marker scores (`sc_markers`) | `pipeline-scrnaseq-sm_env` | `<sc_analysis>/05_sc_annotate/`, `06_sc_pseudobulk/`: cell types, composition, pseudobulk per cell type |
| 10 | `sc_loupe` | 10x loupeR (`make_loupe.R`) | `r_env` | `<sc_analysis>/09_sc_loupe/integrated.cloupe`: one Loupe Browser file for all samples with the pipeline's UMAP, Leiden clusters, cell types, sample and metadata (`sc_loupe_cols`) |
| 10b | `sc_cellxgene` | Python (`make_cellxgene.py`) | `pipeline-scrnaseq-sm_env` | `<sc_analysis>/10_sc_cellxgene/cellxgene.h5ad`: for the CELLxGENE explorer (`pip install cellxgene; cellxgene launch cellxgene.h5ad`): log-normalised expression (CSC), UMAP, cell types, subclusters, Leiden clusters, metadata, QC (`sc_cellxgene: false` to skip) |
| 11 | `sc_dge`, `sc_dge_summary` | DESeq2 (pseudobulk) | `dge_env` | `<sc_analysis>/07_sc_dge/<celltype>/<comparison>/` |
| 12 | `sc_pathway` | clusterProfiler | `dge_env` | `<sc_analysis>/08_sc_pathway/<celltype>/<comparison>/` |

`sc_loupe` needs 10x's loupeR in `r_env` (installed from the GitHub release `loupeR_Linux.tar.gz`; the 10x
EULA is accepted through `AUTO_ACCEPT_EULA=yes` in the rule). Set `sc_loupe: false` to skip it. Each sample's
own Cell Ranger Loupe file (Cell Ranger's clustering) is still in `cellranger/<sample>/outs/cloupe.cloupe`.

As in the bulk pipeline, the raw MultiQC report is a gate: Cell Ranger starts only after it exists.

## Requirements

```bash
# FastQC + MultiQC run in the existing pipeline-bulkrnaseq-sm_env (referenced by name in the Snakefile)
```

Cell Ranger is not on conda: `config.yml` points to `/rds/project/rds-O11U8YqSuCk/bioinformatics/tools/cellranger-10.1.0/cellranger`.
Reference: Ensembl GRCm39 release 113 (`genome/index/cellranger/ensembl/mus_musculus/release-113/mus_musculus_GRCm39_113`, built with cellranger mkref 10.1.0).

## Inputs

- `inputs/filepaths.csv` — `sample,fastq_1,fastq_2`, **one row per FASTQ pair** (paths relative to `run_dir`).
  A sample sequenced on several lanes / flowcells / runs has several rows: FastQC runs per pair
  (`fastq-raw/<sample>_L001.r_1_fastqc.*`, `_L002`, ...; just `<sample>.r_1_fastqc.*` if the sample has one pair),
  and all pairs of a sample go into **one** `cellranger count` (linked as lanes L001, L002, ...). No lane merging needed.
  R1 = barcode + UMI read, R2 = cDNA read. Sample names: letters, digits, `-`, `_` only.
  Generate with `scripts/utils-generate_filepaths.sh <raw_data> <inputs_dir> filepaths.csv`, run from `run_dir`.
- `inputs/metadata.csv` — same format as bulk (`Barcode` column = sample names). Not used by these three steps; kept for downstream analysis.

`raw_data` is a symlink to `../pipeline-scrnaseq-sm_old/raw_data`.

## Running

```bash
sbatch submit_slurm.sh      # 24 cores / 78G / 12h on icelake -> FastQC 12 samples x 2 threads, then Cell Ranger 1 sample at a time (24 cores, 64 GB)
# or interactively
bash run.sh
```

Thread / memory settings are at the top of `run.sh` (`CELLRANGER_THREADS`, `CELLRANGER_MEM`, `FASTQC_THREADS`);
cores come from `SLURM_CPUS_PER_TASK`. If the job hits the time limit, resubmit: finished samples are kept and
unfinished Cell Ranger runs restart from scratch (`--rerun-incomplete`). If Snakemake reports a lock after a killed job,
run once with `--unlock`.

```bash
# Dry run
snakemake -s Snakefile -n --cores 96 --configfile config.yml \
  --config cellranger_threads=16 cellranger_mem=64 fastqc_threads=4 pipeline_dir=$PWD
# QC only
... --until multiqc
# Skip samples
... --config exclude="SITTA5,SITTB5"
```

## Config (`config.yml`)

| Key | Description |
|-----|-------------|
| `dir_flag` | Output folder under `run_dir` (`results_raw`) |
| `run_dir`, `filepaths`, `metadata` | As in the bulk pipeline |
| `multiqc_mode` | `interactive` or `flat` |
| `exclude` | Optional comma-separated samples to skip |
| `cellranger_bin` | Full path to `cellranger` |
| `cellranger_ref` | Cell Ranger reference directory |
| `cellranger_chemistry` | `auto` or e.g. `SC3Pv3`, `SC3Pv4`, `SC5P-R2` |
| `cellranger_create_bam` | `true` / `false` |
| `cellranger_include_introns` | `true` (default) / `false` |
| `cellranger_expect_cells` | Optional integer, empty = auto |
| `qc_check_cat` | Comma-separated metadata columns for the FastQC plots, e.g. `Condition 1,Batch,Sample sex` (columns of `stripplot_qc_groups.png` and tiles in `barplot_qc_run_lane.png`) |
| `cellranger_check_cat` | Metadata column to group the Cell Ranger QC plots by (e.g. `Sample sex`; empty = no grouping) |
| `annotation` | Gene annotation TSV (`ensembl_gene_id`, `gene_symbol`), same Ensembl release as `cellranger_ref`; used by `sex_check` |
| `expected_cells` | Plot only: dashed line at this value on "Estimated Number of Cells" (empty = no line). Does not change Cell Ranger (use `cellranger_expect_cells` for that) |

## Outputs

```
results_raw/
├── fastq-raw/                     # FastQC per sample
├── multiqc-raw/multiqc_report.html
├── qc_check/
│   ├── qc_metrics.csv             # one row per sample: metadata + FastQC metrics (lanes combined)
│   ├── qc_metrics_per_lane.csv    # one row per FASTQ pair: sequencing run, lane + FastQC metrics
│   ├── barplot_qc_run_lane.png    # per-lane values by run + lane (run = hue, lane = shade), with the qc_check_cat groups beside each sample
│   └── stripplot_qc_groups.png    # all FastQC metrics, R1 and R2 side by side, across each qc_check_cat column
├── cellranger/
│   ├── fastq/<sample>/            # symlinks <sample>_S1_L00N_R{1,2}_001.fastq.gz (one lane per FASTQ pair) for Cell Ranger
│   └── <sample>/outs/             # web_summary.html, metrics_summary.csv, *_feature_bc_matrix(.h5), BAM, cloupe
├── merged-counts/
│   ├── merged_counts.csv          # pseudobulk counts: gene_id x sample (UMIs summed over all cells)
│   └── n_cells.csv                # cells per sample in the filtered matrix
├── sample_check/
│   └── heatmap_sex.png            # sex-marker heatmap (as in pipeline-bulkrnaseq-sm)
└── cellranger_check/
    ├── cellranger_metrics.csv           # one row per sample: metadata + all Cell Ranger metrics as numbers
    ├── barplot_cellranger_metrics.png   # 12 key metrics per sample, dashed lines = 10x guidelines
    └── barplot_cellranger_mapping.png   # exonic / intronic / intergenic / unmapped reads per sample
```

## Author

Maintained by mk2314, University of Cambridge
