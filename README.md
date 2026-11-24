
# AMR Metagenomics Pipeline

A Snakemake-based pipeline for identifying antimicrobial resistance (AMR) genes in metagenomic sequencing data and investigating their potential bacterial taxonomic origins.

The pipeline combines multiple AMR detection approaches:

- **StarAMR/ResFinder:** Detection of resistance genes in assembled sequences.
- **CARD/RGI (contig):** Detection of resistance-associated genes in assembled sequences.
- **CARD/RGI (reads):** Read-based resistance analysis using KMA.
- **argNorm:** Standardization of resistance annotations using CARD ARO identifiers and ontology information.
- **hAMRonization:** Conversion of AMR detection results into standardized formats.
- **Kraken2 and BLAST:** Taxonomic investigation of resistance-associated scaffolds selected using StarAMR/ResFinder.

The workflow also generates per-sample Excel reports comparing AMR detections across the different analysis methods and preserving their supporting evidence.


## Requirements

The pipeline runs on Linux (also tested under WSL2) and requires Conda and Snakemake.

Four Conda environments are used:

- `ar-pipeline` — Main workflow and analysis tools
- `rgi` — CARD/RGI analysis
- `argnorm` — AMR annotation normalization
- `hamronization` — Standardized AMR reporting

Environment definitions are provided in `envs/`.

Kraken2, BLAST and CARD reference databases must be installed separately.

## Installation

Clone the repository and enter the project directory.

Create the required Conda environments:

```bash
conda env create -f envs/ar-pipeline.yaml
conda env create -f envs/rgi.yaml
conda env create -f envs/argnorm.yaml
conda env create -f envs/hamronization.yaml
```

### CARD ontology setup for argNorm

The pipeline uses a validated CARD Antibiotic Resistance Ontology
(ARO) for annotation normalization.

The ontology is stored in:

`workflow/normalization/data/aro.obo`

This file was obtained from the official CARD ARO repository
(https://github.com/arpcard/aro) on November 13, 2026.
Its ontology header is dated August 11, 2026.

For compatibility with pronto 2.7.4, lines beginning with
`property_value: classified_as_` were removed from the
downloaded ontology.

The SHA-256 checksum of the validated file is:

`0b132e8fb454b45158793fe691f2d4f4b772bb13e3896d2d1dcfd7db3a2a1318`

After creating the Conda environments, install this ontology
into the argNorm environment:

```bash
conda run -n argnorm python workflow/normalization/install_aro_ontology.py install
```

Verify the installation:

```bash
conda run -n argnorm python workflow/normalization/install_aro_ontology.py check
```

The installation script preserves a backup of the original
argNorm ontology and verifies the installed file using SHA-256.

All three normalization rules (StarAMR/ResFinder, RGI contig
and RGI reads) verify the ontology before processing. A mismatch
stops normalization to prevent inconsistent annotations.

This ARO file is used for annotation normalization and is
separate from the CARD reference database used by RGI.

Ontology updates should be performed deliberately and validated
before use. The replacement ontology and its expected SHA-256
checksum must be updated together. Updating the ontology may
change downstream annotations.


Activate the main environment before running the pipeline:

```bash
conda activate ar-pipeline
```

The workflow requires separately prepared Kraken2 and nucleotide BLAST databases, as well as a CARD database initialized for RGI. Their locations must be specified in `config.yaml`.

For CARD, `card.database_path` must point to the directory containing RGI's `localDB/` folder, including `localDB/loaded_databases.json`. The appropriate reference databases and indexes must be prepared for both contig-based and read-based RGI analysis.

### CARD database preparation for RGI

CARD reference data must be downloaded separately from the [official CARD website](https://card.mcmaster.ca/). The pipeline requires both the CARD database for contig-based analysis and the canonical reference sequences for read-based analysis with KMA.

Choose a directory for the CARD database and place the downloaded `card.json` file there.

For a new CARD installation, open a terminal in that directory and run:

```bash
conda run -n rgi rgi card_annotation -i card.json
```

This generates the reference FASTA files required for read-based analysis.

Next, load the CARD database and its canonical reference sequences:

```bash
conda run -n rgi rgi load \
    --card_json card.json \
    --card_annotation card_database_v4.0.2.fasta \
    --local
```

The FASTA filename shown is for CARD 4.0.2. Replace it with the filename generated for the installed CARD release.

Verify the loaded database:

```bash
conda run -n rgi rgi database --version --local
```

The `--local` option loads the reference database into the current working directory under `localDB/`. The pipeline expects this directory structure and runs RGI from the configured CARD database directory.

Set `card.database_path` in `config.yaml` to the directory containing `localDB/`, not to `card.json` or `localDB/` itself.

RGI may generate the required KMA indexes when read-based analysis is first performed.

## Input data

The pipeline requires paired-end Illumina FASTQ files. By default, input files are expected in the `inputs/` directory, but a different location can be specified using `all.input_fp` in `config.yaml`.

Files must follow this naming convention:

- `SampleName_1.fastq.gz`
- `SampleName_2.fastq.gz`

Create a `samples.csv` file using `samples.example.csv` as a template. List one sample identifier per line, without the FASTQ suffixes.

For example, `ExampleSample_S1_L001` corresponds to:

- `inputs/ExampleSample_S1_L001_1.fastq.gz`
- `inputs/ExampleSample_S1_L001_2.fastq.gz`

Only samples listed in `samples.csv` will be processed.

## Configuration

Pipeline settings are defined in `config.yaml`.

Before running the workflow, update the following settings:

- `kraken2.db` — Path to a Kraken2 database directory containing `hash.k2d`, `opts.k2d`, `taxo.k2d`, `names.dmp` and `nodes.dmp`. The taxonomy files are also required by the pipeline's result-collection script.
- `blast.db` — Path to the prefix of an existing nucleotide BLAST database, not merely its containing directory or an unformatted FASTA file.
- `card.database_path` — Path to the CARD database.
- `threads` settings — Number of CPU threads assigned to individual tools (configured separately under `metaspades`, `staramr`, `kraken2`, `blast` and `card`).

The configuration also defines input/output directories, the sample list and BLAST analysis parameters.

Software and database versions are detected automatically, including StarAMR, RGI, the ResFinder database commit and the CARD database version. These values are used in downstream reporting and do not need to be specified manually in config.yaml.

Database paths are machine-specific and must be adjusted for each installation.

The pipeline validates the configured database locations before running analyses. It checks the required Kraken2 database files, verifies the nucleotide BLAST database using BLAST's own utilities, and checks that CARD has been initialized for RGI.

If a required database or file is missing, the workflow stops with an error indicating the problem.

## Usage

Run the pipeline from the project directory after preparing the input files, sample list, configuration and Conda environments.

Activate the main environment:

```bash
conda activate ar-pipeline
```

Preview the workflow without executing any analyses:

```bash
snakemake --cores 6 --dry-run
```

Run the complete pipeline:

```bash
snakemake --cores 6
```

The `--cores` parameter specifies the total number of CPU cores available to Snakemake. Adjust it according to the available hardware.

The workflow processes the samples listed in `samples.csv` and writes results to the output directory specified in `config.yaml` (default: `amr/`).

## Output files

Results are saved in the directory specified by `all.output_folder` in `config.yaml` (default: `amr/`).

The main outputs include:

- **metaSPAdes:** Assembled scaffolds (`{sample}_metaspades/scaffolds.fasta`).
- **StarAMR:** Resistance gene detections (`{sample}_staramr/`).
- **CARD/RGI:** Contig- and read-based AMR detection results (`card/`).
- **Kraken2 and BLAST:** Taxonomic analysis of resistance-associated scaffolds.
- **hAMRonization:** Standardized AMR detection tables and summary reports (`hamronized/`).
- **argNorm:** Normalized resistance annotations (`argnorm/`).
- **Cross-tool comparison:** Per-sample Excel reports (`comparison/reports/`).

Each sample's comparison folder contains:

- `AMR_cross_tool_comparison.xlsx` — Comparison of ARO detections across StarAMR, RGI contigs and RGI reads.
- `AMR_detection_evidence.xlsx` — Detailed detection evidence, including original tool-specific information.

Sample report folder names omit Illumina sample and lane suffixes (e.g., ExampleSample_S1_L001 becomes ExampleSample).
