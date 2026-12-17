# AMR Metagenomics Pipeline

A Snakemake workflow for detecting and comparing antimicrobial resistance (AMR) determinants in paired-end metagenomic sequencing data. The workflow integrates assembly-based and read-based detection, standardized AMR identifiers, ontology annotations and potential taxonomic associations into per-sample analytical tables and Excel reports.

This pipeline is under active development. See [TODO.md](TODO.md) for outstanding work.

## Workflow

1. Assemble paired-end reads using metaSPAdes.
2. Detect AMR determinants using StarAMR/ResFinder, RGI/BLAST on assembled scaffolds and RGI/KMA on sequencing reads.
3. Map StarAMR ResFinder detections to Antibiotic Resistance Ontology (ARO) identifiers using argNorm, retain native RGI ARO assignments and annotate assigned identifiers using the original argNorm and prepared CARD ontologies.
4. Investigate potential taxonomic associations of AMR-associated scaffolds using Kraken2 and BLASTn.
5. Integrate detection, genomic, taxonomic and ontology evidence into per-sample analytical tables and Excel reports.

Optional hAMRonization exports use native detection results and are not inputs to the primary analytical report.

## Requirements

Linux or WSL2 with Bash, Git and Conda. Sufficient RAM and disk space are required for assembly, database searches and generated outputs.

Four Conda environment specifications are provided in `envs/`:

| Environment | Purpose |
| --- | --- |
| `ar-pipeline` | Snakemake, metaSPAdes, StarAMR, Kraken2, BLAST and reporting |
| `rgi` | CARD/RGI and read-level evidence |
| `argnorm` | AMR normalization and ontology annotation |
| `hamronization` | Optional standardized exports |

Direct package versions are specified in the YAML files; these are not complete environment lockfiles. Keep the environment names unchanged, as the workflow uses `conda run` to access them. Clean environment recreation remains pending.

## Installation

Clone the repository and enter its root directory. Create the required Conda environments using strict channel priority (the first command changes your Conda configuration):

```bash
conda config --set channel_priority strict
conda env create -f envs/ar-pipeline.yaml
conda env create -f envs/rgi.yaml
conda env create -f envs/argnorm.yaml
```

For optional hAMRonization exports:

```bash
conda env create -f envs/hamronization.yaml
```

Existing compatible environments may be reused. Database installation is described below.

### Database acquisition and initialization

Activate the main environment and select an external database root:

```bash
conda activate ar-pipeline
export AMR_DATABASES="/path/to/AMR_databases"
```

Replace the example path with your local directory. Install databases separately from Git; the workflow does not download them automatically. The following examples use the database layout in `config.example.yaml`. Record the selected releases and verify available checksums. Different database builds are not scientifically interchangeable.

#### Kraken2

Download a suitable prebuilt database, such as Standard or PlusPF, from the [Kraken2 index archive](https://benlangmead.github.io/aws-indexes/k2).

Extract the downloaded archive (Standard example):

```bash
mkdir -p "$AMR_DATABASES/kraken2/standard"
tar -xzf /path/to/kraken2_archive.tar.gz \
    -C "$AMR_DATABASES/kraken2/standard"
```

The database must contain `hash.k2d`, `opts.k2d`, `taxo.k2d` and matching `names.dmp` and `nodes.dmp` taxonomy files. The taxonomy files may also reside in the `taxonomy/` subdirectory.

Set `kraken2.db` in `config.yaml` to the database directory. Choose a database appropriate for available RAM and storage, verify available checksums and record the database build.

#### BLAST nucleotide database

Download a suitable preformatted nucleotide database from [NCBI](https://www.ncbi.nlm.nih.gov/books/NBK569850/). The tested configuration uses `ref_prok_rep_genomes`.

List available databases:

```bash
update_blastdb.pl --showall
```

Download and extract the selected database, if available:

```bash
mkdir -p "$AMR_DATABASES/blast/ref_prok_rep_genomes"
(
    cd "$AMR_DATABASES/blast/ref_prok_rep_genomes" || exit 1
    update_blastdb.pl --decompress ref_prok_rep_genomes
)
```

Check the installed database:

```bash
blastdbcmd \
    -db "$AMR_DATABASES/blast/ref_prok_rep_genomes/ref_prok_rep_genomes" \
    -dbtype nucl -info
```

Set `blast.db` in `config.yaml` to the database prefix, not its containing directory.

Alternative databases must support nucleotide searches and accession-based retrieval of reference metadata, including TaxIDs. Taxonomic names and lineages are resolved using the configured Kraken2 taxonomy files. Record the selected database build.

#### CARD and RGI

Download matching data and ontology archives from the [official CARD website](https://card.mcmaster.ca/download). The tested release is CARD 4.0.2.

CARD database use by commercial organizations requires written permission from McMaster University, including research use. CARD ontology resources are licensed separately under CC BY 4.0. Review the [CARD terms of use](https://card.mcmaster.ca/about) before use.

Place the following archives in a new directory, `$AMR_DATABASES/card/4.0.2/`:

- `card_data.tar.bz2`
- `ontology-v4.0.2.tar.bz2`

Initialize the local RGI database:

```bash
(
    set -e
    cd "$AMR_DATABASES/card/4.0.2" || exit 1
    tar -xjf card_data.tar.bz2

    conda run -n rgi rgi card_annotation -i card.json

    conda run -n rgi rgi load \
        --card_json card.json \
        --card_annotation card_database_v4.0.2.fasta \
        --local

    conda run -n rgi rgi database --version --local
)
```

The resulting directory should contain:

```text
card/4.0.2/
    card_data.tar.bz2
    ontology-v4.0.2.tar.bz2
    card.json
    aro_index.tsv
    aro_categories.tsv
    card_database_v4.0.2.fasta
    localDB/
        card.json
        card_reference.fasta
        loaded_databases.json
```

Set `card.database_path` to the release directory containing `localDB/`. Retain the original archives and ensure RGI can write its required indexes. Do not initialize over an existing installation.

The current reads-based analysis uses canonical protein homolog model references and expects one reference per reported ARO. Alternative CARD releases require compatibility QC.

#### Ontology preparation

The workflow independently annotates assigned ARO identifiers using two ontology resources:

- The original ontology bundled with argNorm.
- A parser-compatible derivative of the selected CARD ontology.

Snakemake prepares the CARD ontology automatically when required, preserving the original archive. The prepared ontology and its provenance manifest are stored under:

```text
workflow/normalization/data/card/<release>/
```

To prepare the ontology separately after configuring the workflow and sample list:

```bash
snakemake ontology_prepare --cores 1
```

Do not replace the original argNorm ontology. Optional ontology checksum settings are documented in `config.example.yaml`.

#### StarAMR and argNorm

StarAMR and argNorm use their installed database and mapping resources.

Check the StarAMR version and database identities:

```bash
staramr --version
staramr db info
```

The pipeline uses StarAMR ResFinder results and argNorm's ResFinder-to-ARO mapping resources. Preserve the bundled argNorm ontology independently of the prepared CARD ontology.

Database and mapping updates require compatibility QC.

## Input data

Place paired-end FASTQ files in the configured input directory:

```text
inputs/
    Sample01_S1_L001_1.fastq.gz
    Sample01_S1_L001_2.fastq.gz
```

Create a headerless `samples.csv` containing one full sample tag per row:

```text
Sample01_S1_L001
```

Use unique sample identifiers without spaces or shell-sensitive characters. The terminal sequencing suffix (`_S1_L001` in this example) is removed from the report directory name, which must also remain unique.

Keep sequencing files and real sample lists outside Git.

## Configuration

If `config.yaml` does not already exist, create it from the example:

```bash
if [ ! -e config.yaml ]; then
    cp config.example.yaml config.yaml
fi
```

Review and edit `config.yaml` to match the local installation, even if it already exists.

| Setting | Purpose |
| --- | --- |
| `all.input_fp` | Input directory |
| `all.output_folder` | Output directory |
| `all.samplelist_fp` | Sample list |
| `all.scripts` | Helper script directory |
| `kraken2.db` | Kraken2 database directory |
| `blast.db` | BLAST database prefix |
| `card.database_path` | CARD release directory |
| `blast.e-value` | BLAST expectation-value limit |
| `blast.max_target` | Maximum BLAST target sequences |
| `threads` | Per-tool CPU allocation |

Set individual database paths or use the `AMR_DATABASES` environment variable with the example configuration. Run the workflow from the repository root. Startup checks require all three configured external databases and a configured sample list, even for optional targets.

## Usage

Activate the main environment and inspect the planned jobs:

```bash
conda activate ar-pipeline
snakemake --cores 6 --dry-run
```

Run the complete workflow for the configured sample list:

```bash
snakemake --cores 6
```

Alternatively, generate the report for an individual sample (using the default output directory):

```bash
snakemake --cores 6 \
    amr/comparison/reports/Sample01/AMR_review.xlsx
```

The Bash launcher also supports Snakemake options:

```bash
bash ar_analysis.sh -d "$PWD" --cores 6
```

The dry run does not execute analytical jobs, but performs startup checks and may create the output directory. Adjust CPU allocation to available hardware and inspect unexpected rerun requirements before execution.

For optional hAMRonization exports:

```bash
snakemake hamronization_exports --cores 6
```

## Output files

Results are stored in the configured output directory (`amr/` by default).

| Directory | Contents |
| --- | --- |
| `metaspades/` | Assembly scaffolds |
| `staramr/` | Native StarAMR results |
| `card/` | RGI contig and reads results |
| `argnorm/` | Normalized detection annotations |
| `dual_ontology/` | Original and updated ontology annotations |
| `taxonomy/` | Kraken2, BLAST and scaffold evidence |
| `analytical/` | Detailed analytical evidence and integrated comparisons |
| `comparison/` | Common detection tables and final reports |
| `hamronized/` | Optional hAMRonization exports |

The main per-sample outputs are:

```text
amr/comparison/reports/Sample01/
    AMR_review.xlsx
    AMR_review.redundancy.tsv
```

All analytical tables and reports are generated automatically through Snakemake.

### Excel report

The per-sample `AMR_review.xlsx` workbook contains the following worksheets:

| Worksheet | Contents |
| --- | --- |
| Overview | Sample summary and interpretation guide |
| AMR determinants | Cross-method ARO comparison |
| Potential hosts | Scaffold-associated taxonomic evidence |
| StarAMR evidence | Individual ResFinder detections |
| RGI contig evidence | Assembly-based detection evidence |
| RGI reads evidence | Read-based detection evidence |
| Genomic pairs | ARO correspondence and genomic overlap |
| Ontology evidence | Original and updated ontology annotations |
| Official classifications | CARD classification records |
| Detection links | Individual detection traceability |
| Normalization exceptions | Unmapped detection diagnostics |

Detailed measurement definitions and interpretation notes are provided within the workbook.

### Interpretation and limitations

- AMR detections and agreement between methods do not establish phenotypic resistance.
- Taxonomic associations from Kraken2 and BLAST do not establish definitive gene-host attribution.
- ARO agreement does not establish a shared genomic locus. Official CARD classifications and ontology-derived associations are distinct.
- Native tool detection criteria are retained. The comparison introduces no additional numerical AMR detection thresholds.
- Changes to detection tools or reference databases require compatibility QC.

The pipeline has undergone scoped QC. Complete all-sample QC, clean deployment and further reporting development remain pending.

See [TODO.md](TODO.md) for outstanding work.
