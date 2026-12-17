import pandas as pd
import os
import re

# Load pipeline settings from the configuration file in the project directory.
configfile: "config.yaml"

include: "workflow/setup/database_config.smk"

output_folder = config["all"]["output_folder"]
scripts_dir = os.path.join(workflow.basedir, config["all"]["scripts"])

# Read sample identifiers from the first column of the sample list.
# The CSV file has no header, and each row represents one sample.
sample_file = config["all"]["samplelist_fp"]

tags = list(pd.read_csv(sample_file, header=None).iloc[:, 0])

# Remove sequencing suffixes (e.g. _S1_L001) to create shorter report names.
sample_names = [
    re.sub(r"_S\d+_L\d+$", "", tag)
    for tag in tags
]

# Create the output directory if it does not already exist.
os.makedirs(output_folder, exist_ok=True)

# Include the primary normalization, ontology, evidence, taxonomy and reporting rules.
include: "workflow/ontology/rules.smk"
include: "workflow/normalization/rules.smk"
include: "workflow/evidence/rules.smk"
include: "workflow/evidence/taxonomy/rules.smk"
include: "workflow/comparison/rules.smk"
include: "workflow/reporting/rules.smk"


# Define all expected workflow outputs.
# Snakemake uses this rule as the default target to determine which analyses and reports need to be generated.
rule all:
    default_target: True
    input:
        # Genome assembly and StarAMR resistance gene detection
        scaffolds=expand(output_folder + "/metaspades/{tag}/scaffolds.fasta", tag=tags),
        results=expand(output_folder + "/staramr/{tag}/results.xlsx", tag=tags),

        # Scaffold taxonomy linked to normalized AMR detections.
        taxonomy_reports=expand(output_folder + "/taxonomy/reports/{tag}_taxonomy.tsv",tag=tags),


        # CARD/RGI resistance gene detection from assembled contigs and raw reads
        card_contig=expand(output_folder + "/card/contig/{tag}_RGI.txt", tag=tags),
        card_reads=expand(output_folder + "/card/reads/{tag}_RGI.gene_mapping_data.txt", tag=tags),


        # Initial normalization precedes independent dual-ontology annotation.
        argnorm_staramr=expand(output_folder + "/argnorm/staramr/{tag}_staramr_argnorm_resfinder.tsv",tag=tags),
        argnorm_rgi_contig=expand(output_folder + "/argnorm/rgi/contig/{tag}_rgi_argnorm_contig.tsv",tag=tags),
        argnorm_rgi_reads=expand(output_folder + "/argnorm/rgi/reads/{tag}_rgi_argnorm_reads.tsv",tag=tags),

        # Shared analytical evidence tables for each sample
        analytical_scaffolds=expand(output_folder + "/analytical/{tag}/scaffolds.tsv", tag=tags),
        analytical_blast=expand(output_folder + "/analytical/{tag}/blast_alignments.tsv", tag=tags),
        analytical_alleles=expand(output_folder + "/analytical/{tag}/reference_alleles.tsv", tag=tags),
        analytical_staramr=expand(output_folder + "/analytical/{tag}/staramr_evidence.tsv", tag=tags),
        analytical_rgi_contig=expand(output_folder + "/analytical/{tag}/rgi_contig_evidence.tsv", tag=tags),
        analytical_rgi_reads_alleles=expand(output_folder + "/analytical/{tag}/rgi_reads_allele_evidence.tsv", tag=tags),
        analytical_rgi_reads_genes=expand(output_folder + "/analytical/{tag}/rgi_reads_gene_evidence.tsv", tag=tags),
        analytical_rgi_reads_mapping=expand(output_folder + "/analytical/{tag}/rgi_reads_mapping_summary.tsv", tag=tags),
        analytical_rgi_reads_omitted=expand(output_folder + "/analytical/{tag}/rgi_reads_omitted_references.tsv", tag=tags),

        # Extended AMR-associated scaffold and taxonomy evidence
        analytical_scaffold_evidence=expand(output_folder + "/analytical/{tag}/scaffold_evidence.tsv", tag=tags),
        analytical_blast_evidence=expand(output_folder + "/analytical/{tag}/blast_alignment_evidence.tsv", tag=tags),
        analytical_amr_blast_associations=expand(output_folder + "/analytical/{tag}/amr_blast_associations.tsv", tag=tags),
        analytical_detection_taxonomy=expand(output_folder + "/analytical/{tag}/detection_taxonomy_summary.tsv", tag=tags),

        # Integrated per-sample ontology evidence
        ontology_evidence=expand(output_folder + "/analytical/{tag}/ontology_evidence.json", tag=tags),

        # Generate the final per-sample workbook and its redundancy audit.
        amr_review=expand(output_folder + "/comparison/reports/{sample}/AMR_review.xlsx", sample=sample_names),
        amr_review_audit=expand(output_folder + "/comparison/reports/{sample}/AMR_review.redundancy.tsv", sample=sample_names)


# Assemble paired-end sequencing reads into scaffolds using metaSPAdes.
rule metaspades:
    input:
        # Locate the forward (R1) and reverse (R2) FASTQ files for each sample.
        r1=lambda wildcards: os.path.join(config["all"]["input_fp"], f"{wildcards.tag}_1.fastq.gz"),
        r2=lambda wildcards: os.path.join(config["all"]["input_fp"], f"{wildcards.tag}_2.fastq.gz")

    output:
        # Store the assembly directory and the resulting scaffolds FASTA file.
        metaspades=directory("{output_folder}/metaspades/{tag}"),
        scaffolds="{output_folder}/metaspades/{tag}/scaffolds.fasta"

    threads:
        # Use the number of threads specified under metaspades in config.yaml.
        config["metaspades"]["threads"]

    shell:
        """
        metaspades.py \
            -1 "{input.r1}" \
            -2 "{input.r2}" \
            -o "{output.metaspades}" \
            -t {threads}
        """


# Identify antimicrobial resistance genes in assembled scaffolds using StarAMR.
rule staramr:
    input:
        # Use the scaffolds generated by metaSPAdes.
        metaspades = "{output_folder}/metaspades/{tag}/scaffolds.fasta"

    output:
        # Save StarAMR results, including the Excel report and ResFinder hits.
        # Only StarAMR ResFinder hits feed the current comparison; PointFinder support remains pending.
        staramr = directory("{output_folder}/staramr/{tag}/"),
        results = "{output_folder}/staramr/{tag}/results.xlsx",
        resfinder = "{output_folder}/staramr/{tag}/resfinder.tsv"

    threads:
        # Read the number of threads from config.yaml.
        config["staramr"]["threads"]

    shell:
        """
        # StarAMR requires its output directory not to exist.
        rm -rf -- "{output.staramr}"
        staramr search \
            -o "{output.staramr}" \
            "{input.metaspades}" \
            -n {threads}
        """


# Track stable loaded CARD resources used by both RGI analyses.
# Generated search indexes remain managed by RGI.

from functools import lru_cache as _rgi_reference_cache


@_rgi_reference_cache(maxsize=None)
def rgi_detection_resource_files(mode):
    from pathlib import Path

    root = Path(
        os.path.expandvars(config["card"]["database_path"])
    ).expanduser().resolve() / "localDB"

    files = [
        root / "card.json",
        root / "loaded_databases.json",
    ]

    if mode == "reads":
        files.append(root / "card_reference.fasta")
    elif mode != "contig":
        raise ValueError(f"Unknown RGI analysis mode: {mode}")

    for path in files:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(
                f"Missing or empty loaded CARD resource: {path}"
            )

    return tuple(str(path) for path in files)


@_rgi_reference_cache(maxsize=None)
def rgi_detection_resource_identity(mode):
    import hashlib
    import json
    from pathlib import Path

    records = []

    for filename in rgi_detection_resource_files(mode):
        path = Path(filename)

        with path.open("rb") as handle:
            checksum = hashlib.file_digest(
                handle, "sha256"
            ).hexdigest()

        records.append({
            "path": str(path),
            "sha256": checksum,
        })

    encoded = json.dumps(
        records, sort_keys=True
    ).encode("utf-8")

    return hashlib.sha256(encoded).hexdigest()


# Identify AMR determinants in assembled scaffolds using RGI.
rule rgi_contig:
    input:
        card_resources=lambda wildcards: rgi_detection_resource_files("contig"),
        # Use the scaffolds generated by metaSPAdes.
        scaffolds = "{output_folder}/metaspades/{tag}/scaffolds.fasta"
    output:
        # Store the RGI resistance gene detection results.
        "{output_folder}/card/contig/{tag}_RGI.txt",
        "{output_folder}/card/contig/{tag}_RGI.json"
    threads:
        # Read the number of threads from config.yaml.
        config["card"]["threads"]
    params:
        card_resource_identity=lambda wildcards: rgi_detection_resource_identity("contig"),
        # Directory containing the local CARD database.
        card_dir = config["card"]["database_path"],

        # Absolute path to the original assembly file.
        input_scaffolds = lambda wc: os.path.abspath(
            os.path.join(output_folder, "metaspades", wc.tag, "scaffolds.fasta")
        ),

        # Temporary symbolic link used to access the assembly while running RGI from the CARD database directory.
        input_alias = lambda wc: os.path.abspath(
            os.path.join(output_folder, "card", "contig", f"{wc.tag}_scaffolds.fasta")
        ),

        # Prefix for the RGI output files.
        output_prefix = lambda wc: os.path.abspath(
            os.path.join(output_folder, "card", "contig", f"{wc.tag}_RGI")
        )
    shell:
        """
        # Create the output directory and a symbolic link to the assembly.
        mkdir -p "$(dirname "{params.output_prefix}")"
        ln -sf "{params.input_scaffolds}" "{params.input_alias}"

        # Remove the temporary symbolic link when the shell exits.
        trap 'rm -f "{params.input_alias}"' EXIT

        # Run RGI from the local CARD database directory.
        cd "{params.card_dir}" &&
        conda run --no-capture-output -n rgi \
            rgi main \
            -i "{params.input_alias}" \
            -o "{params.output_prefix}" \
            -t contig \
            -a BLAST \
            -n {threads} \
            -d wgs \
            --local \
            --clean
        """

# Identify antimicrobial resistance genes directly from paired-end reads using CARD/RGI's read-mapping workflow (RGI bwt with KMA).
rule rgi_reads:
    input:
        card_resources=lambda wildcards: rgi_detection_resource_files("reads"),
        # Use the original paired-end FASTQ files for each sample.
        r1 = lambda wc: os.path.join(config["all"]["input_fp"], f"{wc.tag}_1.fastq.gz"),
        r2 = lambda wc: os.path.join(config["all"]["input_fp"], f"{wc.tag}_2.fastq.gz")
    output:
        # Retain native gene, allele, KMA and mapping files required for downstream evidence.
        gene_mapping = "{output_folder}/card/reads/{tag}_RGI.gene_mapping_data.txt",
        allele_mapping = "{output_folder}/card/reads/{tag}_RGI.allele_mapping_data.txt",
        allele_json = "{output_folder}/card/reads/{tag}_RGI.allele_mapping_data.json",
        kma_results = "{output_folder}/card/reads/{tag}_RGI.temp.sam.temp.res",
        kma_consensus = "{output_folder}/card/reads/{tag}_RGI.temp.sam.temp.fsa",
        kma_alignment = "{output_folder}/card/reads/{tag}_RGI.temp.sam.temp.aln",
        kma_vcf = "{output_folder}/card/reads/{tag}_RGI.temp.sam.temp.vcf.gz",
        coverage_histogram = "{output_folder}/card/reads/{tag}_RGI.coverage_all_positions.temp.txt",
        idxstats = "{output_folder}/card/reads/{tag}_RGI.temp.txt",
        overall_mapping_stats = "{output_folder}/card/reads/{tag}_RGI.overall_mapping_stats.txt",
        artifacts_mapping_stats = "{output_folder}/card/reads/{tag}_RGI.artifacts_mapping_stats.txt",
        reference_mapping_stats = "{output_folder}/card/reads/{tag}_RGI.reference_mapping_stats.txt"
    threads:
        # Read the number of threads from config.yaml.
        config["card"]["threads"]
    params:
        card_resource_identity=lambda wildcards: rgi_detection_resource_identity("reads"),
        # Directory containing the local CARD database.
        card_dir = config["card"]["database_path"],

        # Absolute input paths are required because the shell command changes its working directory before running RGI.
        r1 = lambda wc: os.path.abspath(os.path.join(config["all"]["input_fp"], f"{wc.tag}_1.fastq.gz")),
        r2 = lambda wc: os.path.abspath(os.path.join(config["all"]["input_fp"], f"{wc.tag}_2.fastq.gz")),

        # Prefix for the read-based RGI output files.
        output_prefix = lambda wc: os.path.abspath(
            os.path.join(output_folder, "card", "reads", f"{wc.tag}_RGI")
        )
    shell:
        """
        # Create the output directory if it does not exist.
        mkdir -p "$(dirname "{params.output_prefix}")"

        # Run read mapping using KMA and the locally installed CARD database.
        cd "{params.card_dir}" &&
        conda run --no-capture-output -n rgi \
            rgi bwt \
            -1 "{params.r1}" \
            -2 "{params.r2}" \
            -a kma \
            -n {threads} \
            -o "{params.output_prefix}" \
            --local
        """

# Sample workflow resources without making monitoring failures fatal.
onstart:
    global _amr_performance_monitor
    _amr_performance_monitor = None
    try:
        import runpy
        from pathlib import Path

        monitor_path = (
            Path(workflow.basedir)
            / "workflow/setup/performance_monitor.py"
        )

        monitor_class = runpy.run_path(
            str(monitor_path)
        )["PerformanceMonitor"]

        _amr_performance_monitor = monitor_class()
    except Exception as error:
        print("Performance monitoring unavailable:", error)

onsuccess:
    try:
        monitor = globals().get("_amr_performance_monitor")
        if monitor is not None:
            monitor.finish("successful", log)
    except Exception as error:
        print("Performance summary unavailable:", error)

onerror:
    try:
        monitor = globals().get("_amr_performance_monitor")
        if monitor is not None:
            monitor.finish("failed", log)
    except Exception as error:
        print("Performance summary unavailable:", error)

# Optional standardized AMR interoperability exports.
include: "workflow/hamronization.smk"
