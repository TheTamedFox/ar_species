# Optional hAMRonization interoperability exports.
#
# These rules consume native AMR detection outputs independently of the primary analytical reporting pipeline.
#
# Request explicitly:
#   snakemake hamronization_exports --cores N
#
# Current implementation: hAMRonization 1.3.1.
# Comparison with newer versions is deferred to investigation O05.
# Standardized outputs are not authoritative inputs for AMR_review.xlsx.


# Convert native StarAMR ResFinder detections to standardized TSV.
rule hamronize_staramr:
    input:
        # ResFinder resistance gene detections produced by StarAMR.
        resfinder = "{output_folder}/staramr/{tag}/resfinder.tsv",

        # Header template used when no resistance genes are detected.
        empty_header = os.path.join(scripts_dir, "hamronized_empty_header.tsv")


    output:
        # Standardized TSV file for each sample.
        "{output_folder}/hamronized/staramr/{tag}.tsv"

    params:
        # Record the automatically detected StarAMR and ResFinder versions.
        software_version = config["hamronization"]["analysis_software_version"],
        database_version = config["hamronization"]["reference_database_version"],


    shell:
        """
        if [ "$(wc -l < "{input.resfinder}")" -le 1 ]; then
            cp "{input.empty_header}" "{output}"
        else
            conda run --no-capture-output -n hamronization \
                hamronize staramr \
                "{input.resfinder}" \
                --format tsv \
                --output "{output}" \
                --analysis_software_version {params.software_version} \
                --reference_database_version {params.database_version}
        fi
        """


# Convert native contig-based RGI detections to standardized TSV.
rule hamronize_rgi_contig:
    input:
        # Original RGI results generated from assembled scaffolds.
        rgi_contig = "{output_folder}/card/contig/{tag}_RGI.txt",

        # Standard header for samples without RGI detections.
        empty_header = os.path.join(scripts_dir, "hamronized_empty_header.tsv")
    output:
        # Standardized RGI results for each sample.
        "{output_folder}/hamronized/rgi/contig/{tag}.tsv"
    params:
        # Record the RGI software version and CARD database version.
        software_version = config["hamronization"]["rgi_software_version"],
        database_version = config["card"]["database_version"]
    shell:
        """
        # Create the output directory if it does not exist.
        mkdir -p "$(dirname "{output}")"

        # Preserve a valid TSV header when RGI reports no detections.
        if [ "$(wc -l < "{input.rgi_contig}")" -le 1 ]; then
            cp "{input.empty_header}" "{output}"
        else
            # Convert nonempty RGI results as before.
            conda run --no-capture-output -n hamronization \
                hamronize rgi \
                "{input.rgi_contig}" \
                --format tsv \
                --output "{output}" \
                --analysis_software_version {params.software_version} \
                --reference_database_version {params.database_version} \
                --input_file_name {wildcards.tag}_contigs
        fi
        """


# Convert RGI gene-level results and enrich them with native allele depth.
rule hamronize_rgi_reads:
    input:
        # Gene-level detections and allele-level mapping statistics from RGI bwt.
        gene_mapping = "{output_folder}/card/reads/{tag}_RGI.gene_mapping_data.txt",
        allele_mapping = "{output_folder}/card/reads/{tag}_RGI.allele_mapping_data.txt",
        empty_header = os.path.join(scripts_dir, "hamronized_empty_header.tsv")
    output:
        # Final standardized TSV with additional coverage depth information.
        "{output_folder}/hamronized/rgi/reads/{tag}.tsv"
    params:
        # Record the RGI software version and CARD database version.
        software_version = config["hamronization"]["rgi_software_version"],
        database_version = config["card"]["database_version"]
    run:
        import pandas as pd
        import os

        # Define a temporary file for the initial hAMRonization output.
        raw_output = str(output[0]) + ".raw"

        # Create the output directory if necessary.
        os.makedirs(os.path.dirname(str(output[0])), exist_ok=True)

        try:
            # Standardize the RGI gene-mapping results using hAMRonization.
            shell("""
                conda run --no-capture-output -n hamronization \
                    hamronize rgi \
                    "{input.gene_mapping}" \
                    --format tsv \
                    --output "{raw_output}" \
                    --analysis_software_version {params.software_version} \
                    --reference_database_version {params.database_version} \
                    --input_file_name {wildcards.tag}_reads
            """)

            # Use the standard header when hAMRonization returns zero detections.
            source = input.empty_header if os.path.getsize(raw_output) == 0 else raw_output

            # Read the standardized results while preserving accession identifiers as strings.
            gene_df = pd.read_csv(
                source, sep="\t",
                dtype={"reference_accession": "string"}
            )

            # Read the allele-mapping results containing coverage depth information.
            allele_df = pd.read_csv(
                input.allele_mapping, sep="\t",
                dtype={"ARO Accession": "string"}
            )

            # Require unique ARO accessions to avoid ambiguous depth assignments.
            if allele_df["ARO Accession"].duplicated().any():
                raise ValueError(
                    f"Duplicate ARO accessions in {input.allele_mapping}"
                )

            # Create a lookup table linking each ARO accession to its depth.
            depth_map = allele_df.set_index("ARO Accession")["Depth"]

            # Add coverage depth to standardized detections by matching ARO accessions.
            gene_df["coverage_depth"] = (
                gene_df["reference_accession"].map(depth_map)
            )

            # Save the enriched standardized results.
            gene_df.to_csv(output[0], sep="\t", index=False)
        finally:
            if os.path.exists(raw_output):
                os.remove(raw_output)


# Optional entry point for standardized exports across all samples.
rule hamronization_exports:
    input:
        expand(
            output_folder + "/hamronized/summary/per_sample/{tag}.tsv",
            tag=tags,
        ),
        expand(
            output_folder + "/hamronized/summary/per_sample/{tag}.html",
            tag=tags,
        )


# Generate standardized TSV and interactive HTML summaries per sample.
rule hamronize_sample:
    input:
        # Standardized results from the three analysis approaches.
        staramr = output_folder + "/hamronized/staramr/{tag}.tsv",
        rgi_contig = output_folder + "/hamronized/rgi/contig/{tag}.tsv",
        rgi_reads = output_folder + "/hamronized/rgi/reads/{tag}.tsv"
    output:
        # Per-sample TSV and interactive HTML summaries.
        tsv = output_folder + "/hamronized/summary/per_sample/{tag}.tsv",
        html = output_folder + "/hamronized/summary/per_sample/{tag}.html"
    shell:
        """
        # Create the directory for per-sample summaries.
        mkdir -p "$(dirname "{output.tsv}")"

        # Generate a tabular TSV summary of the three analysis outputs.
        conda run --no-capture-output -n hamronization \
            hamronize summarize -t tsv \
            -o "{output.tsv}" \
            "{input.staramr}" "{input.rgi_contig}" "{input.rgi_reads}"

        # Generate an interactive HTML summary of the same results.
        conda run --no-capture-output -n hamronization \
            hamronize summarize -t interactive \
            -o "{output.html}" \
            "{input.staramr}" "{input.rgi_contig}" "{input.rgi_reads}"
        """


# Historical combined summary, available only when explicitly requested.
rule hamronize_summary:
    input:
        # Collect standardized StarAMR, RGI contig and RGI read results.
        expand(output_folder + "/hamronized/staramr/{tag}.tsv", tag=tags)
        + expand(output_folder + "/hamronized/rgi/contig/{tag}.tsv", tag=tags)
        + expand(output_folder + "/hamronized/rgi/reads/{tag}.tsv", tag=tags)

    output:
        # Combined TSV and interactive HTML summaries.
        tsv = output_folder + "/hamronized/summary/combined_report.tsv",
        html = output_folder + "/hamronized/summary/combined_report.html"

    shell:
        """
        # Create the summary output directory if necessary.
        mkdir -p "$(dirname "{output.tsv}")"

        # Generate a combined tabular report from all input files.
        conda run --no-capture-output -n hamronization \
            hamronize summarize -t tsv \
            -o "{output.tsv}" {input:q}

        # Generate an interactive HTML report from the same inputs.
        conda run --no-capture-output -n hamronization \
            hamronize summarize -t interactive \
            -o "{output.html}" {input:q}
        """
