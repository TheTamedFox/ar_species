# Snakemake rules: normalization



# Assign ARO identifiers to native ResFinder hits using argNorm mapping resources.
rule staramr_normalize:
    input:
        original_ontology=lambda wildcards: argnorm_original_ontology(),
        mapping_resources=lambda wildcards: argnorm_resfinder_resources(),
        resfinder = "{output_folder}/staramr/{tag}/resfinder.tsv",
        script = os.path.join(
            workflow.basedir,
            "workflow",
            "normalization",
            "normalize_staramr_resfinder.py"
        )
    output:
        "{output_folder}/argnorm/staramr/{tag}_staramr_argnorm_resfinder.tsv"
    shell:
        """
        # Normalize the StarAMR/ResFinder results.
        python "{input.script}" "{input.resfinder}" "{output}"
        """



# Normalize contig-based CARD/RGI resistance gene detections.
# Preserve RGI's original ARO identifiers and detection evidence.
rule rgi_contig_normalize:
    input:
        rgi = "{output_folder}/card/contig/{tag}_RGI.txt",
        original_ontology=lambda wildcards: argnorm_original_ontology(),
        script = os.path.join(
            workflow.basedir,
            "workflow",
            "normalization",
            "normalize_rgi.py"
        )
    output:
        "{output_folder}/argnorm/rgi/contig/{tag}_rgi_argnorm_contig.tsv"
    shell:
        """
        # Standardize and annotate RGI contig detections
        # using argNorm's installed ontology.
        conda run --no-capture-output -n argnorm python "{input.script}" \
            "{input.rgi}" "{output}" contig
        """



# Normalize read-based CARD/RGI resistance gene detections.
# Preserve RGI's original ARO identifiers and detection evidence.
rule rgi_reads_normalize:
    input:
        rgi = "{output_folder}/card/reads/{tag}_RGI.gene_mapping_data.txt",
        original_ontology=lambda wildcards: argnorm_original_ontology(),
        script = os.path.join(
            workflow.basedir,
            "workflow",
            "normalization",
            "normalize_rgi.py"
        )
    output:
        "{output_folder}/argnorm/rgi/reads/{tag}_rgi_argnorm_reads.tsv"
    shell:
        """
        # Standardize and annotate RGI read-based detections
        # using argNorm's installed ontology.
        conda run --no-capture-output -n argnorm python "{input.script}" \
            "{input.rgi}" "{output}" reads
        """



# Convert dual-ontology StarAMR detections to the shared comparison format.
rule staramr_common:
    input:
        data="{output_folder}/dual_ontology/staramr/{tag}_staramr_argnorm_resfinder.tsv",
        # Locate the script that converts normalized results into the common comparison format.
        script= os.path.join(
            workflow.basedir,
            "workflow",
            "normalization",
            "to_common_format.py"
        )
    output:
        # Standardized comparison table for each sample.
        "{output_folder}/comparison/staramr/{tag}.tsv"
    shell:
        """
        # Convert the results and label their tool and analysis source.
        python "{input.script}" "{input.data}" "{output}" "StarAMR" "ResFinder"
        """



# Convert dual-ontology RGI contig detections to the shared comparison format.
rule rgi_contig_common:
    input:
        data="{output_folder}/dual_ontology/rgi/contig/{tag}_rgi_argnorm_contig.tsv",
        # Locate the script responsible for converting normalized results into the common comparison format.
        script= os.path.join(
            workflow.basedir,
            "workflow",
            "normalization",
            "to_common_format.py"
        )
    output:
        # Common-format comparison table for contig-based RGI detections.
        "{output_folder}/comparison/rgi/contig/{tag}.tsv"
    shell:
        """
        # Convert the results and label their source as RGI contig analysis.
        python "{input.script}" "{input.data}" "{output}" "RGI" "contig"
        """



# Convert dual-ontology RGI reads detections to the shared comparison format.
rule rgi_reads_common:
    input:
        data="{output_folder}/dual_ontology/rgi/reads/{tag}_rgi_argnorm_reads.tsv",
        # Locate the script responsible for converting normalized results into the common comparison format.
        script= os.path.join(
            workflow.basedir,
            "workflow",
            "normalization",
            "to_common_format.py"
        )
    output:
        # Common-format comparison table for read-based RGI detections.
        "{output_folder}/comparison/rgi/reads/{tag}.tsv"
    shell:
        """
        # Convert the results and label their source as RGI read-based analysis.
        python "{input.script}" "{input.data}" "{output}" "RGI" "reads"
        """
