# Snakemake rules: evidence



# Generate extended StarAMR analytical evidence for each sample.
rule staramr_evidence:
    input:
        common="{output_folder}/comparison/staramr/{tag}.tsv",
        fasta="{output_folder}/metaspades/{tag}/scaffolds.fasta",
        script=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "staramr_evidence.py"
        ),
        coordinate_module=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "genomic_coordinates.py"
        )
    output:
        evidence="{output_folder}/analytical/{tag}/staramr_evidence.tsv"
    threads: 1
    shell:
        """
        python -B -m workflow.evidence.staramr_evidence \
            --tag "{wildcards.tag}" \
            --common "{input.common}" \
            --fasta "{input.fasta}" \
            --output "{output.evidence}"
        """




# Build extended contig-based RGI analytical evidence.
# Assemble contig evidence from native RGI records and assembly sequences.
# Track all local scientific and correspondence modules as dependencies.
rule rgi_contig_evidence:
    input:
        common="{output_folder}/comparison/rgi/contig/{tag}.tsv",
        native="{output_folder}/card/contig/{tag}_RGI.txt",
        supplementary="{output_folder}/card/contig/{tag}_RGI.json",
        fasta="{output_folder}/metaspades/{tag}/scaffolds.fasta",
        script=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "rgi_contig/rgi_contig_evidence.py"
        ),
        correspondence_module=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "rgi_contig/rgi_record_correspondence.py"
        ),
        measurements_module=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "rgi_contig/rgi_contig_measurements.py"
        ),
        coordinates_module=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "rgi_contig/rgi_contig_coordinates.py"
        ),
        coordinate_module=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "genomic_coordinates.py"
        )
    output:
        evidence="{output_folder}/analytical/{tag}/rgi_contig_evidence.tsv"
    threads: 1
    shell:
        """
        python -B -m workflow.evidence.rgi_contig.rgi_contig_evidence \
            --tag "{wildcards.tag}" \
            --common "{input.common}" \
            --native "{input.native}" \
            --json "{input.supplementary}" \
            --fasta "{input.fasta}" \
            --output "{output.evidence}"
        """



# Generate reference, extended allele and gene evidence sequentially.
# Use the RGI environment for allele sequence and variant processing.
# All three analytical tables remain explicit outputs.
rule rgi_reads_evidence:
    input:
        common="{output_folder}/comparison/rgi/reads/{tag}.tsv",
        native_alleles="{output_folder}/card/reads/{tag}_RGI.allele_mapping_data.txt",
        gene_script=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "rgi_reads/build_rgi_reads_gene_evidence.py"
        ),
        allele_json="{output_folder}/card/reads/{tag}_RGI.allele_mapping_data.json",
        kma="{output_folder}/card/reads/{tag}_RGI.temp.sam.temp.res",
        fasta="{output_folder}/card/reads/{tag}_RGI.temp.sam.temp.fsa",
        alignment="{output_folder}/card/reads/{tag}_RGI.temp.sam.temp.aln",
        vcf="{output_folder}/card/reads/{tag}_RGI.temp.sam.temp.vcf.gz",
        histogram="{output_folder}/card/reads/{tag}_RGI.coverage_all_positions.temp.txt",
        script=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "rgi_reads/rgi_reads_allele_evidence.py"
        ),
        modules=[
            os.path.join(
                workflow.basedir, "workflow", "evidence", name
            )
            for name in [
                "records/reference_allele_records.py",
                "rgi_reads/rgi_reads_reference_alignment.py",
                "rgi_reads/rgi_reads_kma_coverage.py",
                "rgi_reads/rgi_reads_sequence_evidence.py",
                "rgi_reads/rgi_reads_variant_evidence.py",
            ]
        ]
    output:
        base="{output_folder}/analytical/{tag}/reference_alleles.tsv",
        alleles="{output_folder}/analytical/{tag}/rgi_reads_allele_evidence.tsv",
        genes="{output_folder}/analytical/{tag}/rgi_reads_gene_evidence.tsv"
    threads: 1
    shell:
        """
        python -B -m workflow.evidence.records.reference_allele_records \\
            --tag {wildcards.tag:q} \\
            --common-reads {input.common:q} \\
            --native-alleles {input.native_alleles:q} \\
            --output {output.base:q}

        conda run --no-capture-output -n rgi python -B -m workflow.evidence.rgi_reads.rgi_reads_allele_evidence \
            --tag "{wildcards.tag}" \
            --base "{output.base}" \
            --json "{input.allele_json}" \
            --kma "{input.kma}" \
            --fasta "{input.fasta}" \
            --alignment "{input.alignment}" \
            --vcf "{input.vcf}" \
            --histogram "{input.histogram}" \
            --output "{output.alleles}"

        python -B -m workflow.evidence.rgi_reads.build_rgi_reads_gene_evidence \
            --tag "{wildcards.tag}" \
            --common "{input.common}" \
            --alleles "{output.alleles}" \
            --output "{output.genes}"
        """



# Generate sample-level RGI mapping evidence and omitted references.
rule rgi_reads_mapping:
    input:
        alleles="{output_folder}/card/reads/{tag}_RGI.allele_mapping_data.txt",
        allele_json="{output_folder}/card/reads/{tag}_RGI.allele_mapping_data.json",
        idxstats="{output_folder}/card/reads/{tag}_RGI.temp.txt",
        overall="{output_folder}/card/reads/{tag}_RGI.overall_mapping_stats.txt",
        artifacts="{output_folder}/card/reads/{tag}_RGI.artifacts_mapping_stats.txt",
        references="{output_folder}/card/reads/{tag}_RGI.reference_mapping_stats.txt",
        script=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "rgi_reads/rgi_reads_mapping_summary.py"
        ),
        modules=[
            os.path.join(
                workflow.basedir, "workflow", "evidence", name
            )
            for name in [
                "rgi_reads/rgi_reads_reference_alignment.py",
                "records/reference_allele_records.py",
            ]
        ]
    output:
        summary="{output_folder}/analytical/{tag}/rgi_reads_mapping_summary.tsv",
        omitted="{output_folder}/analytical/{tag}/rgi_reads_omitted_references.tsv"
    threads: 1
    shell:
        """
        python -B -m workflow.evidence.rgi_reads.rgi_reads_mapping_summary \
            --tag "{wildcards.tag}" \
            --alleles "{input.alleles}" \
            --idxstats "{input.idxstats}" \
            --overall "{input.overall}" \
            --artifacts "{input.artifacts}" \
            --references "{input.references}" \
            --json "{input.allele_json}" \
            --summary-output "{output.summary}" \
            --omitted-output "{output.omitted}"
        """
