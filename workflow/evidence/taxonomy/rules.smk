# Snakemake rules: evidence/taxonomy




# Select unique AMR-associated scaffolds for taxonomic analysis.
# Use raw StarAMR and RGI contig detections so changes to argNorm or CARD ontology annotations do not invalidate taxonomy searches.
# StarAMR and RGI Perfect/Strict detections qualify for selection.
# RGI Loose detections do not independently select scaffolds.
rule taxonomy_select:
    input:
        # Original MetaSPAdes assembly.
        assembly="{output_folder}/metaspades/{tag}/scaffolds.fasta",

        # Raw detection results, independent of ontology annotation.
        staramr="{output_folder}/staramr/{tag}/resfinder.tsv",
        rgi_contig="{output_folder}/card/contig/{tag}_RGI.txt",

        # Selector script.
        selector=os.path.join(
            scripts_dir, "select_scaffolds_from_raw.py"
        )

    output:
        # Each qualifying scaffold appears exactly once.
        fasta="{output_folder}/taxonomy/scaffolds/{tag}.fasta"

    shell:
        """
        python {input.selector:q} \
            --tag {wildcards.tag:q} \
            --assembly {input.assembly:q} \
            --staramr {input.staramr:q} \
            --rgi-contig {input.rgi_contig:q} \
            --fasta-out {output.fasta:q}
        """




# Preserve all normalized AMR detections and their scaffold IDs.
# Unlike scaffold selection, detection links use the dual-ontology comparison tables.
# All detections remain separate, including RGI Loose hits and matching gene calls from different tools.
rule taxonomy_links:
    input:
        # Standardized and annotated detection tables.
        staramr="{output_folder}/comparison/staramr/{tag}.tsv",
        rgi_contig="{output_folder}/comparison/rgi/contig/{tag}.tsv",

        # Association generator script.
        script=os.path.join(
            scripts_dir, "build_detection_scaffold_links.py"
        )

    output:
        # Complete detection-to-scaffold associations.
        links="{output_folder}/taxonomy/associations/{tag}.tsv"

    shell:
        """
        python {input.script:q} \
            --tag {wildcards.tag:q} \
            --staramr {input.staramr:q} \
            --rgi-contig {input.rgi_contig:q} \
            --links-out {output.links:q}
        """



# Classify each unique AMR-associated scaffold once with Kraken2.
# The same scaffold may contain multiple resistance genes, but its sequence only needs one taxonomic classification per sample.
rule kraken2:
    input:
        fasta="{output_folder}/taxonomy/scaffolds/{tag}.fasta",
        database_files=lambda wildcards: taxonomy_database_files("kraken2"),
        script=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "taxonomy/taxonomy_search.py"
        ),
        identity_module=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "taxonomy/database_identity.py"
        )
    output:
        kraken="{output_folder}/taxonomy/kraken2/{tag}.txt",
        provenance="{output_folder}/taxonomy/kraken2/{tag}.execution.json"
    threads:
        config["kraken2"]["threads"]
    params:
        database=config["kraken2"]["db"],
        identity=lambda wildcards: taxonomy_database_fingerprint("kraken2")
    shell:
        """
        python -B -m workflow.evidence.taxonomy.taxonomy_search \
            --tool kraken2 \
            --database {params.database:q} \
            --fasta {input.fasta:q} \
            --output {output.kraken:q} \
            --provenance {output.provenance:q} \
            --threads {threads} \
            --expected-identity {params.identity:q}
        """




# Search each unique AMR-associated scaffold once with BLASTn.
# Retain the original BLAST output order and all 11 alignment fields.
# Preserve individual alignments without merging them.
rule blastn:
    input:
        fasta="{output_folder}/taxonomy/scaffolds/{tag}.fasta",
        database_files=lambda wildcards: taxonomy_database_files("blast"),
        script=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "taxonomy/taxonomy_search.py"
        ),
        identity_module=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "taxonomy/database_identity.py"
        )
    output:
        blast="{output_folder}/taxonomy/blast/{tag}.tsv",
        provenance="{output_folder}/taxonomy/blast/{tag}.execution.json"
    threads:
        config["blast"]["threads"]
    params:
        blast_db=config["blast"]["db"],
        evalue=config["blast"]["e-value"],
        max_target=config["blast"]["max_target"],
        identity=lambda wildcards: taxonomy_database_fingerprint("blast")
    shell:
        """
        python -B -m workflow.evidence.taxonomy.taxonomy_search \
            --tool blastn \
            --database {params.blast_db:q} \
            --fasta {input.fasta:q} \
            --output {output.blast:q} \
            --provenance {output.provenance:q} \
            --threads {threads} \
            --expected-identity {params.identity:q} \
            --evalue {params.evalue:q} \
            --max-target {params.max_target}
        """



# Collect native taxonomy results and build extended evidence.
# Preserve detection correspondence, provenance and every table.
# Native Kraken2 and BLAST searches remain independent.
rule taxonomy_evidence:
    input:
        links="{output_folder}/taxonomy/associations/{tag}.tsv",
        taxonomy_files=lambda wildcards: taxonomy_database_files("taxonomy"),
        collector=os.path.join(
            scripts_dir, "collect_scaffold_taxonomy.py"
        ),
        scaffold_module=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "records/scaffold_records.py"
        ),
        blast_module=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "records/blast_alignment_records.py"
        ),
        staramr="{output_folder}/analytical/{tag}/staramr_evidence.tsv",
        rgi_contig="{output_folder}/analytical/{tag}/rgi_contig_evidence.tsv",
        assembly="{output_folder}/metaspades/{tag}/scaffolds.fasta",
        selected="{output_folder}/taxonomy/scaffolds/{tag}.fasta",
        kraken="{output_folder}/taxonomy/kraken2/{tag}.txt",
        blast="{output_folder}/taxonomy/blast/{tag}.tsv",
        kraken_provenance="{output_folder}/taxonomy/kraken2/{tag}.execution.json",
        blast_provenance="{output_folder}/taxonomy/blast/{tag}.execution.json",
        kraken_database_files=lambda wildcards: taxonomy_database_files("kraken2"),
        blast_database_files=lambda wildcards: taxonomy_database_files("blast"),
        nodes=lambda wildcards: next(
            path for path in taxonomy_database_files("taxonomy")
            if os.path.basename(path) == "nodes.dmp"
        ),
        names=lambda wildcards: next(
            path for path in taxonomy_database_files("taxonomy")
            if os.path.basename(path) == "names.dmp"
        ),
        script=os.path.join(
            workflow.basedir, "workflow", "evidence",
            "taxonomy/build_taxonomy_evidence.py"
        ),
        modules=[
            os.path.join(
                workflow.basedir, "workflow", "evidence",
                filename
            )
            for filename in (
                "taxonomy/scaffold_sequence_evidence.py",
                "taxonomy/taxonomy_context.py",
                "taxonomy/kraken_evidence.py",
                "taxonomy/blast_alignment_evidence.py",
                "taxonomy/blast_detection_evidence.py",
                "taxonomy/scaffold_blast_summary.py",
                "genomic_coordinates.py",
                "taxonomy/database_identity.py",
                "taxonomy/taxonomy_search.py",
            )
        ]
    output:
        taxonomy_report="{output_folder}/taxonomy/reports/{tag}_taxonomy.tsv",
        blast_hits="{output_folder}/taxonomy/reports/{tag}_blast_hits.tsv",
        scaffold_records="{output_folder}/analytical/{tag}/scaffolds.tsv",
        blast_records="{output_folder}/analytical/{tag}/blast_alignments.tsv",
        scaffolds="{output_folder}/analytical/{tag}/scaffold_evidence.tsv",
        blast="{output_folder}/analytical/{tag}/blast_alignment_evidence.tsv",
        associations="{output_folder}/analytical/{tag}/amr_blast_associations.tsv",
        detections="{output_folder}/analytical/{tag}/detection_taxonomy_summary.tsv"
    params:
        taxonomy_dir=lambda wildcards: os.path.dirname(
            taxonomy_database_files("taxonomy")[0]
        ),
        kraken_database=config["kraken2"]["db"],
        blast_database=config["blast"]["db"],
        kraken_identity=lambda wildcards: taxonomy_database_fingerprint("kraken2"),
        blast_identity=lambda wildcards: taxonomy_database_fingerprint("blast"),
        taxonomy_identity=lambda wildcards: taxonomy_database_fingerprint("taxonomy")
    threads: 1
    shell:
        """
        python {input.collector:q} \\
            --tag {wildcards.tag:q} \\
            --links {input.links:q} \\
            --kraken {input.kraken:q} \\
            --blast {input.blast:q} \\
            --taxonomy {params.taxonomy_dir:q} \\
            --selected-fasta {input.selected:q} \\
            --report {output.taxonomy_report:q} \\
            --details {output.blast_hits:q}

        python -B -m workflow.evidence.records.scaffold_records \\
            --tag {wildcards.tag:q} \\
            --taxonomy {output.taxonomy_report:q} \\
            --output {output.scaffold_records:q}

        python -B -m workflow.evidence.records.blast_alignment_records \\
            --tag {wildcards.tag:q} \\
            --blast-hits {output.blast_hits:q} \\
            --scaffolds {output.scaffold_records:q} \\
            --output {output.blast_records:q}

        python -B -m workflow.evidence.taxonomy.build_taxonomy_evidence \
            --tag {wildcards.tag:q} \
            --scaffold-table {output.scaffold_records:q} \
            --blast-table {output.blast_records:q} \
            --staramr {input.staramr:q} \
            --rgi-contig {input.rgi_contig:q} \
            --assembly {input.assembly:q} \
            --selected-fasta {input.selected:q} \
            --kraken-path {input.kraken:q} \
            --blast-path {input.blast:q} \
            --database {params.blast_database:q} \
            --nodes {input.nodes:q} \
            --names {input.names:q} \
            --kraken-database {params.kraken_database:q} \
            --kraken-provenance {input.kraken_provenance:q} \
            --blast-provenance {input.blast_provenance:q} \
            --expected-kraken-identity {params.kraken_identity:q} \
            --expected-blast-identity {params.blast_identity:q} \
            --expected-taxonomy-identity {params.taxonomy_identity:q} \
            --scaffolds-output {output.scaffolds:q} \
            --blast-output {output.blast:q} \
            --associations-output {output.associations:q} \
            --detections-output {output.detections:q}
        """
