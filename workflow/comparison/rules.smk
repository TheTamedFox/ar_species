# Snakemake rules: comparison




# ============================================================
# Integrated AMR comparison
# ============================================================

# Each analytical table is an explicit output, rather than an opaque directory. This allows Snakemake to detect missing files and track dependencies individually.
AMR_REVIEW_INTEGRATED_FILES = (
    "amr_comparison.tsv",
    "aro_categorical_evidence.tsv",
    "aro_genomic_evidence.tsv",
    "aro_host_evidence.tsv",
    "aro_ontology_summary.tsv",
    "aro_official_classifications.tsv",
    "detection_links.tsv",
    "unmapped_detections.tsv",
)




# Combine existing analytical evidence without repeating AMR detection, ontology calculations or numerical aggregation.
# Unmapped observations remain in the detection inventory.
rule amr_comparison:
    input:
        common_staramr=output_folder + "/comparison/staramr/{tag}.tsv",
        common_contig=output_folder + "/comparison/rgi/contig/{tag}.tsv",
        common_reads=output_folder + "/comparison/rgi/reads/{tag}.tsv",

        staramr=output_folder + "/analytical/{tag}/staramr_evidence.tsv",
        contig=output_folder + "/analytical/{tag}/rgi_contig_evidence.tsv",
        reads=output_folder + "/analytical/{tag}/rgi_reads_gene_evidence.tsv",

        ontology=output_folder + "/analytical/{tag}/ontology_evidence.json",
        taxonomy=output_folder + "/analytical/{tag}/detection_taxonomy_summary.tsv",
        scaffolds=output_folder + "/analytical/{tag}/scaffold_evidence.tsv",
        blast=output_folder + "/analytical/{tag}/blast_alignment_evidence.tsv",

        script=os.path.join(
            workflow.basedir, "workflow", "comparison",
            "run_integrated_comparison.py"
        ),

        # Track the implementation modules so that source changes can trigger regeneration of the integrated evidence.
        modules=[
            os.path.join(
                workflow.basedir, "workflow", "comparison", name
            )
            for name in ['build_aro_genomic_evidence.py', 'build_aro_host_evidence.py', 'build_aro_ontology_summary.py']
        ]
    output:
        tables=expand(
            output_folder + "/analytical/{{tag}}/integrated/{filename}",
            filename=AMR_REVIEW_INTEGRATED_FILES
        )
    params:
        output_dir=lambda wc, output: os.path.dirname(output.tables[0])
    threads: 1
    shell:
        """
        python -B {input.script:q} \
            --tag {wildcards.tag:q} \
            --common-staramr {input.common_staramr:q} \
            --common-contig {input.common_contig:q} \
            --common-reads {input.common_reads:q} \
            --staramr-evidence {input.staramr:q} \
            --contig-evidence {input.contig:q} \
            --reads-evidence {input.reads:q} \
            --ontology {input.ontology:q} \
            --taxonomy {input.taxonomy:q} \
            --scaffolds {input.scaffolds:q} \
            --blast {input.blast:q} \
            --output-dir {params.output_dir:q}
        """
