# Snakemake rules: reporting




# Generate per-sample Excel reports comparing AMR gene detections from StarAMR/ResFinder, RGI contig and RGI read-based analyses.
# Map report sample names to their original sequencing tags.
report_tag_by_sample = dict(zip(sample_names, tags))

if len(report_tag_by_sample) != len(tags):
    raise ValueError("Duplicate sample names in report mapping.")




# Reuse the existing sample-name mapping for the report directory.
# Analytical evidence continues to use the full sequencing tag.
def amr_review_evidence_path(wc, filename):
    return os.path.join(
        output_folder,
        "analytical",
        report_tag_by_sample[wc.sample],
        filename
    )




# Generate the final per-sample workbook from integrated summaries and individual detection-level evidence.
# Preserve individual numerical measurements and distinguish missing evidence from zero.
# The workbook introduces no biological detection or resistance classification thresholds.
rule amr_report:
    input:
        integrated=lambda wc: [
            amr_review_evidence_path(wc, "integrated/" + filename)
            for filename in AMR_REVIEW_INTEGRATED_FILES
        ],

        # Individual evidence supplies direct measurements, reference details and normalization exceptions.
        staramr=lambda wc: amr_review_evidence_path(
            wc, "staramr_evidence.tsv"
        ),
        contig=lambda wc: amr_review_evidence_path(
            wc, "rgi_contig_evidence.tsv"
        ),
        reads_gene=lambda wc: amr_review_evidence_path(
            wc, "rgi_reads_gene_evidence.tsv"
        ),
        reads_allele=lambda wc: amr_review_evidence_path(
            wc, "rgi_reads_allele_evidence.tsv"
        ),
        ontology=lambda wc: amr_review_evidence_path(
            wc, "ontology_evidence.json"
        ),

        script=os.path.join(
            workflow.basedir, "workflow", "reporting",
            "build_amr_review.py"
        ),

    output:
        workbook=output_folder + "/comparison/reports/{sample}/AMR_review.xlsx",
        audit=output_folder + "/comparison/reports/{sample}/AMR_review.redundancy.tsv"
    params:
        integrated_dir=lambda wc, input: os.path.dirname(input.integrated[0])
    threads: 1
    shell:
        """
        python -B {input.script:q} \
            --input {params.integrated_dir:q} \
            --output {output.workbook:q} \
            --contig-evidence {input.contig:q} \
            --reads-gene {input.reads_gene:q} \
            --reads-allele {input.reads_allele:q} \
            --staramr-evidence {input.staramr:q} \
            --ontology-evidence {input.ontology:q}
        """
