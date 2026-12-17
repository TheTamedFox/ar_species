"""Assemble extended RGI reference allele evidence."""

import argparse
import csv
import os
import tempfile
from pathlib import Path
from workflow.evidence.records.reference_allele_records import read_table
from workflow.evidence.rgi_reads.rgi_reads_reference_alignment import REFERENCE_FIELDS, reference_metadata
from workflow.evidence.rgi_reads.rgi_reads_reference_alignment import ALIGNMENT_FIELDS, read_allele_json, alignment_metadata
from workflow.evidence.rgi_reads.rgi_reads_kma_coverage import KMA_FIELDS, read_kma_results, kma_metadata, alignment_measurements
from workflow.evidence.rgi_reads.rgi_reads_sequence_evidence import CONSENSUS_FIELDS, read_consensus_fasta, consensus_metadata
from workflow.evidence.rgi_reads.rgi_reads_sequence_evidence import PROTEIN_FIELDS, protein_metadata
from workflow.evidence.rgi_reads.rgi_reads_variant_evidence import VCF_FIELDS, read_vcf_records, vcf_metadata
from workflow.evidence.rgi_reads.rgi_reads_variant_evidence import POSITION_FIELDS, read_kma_alignment, positional_metadata
from workflow.evidence.rgi_reads.rgi_reads_kma_coverage import HISTOGRAM_FIELDS, read_depth_histograms, histogram_metadata


EXTRA_FIELDS = (
    REFERENCE_FIELDS
    + ALIGNMENT_FIELDS
    + KMA_FIELDS
    + CONSENSUS_FIELDS
    + PROTEIN_FIELDS
    + VCF_FIELDS
    + POSITION_FIELDS
    + HISTOGRAM_FIELDS
)


def require_reference_set(label, observed, expected):
    """Reject missing or extra native reference identifiers relative to the expected set."""
    missing = expected - set(observed)
    extra = set(observed) - expected

    if missing or extra:
        raise ValueError(
            f"{label} reference correspondence mismatch: "
            f"{len(missing)} missing, {len(extra)} extra"
        )


def add_fields(record, supplement, fields):
    """Append evidence only when field order is correct and columns do not conflict."""
    if list(supplement) != fields:
        raise ValueError("Unexpected supplementary schema")

    if set(record) & set(supplement):
        raise ValueError("Conflicting analytical columns")

    record.update(supplement)


def build_allele_evidence(
    tag, base, json, kma, fasta,
    alignment, vcf, histogram, output
):
    """Validate native reference correspondence and atomically write extended allele evidence."""
    inputs = [
        base, json, kma, fasta,
        alignment, vcf, histogram
    ]

    output = Path(output)

    if output.resolve() in {
        Path(path).resolve() for path in inputs
    }:
        raise ValueError("Output must not replace an input")

    fields, rows = read_table(base, {
        "Sample_tag", "Allele_ID", "Detection_ID",
        "ARO", "Allele_source_row",
        "Reference Sequence", "ARO Accession",
    })

    output_fields = fields + EXTRA_FIELDS

    if len(output_fields) != len(set(output_fields)):
        raise ValueError("Conflicting output column names")

    references = set()

    for number, row in enumerate(rows, 1):
        if row["Sample_tag"] != tag:
            raise ValueError("Incorrect allele sample tag")

        if row["Allele_ID"] != f"{tag}:allele:{number}":
            raise ValueError("Incorrect allele identifier")

        if int(row["Allele_source_row"]) != number:
            raise ValueError("Incorrect native source row")

        if not row["Detection_ID"].startswith(
            f"{tag}:rgi_reads:"
        ):
            raise ValueError("Incorrect gene detection identifier")

        reference = row["Reference Sequence"]

        if reference in references:
            raise ValueError("Duplicate analytical reference")

        references.add(reference)

    json_index, empty_count = read_allele_json(json)
    kma_index = read_kma_results(kma)
    sequences = read_consensus_fasta(fasta)
    alignments = read_kma_alignment(alignment)
    variants = read_vcf_records(vcf)
    histograms = read_depth_histograms(histogram)

    # Require exact reference sets for mandatory evidence and permit absent per-reference VCF or histogram records.
    for label, index in [
        ("JSON", json_index),
        ("KMA results", kma_index),
        ("KMA FASTA", sequences),
        ("KMA alignment", alignments),
    ]:
        require_reference_set(label, index, references)

    if set(variants) - references:
        raise ValueError("VCF contains unlinked references")

    records = []

    for row in rows:
        ref = row["Reference Sequence"]
        sequence = sequences[ref]
        vcf_records = variants.get(ref, [])

        measurements = alignment_measurements(alignments[ref])
        query_length = len(measurements[1])

        kma_values = kma_metadata(
            row, kma_index[ref], measurements
        )

        supplements = [
            (REFERENCE_FIELDS, reference_metadata(row)),
            (
                ALIGNMENT_FIELDS,
                alignment_metadata(row, json_index[ref])
            ),
            (KMA_FIELDS, kma_values),
            (
                CONSENSUS_FIELDS,
                consensus_metadata(row, sequence, query_length)
            ),
            (PROTEIN_FIELDS, protein_metadata(row)),
            (VCF_FIELDS, vcf_metadata(row, vcf_records)),
            (
                POSITION_FIELDS,
                positional_metadata(
                    row, sequence, alignments[ref], vcf_records, measurements
                )
            ),
            (
                HISTOGRAM_FIELDS,
                histogram_metadata(row, histograms.get(ref))
            ),
        ]

        record = row.copy()

        for supplement_fields, supplement in supplements:
            add_fields(record, supplement, supplement_fields)

        if list(record) != output_fields:
            raise ValueError("Incorrect assembled schema")

        records.append(record)

    output.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        prefix=".allele_evidence_",
        dir=output.parent
    ) as directory:
        staged = Path(directory) / output.name

        with staged.open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=output_fields,
                delimiter="\t"
            )

            writer.writeheader()
            writer.writerows(records)

        os.replace(staged, output)

    return len(records), len(output_fields)


def main():
    """Parse the existing command-line interface and report generated analytical output."""
    parser = argparse.ArgumentParser(
        description=__doc__
    )

    for argument in [
        "tag", "base", "json", "kma", "fasta",
        "alignment", "vcf", "histogram", "output"
    ]:
        parser.add_argument("--" + argument, required=True)

    args = parser.parse_args()

    rows, columns = build_allele_evidence(**vars(args))

    print(
        f"Extended allele evidence: {args.tag}: "
        f"{rows} records, {columns} columns"
    )


if __name__ == "__main__":
    main()
