"""Summarize supplementary RGI reads evidence by detection. Write extended RGI reads gene-level analytical evidence."""

from collections import defaultdict
from decimal import Decimal
import re
from workflow.evidence.records.reference_allele_records import normalize_aro
import argparse
import csv
import os
import tempfile
from pathlib import Path
from workflow.evidence.records.reference_allele_records import read_table


# Summarize supplementary RGI reads evidence by detection.

SCALAR_FIELDS = {
    "KMA_depth": "Reads_KMA_depth",
    "Histogram_mean_depth": "Reads_histogram_mean_depth",
    "Histogram_breadth_10x_pct": "Reads_breadth_10x_pct",
    "KMA_lowercase_canonical_pct": "Reads_lowercase_pct",
}


GENE_FIELDS = [
    "Reads_native_read_count_correspondence",
    "Reads_native_coverage_correspondence",
    "Reads_native_covered_length_correspondence",
    "Reads_native_MAPQ_correspondence",
    "Reads_reference_length_correspondence",
    "Reads_reference_length_bp",
    "Reads_reference_identity_status",
]

for prefix in SCALAR_FIELDS.values():
    GENE_FIELDS.append(prefix)

GENE_FIELDS.extend([
    "Reads_consensus_DNA_reported_alleles",
    "Reads_consensus_protein_reported_alleles",
    "Reads_protein_stop_assessed_alleles",
    "Reads_alleles_with_internal_stops",
    "Reads_alleles_with_ambiguous_X",
])


def number(value):
    """Parse a finite nonnegative gene or allele measurement as Decimal."""
    value = Decimal(str(value))

    if not value.is_finite() or value < 0:
        raise ValueError("Invalid numerical measurement")

    return value


def correspondence(observed, expected, tolerance=0):
    """Compare numerical measurements using the existing specified tolerance."""
    return (
        "agrees"
        if abs(observed - expected) <= tolerance
        else "different"
    )


def parse_reported_identity(value):
    """Parse native reference-protein identity values or ranges and report format status."""
    value = value.strip()

    if not value:
        return "", "", "not_reported"

    parts = re.split(r"\s*-\s*", value)

    try:
        values = [number(part) for part in parts]
    except (ValueError, ArithmeticError):
        return "", "", "unrecognized_format"

    if len(values) not in (1, 2):
        return "", "", "unrecognized_format"

    if any(v > 100 for v in values):
        return "", "", "unexpected_value"

    if len(values) == 2 and values[0] > values[1]:
        return "", "", "unexpected_range"

    return (
        min(values),
        max(values),
        "single_reported_value"
        if len(values) == 1
        else "reported_range"
    )


def gene_metadata(gene, alleles):
    """Require one allele per detection and preserve direct measurements and native correspondence."""
    result = dict.fromkeys(GENE_FIELDS, "")

    count = len(alleles)

    if not count:
        raise ValueError("Gene has no linked alleles")

    expected = number(
        gene["source_Alleles with Mapped Reads"]
    )

    if count != expected:
        raise ValueError("Gene allele count mismatch")

    if count != 1:
        raise ValueError(
            "Expected one reference allele per detection"
        )

    for allele in alleles:
        for field in ("Sample_tag", "Detection_ID"):
            if allele[field] != gene[field]:
                raise ValueError(
                    f"Gene allele correspondence mismatch: {field}"
                )

        if normalize_aro(allele["ARO"]) != normalize_aro(
            gene["ARO"]
        ):
            raise ValueError("Gene allele ARO mismatch")


    read_fields = [
        "Completely Mapped Reads",
        "Mapped Reads with Flanking Sequence",
        "All Mapped Reads",
    ]

    read_agreement = all(
        sum(number(a[field]) for a in alleles)
        == number(gene["source_" + field])
        for field in read_fields
    )

    result["Reads_native_read_count_correspondence"] = (
        "agrees" if read_agreement else "different"
    )

    average_fields = [
        (
            "Percent Coverage",
            "source_Average Percent Coverage",
            "Reads_native_coverage_correspondence",
        ),
        (
            "Length Coverage (bp)",
            "source_Average Length Coverage (bp)",
            "Reads_native_covered_length_correspondence",
        ),
        (
            "Average MAPQ (Completely Mapped Reads)",
            "source_Average MAPQ (Completely Mapped Reads)",
            "Reads_native_MAPQ_correspondence",
        ),
    ]

    for allele_field, gene_field, output in average_fields:
        mean = sum(
            number(a[allele_field]) for a in alleles
        ) / count

        result[output] = correspondence(
            mean,
            number(gene[gene_field]),
            Decimal("0.005")
        )

    lengths = [
        int(a["Reference Length"]) for a in alleles
    ]

    reported_lengths = [
        int(value.strip())
        for value in gene["source_Reference Length"].split(";")
    ]

    result.update({
        "Reads_reference_length_correspondence": (
            "agrees"
            if sorted(lengths) == sorted(reported_lengths)
            else "different"
        ),
        "Reads_reference_length_bp": lengths[0],
    })

    identity = gene[
        "source_Reference Allele(s) Identity to CARD Reference Protein (%)"
    ]

    _, _, status = parse_reported_identity(identity)

    if status == "reported_range":
        raise ValueError(
            "Unexpected reference identity range"
        )

    result["Reads_reference_identity_status"] = status

    for field, output in SCALAR_FIELDS.items():
        value = alleles[0][field]
        result[output] = number(value) if value != "" else ""

    assessed = [
        a for a in alleles
        if a["RGI_consensus_internal_stop_count"] != ""
    ]

    result.update({
        "Reads_consensus_DNA_reported_alleles": sum(
            bool(a["Consensus Sequence DNA"]) for a in alleles
        ),
        "Reads_consensus_protein_reported_alleles": sum(
            bool(a["Consensus Sequence Protein"]) for a in alleles
        ),
        "Reads_protein_stop_assessed_alleles": len(assessed),
        "Reads_alleles_with_internal_stops": (
            sum(
                number(a["RGI_consensus_internal_stop_count"]) > 0
                for a in assessed
            ) if assessed else ""
        ),
        "Reads_alleles_with_ambiguous_X": (
            sum(
                number(a["RGI_consensus_ambiguous_AA_count"]) > 0
                for a in assessed
            ) if assessed else ""
        ),
    })

    return result


def assemble_gene_records(genes, alleles):
    """Link unique allele IDs to gene detections and append gene evidence in source order."""
    grouped = defaultdict(list)
    gene_ids = set()
    allele_ids = set()

    for gene in genes:
        identifier = gene["Detection_ID"]

        if identifier in gene_ids:
            raise ValueError("Duplicate gene detection identifier")

        if gene["Detection_source"] != "rgi_reads":
            raise ValueError("Unexpected gene detection source")

        gene_ids.add(identifier)

    for allele in alleles:
        identifier = allele["Allele_ID"]

        if identifier in allele_ids:
            raise ValueError("Duplicate allele identifier")

        allele_ids.add(identifier)

        if allele["Detection_ID"] not in gene_ids:
            raise ValueError("Orphan allele")

        grouped[allele["Detection_ID"]].append(allele)

    records = []

    for gene in genes:
        if set(gene) & set(GENE_FIELDS):
            raise ValueError("Conflicting gene evidence columns")

        result = gene.copy()

        result.update(
            gene_metadata(
                gene, grouped[gene["Detection_ID"]]
            )
        )

        records.append(result)

    return records


# Write extended RGI reads gene-level analytical evidence.

GENE_REQUIRED = {
    "Sample_tag",
    "Detection_ID",
    "Detection_source",
    "ARO",
    "source_Alleles with Mapped Reads",
    "source_Completely Mapped Reads",
    "source_Mapped Reads with Flanking Sequence",
    "source_All Mapped Reads",
    "source_Average Percent Coverage",
    "source_Average Length Coverage (bp)",
    "source_Average MAPQ (Completely Mapped Reads)",
    "source_Reference Length",
    "source_Reference Allele(s) Identity to CARD Reference Protein (%)",
}


ALLELE_REQUIRED = {
    "Sample_tag",
    "Detection_ID",
    "Allele_ID",
    "ARO",
    "Reference Length",
    "Completely Mapped Reads",
    "Mapped Reads with Flanking Sequence",
    "All Mapped Reads",
    "Percent Coverage",
    "Length Coverage (bp)",
    "Average MAPQ (Completely Mapped Reads)",
    "Consensus Sequence DNA",
    "Consensus Sequence Protein",
    "RGI_consensus_internal_stop_count",
    "RGI_consensus_ambiguous_AA_count",
} | set(SCALAR_FIELDS)


def build_gene_evidence(tag, common, alleles, output):
    """Validate gene and allele inputs and atomically write the extended gene evidence TSV."""
    output = Path(output)

    if output.resolve() in {
        Path(common).resolve(),
        Path(alleles).resolve(),
    }:
        raise ValueError("Output must not replace an input")

    fields, genes = read_table(common, GENE_REQUIRED)

    _, allele_rows = read_table(
        alleles, ALLELE_REQUIRED
    )

    output_fields = fields + GENE_FIELDS

    if len(output_fields) != len(set(output_fields)):
        raise ValueError("Conflicting output column names")

    for number, gene in enumerate(genes, 1):
        if gene["Sample_tag"] != tag:
            raise ValueError("Incorrect gene sample tag")

        if gene["Detection_ID"] != f"{tag}:rgi_reads:{number}":
            raise ValueError("Incorrect gene detection identifier")

        if gene["Detection_source"] != "rgi_reads":
            raise ValueError("Incorrect gene detection source")

    for allele in allele_rows:
        if allele["Sample_tag"] != tag:
            raise ValueError("Incorrect allele sample tag")

    records = assemble_gene_records(genes, allele_rows)

    for record in records:
        if list(record) != output_fields:
            raise ValueError("Incorrect assembled gene schema")

    output.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        prefix=".gene_evidence_",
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
    parser = argparse.ArgumentParser(description=__doc__)

    for argument in ("tag", "common", "alleles", "output"):
        parser.add_argument("--" + argument, required=True)

    args = parser.parse_args()

    rows, columns = build_gene_evidence(**vars(args))

    print(
        f"Extended gene evidence: {args.tag}: "
        f"{rows} records, {columns} columns"
    )


if __name__ == "__main__":
    main()
