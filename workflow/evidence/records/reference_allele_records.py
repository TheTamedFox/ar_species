"""Link native RGI reference alleles to gene-level detections."""

import csv
import re
from collections import Counter
from pathlib import Path


def read_table(path, required):
    """Read a TSV and check required columns and record structure."""
    with Path(path).open(
        encoding="utf-8-sig", newline=""
    ) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []

        missing = required - set(fields)

        if missing:
            raise ValueError(f"Missing columns: {sorted(missing)}")

        if len(fields) != len(set(fields)):
            raise ValueError("Duplicate input columns")

        rows = list(reader)

    for number, row in enumerate(rows, 1):
        if None in row or None in row.values():
            raise ValueError(f"Malformed record: {number}")

    return fields, rows


def normalize_aro(value):
    """Standardize ARO accession formatting without changing the assigned identity.

    Check accession syntax, not ontology membership or biological assignment.
    """
    value = value.strip()

    if not value.startswith("ARO:"):
        value = "ARO:" + value

    if not re.fullmatch(r"ARO:[0-9]+", value):
        raise ValueError(f"Invalid ARO accession: {value}")

    return value


def build_reference_allele_records(
    common_path, allele_path, output_path, tag
):
    """Link native RGI reads reference records to common-format gene detections.

    Require agreement between common-format and native gene-level ARO accessions.
    Each ARO must identify one gene-level detection within the sample.
    Reference identifiers and native allele ARO accessions must agree.
    Preserve all native allele fields and their original row order.
    Reconcile observed reference counts with the native reported allele counts.
    """

    _, genes = read_table(common_path, {
        "Sample_tag", "Detection_ID",
        "Detection_source", "ARO",
        "source_ARO Accession",
        "source_Alleles with Mapped Reads",
    })

    fields, alleles = read_table(allele_path, {
        "Reference Sequence", "ARO Accession"
    })

    metadata = [
        "Sample_tag",
        "Allele_ID",
        "Detection_ID",
        "ARO",
        "Allele_source_row",
    ]

    if set(metadata) & set(fields):
        raise ValueError("Reserved allele metadata columns")

    detections = {}
    expected_counts = {}

    for number, row in enumerate(genes, 1):
        if row["Sample_tag"] != tag:
            raise ValueError("Incorrect gene sample tag")

        if row["Detection_source"] != "rgi_reads":
            raise ValueError("Incorrect detection source")

        detection_id = row["Detection_ID"]

        if detection_id != f"{tag}:rgi_reads:{number}":
            raise ValueError(f"Invalid detection ID: {detection_id}")

        aro = normalize_aro(row["ARO"])

        if normalize_aro(row["source_ARO Accession"]) != aro:
            raise ValueError(f"Inconsistent source ARO: {aro}")

        if aro in detections:
            raise ValueError(f"Duplicate gene-level ARO: {aro}")

        count = int(row["source_Alleles with Mapped Reads"])

        if count < 1:
            raise ValueError(f"Invalid reported allele count: {aro}")

        detections[aro] = detection_id
        expected_counts[aro] = count

    seen_references = set()
    observed_counts = Counter()
    records = []

    for number, row in enumerate(alleles, 1):
        reference = row["Reference Sequence"]
        match = re.match(r"^(ARO:[0-9]+)\|", reference)

        if not match:
            raise ValueError(f"Invalid reference sequence: {reference}")

        aro = match.group(1)

        if normalize_aro(row["ARO Accession"]) != aro:
            raise ValueError(f"Inconsistent allele ARO: {reference}")

        if reference in seen_references:
            raise ValueError(f"Duplicate reference: {reference}")

        if aro not in detections:
            raise ValueError(f"Allele without gene detection: {aro}")

        seen_references.add(reference)
        observed_counts[aro] += 1

        # Use execution-local row identifiers to preserve native allele traceability.
        record = {
            "Sample_tag": tag,
            "Allele_ID": f"{tag}:allele:{number}",
            "Detection_ID": detections[aro],
            "ARO": aro,
            "Allele_source_row": number,
        }

        record.update(row)
        records.append(record)

    for aro, expected in expected_counts.items():
        observed = observed_counts[aro]

        if expected != observed:
            raise ValueError(
                f"Allele count mismatch for {aro}: "
                f"expected {expected}, observed {observed}"
            )

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=metadata + fields,
            delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(records)

    return len(detections), len(records)


def main():
    """Generate per-sample RGI reads reference allele records."""
    import argparse

    parser = argparse.ArgumentParser(description=main.__doc__)

    for argument in ('tag', 'common-reads', 'native-alleles', 'output'):
        parser.add_argument("--" + argument, required=True)

    args = parser.parse_args()

    gene_count, allele_count = build_reference_allele_records(
        args.common_reads,
        args.native_alleles,
        args.output,
        args.tag,
    )

    print(f"Reference allele records: {args.tag}")
    print(f"  RGI reads detections: {gene_count}")
    print(f"  Reference allele records: {allele_count}")


if __name__ == "__main__":
    main()
