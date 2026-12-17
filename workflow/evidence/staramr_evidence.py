"""Build extended StarAMR analytical evidence records."""

import csv
import re
from decimal import Decimal
from pathlib import Path

from workflow.evidence.genomic_coordinates import (
    read_scaffold_lengths,
    scaffold_measurements,
    interval_measurements,
    positive_integer,
)


DERIVED_FIELDS = [
    "HSP_length_bp",
    "Reference_length_bp",
    "Coordinate_orientation",
    "Scaffold_length_bp",
    "Scaffold_kmer_coverage",
    "Coordinate_low",
    "Coordinate_high",
    "Coordinate_interval_length_bp",
    "Nearest_boundary_distance_bp",
]


def validate_percentage(value, field, maximum=None):
    """Check percentage syntax and an optional upper bound."""
    if not re.fullmatch(r"[0-9]+(?:\.[0-9]+)?", value):
        raise ValueError(f"Invalid {field}: {value}")

    if maximum is not None and Decimal(value) > maximum:
        raise ValueError(f"Invalid {field}: {value}")


def alignment_measurements(row):
    """Extract native HSP and reference lengths and check percentages."""
    match = re.fullmatch(
        r"(\d+)/(\d+)",
        row["source_HSP Length/Total Length"]
    )

    if not match:
        raise ValueError("Invalid HSP/reference length format")

    hsp = positive_integer(match.group(1), "HSP length")
    reference = positive_integer(match.group(2), "reference length")

    # Check measurement validity without imposing additional detection thresholds.
    # Native overlap can exceed 100% and is not clipped or recalculated.
    validate_percentage(row["source_%Identity"], "identity", 100)
    validate_percentage(row["source_%Overlap"], "overlap")

    return {
        "HSP_length_bp": hsp,
        "Reference_length_bp": reference,
    }


def build_staramr_evidence(
    common_path, fasta_path, output_path, tag
):
    """Preserve native detections and append alignment and scaffold measurements."""
    required = {
        "Sample_tag", "Detection_ID", "Detection_source",
        "Tool", "Analysis", "Gene", "ARO", "Scaffold_ID",
        "source_Contig", "source_Start", "source_End",
        "source_%Identity", "source_%Overlap",
        "source_HSP Length/Total Length",
    }

    with Path(common_path).open(
        encoding="utf-8-sig", newline=""
    ) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []

        missing = required - set(fields)

        if missing:
            raise ValueError(f"Missing columns: {sorted(missing)}")

        # Reject ambiguous columns and prevent overwriting existing evidence.
        if len(fields) != len(set(fields)):
            raise ValueError("Duplicate input columns")

        if set(DERIVED_FIELDS) & set(fields):
            raise ValueError("Reserved derived measurement columns")

        rows = list(reader)

    # Check sample, method, row identity and scaffold correspondence before deriving measurements.
    for number, row in enumerate(rows, 1):
        if None in row or None in row.values():
            raise ValueError(f"Malformed record: {number}")

        if row["Sample_tag"] != tag:
            raise ValueError(f"Incorrect sample tag: {number}")

        if (
            row["Detection_source"] != "staramr"
            or row["Tool"] != "StarAMR"
            or row["Analysis"] != "ResFinder"
        ):
            raise ValueError(f"Incorrect detection source: {number}")

        if row["Detection_ID"] != f"{tag}:staramr:{number}":
            raise ValueError(f"Incorrect detection ID: {number}")

        if not row["Scaffold_ID"]:
            raise ValueError(f"Missing scaffold ID: {number}")

        if row["Scaffold_ID"] != row["source_Contig"].strip():
            raise ValueError(f"Inconsistent scaffold ID: {number}")

    required_ids = {row["Scaffold_ID"] for row in rows}

    # Measure the associated scaffold sequences in the assembly FASTA.
    lengths = read_scaffold_lengths(
        fasta_path, required_ids
    )

    # Check header lengths against sequence lengths and extract native scaffold k-mer coverage.
    # Scaffold k-mer coverage is not read-mapping depth or breadth.
    scaffold_data = {
        scaffold: scaffold_measurements(scaffold, length)
        for scaffold, length in lengths.items()
    }

    records = []

    # Retain every detection in input order, including detections without an ARO assignment.
    for row in rows:
        record = dict(row)

        record.update(alignment_measurements(row))

        start = positive_integer(row["source_Start"], "start")
        end = positive_integer(row["source_End"], "end")

        # Infer orientation from coordinate order and leave equal endpoints undetermined.
        orientation = (
            "forward" if start < end
            else "reverse" if start > end
            else "undetermined"
        )

        record.update({
            "Coordinate_orientation": orientation,
        })

        record.update(
            scaffold_data[row["Scaffold_ID"]]
        )

        # Measure the inclusive genomic span independently of the reported HSP length.
        # A nearest boundary distance of zero means that the interval touches a scaffold end.
        record.update(interval_measurements(
            start,
            end,
            record["Scaffold_length_bp"],
            include_boundary=True
        ))

        records.append(record)

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # Preserve the complete output schema even when no detections are present.
    with output_path.open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields + DERIVED_FIELDS,
            delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(records)

    return len(records)


def main():
    """Run StarAMR analytical evidence generation from workflow arguments."""
    import argparse

    parser = argparse.ArgumentParser(
        description="Build extended StarAMR analytical evidence"
    )

    parser.add_argument("--tag", required=True)
    parser.add_argument("--common", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--output", required=True)

    args = parser.parse_args()

    count = build_staramr_evidence(
        args.common,
        args.fasta,
        args.output,
        args.tag
    )

    print(f"\nStarAMR analytical evidence: {args.tag}")
    print(f"  Detection records: {count}")
    print(f"  Structured measurements: {len(DERIVED_FIELDS)}")
    print(f"  Output: {args.output}")


if __name__ == "__main__":
    main()
