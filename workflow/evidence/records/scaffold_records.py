"""Build one analytical record per AMR-associated scaffold."""

import csv
from collections import Counter
from pathlib import Path


def build_scaffold_records(taxonomy_path, output_path, tag):
    """Group assembly-based detection records by scaffold within one sample.

    Preserve StarAMR and RGI contig detection counts independently.
    Count distinct nonempty ARO accessions separately from unmapped detections.
    Shared taxonomy fields must agree across all detections on the same scaffold.
    Write a header-only table when no detection records are present.
    """
    taxonomy_path = Path(taxonomy_path)
    output_path = Path(output_path)

    groups = {}
    seen_ids = set()

    with taxonomy_path.open(
        encoding="utf-8-sig", newline=""
    ) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        headers = reader.fieldnames or []

        required = {
            "Sample_tag", "Scaffold_ID",
            "Detection_ID", "Detection_source",
            "ARO", "Taxonomy_analysis_status",
            "Kraken2_status", "Kraken2_taxid",
            "BLAST_status", "BLAST_hit_count",
        }

        missing = required - set(headers)

        if missing:
            raise ValueError(f"Missing columns: {sorted(missing)}")

        if len(headers) != len(set(headers)):
            raise ValueError("Duplicate input columns")

        taxonomy_fields = [
            field for field in headers
            if field == "Taxonomy_analysis_status"
            or field.startswith(("Kraken2_", "BLAST_"))
        ]

        for number, row in enumerate(reader, 1):
            if None in row or None in row.values():
                raise ValueError(f"Malformed record: {number}")

            if row["Sample_tag"] != tag:
                raise ValueError(f"Incorrect sample tag: {number}")

            scaffold = row["Scaffold_ID"]
            detection = row["Detection_ID"]
            source = row["Detection_source"]

            if not scaffold or not detection:
                raise ValueError(f"Missing identifier: {number}")

            if detection in seen_ids:
                raise ValueError(f"Duplicate detection: {detection}")

            if source not in {"staramr", "rgi_contig"}:
                raise ValueError(f"Invalid source: {source}")

            prefix = f"{tag}:{source}:"
            suffix = detection.removeprefix(prefix)

            if not detection.startswith(prefix):
                raise ValueError(f"Invalid detection ID: {detection}")

            if not suffix.isdecimal() or int(suffix) < 1:
                raise ValueError(f"Invalid detection ID: {detection}")

            seen_ids.add(detection)
            groups.setdefault(scaffold, []).append(row)

    fields = [
        "Sample_tag", "Scaffold_ID",
        "Detection_count",
        "StarAMR_detection_count",
        "RGI_contig_detection_count",
        "Distinct_mapped_AROs",
        "Unmapped_detection_count",
    ] + taxonomy_fields

    records = []

    for scaffold, rows in groups.items():
        counts = Counter(
            row["Detection_source"] for row in rows
        )

        record = {
            "Sample_tag": tag,
            "Scaffold_ID": scaffold,
            "Detection_count": len(rows),
            "StarAMR_detection_count": counts["staramr"],
            "RGI_contig_detection_count": counts["rgi_contig"],
            "Distinct_mapped_AROs": len({
                row["ARO"] for row in rows if row["ARO"]
            }),
            "Unmapped_detection_count": sum(
                not row["ARO"] for row in rows
            ),
        }

        # All detection rows on the same scaffold must agree on taxonomy evidence.
        for field in taxonomy_fields:
            values = {row[field] for row in rows}

            if len(values) != 1:
                raise ValueError(
                    f"Inconsistent {field} for {scaffold}"
                )

            record[field] = rows[0][field]

        records.append(record)

    assert sum(
        r["Detection_count"] for r in records
    ) == len(seen_ids)

    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(records)

    return len(records), len(seen_ids)


def main():
    """Generate per-sample scaffold records."""
    import argparse

    parser = argparse.ArgumentParser(description=main.__doc__)

    for argument in ('tag', 'taxonomy', 'output'):
        parser.add_argument("--" + argument, required=True)

    args = parser.parse_args()

    scaffold_count, detection_count = build_scaffold_records(
        args.taxonomy,
        args.output,
        args.tag,
    )

    print(f"Scaffold records: {args.tag}")
    print(f"  Contig detection associations: {detection_count}")
    print(f"  Unique scaffolds: {scaffold_count}")


if __name__ == "__main__":
    main()
