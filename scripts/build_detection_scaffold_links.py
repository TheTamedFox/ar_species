#!/usr/bin/env python3
"""Preserve normalized AMR detections and their scaffold associations.

This script uses the common-format cross-tool comparison tables.
It does not select scaffolds or modify resistance annotations.
Retain every assembly-based detection, including RGI Loose detections.
"""

import argparse
import csv
from pathlib import Path


def build_links(tag, staramr, rgi_contig, links_out):

    """Preserve every contig detection and its original scaffold association."""
    sources = [
        ("staramr", "StarAMR", staramr),
        ("rgi_contig", "RGI", rgi_contig),
    ]

    metadata_columns = [
        "Sample_tag",
        "Detection_ID",
        "Detection_source",
    ]

    original_columns = []
    detections = []

    for source, expected_tool, path in sources:

        with path.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle, delimiter="\t")

            if reader.fieldnames is None:
                raise ValueError(f"Missing TSV header: {path}")

            required = {
                "Tool",
                "Gene",
                "ARO",
                "Scaffold_ID",
            }

            if not required.issubset(reader.fieldnames):
                raise ValueError(
                    f"Missing required columns in {path}"
                )

            supplied_metadata = (
                set(metadata_columns) & set(reader.fieldnames)
            )

            if supplied_metadata and supplied_metadata != set(metadata_columns):
                raise ValueError(
                    f"Incomplete detection metadata in {path}"
                )

            # Preserve the union of original tool-specific columns.
            # No evidence fields are intentionally removed.
            for column in reader.fieldnames:
                if (
                    column not in original_columns
                    and column not in metadata_columns
                ):
                    original_columns.append(column)

            for number, row in enumerate(reader, start=1):

                if None in row or any(
                    value is None for value in row.values()
                ):
                    raise ValueError(
                        f"Malformed TSV row: {path}:{number}"
                    )

                if row["Tool"] != expected_tool:
                    raise ValueError(
                        f"Unexpected tool in {path}:{number}"
                    )

                # ARO is a required column, but an unmapped detection may have a blank ARO.
                if not all(
                    row[column].strip()
                    for column in ["Gene", "Scaffold_ID"]
                ):
                    raise ValueError(
                        f"Missing detection information: "
                        f"{path}:{number}"
                    )

                # Preserve each detection separately, even when another tool detects the same ARO on the same scaffold.
                # RGI Loose detections are also retained here.
                # Selection eligibility is handled separately.
                expected_metadata = {
                    "Sample_tag": tag,
                    "Detection_ID": f"{tag}:{source}:{number}",
                    "Detection_source": source,
                }

                if supplied_metadata:
                    for column, expected in expected_metadata.items():
                        if row[column] != expected:
                            raise ValueError(
                                f"Incorrect {column}: {path}:{number}"
                            )

                detections.append({
                    "Sample_tag": tag,
                    "Detection_ID": (
                        f"{tag}:{source}:{number}"
                    ),
                    "Detection_source": source,
                    **row,
                })

    # Detection IDs are unique within an execution and depend on method-specific row order.
    ids = [row["Detection_ID"] for row in detections]

    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate detection identifiers")

    # The association table is independent of the selected FASTA.
    # This allows a Loose-only detection to remain documented even when its scaffold is excluded from taxonomy.
    fieldnames = metadata_columns + original_columns

    links_out.parent.mkdir(parents=True, exist_ok=True)

    with links_out.open(
        "w", newline="", encoding="utf-8"
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="raise",
        )

        writer.writeheader()
        writer.writerows(detections)

    print(
        f"{tag}: preserved {len(detections)} "
        "normalized AMR detections"
    )


def main():

    """Parse common-format input paths and build detection-scaffold links."""
    parser = argparse.ArgumentParser()

    parser.add_argument("--tag", required=True)
    parser.add_argument(
        "--staramr", required=True, type=Path
    )
    parser.add_argument(
        "--rgi-contig", required=True, type=Path
    )
    parser.add_argument(
        "--links-out", required=True, type=Path
    )

    args = parser.parse_args()

    build_links(
        tag=args.tag,
        staramr=args.staramr,
        rgi_contig=args.rgi_contig,
        links_out=args.links_out,
    )


if __name__ == "__main__":
    main()
