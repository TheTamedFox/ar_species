#!/usr/bin/env python3
"""Select unique AMR-associated scaffolds from raw detection results.

This selector is deliberately independent of argNorm and CARD ontology
annotations. Taxonomic analysis depends on scaffold sequences, not on
how the associated resistance genes are subsequently annotated.
"""

import argparse
import csv
from pathlib import Path

from Bio import SeqIO


def select_scaffolds(tag, assembly, staramr, rgi_contig, fasta_out):
    """Extract one original MetaSPAdes sequence per selected scaffold."""

    # Use raw StarAMR and RGI contig detections to identify scaffolds.
    # StarAMR and RGI Perfect/Strict detections qualify for taxonomy.
    # Loose detections do not independently trigger scaffold selection.
    # All original detection results remain available for reporting.
    sources = [
        ("StarAMR", staramr),
        ("RGI contig", rgi_contig),
    ]

    wanted = set()
    detection_counts = {}

    for source_name, path in sources:
        count = 0

        # Both raw formats have a Contig column containing the original MetaSPAdes scaffold identifier.
        with path.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle, delimiter="\t")

            # The original scaffold ID is required for both tools.
            # RGI additionally provides its native detection category.
            required_columns = {"Contig"}

            if source_name == "RGI contig":
                required_columns.add("Cut_Off")

            if (
                    not reader.fieldnames
                    or not required_columns.issubset(reader.fieldnames)
            ):
                raise ValueError(
                    f"Missing required columns in {source_name}: {path}"
                )

            for number, row in enumerate(reader, start=1):

                # Reject malformed input rather than silently losing data.
                if None in row or any(value is None for value in row.values()):
                    raise ValueError(
                        f"Malformed {source_name} row {number}: {path}"
                    )

                scaffold = row["Contig"].strip()

                if not scaffold:
                    raise ValueError(
                        f"Missing scaffold in {source_name} "
                        f"row {number}: {path}"
                    )

                if source_name == "StarAMR":
                    # Every StarAMR detection qualifies its scaffold for taxonomic analysis.
                    wanted.add(scaffold)

                elif source_name == "RGI contig":
                    # Use the native RGI detection category independently of ARO mapping.
                    cutoff = row["Cut_Off"].strip()

                    if cutoff not in {"Perfect", "Strict", "Loose"}:
                        raise ValueError(
                            f"Unexpected RGI cutoff {cutoff!r} "
                            f"in {path}, row {number}"
                        )

                    # Perfect and Strict hits qualify automatically.
                    # Loose detections do not independently qualify a scaffold for taxonomy.
                    if cutoff in {"Perfect", "Strict"}:
                        wanted.add(scaffold)

                # Count every detection, including Loose hits.
                # Selection never deletes the original detection data.
                count += 1

        detection_counts[source_name] = count

    # Preserve the original assembly record IDs and sequences.
    # These IDs will be used as Kraken2 and BLAST query IDs.
    records = []
    found = set()

    for record in SeqIO.parse(assembly, "fasta"):
        if record.id not in wanted:
            continue

        if record.id in found:
            raise ValueError(
                f"Duplicate assembly identifier: {record.id}"
            )

        found.add(record.id)
        records.append(record)

    # Never silently omit a scaffold that qualifies for taxonomy.
    missing = wanted - found

    if missing:
        raise ValueError(
            f"{tag}: scaffolds missing from MetaSPAdes: "
            f"{sorted(missing)}"
        )

    # If no scaffolds qualify for taxonomy, produce an empty FASTA.
    # Downstream Kraken2 and BLAST rules already handle empty inputs.
    fasta_out.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(records, fasta_out, "fasta")

    print(
        f"{tag}: "
        f"StarAMR={detection_counts['StarAMR']}, "
        f"RGI={detection_counts['RGI contig']}, "
        f"unique scaffolds={len(records)}"
    )


def main():
    """Parse native detection and assembly paths and run scaffold selection."""
    parser = argparse.ArgumentParser()

    parser.add_argument("--tag", required=True)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--staramr", required=True, type=Path)
    parser.add_argument("--rgi-contig", required=True, type=Path)
    parser.add_argument("--fasta-out", required=True, type=Path)

    args = parser.parse_args()

    select_scaffolds(
        tag=args.tag,
        assembly=args.assembly,
        staramr=args.staramr,
        rgi_contig=args.rgi_contig,
        fasta_out=args.fasta_out,
    )


if __name__ == "__main__":
    main()
