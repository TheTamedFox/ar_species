"""Build identifiable BLAST alignment records."""

import csv
from collections import Counter, defaultdict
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


def build_blast_alignment_records(
    blast_path, scaffold_path, output_path, tag
):
    """Link collected BLAST alignments to AMR-associated scaffolds.

    Alignment identifiers use native input line numbers and are execution-local.
    Preserve input row order and all collected alignment fields.
    Check alignment counts and recorded per-scaffold output order against scaffold records.
    Retain individual alignments rather than collapsing them into unique reference genomes.
    """
    fields, hits = read_table(blast_path, {
        "Sample_tag", "BLAST_input_line",
        "BLAST_output_order", "qseqid",
        "sseqid", "stitle", "pident", "length",
        "qstart", "qend", "sstart", "send",
        "evalue", "bitscore",
    })

    _, scaffolds = read_table(scaffold_path, {
        "Sample_tag", "Scaffold_ID", "BLAST_hit_count"
    })

    new_fields = ["BLAST_alignment_ID", "Scaffold_ID"]

    if set(new_fields) & set(fields):
        raise ValueError("Reserved alignment metadata columns")

    expected = {}

    for row in scaffolds:
        scaffold = row["Scaffold_ID"]

        if row["Sample_tag"] != tag:
            raise ValueError("Incorrect scaffold sample tag")

        if not scaffold or scaffold in expected:
            raise ValueError(f"Invalid scaffold key: {scaffold}")

        count = row["BLAST_hit_count"]

        # Treat an empty hit count as zero only for alignment-count reconciliation.
        expected[scaffold] = int(count) if count else 0

        if expected[scaffold] < 0:
            raise ValueError(f"Invalid hit count: {scaffold}")

    seen_lines = set()
    counts = Counter()
    orders = defaultdict(list)
    records = []

    for row in hits:
        if row["Sample_tag"] != tag:
            raise ValueError("Incorrect BLAST sample tag")

        scaffold = row["qseqid"]

        if scaffold not in expected:
            raise ValueError(f"Unknown scaffold: {scaffold}")

        line = int(row["BLAST_input_line"])
        order = int(row["BLAST_output_order"])

        if line < 1 or line in seen_lines:
            raise ValueError(f"Invalid BLAST input line: {line}")

        if order < 1:
            raise ValueError(f"Invalid BLAST order: {order}")

        seen_lines.add(line)
        counts[scaffold] += 1
        orders[scaffold].append(order)

        record = dict(row)
        record["BLAST_alignment_ID"] = f"{tag}:blast:{line}"
        record["Scaffold_ID"] = scaffold

        records.append(record)

    for scaffold, count in expected.items():
        if counts[scaffold] != count:
            raise ValueError(f"BLAST count mismatch: {scaffold}")

        if orders[scaffold] != list(range(1, count + 1)):
            raise ValueError(f"Invalid alignment order: {scaffold}")

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields + new_fields,
            delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(records)

    return len(records)


def main():
    """Generate per-sample BLAST alignment records."""
    import argparse

    parser = argparse.ArgumentParser(description=main.__doc__)

    for argument in ('tag', 'blast-hits', 'scaffolds', 'output'):
        parser.add_argument("--" + argument, required=True)

    args = parser.parse_args()

    alignment_count = build_blast_alignment_records(
        args.blast_hits,
        args.scaffolds,
        args.output,
        args.tag,
    )

    print(f"BLAST alignment records: {args.tag}: {alignment_count}")


if __name__ == "__main__":
    main()
