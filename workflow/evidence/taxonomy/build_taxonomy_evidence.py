"""Assemble extended per-sample taxonomy evidence tables."""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from workflow.evidence.taxonomy.scaffold_sequence_evidence import (
    SCAFFOLD_SEQUENCE_FIELDS,
    read_scaffold_sequences,
    sequence_metadata,
)
from workflow.evidence.taxonomy.taxonomy_context import load_taxonomy
from workflow.evidence.taxonomy.kraken_evidence import (
    KRAKEN_POSITION_FIELDS,
    read_kraken_records,
    position_metadata,
    KRAKEN_CLADE_FIELDS,
    required_taxids,
    clade_metadata,
)
from workflow.evidence.taxonomy.blast_alignment_evidence import (
    BLAST_COORDINATE_FIELDS,
    BLAST_ORDER_FIELDS,
    coordinate_metadata,
    ordering_metadata,
    BLAST_REFERENCE_FIELDS,
    reference_accession,
    retrieve_reference_metadata,
    reference_metadata,
    BLAST_TAXONOMY_FIELDS,
    taxonomic_metadata,
)
from workflow.evidence.taxonomy.blast_detection_evidence import (
    ASSOCIATION_FIELDS,
    detection_scaffold,
    build_associations,
    DETECTION_SUMMARY_FIELDS,
    build_detection_summaries,
)
from workflow.evidence.taxonomy.scaffold_blast_summary import (
    SCAFFOLD_BLAST_SUMMARY_FIELDS,
    build_scaffold_blast_summaries,
)
from workflow.evidence.taxonomy.taxonomy_context import (
    read_selected_ids,
    read_blast_hit_counts,
    check_complete_taxonomy_inputs,
)



from workflow.evidence.taxonomy.database_identity import (
    kraken_identity,
    blast_identity,
)
from workflow.evidence.taxonomy.taxonomy_search import check_search_record


BASE_SCAFFOLD_FIELDS = (
    "Sample_tag",
    "Scaffold_ID",
    "Detection_count",
    "StarAMR_detection_count",
    "RGI_contig_detection_count",
    "Distinct_mapped_AROs",
    "Unmapped_detection_count",
    "Taxonomy_analysis_status",
    "Kraken2_status",
    "Kraken2_taxid",
    "Kraken2_scientific_name",
    "Kraken2_rank",
    "Kraken2_lineage",
    "BLAST_status",
    "BLAST_hit_count",
    "BLAST_first_subject",
    "BLAST_first_title",
    "BLAST_first_evalue",
    "BLAST_first_bitscore",
)

NATIVE_BLAST_FIELDS = (
    "qseqid", "sseqid", "stitle", "pident", "length",
    "qstart", "qend", "sstart", "send", "evalue",
    "bitscore",
)

BASE_BLAST_FIELDS = (
    "Sample_tag",
    "BLAST_input_line",
    "BLAST_output_order",
    *NATIVE_BLAST_FIELDS,
    "BLAST_alignment_ID",
    "Scaffold_ID",
)

SCAFFOLD_EVIDENCE_FIELDS = (
    BASE_SCAFFOLD_FIELDS
    + SCAFFOLD_SEQUENCE_FIELDS
    + KRAKEN_POSITION_FIELDS
    + KRAKEN_CLADE_FIELDS
    + tuple(
        field for field in SCAFFOLD_BLAST_SUMMARY_FIELDS
        if field not in {"Sample_tag", "Scaffold_ID"}
    )
)

BLAST_EVIDENCE_FIELDS = (
    BASE_BLAST_FIELDS
    + BLAST_COORDINATE_FIELDS
    + BLAST_ORDER_FIELDS
    + BLAST_REFERENCE_FIELDS
    + BLAST_TAXONOMY_FIELDS
)

TABLE_FIELDS = {
    "scaffolds": SCAFFOLD_EVIDENCE_FIELDS,
    "blast": BLAST_EVIDENCE_FIELDS,
    "associations": ASSOCIATION_FIELDS,
    "detections": DETECTION_SUMMARY_FIELDS,
}


def read_table(path, tag, required):
    """Read a sample-specific TSV and check its required fields and row structure."""
    with Path(path).open(
        encoding="utf-8-sig", newline=""
    ) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []

        if len(columns) != len(set(columns)):
            raise ValueError(f"Duplicate columns: {path}")

        if set(required) - set(columns):
            raise ValueError(f"Missing required columns: {path}")

        rows = list(reader)

    for row in rows:
        if None in row or None in row.values():
            raise ValueError(f"Malformed table row: {path}")

        if row["Sample_tag"] != tag:
            raise ValueError(f"Sample mismatch: {path}")

    return rows


def indexed(rows, field):
    """Index records by a required unique identifier."""
    result = {}

    for row in rows:
        key = row[field]

        if not key or key in result:
            raise ValueError(f"Missing or duplicate {field}: {key}")

        result[key] = row

    return result


def extend(row, extra):
    """Append evidence fields without overwriting existing values."""
    overlap = set(row) & set(extra)

    if overlap:
        raise ValueError(f"Repeated evidence fields: {overlap}")

    row.update(extra)


def check_native_blast(path, rows):
    """Check every native BLAST line against analytical alignment records and order."""
    native = {}

    with Path(path).open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if line.strip():
                native[number] = tuple(
                    line.rstrip("\r\n").split("\t")
                )

    observed = {}
    grouped = defaultdict(list)

    for row in rows:
        number = int(row["BLAST_input_line"])

        if number in observed or number not in native:
            raise ValueError("Invalid native BLAST line reference")

        values = tuple(
            row[field] for field in NATIVE_BLAST_FIELDS
        )

        if values != native[number]:
            raise ValueError(
                f"Native BLAST field mismatch at line {number}"
            )

        if row["qseqid"] != row["Scaffold_ID"]:
            raise ValueError("BLAST scaffold identifier mismatch")

        observed[number] = values
        grouped[row["Scaffold_ID"]].append((
            number, int(row["BLAST_output_order"])
        ))

    if set(observed) != set(native):
        raise ValueError("Incomplete native BLAST correspondence")

    for records in grouped.values():
        orders = [
            order for _, order in sorted(records)
        ]

        if orders != sorted(set(orders)):
            raise ValueError("Native BLAST ordering mismatch")


def build_tables(
    tag, scaffold_table, blast_table, staramr, rgi_contig,
    assembly, selected_fasta, kraken_path, blast_path,
    database, nodes, names
):
    """Assemble scaffold, alignment, association and detection evidence with correspondence checks."""
    scaffold_rows = read_table(
        scaffold_table, tag, BASE_SCAFFOLD_FIELDS
    )

    scaffolds = indexed(scaffold_rows, "Scaffold_ID")

    alignments = read_table(
        blast_table, tag, BASE_BLAST_FIELDS
    )

    indexed(alignments, "BLAST_alignment_ID")

    detections = []

    for path, expected_source in (
        (staramr, "staramr"),
        (rgi_contig, "rgi_contig"),
    ):
        rows = read_table(
            path, tag,
            ("Sample_tag", "Detection_ID", "Detection_source")
        )

        if any(
            row["Detection_source"] != expected_source
            for row in rows
        ):
            raise ValueError("Detection source mismatch")

        detections.extend(rows)

    indexed(detections, "Detection_ID")

    counts = Counter(
        detection_scaffold(row) for row in detections
    )

    method_counts = Counter(
        (detection_scaffold(row), row["Detection_source"])
        for row in detections
    )

    if set(counts) != set(scaffolds):
        raise ValueError("Detection and scaffold collections disagree")

    for identifier, row in scaffolds.items():
        expected = (
            counts[identifier],
            method_counts[identifier, "staramr"],
            method_counts[identifier, "rgi_contig"],
        )

        observed = tuple(
            int(row[field]) for field in (
                "Detection_count",
                "StarAMR_detection_count",
                "RGI_contig_detection_count",
            )
        )

        if observed != expected:
            raise ValueError("Scaffold detection counts disagree")

    selected = read_selected_ids(selected_fasta)
    kraken = read_kraken_records(kraken_path)
    blast_counts = read_blast_hit_counts(blast_path)

    assessments = check_complete_taxonomy_inputs(
        scaffolds, selected, kraken, blast_counts
    )

    check_native_blast(blast_path, alignments)

    sequences = read_scaffold_sequences(
        assembly, set(scaffolds)
    )

    selected_sequences = read_scaffold_sequences(
        selected_fasta, selected
    )

    for identifier in selected:
        if sequences[identifier] != selected_sequences[identifier]:
            raise ValueError(
                f"Selected scaffold sequence mismatch: {identifier}"
            )

    lengths = {
        identifier: len(sequence)
        for identifier, sequence in sequences.items()
    }

    accessions = {
        reference_accession(row["sseqid"])[0]
        for row in alignments
    }

    reference_records = retrieve_reference_metadata(
        database, accessions
    )

    ordering = ordering_metadata(alignments)
    taxids = set(required_taxids(kraken))

    extended_blast = []

    for original in alignments:
        row = dict(original)

        extend(row, coordinate_metadata(
            original, lengths[row["Scaffold_ID"]]
        ))

        extend(row, ordering[row["BLAST_alignment_ID"]])

        extend(row, reference_metadata(
            original, row, reference_records
        ))

        if row["BLAST_reference_taxid"]:
            taxids.add(int(row["BLAST_reference_taxid"]))

        extended_blast.append(row)

    taxonomy = load_taxonomy(nodes, names, taxids)

    for row in extended_blast:
        extend(row, taxonomic_metadata(
            scaffolds[row["Scaffold_ID"]],
            row, taxonomy
        ))

    scaffold_summaries = indexed(
        build_scaffold_blast_summaries(
            tag, scaffolds, extended_blast,
            lengths, assessments
        ),
        "Scaffold_ID"
    )

    extended_scaffolds = []

    for identifier, original in scaffolds.items():
        row = dict(original)
        sequence = sequences[identifier]

        extend(row, sequence_metadata(identifier, sequence))

        if identifier in kraken:
            extend(row, position_metadata(
                kraken[identifier], sequence
            ))

            extend(row, clade_metadata(
                kraken[identifier], taxonomy
            ))
        else:
            extend(row, dict.fromkeys(KRAKEN_POSITION_FIELDS, ""))

            clade = dict.fromkeys(KRAKEN_CLADE_FIELDS, "")
            clade["Kraken2_assigned_taxonomy_status"] = "not_assessed"
            clade["Kraken2_clade_calculation_status"] = "not_assessed"

            extend(row, clade)

        extend(row, {
            field: value
            for field, value in scaffold_summaries[identifier].items()
            if field not in {"Sample_tag", "Scaffold_ID"}
        })

        extended_scaffolds.append(row)

    associations = build_associations(
        tag, detections, extended_blast, lengths
    )

    detection_summaries = build_detection_summaries(
        tag, detections, extended_blast, associations,
        lengths, assessments
    )

    tables = {
        "scaffolds": extended_scaffolds,
        "blast": extended_blast,
        "associations": associations,
        "detections": detection_summaries,
    }

    for name, rows in tables.items():
        fields = TABLE_FIELDS[name]

        if len(fields) != len(set(fields)):
            raise ValueError(f"Duplicate output schema fields: {name}")

        for row in rows:
            if set(row) != set(fields):
                raise ValueError(
                    f"Output schema mismatch: {name}; "
                    f"missing={set(fields) - set(row)}; "
                    f"extra={set(row) - set(fields)}"
                )

    return tables


def write_table(path, fields, rows):
    """Write an analytical TSV with its prescribed field order."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields,
            delimiter="\t", lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(rows)



def build_provenanced_tables(
    kraken_database,
    kraken_provenance,
    blast_provenance,
    expected_kraken_identity,
    expected_blast_identity,
    expected_taxonomy_identity,
    **inputs
):
    """Assemble production evidence using corresponding search records."""

    def check_inputs():
        """Verify database identities, taxonomy files and native search provenance."""
        kraken = kraken_identity(kraken_database)
        blast = blast_identity(inputs["database"])

        classification = kraken["classification"]
        taxonomy = kraken["taxonomy"]

        for name, manifest, expected in (
            ("Kraken2", classification, expected_kraken_identity),
            ("BLAST", blast, expected_blast_identity),
            ("Taxonomy", taxonomy, expected_taxonomy_identity),
        ):
            if manifest["identity_sha256"] != expected:
                raise ValueError(f"{name} database identity mismatch")

        taxonomy_files = {
            Path(record["path"]).resolve()
            for record in taxonomy["files"]
        }

        supplied_files = {
            Path(inputs["nodes"]).resolve(),
            Path(inputs["names"]).resolve(),
        }

        if supplied_files != taxonomy_files:
            raise ValueError("Taxonomy hierarchy file mismatch")

        kraken_record = check_search_record(
            "kraken2",
            inputs["selected_fasta"],
            inputs["kraken_path"],
            kraken_provenance,
            classification,
        )

        blast_record = check_search_record(
            "blastn",
            inputs["selected_fasta"],
            inputs["blast_path"],
            blast_provenance,
            blast,
        )

        return (
            classification,
            taxonomy,
            blast,
            kraken_record,
            blast_record,
        )

    before = check_inputs()

    tables = build_tables(**inputs)

    after = check_inputs()

    if before != after:
        raise ValueError(
            "Execution evidence changed during analytical assembly"
        )

    return tables


def main():
    """Parse inputs and distinct output paths, then build and export provenanced tables."""
    parser = argparse.ArgumentParser(description=__doc__)

    for name in (
        "tag", "scaffold-table", "blast-table",
        "staramr", "rgi-contig", "assembly",
        "selected-fasta", "kraken-path", "blast-path",
        "database", "nodes", "names",
    ):
        parser.add_argument(f"--{name}", required=True)

    for name in (
        "kraken-database",
        "kraken-provenance",
        "blast-provenance",
        "expected-kraken-identity",
        "expected-blast-identity",
        "expected-taxonomy-identity",
    ):
        parser.add_argument(f"--{name}", required=True)

    for name in TABLE_FIELDS:
        parser.add_argument(
            f"--{name}-output", required=True
        )

    args = vars(parser.parse_args())

    outputs = {
        name: args.pop(f"{name}_output")
        for name in TABLE_FIELDS
    }

    resolved = {
        Path(path).resolve() for path in outputs.values()
    }

    if len(resolved) != len(outputs):
        raise ValueError("Output paths must be distinct")

    inputs = {
        Path(value).resolve()
        for name, value in args.items()
        if name != "tag" and not name.startswith("expected_")
    }

    if resolved & inputs:
        raise ValueError("Output path overlaps an input")

    tables = build_provenanced_tables(**args)

    for name, rows in tables.items():
        write_table(
            outputs[name], TABLE_FIELDS[name], rows
        )

        print(
            f"{name}: {len(rows)} rows, "
            f"{len(TABLE_FIELDS[name])} fields"
        )


if __name__ == "__main__":
    main()
