"""Build per-sample RGI contig evidence while preserving native detections."""

import argparse
import csv
import json
import os
from decimal import Decimal
from pathlib import Path
from tempfile import NamedTemporaryFile
from workflow.evidence.genomic_coordinates import scaffold_measurements, interval_measurements
import workflow.evidence.rgi_contig.rgi_contig_measurements as measurements
import workflow.evidence.rgi_contig.rgi_contig_coordinates as coordinates
from workflow.evidence.rgi_contig.rgi_record_correspondence import (
    match_native_records, match_json_hit, JSON_FIELD_PAIRS
)

SUPPORTED_MODELS = {
    "protein homolog model",
    "protein overexpression model",
    "protein variant model"
}

GENOMIC_FIELDS = [
    "Coordinate_orientation",
    "Scaffold_length_bp",
    "Scaffold_kmer_coverage",
    "Coordinate_low",
    "Coordinate_high",
    "Coordinate_interval_length_bp",
    "Nearest_boundary_distance_bp",
]

NATIVE_ORIGINAL_FIELDS = [
    "RGI_native_ARO",
    "RGI_native_SNPs_in_Best_Hit_ARO",
    "RGI_native_Other_SNPs",
]

STATUS_FIELDS = [
    "Genomic_coordinate_status",
    "Genomic_ORF_DNA_status",
    "RGI_native_measurement_status",
    "RGI_native_measurement_note",
    "Prodigal_metadata_status",
    "Prodigal_metadata_note",
    "RGI_JSON_correspondence_status",
    "RGI_JSON_correspondence_note",
    "RGI_JSON_candidate_hit_count",
    "Supplementary_alignment_status",
    "Supplementary_alignment_note",
    "Physical_alignment_validation_note",
]

DERIVED_FIELDS = (
    NATIVE_ORIGINAL_FIELDS
    + GENOMIC_FIELDS
    + measurements.NATIVE_FIELDS
    + coordinates.ORF_FIELDS
    + measurements.ALIGNMENT_FIELDS
    + coordinates.QUERY_FIELDS
    + STATUS_FIELDS
)

assert len(DERIVED_FIELDS) == len(set(DERIVED_FIELDS))


def apply_measurements(
    result, calculate, status_field, note_field,
    allow_missing_keys=False
):
    """Record measurement failures separately from unavailable fields and successful QC."""
    try:
        measurements = calculate()

    except ValueError as error:
        result[status_field] = "validation_failed"
        result[note_field] = str(error)
        return False

    except KeyError as error:
        if not allow_missing_keys:
            raise

        result[status_field] = "missing_fields"
        result[note_field] = str(error)
        return False

    result.update(measurements)
    result[status_field] = "validated"
    return True


def assemble_rgi_record(
    native, scaffold_sequence, json_data,
    *, allow_missing_json=False
):
    """Combine native, assembly, ORF and alignment evidence for one detection."""
    result = dict.fromkeys(DERIVED_FIELDS, "")

    if json_data is None and not allow_missing_json:
        raise ValueError("Required supplementary JSON unavailable")

    if json_data is not None and not isinstance(json_data, dict):
        raise ValueError("Invalid supplementary JSON structure")

    result.update({
        "RGI_native_ARO": native["ARO"],
        "RGI_native_SNPs_in_Best_Hit_ARO":
            native["SNPs_in_Best_Hit_ARO"],
        "RGI_native_Other_SNPs": native["Other_SNPs"],
    })

    sequence = scaffold_sequence.upper()

    result.update(scaffold_measurements(
        native["Contig"], len(sequence)
    ))

    result.update(interval_measurements(
        native["Start"], native["Stop"], len(sequence),
        include_boundary=True
    ))

    start = int(native["Start"])
    stop = int(native["Stop"])
    strand = native["Orientation"]

    if start > stop or strand not in ("+", "-"):
        raise ValueError("Invalid RGI genomic coordinate convention")

    result.update({
        "Coordinate_orientation":
            "forward" if strand == "+" else "reverse",
        "Genomic_coordinate_status": "validated",
    })

    if native["Predicted_DNA"]:
        genomic = coordinates.orient_sequence(
            sequence[start - 1:stop], strand
        )

        if genomic != native["Predicted_DNA"].upper():
            raise ValueError("Native predicted DNA differs from assembly")

        result["Genomic_ORF_DNA_status"] = "validated"

    else:
        result["Genomic_ORF_DNA_status"] = "missing"

    # Retain unsupported models without deriving model-specific measurements.
    supported = native["Model_type"] in SUPPORTED_MODELS

    if not supported:
        for field in [
            "RGI_native_measurement_status",
            "Prodigal_metadata_status",
            "RGI_JSON_correspondence_status",
            "Supplementary_alignment_status",
            "Physical_alignment_validation_status",
        ]:
            result[field] = "unsupported_model"

        return result

    hit = None

    if json_data is not None:
        hit = match_json_hit(native, json_data)

        full_reference = hit.get("sequence_from_broadstreet")

        if (
            full_reference is not None
            and full_reference != native["CARD_Protein_Sequence"]
        ):
            raise ValueError("Native/JSON full reference sequence disagreement")

        result["RGI_JSON_correspondence_status"] = "validated"

        result["RGI_JSON_candidate_hit_count"] = len(
            json_data[native["ORF_ID"]]
        )

    else:
        result["RGI_JSON_correspondence_status"] = "file_unavailable"
        result["RGI_JSON_correspondence_note"] = (
            "Supplementary JSON absent; legacy mode explicitly permitted"
        )

    apply_measurements(
        result,
        lambda: measurements.native_measurements(native),
        "RGI_native_measurement_status",
        "RGI_native_measurement_note"
    )

    orf_valid = apply_measurements(
        result,
        lambda: coordinates.parse_prodigal_metadata(
            native["ORF_ID"],
            native["Contig"],
            native["Start"],
            native["Stop"],
            strand
        ),
        "Prodigal_metadata_status",
        "Prodigal_metadata_note"
    )

    if hit is None:
        result["Supplementary_alignment_status"] = "file_unavailable"
        result["Physical_alignment_validation_status"] = "file_unavailable"
        return result

    apply_measurements(
        result,
        lambda: measurements.alignment_measurements(
            hit,
            native["Predicted_Protein"],
            native["CARD_Protein_Sequence"]
        ),
        "Supplementary_alignment_status",
        "Supplementary_alignment_note",
        allow_missing_keys=True
    )

    # Derive physical alignment coordinates only after the ORF metadata passes QC.
    if orf_valid:
        apply_measurements(
            result,
            lambda: coordinates.derive_query_alignment(
                dna=native["Predicted_DNA"],
                protein=native["Predicted_Protein"],
                aligned_query=hit["query"],
                start=start,
                stop=stop,
                strand=strand,
                start_type=result["Prodigal_start_type"],
                query_start=hit["query_start"],
                query_end=hit["query_end"],
                scaffold_sequence=sequence
            ),
            "Physical_alignment_validation_status",
            "Physical_alignment_validation_note",
            allow_missing_keys=True
        )

    else:
        result["Physical_alignment_validation_status"] = (
            "prerequisite_unavailable"
        )

        result["Physical_alignment_validation_note"] = (
            "Prodigal metadata could not be validated"
        )

    return result


def read_tsv(path):
    """Read native or common TSV records with header and row-width guards."""
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []

        if not fields or len(fields) != len(set(fields)):
            raise ValueError(f"Invalid TSV header: {path}")

        rows = list(reader)

    if any(
        None in row or None in row.values()
        for row in rows
    ):
        raise ValueError(f"Malformed TSV records: {path}")

    return fields, rows


def read_scaffold_sequences(path, required_ids):
    """Load required assembly sequences by unique scaffold ID."""
    required_ids = set(required_ids)
    sequences = {}
    scaffold = None

    with path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                header = line[1:].split()

                if not header:
                    raise ValueError("Empty FASTA identifier")

                scaffold = header[0]

                if scaffold in required_ids:
                    if scaffold in sequences:
                        raise ValueError(
                            f"Duplicate scaffold: {scaffold}"
                        )

                    sequences[scaffold] = []

            else:
                if scaffold is None:
                    raise ValueError(
                        "FASTA sequence before first header"
                    )

                if scaffold in required_ids:
                    if any(char.isspace() for char in line):
                        raise ValueError(
                            f"Whitespace within scaffold sequence: {scaffold}"
                        )

                    sequences[scaffold].append(line.upper())

    missing = required_ids - set(sequences)

    if missing:
        raise ValueError(
            f"Required scaffolds missing: {sorted(missing)}"
        )

    return {
        key: "".join(parts)
        for key, parts in sequences.items()
    }


def unique_json_object(pairs):
    """Reject duplicate JSON keys to prevent silent evidence replacement."""
    result = {}

    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")

        result[key] = value

    return result


def read_json(path, allow_missing):
    """Read supplementary RGI evidence with exact decimals and explicit legacy missingness."""
    if path is None:
        if allow_missing:
            return None

        raise ValueError("Supplementary JSON path required")

    try:
        with path.open(encoding="utf-8") as handle:
            data = json.load(
                handle,
                parse_float=Decimal,
                object_pairs_hook=unique_json_object
            )

    except FileNotFoundError:
        if allow_missing:
            return None

        raise

    if not isinstance(data, dict):
        raise ValueError("Invalid supplementary JSON structure")

    return data


def write_tsv(output_path, fields, rows):
    """Write the ordered analytical schema using atomic file replacement."""
    output_path.parent.mkdir(parents=True, exist_ok=True)

    temporary_path = None

    try:
        with NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="",
            dir=output_path.parent,
            prefix=f".{output_path.name}.",
            suffix=".tmp",
            delete=False
        ) as handle:
            temporary_path = Path(handle.name)

            writer = csv.DictWriter(
                handle,
                fieldnames=fields,
                delimiter="\t",
                lineterminator="\n"
            )

            writer.writeheader()
            writer.writerows(rows)

        os.replace(temporary_path, output_path)

    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)


def build_rgi_contig_evidence(
    common_path, native_path, json_path,
    fasta_path, output_path, tag,
    *, allow_missing_json=False
):
    """Match every common detection to native evidence and assemble the extended TSV."""
    common_path = Path(common_path)
    native_path = Path(native_path)
    fasta_path = Path(fasta_path)
    output_path = Path(output_path)

    if json_path is not None:
        json_path = Path(json_path)

    input_paths = [
        common_path, native_path, fasta_path
    ]

    if json_path is not None:
        input_paths.append(json_path)

    if output_path.resolve() in {
        path.resolve() for path in input_paths
    }:
        raise ValueError("Output must not overwrite an input file")

    common_fields, common_rows = read_tsv(common_path)
    native_fields, native_rows = read_tsv(native_path)

    required_native = {
        field for field, _ in JSON_FIELD_PAIRS
    }

    required_native.update({
        "ORF_ID",
        "ID",
        "CARD_Protein_Sequence",
        "Percentage Length of Reference Sequence",
        "SNPs_in_Best_Hit_ARO",
        "Other_SNPs"
    })

    missing = required_native - set(native_fields)

    if missing:
        raise ValueError(
            f"Missing required native columns: {sorted(missing)}"
        )

    collisions = set(common_fields) & set(DERIVED_FIELDS)

    if collisions:
        raise ValueError(
            f"Analytical column collisions: {sorted(collisions)}"
        )

    matched = match_native_records(
        native_fields,
        native_rows,
        common_fields,
        common_rows,
        tag
    )

    json_data = read_json(
        json_path,
        allow_missing_json
    )

    required_ids = {
        native["Contig"]
        for _, native in matched
    }

    sequences = read_scaffold_sequences(
        fasta_path,
        required_ids
    )

    records = []

    for common, native in matched:
        analytical = assemble_rgi_record(
            native,
            sequences[native["Contig"]],
            json_data,
            allow_missing_json=allow_missing_json
        )

        if list(analytical) != DERIVED_FIELDS:
            raise ValueError("Unexpected analytical record schema")

        record = dict(common)
        record.update(analytical)

        records.append(record)

    fields = common_fields + DERIVED_FIELDS

    if len(records) != len(common_rows):
        raise ValueError("Unexpected analytical detection count")

    write_tsv(output_path, fields, records)

    return len(records), len(fields)


def main():
    """Expose the existing per-sample command-line interface used by Snakemake."""
    parser = argparse.ArgumentParser(
        description="Build extended RGI contig evidence"
    )

    parser.add_argument("--tag", required=True)
    parser.add_argument("--common", required=True)
    parser.add_argument("--native", required=True)
    parser.add_argument("--json", dest="json_path")
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--output", required=True)

    parser.add_argument(
        "--allow-missing-json",
        action="store_true",
        help="Explicitly permit unavailable legacy JSON evidence"
    )

    args = parser.parse_args()

    rows, columns = build_rgi_contig_evidence(
        args.common,
        args.native,
        args.json_path,
        args.fasta,
        args.output,
        args.tag,
        allow_missing_json=args.allow_missing_json
    )

    print(
        f"Built RGI contig evidence for {args.tag}: "
        f"{rows} detections, {columns} columns"
    )


if __name__ == "__main__":
    main()
