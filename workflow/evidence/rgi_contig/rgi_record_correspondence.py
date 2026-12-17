"""Validate exact correspondence between RGI evidence records."""

import re
from decimal import Decimal, InvalidOperation


MISSING_MARKERS = {"n/a", "na", "nan", "null"}

SNP_FIELDS = {
    "SNPs_in_Best_Hit_ARO",
    "Other_SNPs"
}


def native_key(row):
    """Identify a native detection by its ORF identifier and selected hit ID."""
    key = (row["ORF_ID"], row["ID"])

    if not all(key):
        raise ValueError("Empty native RGI record identifier")

    return key


def canonical_aro(value):
    """Standardize numeric ARO accessions for exact correspondence checks."""
    accession = str(value).removeprefix("ARO:")

    if not re.fullmatch(r"[0-9]+", accession):
        return None

    return f"ARO:{accession}"


def native_value_agrees(field, native, preserved):
    """Compare native and preserved values with existing ARO and SNP missingness conventions."""
    if native == preserved:
        return True

    if field == "ARO":
        canonical = canonical_aro(native)

        return (
            canonical is not None
            and preserved == canonical
        )

    if field in SNP_FIELDS:
        return (
            native.lower() in MISSING_MARKERS
            and preserved == ""
        )

    return False


def match_native_records(
    raw_fields, raw_rows,
    common_fields, common_rows, tag
):
    """Require one-to-one native/common correspondence and consistent detection metadata."""
    required_native = {
        "ORF_ID", "ID", "ARO", "Contig"
    }

    required_common = {
        "Sample_tag", "Detection_source",
        "Detection_ID", "Tool", "Analysis",
        "ARO", "Scaffold_ID"
    }

    required_common.update(
        f"source_{field}" for field in raw_fields
    )

    for label, fields, required in [
        ("native", raw_fields, required_native),
        ("common", common_fields, required_common)
    ]:
        if len(fields) != len(set(fields)):
            raise ValueError(f"Duplicate {label} columns")

        missing = required - set(fields)

        if missing:
            raise ValueError(
                f"Missing {label} columns: {sorted(missing)}"
            )

    if len(raw_rows) != len(common_rows):
        raise ValueError("Native and common record counts disagree")

    # Match native records by ORF and hit identifiers rather than row order.
    lookup = {}

    for row in raw_rows:
        key = native_key(row)

        if key in lookup:
            raise ValueError("Duplicate native RGI record key")

        lookup[key] = row

    matched = []
    used_keys = set()

    for index, row in enumerate(common_rows, start=1):
        expected_id = f"{tag}:rgi_contig:{index}"

        if (
            row["Sample_tag"] != tag
            or row["Detection_source"] != "rgi_contig"
            or row["Tool"] != "RGI"
            or row["Analysis"] != "contig"
            or row["Detection_ID"] != expected_id
        ):
            raise ValueError(
                f"Invalid detection metadata: {expected_id}"
            )

        key = (row["source_ORF_ID"], row["source_ID"])

        if key in used_keys:
            raise ValueError("Duplicate common RGI record key")

        if key not in lookup:
            raise ValueError(
                f"Native record not found: {expected_id}"
            )

        original = lookup[key]

        for field in raw_fields:
            if not native_value_agrees(
                field,
                original[field],
                row[f"source_{field}"]
            ):
                raise ValueError(
                    f"Native/common disagreement: "
                    f"{expected_id} | {field}"
                )

        if row["Scaffold_ID"] != original["Contig"]:
            raise ValueError(
                f"Scaffold disagreement: {expected_id}"
            )

        expected_aro = canonical_aro(original["ARO"])

        if row["ARO"] and row["ARO"] != expected_aro:
            raise ValueError(
                f"Standardized ARO disagreement: {expected_id}"
            )

        used_keys.add(key)
        matched.append((row, original))

    if used_keys != set(lookup):
        raise ValueError("Unmatched native RGI records")

    return matched


JSON_FIELD_PAIRS = [
    ("ARO", "ARO_accession"),
    ("Model_ID", "model_id"),
    ("Cut_Off", "type_match"),
    ("Best_Hit_ARO", "ARO_name"),
    ("Model_type", "model_type"),
    ("Best_Identities", "perc_identity"),
    ("Pass_Bitscore", "pass_bitscore"),
    ("Best_Hit_Bitscore", "bit_score"),
    ("Hit_Start", "hit_start"),
    ("Hit_End", "hit_end"),
    ("Start", "orf_start"),
    ("Stop", "orf_end"),
    ("Orientation", "orf_strand"),
    ("Contig", "orf_from"),
    ("Predicted_DNA", "orf_dna_sequence"),
    ("Predicted_Protein", "orf_prot_sequence"),
]


JSON_NUMERIC_FIELDS = {
    "Best_Identities",
    "Pass_Bitscore",
    "Best_Hit_Bitscore",
    "Hit_Start",
    "Hit_End",
    "Start",
    "Stop"
}


def json_value_agrees(field, native, supplementary):
    """Compare native TSV and JSON evidence using exact finite decimal values where applicable."""
    if supplementary is None:
        return False

    if field == "ARO":
        canonical = canonical_aro(native)

        return (
            canonical is not None
            and canonical == canonical_aro(supplementary)
        )

    if field in JSON_NUMERIC_FIELDS:
        if (
            field == "Pass_Bitscore"
            and native.lower() in ("", "n/a")
        ):
            return str(supplementary).lower() == native.lower()

        try:
            a = Decimal(native)
            b = Decimal(str(supplementary))

        except InvalidOperation:
            return False

        return a.is_finite() and b.is_finite() and a == b

    return native == str(supplementary)


def match_json_hit(row, data):
    """Locate the selected native hit and verify its supplementary JSON fields."""
    # Retrieve the hit selected by RGI rather than ranking the JSON candidates again.
    orf, hit_id = native_key(row)

    if orf not in data or not isinstance(data[orf], dict):
        raise ValueError(f"JSON ORF not found: {orf}")

    hits = data[orf]

    if hit_id not in hits or not isinstance(hits[hit_id], dict):
        raise ValueError(f"JSON hit not found: {orf} | {hit_id}")

    hit = hits[hit_id]

    for native_field, json_field in JSON_FIELD_PAIRS:
        if not json_value_agrees(
            native_field,
            row[native_field],
            hit.get(json_field)
        ):
            raise ValueError(
                f"Native/JSON disagreement: "
                f"{orf} | {native_field} | {json_field}"
            )

    return hit
