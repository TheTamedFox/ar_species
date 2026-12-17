"""Extract supplementary RGI reads reference metadata. Summarize individual native RGI alignment records."""

import re
from workflow.evidence.records.reference_allele_records import normalize_aro
import json
from collections import Counter
from decimal import Decimal
from statistics import median


# Extract supplementary RGI reads reference metadata.

REFERENCE_FIELDS = [
    "Reference_encoded_ID",
    "Reference_encoded_name",
    "Reference_NCBI_accession",
    "Reference_name_correspondence",
    "Reference_identifier_status",
]


def reference_metadata(row):
    """Check native and embedded ARO accessions and parse reference identifier metadata."""
    reference = row["Reference Sequence"]
    aro = normalize_aro(row["ARO"])

    if normalize_aro(row["ARO Accession"]) != aro:
        raise ValueError("Inconsistent native allele ARO")

    embedded = re.match(r"^(ARO:[0-9]+)\|", reference)

    if not embedded or embedded.group(1) != aro:
        raise ValueError("Inconsistent embedded reference ARO")

    result = dict.fromkeys(REFERENCE_FIELDS, "")

    match = re.fullmatch(
        r"(ARO:[0-9]+)\|ID:([0-9]+)\|"
        r"Name:([^|]+)\|NCBI:([^|]+)",
        reference
    )

    if not match:
        result["Reference_identifier_status"] = (
            "unrecognized_format"
        )
        return result

    _, identifier, name, accession = match.groups()

    native_name = row["ARO Term"]

    if name == native_name:
        name_status = "exact"

    elif name.replace("_", " ") == native_name:
        name_status = "space_equivalent"

    else:
        name_status = "different"

    result.update({
        "Reference_encoded_ID": identifier,
        "Reference_encoded_name": name,
        "Reference_NCBI_accession": accession,
        "Reference_name_correspondence": name_status,
        "Reference_identifier_status": "parsed",
    })

    return result


# Summarize individual native RGI alignment records.

FLAG_FIELDS = [
    ("Alignment_paired_count", 1),
    ("Alignment_proper_pair_count", 2),
    ("Alignment_unmapped_count", 4),
    ("Alignment_read1_count", 64),
    ("Alignment_read2_count", 128),
    ("Alignment_secondary_count", 256),
    ("Alignment_QC_failed_count", 512),
    ("Alignment_duplicate_count", 1024),
    ("Alignment_supplementary_count", 2048),
]


ALIGNMENT_FIELDS = [
    "Alignment_record_count",
    "Alignment_mapped_count",
    "Alignment_primary_count",
    "Alignment_MAPQ_min",
    "Alignment_MAPQ_median",
    "Alignment_MAPQ_max",
    "Alignment_MAPQ_mean",
    "Alignment_MAPQ_zero_count",
    "Alignment_MAPQ_zero_pct",
    "Alignment_MAPQ_255_count",
    "Alignment_MAPQ_255_pct",
    "Alignment_forward_mapped_count",
    "Alignment_reverse_mapped_count",
    "Alignment_mapped_with_mapped_mate_count",
    "Alignment_mapped_singleton_count",
] + [
    field for field, bit in FLAG_FIELDS
] + [
    "Alignment_flag_distribution",
    "Alignment_read_count_correspondence",
    "Alignment_MAPQ_correspondence",
    "Alignment_JSON_status",
]


def unique_keys(pairs):
    """Reject duplicate object keys when decoding native allele JSON."""
    result = {}

    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key: {key}")
        result[key] = value

    return result


def index_allele_json(records):
    """Index nonempty native JSON records by reference and count empty entries."""
    if not isinstance(records, list):
        raise ValueError("Expected a JSON record list")

    index = {}
    empty_count = 0

    for record in records:
        if record == {}:
            empty_count += 1
            continue

        if not isinstance(record, dict):
            raise ValueError("Unexpected JSON record type")

        reference = record["id"]

        if reference in index:
            raise ValueError(
                f"Duplicate JSON reference: {reference}"
            )

        index[reference] = record

    return index, empty_count


def read_allele_json(path):
    """Read native allele JSON with duplicate-key and reference checks."""
    with open(path, encoding="utf-8") as handle:
        records = json.load(
            handle, object_pairs_hook=unique_keys
        )

    return index_allele_json(records)


def alignment_metadata(row, record):
    """Check JSON correspondence and summarize alignment records, SAM flags and MAPQ."""
    reference = row["Reference Sequence"]

    if record["id"] != reference:
        raise ValueError("Incorrect JSON reference")

    if normalize_aro(str(record["aro_accession"])) != (
        normalize_aro(row["ARO Accession"])
    ):
        raise ValueError("Incorrect JSON ARO accession")

    for native, key in [
        ("Completely Mapped Reads", "mapped"),
        ("Mapped Reads with Flanking Sequence", "unmapped"),
        ("All Mapped Reads", "all"),
    ]:
        if int(row[native]) != int(record["reads"][key]):
            raise ValueError(
                f"JSON read count mismatch: {reference}"
            )

    alignments = record["alignments"]

    if not isinstance(alignments, list):
        raise ValueError("Invalid alignment list")

    mapqs = []
    flags = Counter()
    mapped = 0
    primary = 0
    forward = 0
    reverse = 0
    mapped_mate = 0
    singleton = 0

    for alignment in alignments:
        if alignment["rname"] != reference:
            raise ValueError("Incorrect alignment reference")

        mapq = int(alignment["mapq"])
        flag = int(alignment["flag"])

        if not 0 <= mapq <= 255:
            raise ValueError("Invalid MAPQ value")

        if not 0 <= flag <= 65535:
            raise ValueError("Invalid SAM flag")

        mapqs.append(mapq)
        flags[flag] += 1

        if not flag & (256 | 2048):
            primary += 1

        if not flag & 4:
            mapped += 1

            if flag & 16:
                reverse += 1
            else:
                forward += 1

            if flag & 1:
                if flag & 8:
                    singleton += 1
                else:
                    mapped_mate += 1

    count = len(mapqs)

    result = dict.fromkeys(ALIGNMENT_FIELDS, "")

    result.update({
        "Alignment_record_count": count,
        "Alignment_mapped_count": mapped,
        "Alignment_primary_count": primary,
        "Alignment_forward_mapped_count": forward,
        "Alignment_reverse_mapped_count": reverse,
        "Alignment_mapped_with_mapped_mate_count":
            mapped_mate,
        "Alignment_mapped_singleton_count": singleton,
        "Alignment_MAPQ_zero_count": mapqs.count(0),
        "Alignment_MAPQ_255_count": mapqs.count(255),
        "Alignment_flag_distribution": "; ".join(
            f"{flag}:{n}"
            for flag, n in sorted(flags.items())
        ),
        "Alignment_read_count_correspondence": (
            "agrees"
            if count == int(row["All Mapped Reads"])
            else "different"
        ),
        "Alignment_JSON_status": (
            "available" if count else "empty_alignment_list"
        ),
    })

    for field, bit in FLAG_FIELDS:
        result[field] = sum(
            n for flag, n in flags.items()
            if flag & bit
        )

    native_mean = Decimal(
        row["Average MAPQ (Completely Mapped Reads)"]
    )

    json_mean = Decimal(str(record["mapq_average"]))

    if native_mean != json_mean:
        raise ValueError("Native and JSON MAPQ differ")

    # Calculate MAPQ statistics from all JSON alignment records, including unmapped records.
    if count:
        mean = sum(mapqs) / count

        result.update({
            "Alignment_MAPQ_min": min(mapqs),
            "Alignment_MAPQ_median": median(mapqs),
            "Alignment_MAPQ_max": max(mapqs),
            "Alignment_MAPQ_mean": format(mean, ".6f"),
            "Alignment_MAPQ_zero_pct": format(
                100 * mapqs.count(0) / count, ".6f"
            ),
            "Alignment_MAPQ_255_pct": format(
                100 * mapqs.count(255) / count, ".6f"
            ),
            "Alignment_MAPQ_correspondence": (
                "agrees"
                if Decimal(format(mean, ".2f")) == native_mean
                else "different"
            ),
        })

    else:
        result["Alignment_MAPQ_correspondence"] = (
            "not_calculable"
        )

    return result
