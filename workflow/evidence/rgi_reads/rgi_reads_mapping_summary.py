"""Summarize reference-level native RGI mapping evidence. Assemble sample-level RGI reads mapping evidence."""

from decimal import Decimal
import argparse
import csv
import os
import re
import tempfile
from pathlib import Path
from workflow.evidence.records.reference_allele_records import read_table
from workflow.evidence.rgi_reads.rgi_reads_reference_alignment import read_allele_json


# Summarize reference-level native RGI mapping evidence.

OMITTED_FIELDS = [
    "Sample_tag",
    "Reference_Sequence",
    "Reference_length_bp",
    "Mapped_read_records",
    "Unmapped_read_records",
]


MAPPING_FIELDS = [
    "Sample_tag",
    "Mapping_total_read_records",
    "Mapping_mapped_read_records",
    "Mapping_unmapped_read_records",
    "Mapping_unplaced_unmapped_records",
    "Mapping_reference_associated_unmapped_records",
    "Mapping_mapped_pct",
    "Mapping_database_reference_count",
    "Mapping_positive_reference_count",
    "Mapping_reported_reference_count",
    "Mapping_omitted_reference_count",
    "Mapping_reported_mapped_records",
    "Mapping_omitted_mapped_records",
    "Mapping_omitted_mapped_pct",
]


def read_idxstats(path):
    """Read reference lengths and mapped/unmapped record counts, including the unplaced row."""
    index = {}
    unplaced = None

    with open(path, encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue

            fields = line.rstrip("\r\n").split("\t")

            if len(fields) != 4:
                raise ValueError(
                    f"Malformed idxstats row: {number}"
                )

            reference, length, mapped, unmapped = fields

            length = int(length)
            mapped = int(mapped)
            unmapped = int(unmapped)

            if not reference or min(length, mapped, unmapped) < 0:
                raise ValueError("Invalid idxstats record")

            if reference == "*":
                if unplaced is not None:
                    raise ValueError("Duplicate unplaced record")

                if length != 0 or mapped != 0:
                    raise ValueError("Invalid unplaced record")

                unplaced = unmapped
                continue

            if length <= 0:
                raise ValueError("Invalid reference length")

            if reference in index:
                raise ValueError("Duplicate idxstats reference")

            index[reference] = {
                "length": length,
                "mapped": mapped,
                "unmapped": unmapped,
            }

    if unplaced is None:
        raise ValueError("Unplaced idxstats record missing")

    return index, unplaced


def percentage(numerator, denominator):
    """Return a six-decimal percentage or blank for a zero denominator."""
    if not denominator:
        return ""

    return format(
        Decimal(100 * numerator) / denominator,
        ".6f"
    )


def summarize_reference_mapping(
    tag, index, unplaced, allele_rows, mapped_pct
):
    """Partition mapped records into reported and omitted references with correspondence checks."""
    reported = set()

    for row in allele_rows:
        reference = row["Reference Sequence"]

        if reference in reported:
            raise ValueError("Duplicate reported reference")

        if reference not in index:
            raise ValueError(
                "Reported reference missing from idxstats"
            )

        entry = index[reference]

        if entry["mapped"] <= 0:
            raise ValueError(
                "Reported reference has no mapped records"
            )

        if int(row["Reference Length"]) != entry["length"]:
            raise ValueError("Reference length mismatch")

        if int(row["Completely Mapped Reads"]) != entry["mapped"]:
            raise ValueError("Mapped record count mismatch")

        if int(row["Mapped Reads with Flanking Sequence"]) != entry["unmapped"]:
            raise ValueError("Unmapped record count mismatch")

        if int(row["All Mapped Reads"]) != (
            entry["mapped"] + entry["unmapped"]
        ):
            raise ValueError("Total reference record count mismatch")

        reported.add(reference)

    positive = {
        ref for ref, entry in index.items()
        if entry["mapped"] > 0
    }

    # Keep mapped but unreported references separate from reported detections.
    omitted = positive - reported

    mapped = sum(
        entry["mapped"] for entry in index.values()
    )

    associated_unmapped = sum(
        entry["unmapped"] for entry in index.values()
    )

    unmapped = associated_unmapped + unplaced
    total = mapped + unmapped

    reported_mapped = sum(
        index[ref]["mapped"] for ref in reported
    )

    omitted_mapped = sum(
        index[ref]["mapped"] for ref in omitted
    )

    if reported_mapped + omitted_mapped != mapped:
        raise ValueError("Mapped reference partition mismatch")

    summary = {
        "Sample_tag": tag,
        "Mapping_total_read_records": total,
        "Mapping_mapped_read_records": mapped,
        "Mapping_unmapped_read_records": unmapped,
        "Mapping_unplaced_unmapped_records": unplaced,
        "Mapping_reference_associated_unmapped_records":
            associated_unmapped,
        "Mapping_mapped_pct": mapped_pct,
        "Mapping_database_reference_count": len(index),
        "Mapping_positive_reference_count": len(positive),
        "Mapping_reported_reference_count": len(reported),
        "Mapping_omitted_reference_count": len(omitted),
        "Mapping_reported_mapped_records": reported_mapped,
        "Mapping_omitted_mapped_records": omitted_mapped,
        "Mapping_omitted_mapped_pct":
            percentage(omitted_mapped, mapped),
    }

    records = []

    for reference in sorted(omitted):
        entry = index[reference]

        records.append({
            "Sample_tag": tag,
            "Reference_Sequence": reference,
            "Reference_length_bp": entry["length"],
            "Mapped_read_records": entry["mapped"],
            "Unmapped_read_records": entry["unmapped"],
        })

    return summary, records


# Assemble sample-level RGI reads mapping evidence.

FLAG_FIELDS = {
    "primary": "Mapping_primary_records",
    "secondary": "Mapping_secondary_records",
    "supplementary": "Mapping_supplementary_records",
    "duplicates": "Mapping_duplicate_records",
    "primary duplicates": "Mapping_primary_duplicate_records",
    "primary mapped": "Mapping_primary_mapped_records",
    "paired in sequencing": "Mapping_paired_records",
    "read1": "Mapping_read1_records",
    "read2": "Mapping_read2_records",
    "properly paired": "Mapping_properly_paired_records",
    "with itself and mate mapped":
        "Mapping_self_and_mate_mapped_records",
    "singletons": "Mapping_singleton_records",
    "with mate mapped to a different chr":
        "Mapping_mate_different_reference_records",
    "with mate mapped to a different chr (mapQ>=5)":
        "Mapping_mate_different_reference_MAPQ5_records",
}


BAM_COMPARISONS = {
    "Duplicates": "duplicates",
    "Paired-end reads": "paired in sequencing",
    "'Proper-pairs'": "properly paired",
    "Both pairs mapped": "with itself and mate mapped",
    "Read 1": "read1",
    "Read 2": "read2",
    "Singletons": "singletons",
}


SUMMARY_FIELDS = MAPPING_FIELDS + list(FLAG_FIELDS.values()) + [
    "Mapping_QC_failed_records",
    "Mapping_BamTools_forward_records",
    "Mapping_BamTools_reverse_records",
    "Mapping_JSON_empty_records",
    "Mapping_total_count_correspondence",
    "Mapping_mapped_count_correspondence",
    "Mapping_reference_count_correspondence",
    "Mapping_BAM_statistics_correspondence",
    "Mapping_JSON_empty_count_correspondence",
    "Mapping_reported_mapped_count_correspondence",
    "Mapping_paired_flag_partition_correspondence",
]


def read_bamtools_stats(path):
    """Read required native BamTools counts and reported mapping percentage."""
    result = {}
    mapped_percentage_text = None

    required = {
        "Total reads",
        "Mapped reads",
        "Forward strand",
        "Reverse strand",
        "Failed QC",
    } | set(BAM_COMPARISONS)

    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if ":" not in line:
                continue

            label, value = line.split(":", 1)
            label = label.strip()

            if label not in required:
                continue

            match = re.match(r"\s*(\d+)", value)

            if not match:
                raise ValueError(f"Invalid BamTools count: {label}")

            if label in result:
                raise ValueError(f"Duplicate BamTools field: {label}")

            result[label] = int(match.group(1))

            if label == "Mapped reads":
                mapped_percentage_text = value[match.end():].strip()

    if required - set(result):
        raise ValueError(
            f"Missing BamTools fields: {required - set(result)}"
        )

    if result["Total reads"] == 0:
        if result["Mapped reads"] != 0:
            raise ValueError("Mapped records with zero total")

        result["Mapped reads percentage"] = ""
    else:
        match = re.fullmatch(
            r"\(((?:\d+(?:\.\d*)?|\.\d+)"
            r"(?:[eE][+-]?\d+)?)%\)",
            mapped_percentage_text or ""
        )

        if not match:
            raise ValueError("Native BamTools mapping percentage unavailable")

        native_pct = match.group(1)

        if not Decimal(0) <= Decimal(native_pct) <= Decimal(100):
            raise ValueError("Invalid native BamTools mapping percentage")

        result["Mapped reads percentage"] = native_pct

    return result


def read_flagstat(path):
    """Parse native flagstat QC-passed and QC-failed record counts."""
    result = {}

    with open(path, encoding="utf-8") as handle:
        for line in handle:
            match = re.match(
                r"^\s*(\d+)\s*\+\s*(\d+)\s+(.+?)\s*$",
                line
            )

            if not match:
                continue

            passed, failed, label = match.groups()

            label = re.sub(
                r"\s+\((?:[\d.]+%|N/A)\s*:\s*"
                r"(?:[\d.]+%|N/A)\)$",
                "",
                label
            )

            if label.startswith("in total"):
                label = "in total"

            if label in result:
                raise ValueError(f"Duplicate flagstat field: {label}")

            result[label] = (
                int(passed), int(failed)
            )

    required = {"in total", "mapped"} | set(FLAG_FIELDS)

    if required - set(result):
        raise ValueError(
            f"Missing flagstat fields: {required - set(result)}"
        )

    return result


def read_reference_count(path):
    """Extract the native count of reference terms from mapping statistics."""
    text = Path(path).read_text(encoding="utf-8")

    matches = re.findall(
        r"how many reference terms \(or ARO terms\)"
        r"\s*:\s*(\d+)",
        text
    )

    if len(matches) != 1:
        raise ValueError("Reference statistics count unavailable")

    return int(matches[0])


def status(condition):
    """Express a correspondence condition as agrees or different."""
    return "agrees" if condition else "different"


def mapping_metadata(
    tag, index, unplaced, alleles,
    bamtools, flags, reference_count,
    json_index, empty_count
):
    """Cross-check sample mapping counts across native statistics, JSON and allele evidence."""
    summary, omitted = summarize_reference_mapping(
        tag, index, unplaced, alleles,
        bamtools["Mapped reads percentage"]
    )

    reported = {
        row["Reference Sequence"] for row in alleles
    }

    if set(json_index) != reported:
        raise ValueError("JSON and allele reference sets differ")

    def count(label):
        """Combine QC-passed and QC-failed flagstat counts."""
        return sum(flags[label])

    for label, field in FLAG_FIELDS.items():
        summary[field] = count(label)

    total = summary["Mapping_total_read_records"]
    mapped = summary["Mapping_mapped_read_records"]

    summary.update({
        "Mapping_QC_failed_records":
            flags["in total"][1],
        "Mapping_BamTools_forward_records":
            bamtools["Forward strand"],
        "Mapping_BamTools_reverse_records":
            bamtools["Reverse strand"],
        "Mapping_JSON_empty_records":
            empty_count,
        "Mapping_total_count_correspondence": status(
            total == count("in total")
            == bamtools["Total reads"]
        ),
        "Mapping_mapped_count_correspondence": status(
            mapped == count("mapped")
            == bamtools["Mapped reads"]
        ),
        "Mapping_reference_count_correspondence": status(
            reference_count
            == summary["Mapping_positive_reference_count"]
        ),
        "Mapping_BAM_statistics_correspondence": status(
            all(
                bamtools[label] == count(flag)
                for label, flag in BAM_COMPARISONS.items()
            )
            and bamtools["Failed QC"] == flags["in total"][1]
            and bamtools["Forward strand"]
            + bamtools["Reverse strand"] == total
        ),
        "Mapping_JSON_empty_count_correspondence": status(
            empty_count == len(omitted)
        ),
        "Mapping_reported_mapped_count_correspondence": status(
            sum(
                int(record["reads"]["mapped"])
                for record in json_index.values()
            ) == summary["Mapping_reported_mapped_records"]
        ),
    })

    # Check the paired-record partition only when all records are primary and paired.
    if (
        count("primary") == total
        and count("paired in sequencing") == total
    ):
        partition = status(
            count("read1") + count("read2") == total
            and count("with itself and mate mapped")
            + count("singletons") == mapped
        )
    else:
        partition = "not_assessed_mixed_alignment_categories"

    summary["Mapping_paired_flag_partition_correspondence"] = (
        partition
    )

    if list(summary) != SUMMARY_FIELDS:
        raise ValueError("Unexpected mapping summary schema")

    return summary, omitted


def build_mapping_summary(
    tag, alleles, idxstats, overall, artifacts,
    references, json, summary_output, omitted_output
):
    """Build sample mapping and omitted-reference tables, staging both before replacement."""
    inputs = {
        Path(p).resolve()
        for p in (
            alleles, idxstats, overall,
            artifacts, references, json
        )
    }

    outputs = [
        Path(summary_output), Path(omitted_output)
    ]

    resolved = {p.resolve() for p in outputs}

    if len(resolved) != 2 or resolved & inputs:
        raise ValueError("Conflicting input or output paths")

    _, rows = read_table(alleles, {
        "Reference Sequence",
        "Reference Length",
        "Completely Mapped Reads",
        "Mapped Reads with Flanking Sequence",
        "All Mapped Reads",
    })

    index, unplaced = read_idxstats(idxstats)
    json_index, empty_count = read_allele_json(json)

    summary, omitted = mapping_metadata(
        tag, index, unplaced, rows,
        read_bamtools_stats(overall),
        read_flagstat(artifacts),
        read_reference_count(references),
        json_index, empty_count
    )

    # Stage both outputs before replacing either destination.
    staged = []

    for path, fields, records in [
        (outputs[0], SUMMARY_FIELDS, [summary]),
        (outputs[1], OMITTED_FIELDS, omitted),
    ]:
        path.parent.mkdir(parents=True, exist_ok=True)

        fd, name = tempfile.mkstemp(
            prefix=".mapping_",
            dir=path.parent
        )

        staged.append((Path(name), path))

        try:
            with os.fdopen(
                fd, "w", encoding="utf-8", newline=""
            ) as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=fields,
                    delimiter="\t"
                )
                writer.writeheader()
                writer.writerows(records)

            for record in records:
                if list(record) != fields:
                    raise ValueError("Unexpected output schema")

        except Exception:
            for temporary, _ in staged:
                temporary.unlink(missing_ok=True)
            raise

    try:
        for temporary, destination in staged:
            os.replace(temporary, destination)
    finally:
        for temporary, _ in staged:
            temporary.unlink(missing_ok=True)

    return summary, omitted


def main():
    """Parse the existing command-line interface and report generated analytical output."""
    parser = argparse.ArgumentParser(description=__doc__)

    for argument in (
        "tag", "alleles", "idxstats", "overall",
        "artifacts", "references", "json",
        "summary-output", "omitted-output"
    ):
        parser.add_argument("--" + argument, required=True)

    args = parser.parse_args()

    summary, omitted = build_mapping_summary(**vars(args))

    print(
        f"Mapping evidence: {args.tag}: "
        f"{summary['Mapping_mapped_read_records']} mapped records, "
        f"{len(omitted)} omitted references"
    )


if __name__ == "__main__":
    main()
