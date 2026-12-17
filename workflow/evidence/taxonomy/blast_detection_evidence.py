"""Physical BLAST evidence for individual AMR detections.

Association rows preserve all returned alignments on each detection's
scaffold, including zero overlap. Detection summaries independently
check overlap accounting and calculate nonduplicated union coverage.
Neither physical overlap nor taxonomic agreement proves host identity.
"""

import json
from collections import Counter, defaultdict
from decimal import Decimal
from workflow.evidence.genomic_coordinates import positive_integer, interval_measurements


# Detection intervals and alignment associations

INTERVAL_PREFIXES = (
    "Detection_interval",
    "RGI_aligned_query",
    "RGI_native_query",
)

INTERVAL_SUFFIXES = (
    "low",
    "high",
    "length_bp",
    "overlap_bp",
    "overlap_pct_of_interval",
    "overlap_pct_of_BLAST_query",
    "overlap_category",
)

ASSOCIATION_FIELDS = (
    "Sample_tag",
    "Detection_ID",
    "Detection_source",
    "Scaffold_ID",
    "BLAST_alignment_ID",
    "BLAST_scaffold_hit_order",
    "BLAST_is_first_hit",
    "BLAST_has_maximum_bitscore",
    "BLAST_query_low",
    "BLAST_query_high",
    "BLAST_query_span_bp",
    "Primary_interval_kind",
) + tuple(
    f"{prefix}_{suffix}"
    for prefix in INTERVAL_PREFIXES
    for suffix in INTERVAL_SUFFIXES
)


def detection_scaffold(row):
    """Resolve the scaffold identifier and check native correspondence."""
    scaffold = row.get("Scaffold_ID", "")
    native = row.get("source_Contig", "")

    if scaffold and native and scaffold != native:
        raise ValueError("Detection scaffold identifiers disagree")

    identifier = scaffold or native

    if not identifier:
        raise ValueError("Missing detection scaffold identifier")

    return identifier


def detection_intervals(row, scaffold_length):
    """Retain full detection, aligned query and native query intervals."""
    source = row["Detection_source"]

    if source not in {"staramr", "rgi_contig"}:
        raise ValueError(f"Unsupported detection source: {source}")

    full = interval_measurements(
        row["Coordinate_low"],
        row["Coordinate_high"],
        scaffold_length
    )

    low = full["Coordinate_low"]
    high = full["Coordinate_high"]
    length = full["Coordinate_interval_length_bp"]

    if length != positive_integer(
        row["Coordinate_interval_length_bp"],
        "detection interval length"
    ):
        raise ValueError("Detection interval length mismatch")

    intervals = {
        "Detection_interval": (low, high),
        "RGI_aligned_query": None,
        "RGI_native_query": None,
    }

    if source == "staramr":
        return intervals, "staramr_detection"

    aa_start = positive_integer(
        row["Query_alignment_start_aa"],
        "aligned query start"
    )

    aa_end = positive_integer(
        row["Query_alignment_end_aa"],
        "aligned query end"
    )

    residues = positive_integer(
        row["Aligned_query_residues"],
        "aligned query residues"
    )

    if aa_end - aa_start + 1 != residues:
        raise ValueError("Aligned residue count mismatch")

    orientation = row["Coordinate_orientation"]

    if orientation == "forward":
        aligned = (
            low + 3 * (aa_start - 1),
            low + 3 * aa_end - 1
        )
    elif orientation == "reverse":
        aligned = (
            high - 3 * aa_end + 1,
            high - 3 * (aa_start - 1)
        )
    else:
        raise ValueError("Unknown RGI ORF orientation")

    native = tuple(sorted((
        positive_integer(
            row["RGI_native_query_start"],
            "native query start"
        ),
        positive_integer(
            row["RGI_native_query_end"],
            "native query end"
        ),
    )))

    for interval in (aligned, native):
        start, end = interval

        if not low <= start <= end <= high:
            raise ValueError("RGI query interval outside ORF")

        if end - start + 1 != 3 * residues:
            raise ValueError("RGI query interval length mismatch")

    intervals["RGI_aligned_query"] = aligned
    intervals["RGI_native_query"] = native

    return intervals, "rgi_aligned_query"


def interval_overlap(prefix, interval, query):
    """Measure inclusive overlap, preserving zero and not-applicable values."""
    if interval is None:
        return {
            f"{prefix}_{suffix}": ""
            for suffix in INTERVAL_SUFFIXES
        }

    low, high = interval
    qlow, qhigh = query

    length = high - low + 1
    query_length = qhigh - qlow + 1

    if length < 1 or query_length < 1:
        raise ValueError("Invalid overlap interval")

    overlap = max(
        0,
        min(high, qhigh) - max(low, qlow) + 1
    )

    category = (
        "none" if overlap == 0 else
        "full" if overlap == length else
        "partial"
    )

    values = (
        low,
        high,
        length,
        overlap,
        f"{Decimal(100 * overlap) / length:.6f}",
        f"{Decimal(100 * overlap) / query_length:.6f}",
        category,
    )

    return {
        f"{prefix}_{suffix}": value
        for suffix, value in zip(INTERVAL_SUFFIXES, values)
    }


def build_associations(tag, detections, alignments, lengths):
    """Link every detection to all returned alignments on its scaffold."""
    grouped = defaultdict(list)
    alignment_ids = set()
    detection_ids = set()

    for hit in alignments:
        identifier = hit["BLAST_alignment_ID"]
        scaffold = hit["Scaffold_ID"]

        if not identifier or identifier in alignment_ids:
            raise ValueError("Missing or duplicate alignment ID")

        if hit["Sample_tag"] != tag:
            raise ValueError("BLAST sample tag mismatch")

        alignment_ids.add(identifier)

        low = positive_integer(
            hit["BLAST_query_low"], "BLAST query low"
        )
        high = positive_integer(
            hit["BLAST_query_high"], "BLAST query high"
        )

        if not 1 <= low <= high <= lengths[scaffold]:
            raise ValueError("BLAST query outside scaffold")

        if high - low + 1 != positive_integer(
            hit["BLAST_query_span_bp"], "BLAST query span"
        ):
            raise ValueError("BLAST query span mismatch")

        grouped[scaffold].append(hit)

    for hits in grouped.values():
        hits.sort(key=lambda hit: positive_integer(
            hit["BLAST_scaffold_hit_order"],
            "scaffold hit order"
        ))

    output = []

    for detection in detections:
        identifier = detection["Detection_ID"]
        scaffold = detection_scaffold(detection)

        if not identifier or identifier in detection_ids:
            raise ValueError("Missing or duplicate detection ID")

        if detection["Sample_tag"] != tag:
            raise ValueError("Detection sample tag mismatch")

        detection_ids.add(identifier)

        intervals, primary = detection_intervals(
            detection, lengths[scaffold]
        )

        # Keep every alignment, including those with no physical overlap.
        for hit in grouped.get(scaffold, []):
            query = (
                int(hit["BLAST_query_low"]),
                int(hit["BLAST_query_high"]),
            )

            row = {
                "Sample_tag": tag,
                "Detection_ID": identifier,
                "Detection_source":
                    detection["Detection_source"],
                "Scaffold_ID": scaffold,
                "BLAST_alignment_ID":
                    hit["BLAST_alignment_ID"],
                "BLAST_scaffold_hit_order":
                    hit["BLAST_scaffold_hit_order"],
                "BLAST_is_first_hit":
                    hit["BLAST_is_first_hit"],
                "BLAST_has_maximum_bitscore":
                    hit["BLAST_has_maximum_bitscore"],
                "BLAST_query_low": query[0],
                "BLAST_query_high": query[1],
                "BLAST_query_span_bp":
                    query[1] - query[0] + 1,
                "Primary_interval_kind": primary,
            }

            for prefix in INTERVAL_PREFIXES:
                row.update(interval_overlap(
                    prefix, intervals[prefix], query
                ))

            output.append(row)

    return output


# Detection-level overlap and taxonomy summaries

SUMMARY_SUFFIXES = (
    "summary_status",
    "overlapping_hit_count",
    "full_overlap_hit_count",
    "partial_overlap_hit_count",
    "nonoverlapping_hit_count",
    "first_hit_overlap_bp",
    "first_hit_overlap_pct",
    "maximum_single_overlap_bp",
    "maximum_single_overlap_pct",
    "union_overlap_bp",
    "union_overlap_pct",
    "overlapping_maximum_bitscore_hit_count",
)

TAXONOMY_SUMMARY_FIELDS = (
    "Primary_BLAST_reference_accessions",
    "Primary_BLAST_distinct_reference_accession_count",
    "Primary_BLAST_reference_taxids",
    "Primary_BLAST_distinct_reference_taxid_count",
    "Primary_BLAST_reference_taxid_unavailable_hit_count",
    "Primary_BLAST_same_taxid_hit_count",
    "Primary_BLAST_descendant_hit_count",
    "Primary_BLAST_ancestor_hit_count",
    "Primary_BLAST_different_branches_hit_count",
    "Primary_BLAST_correspondence_unavailable_hit_count",
    "Primary_BLAST_LCA_rank_counts",
)

DETECTION_SUMMARY_FIELDS = (
    "Sample_tag",
    "Detection_ID",
    "Detection_source",
    "Scaffold_ID",
    "Scaffold_BLAST_assessment_status",
    "Scaffold_BLAST_alignment_count",
    "Primary_interval_kind",
) + tuple(
    f"{prefix}_{suffix}"
    for prefix in INTERVAL_PREFIXES
    for suffix in SUMMARY_SUFFIXES
) + TAXONOMY_SUMMARY_FIELDS


def pct(numerator, denominator):
    """Format a percentage to six decimal places for a defined denominator."""
    return f"{Decimal(100 * numerator) / denominator:.6f}"


def union_length(intervals):
    """Count unique bases across inclusive intervals without double counting."""
    merged = []

    for low, high in sorted(intervals):
        if low > high:
            raise ValueError("Invalid union interval")

        if merged and low <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], high)
        else:
            merged.append([low, high])

    return sum(high - low + 1 for low, high in merged)


def summarize_interval(prefix, interval, rows, assessment):
    """Check association overlap and summarize individual and collective coverage."""
    result = {
        f"{prefix}_{suffix}": ""
        for suffix in SUMMARY_SUFFIXES
    }

    def put(suffix, value):
        """Store a summary value under its interval prefix."""
        result[f"{prefix}_{suffix}"] = value

    if interval is None:
        put("summary_status", "not_applicable")
        return result

    if assessment != "assessed":
        put("summary_status", assessment)
        return result

    low, high = interval
    length = high - low + 1

    categories = Counter()
    overlaps = []
    clipped = []
    first = []
    maximum_score_overlaps = 0

    for row in rows:
        left = max(low, int(row["BLAST_query_low"]))
        right = min(high, int(row["BLAST_query_high"]))

        bp = max(0, right - left + 1)

        # Recalculate independently to check the association evidence.
        if bp != int(row[f"{prefix}_overlap_bp"]):
            raise ValueError("Association overlap mismatch")

        category = (
            "none" if bp == 0 else
            "full" if bp == length else
            "partial"
        )

        if row[f"{prefix}_overlap_category"] != category:
            raise ValueError("Association category mismatch")

        categories[category] += 1
        overlaps.append(bp)

        if bp:
            clipped.append((left, right))

        if row["BLAST_is_first_hit"]:
            first.append(bp)

        if bp and row["BLAST_has_maximum_bitscore"]:
            maximum_score_overlaps += 1

    if rows and len(first) != 1:
        raise ValueError("Expected exactly one first hit")

    maximum = max(overlaps, default=0)
    # Count overlapping bases only once across all alignments.
    union = union_length(clipped)

    if not maximum <= union <= length:
        raise ValueError("Invalid union coverage")

    status = (
        "no_alignments" if not rows else
        "no_overlap" if maximum == 0 else
        "full_single_alignment" if maximum == length else
        "full_collective_only" if union == length else
        "partial_overlap"
    )

    values = {
        "summary_status": status,
        "overlapping_hit_count":
            categories["full"] + categories["partial"],
        "full_overlap_hit_count": categories["full"],
        "partial_overlap_hit_count": categories["partial"],
        "nonoverlapping_hit_count": categories["none"],
        "first_hit_overlap_bp": first[0] if first else "",
        "first_hit_overlap_pct":
            pct(first[0], length) if first else "",
        "maximum_single_overlap_bp":
            maximum if rows else "",
        "maximum_single_overlap_pct":
            pct(maximum, length) if rows else "",
        "union_overlap_bp": union,
        "union_overlap_pct": pct(union, length),
        "overlapping_maximum_bitscore_hit_count":
            maximum_score_overlaps,
    }

    for suffix, value in values.items():
        put(suffix, value)

    return result


def summarize_taxonomy(rows, hits, prefix, assessment):
    """Summarize reference and taxonomic evidence for overlapping alignments."""
    result = dict.fromkeys(TAXONOMY_SUMMARY_FIELDS, "")

    if assessment != "assessed":
        return result

    accessions = set()
    taxids = set()
    relationships = Counter()
    ranks = Counter()
    missing_taxid = 0

    for row in rows:
        # Taxonomy summary uses only physically overlapping alignments.
        if not int(row[f"{prefix}_overlap_bp"]):
            continue

        hit = hits[row["BLAST_alignment_ID"]]

        accession = hit["BLAST_reference_accession"]

        if accession:
            accessions.add(accession)

        taxid = hit["BLAST_reference_taxid"]

        if (
            taxid
            and hit["BLAST_reference_title_correspondence"] == "agrees"
            and hit["BLAST_subject_coordinate_status"] == "within_reference"
        ):
            taxids.add(int(taxid))
        else:
            missing_taxid += 1

        if hit["Kraken_BLAST_correspondence_status"] == "available":
            relation = hit["Kraken_BLAST_relationship"]

            if relation not in {
                "same_taxid",
                "BLAST_descendant_of_Kraken",
                "BLAST_ancestor_of_Kraken",
                "different_branches",
            }:
                raise ValueError("Unknown taxonomic relationship")

            relationships[relation] += 1
            ranks[hit["Kraken_BLAST_LCA_rank"] or "unavailable"] += 1
        else:
            relationships["unavailable"] += 1

    values = (
        ";".join(sorted(accessions)),
        len(accessions),
        ";".join(str(taxid) for taxid in sorted(taxids)),
        len(taxids),
        missing_taxid,
        relationships["same_taxid"],
        relationships["BLAST_descendant_of_Kraken"],
        relationships["BLAST_ancestor_of_Kraken"],
        relationships["different_branches"],
        relationships["unavailable"],
        json.dumps(dict(ranks), sort_keys=True),
    )

    result.update(zip(TAXONOMY_SUMMARY_FIELDS, values))

    return result


def build_detection_summaries(
    tag, detections, alignments, associations, lengths, assessments
):
    """Build one summary per detection and verify complete association linkage."""
    hits = {}
    scaffold_hits = defaultdict(set)

    for hit in alignments:
        identifier = hit["BLAST_alignment_ID"]

        if identifier in hits:
            raise ValueError("Duplicate alignment ID")

        if hit["Sample_tag"] != tag:
            raise ValueError("Alignment sample mismatch")

        hits[identifier] = hit
        scaffold_hits[hit["Scaffold_ID"]].add(identifier)

    grouped = defaultdict(list)

    for row in associations:
        if row["Sample_tag"] != tag:
            raise ValueError("Association sample mismatch")

        grouped[row["Detection_ID"]].append(row)

    output = []
    seen = set()

    for detection in detections:
        identifier = detection["Detection_ID"]
        scaffold = detection_scaffold(detection)

        if identifier in seen:
            raise ValueError("Duplicate detection ID")

        if detection["Sample_tag"] != tag:
            raise ValueError("Detection sample mismatch")

        seen.add(identifier)

        assessment = assessments[scaffold]

        if assessment not in {
            "assessed", "not_assessed", "unavailable"
        }:
            raise ValueError("Unknown BLAST assessment status")

        rows = grouped.get(identifier, [])

        observed = {
            row["BLAST_alignment_ID"]
            for row in rows
        }

        if len(observed) != len(rows):
            raise ValueError("Duplicate detection-alignment pair")

        if observed != scaffold_hits[scaffold]:
            raise ValueError("Incomplete association collection")

        if any(
            row["Scaffold_ID"] != scaffold
            or row["Detection_source"] != detection["Detection_source"]
            for row in rows
        ):
            raise ValueError("Association detection mismatch")

        if assessment != "assessed" and rows:
            raise ValueError("Unassessed scaffold has BLAST alignments")

        intervals, kind = detection_intervals(
            detection, lengths[scaffold]
        )

        primary = (
            "Detection_interval"
            if kind == "staramr_detection"
            else "RGI_aligned_query"
        )

        result = {
            "Sample_tag": tag,
            "Detection_ID": identifier,
            "Detection_source": detection["Detection_source"],
            "Scaffold_ID": scaffold,
            "Scaffold_BLAST_assessment_status": assessment,
            "Scaffold_BLAST_alignment_count":
                len(rows) if assessment == "assessed" else "",
            "Primary_interval_kind": kind,
        }

        for prefix in INTERVAL_PREFIXES:
            result.update(summarize_interval(
                prefix, intervals[prefix], rows, assessment
            ))

        result.update(summarize_taxonomy(
            rows, hits, primary, assessment
        ))

        output.append(result)

    if set(grouped) - seen:
        raise ValueError("Associations contain unknown detections")

    return output
