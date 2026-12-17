"""Scaffold-level summaries of returned BLAST alignments."""

import json
from collections import Counter, defaultdict
from decimal import Decimal
from statistics import median

from workflow.evidence.genomic_coordinates import positive_integer
from workflow.evidence.taxonomy.blast_alignment_evidence import numeric
from workflow.evidence.taxonomy.blast_detection_evidence import union_length


RELATIONSHIP_FIELDS = {
    "same_taxid": "same_taxid_count",
    "BLAST_descendant_of_Kraken": "descendant_count",
    "BLAST_ancestor_of_Kraken": "ancestor_count",
    "different_branches": "different_branches_count",
    "unavailable": "correspondence_unavailable_count",
}

STATISTIC_GROUPS = (
    "identity_pct",
    "query_span_coverage_pct",
    "subject_span_coverage_pct",
)

SUMMARY_SUFFIXES = (
    "assessment_status",
    "alignment_count",
    "distinct_reference_accession_count",
    "distinct_reference_taxid_count",
    "reference_taxid_unavailable_count",
    "maximum_bitscore",
    "maximum_bitscore_hit_count",
    "first_hit_has_maximum_bitscore",
    "first_hit_identity_pct",
    "first_hit_query_span_coverage_pct",
    "first_hit_subject_span_coverage_pct",
    "query_union_span_bp",
    "query_union_span_coverage_pct",
    "full_query_span_hit_count",
    "subject_coverage_available_count",
) + tuple(
    f"{group}_{stat}"
    for group in STATISTIC_GROUPS
    for stat in ("minimum", "median", "maximum")
) + tuple(
    RELATIONSHIP_FIELDS.values()
) + (
    "LCA_rank_counts",
    "first_hit_relationship",
    "first_hit_LCA_taxid",
    "first_hit_LCA_name",
    "first_hit_LCA_rank",
    "first_hit_correspondence_status",
    "maximum_bitscore_relationship_counts",
)

SCAFFOLD_BLAST_SUMMARY_FIELDS = (
    "Sample_tag",
    "Scaffold_ID",
) + tuple(
    f"Scaffold_BLAST_{suffix}"
    for suffix in SUMMARY_SUFFIXES
)


def percentage(numerator, denominator):
    """Calculate an unrounded Decimal percentage before aggregation."""
    return Decimal(100 * numerator) / denominator


def format_number(value):
    """Format the final measurement to six decimal places."""
    return f"{value:.6f}"


def relationship(hit):
    """Return a supported taxonomic relationship or unavailable status."""
    if hit["Kraken_BLAST_correspondence_status"] != "available":
        return "unavailable"

    value = hit["Kraken_BLAST_relationship"]

    if value not in RELATIONSHIP_FIELDS or value == "unavailable":
        raise ValueError("Invalid available taxonomic relationship")

    return value


def reference_taxid(hit):
    """Return a reference taxid only when title and coordinate correspondence agree."""
    value = hit["BLAST_reference_taxid"]

    if (
        value
        and hit["BLAST_reference_title_correspondence"] == "agrees"
        and hit["BLAST_subject_coordinate_status"] == "within_reference"
    ):
        return positive_integer(value, "reference taxid")

    return None


def summarize_scaffold(tag, scaffold, length, hits, assessment):
    """Summarize returned alignments, unique coverage and taxonomy for one scaffold."""
    length = positive_integer(length, "scaffold length")

    result = dict.fromkeys(SCAFFOLD_BLAST_SUMMARY_FIELDS, "")

    result["Sample_tag"] = tag
    result["Scaffold_ID"] = scaffold

    def put(suffix, value):
        """Store a value under the scaffold BLAST field prefix."""
        result[f"Scaffold_BLAST_{suffix}"] = value

    if assessment not in {"assessed", "not_assessed", "unavailable"}:
        raise ValueError("Unknown BLAST assessment status")

    put("assessment_status", assessment)

    if assessment != "assessed":
        if hits:
            raise ValueError("Unassessed scaffold has BLAST alignments")
        return result

    hits = sorted(
        hits,
        key=lambda hit: positive_integer(
            hit["BLAST_scaffold_hit_order"], "hit order"
        )
    )

    orders = [
        int(hit["BLAST_scaffold_hit_order"])
        for hit in hits
    ]

    if orders != list(range(1, len(hits) + 1)):
        raise ValueError("Nonconsecutive scaffold hit ordering")

    for number, hit in enumerate(hits, 1):
        if hit["BLAST_is_first_hit"] is not (number == 1):
            raise ValueError("Inconsistent first-hit indicator")

    scores = [
        numeric(hit["bitscore"], "bitscore")
        for hit in hits
    ]

    maximum_score = max(scores, default=None)
    top_hits = []

    for hit, score in zip(hits, scores):
        expected = score == maximum_score

        if hit["BLAST_has_maximum_bitscore"] is not expected:
            raise ValueError("Inconsistent maximum-bitscore indicator")

        if expected:
            top_hits.append(hit)

    accessions = set()
    taxids = set()
    missing_taxid = 0

    identities = []
    query_coverages = []
    subject_coverages = []
    intervals = []

    relationships = Counter()
    lca_ranks = Counter()

    full_query = 0

    for hit in hits:
        if hit["Scaffold_ID"] != scaffold:
            raise ValueError("Alignment scaffold mismatch")

        low = positive_integer(
            hit["BLAST_query_low"], "query low"
        )

        high = positive_integer(
            hit["BLAST_query_high"], "query high"
        )

        span = positive_integer(
            hit["BLAST_query_span_bp"], "query span"
        )

        if not 1 <= low <= high <= length:
            raise ValueError("Query interval outside scaffold")

        if span != high - low + 1:
            raise ValueError("Query span mismatch")

        intervals.append((low, high))
        full_query += span == length

        identities.append(
            numeric(hit["pident"], "identity", maximum=100)
        )

        query_coverages.append(
            percentage(span, length)
        )

        subject_coverage = hit["BLAST_subject_span_coverage_pct"]

        if subject_coverage != "":
            subject_coverages.append(
                numeric(
                    subject_coverage,
                    "subject coverage",
                    maximum=100
                )
            )

        accession = hit["BLAST_reference_accession"]

        if accession:
            accessions.add(accession)

        taxid = reference_taxid(hit)

        if taxid is None:
            missing_taxid += 1
        else:
            taxids.add(taxid)

        relation = relationship(hit)
        relationships[relation] += 1

        if relation != "unavailable":
            rank = hit["Kraken_BLAST_LCA_rank"] or "unavailable"
            lca_ranks[rank] += 1

    union = union_length(intervals)

    if union > length:
        raise ValueError("Union exceeds scaffold length")

    put("alignment_count", len(hits))
    put("distinct_reference_accession_count", len(accessions))
    put("distinct_reference_taxid_count", len(taxids))
    put("reference_taxid_unavailable_count", missing_taxid)

    put(
        "maximum_bitscore",
        str(maximum_score) if hits else ""
    )

    put("maximum_bitscore_hit_count", len(top_hits))
    put("query_union_span_bp", union)

    put(
        "query_union_span_coverage_pct",
        format_number(percentage(union, length))
    )

    put("full_query_span_hit_count", full_query)
    put("subject_coverage_available_count", len(subject_coverages))

    for group, values in zip(
        STATISTIC_GROUPS,
        (identities, query_coverages, subject_coverages)
    ):
        if values:
            put(f"{group}_minimum", format_number(min(values)))
            put(f"{group}_median", format_number(median(values)))
            put(f"{group}_maximum", format_number(max(values)))

    for relation, suffix in RELATIONSHIP_FIELDS.items():
        put(suffix, relationships[relation])

    put(
        "LCA_rank_counts",
        json.dumps(dict(lca_ranks), sort_keys=True)
    )

    put(
        "maximum_bitscore_relationship_counts",
        json.dumps(
            dict(Counter(relationship(hit) for hit in top_hits)),
            sort_keys=True
        )
    )

    if hits:
        first = hits[0]

        put(
            "first_hit_has_maximum_bitscore",
            first["BLAST_has_maximum_bitscore"]
        )

        put("first_hit_identity_pct", format_number(identities[0]))

        put(
            "first_hit_query_span_coverage_pct",
            format_number(query_coverages[0])
        )

        put(
            "first_hit_subject_span_coverage_pct",
            first["BLAST_subject_span_coverage_pct"]
        )

        put("first_hit_relationship", relationship(first))

        for suffix, key in (
            ("LCA_taxid", "Kraken_BLAST_LCA_taxid"),
            ("LCA_name", "Kraken_BLAST_LCA_name"),
            ("LCA_rank", "Kraken_BLAST_LCA_rank"),
            ("correspondence_status", "Kraken_BLAST_correspondence_status"),
        ):
            put(f"first_hit_{suffix}", first[key])

    return result


def build_scaffold_blast_summaries(
    tag, scaffolds, alignments, lengths, assessments
):
    """Build one summary per scaffold and verify alignment correspondence."""
    grouped = defaultdict(list)
    seen = set()

    for hit in alignments:
        identifier = hit["BLAST_alignment_ID"]
        scaffold = hit["Scaffold_ID"]

        if not identifier or identifier in seen:
            raise ValueError("Missing or duplicate alignment ID")

        if hit["Sample_tag"] != tag:
            raise ValueError("Alignment sample mismatch")

        if scaffold not in scaffolds:
            raise ValueError("Unknown alignment scaffold")

        seen.add(identifier)
        grouped[scaffold].append(hit)

    return [
        summarize_scaffold(
            tag,
            scaffold,
            lengths[scaffold],
            grouped.get(scaffold, []),
            assessments[scaffold]
        )
        for scaffold in scaffolds
    ]
