"""Summarize original and updated ontology annotations and official CARD classifications as separate evidence tracks."""

import json
from collections import Counter, defaultdict

CATEGORY_TYPES = {
    "AMR Gene Family": "Official_gene_families",
    "Drug Class": "Official_drug_classes",
    "Resistance Mechanism": "Official_resistance_mechanisms",
}

ANNOTATION_FIELDS = (
    "ARO_name",
    "status",
    "confers_resistance_to",
    "confers_resistance_to_names",
    "resistance_to_drug_classes",
    "resistance_to_drug_classes_names",
)

SUMMARY_FIELDS = [
    "Sample_tag",
    "ARO",
    "Detection_count",
    "Official_index_status",
    *CATEGORY_TYPES.values(),
    "Classification_set_comparison",
    "Ontology_annotation_comparison",
    "Structural_comparison_status",
    "Ontology_name_changed",
]

for track in ("Original", "Updated_CARD"):
    SUMMARY_FIELDS.extend(
        track + "_" + field for field in ANNOTATION_FIELDS
    )
    SUMMARY_FIELDS.extend([
        track + "_relationship_count",
        track + "_resistance_link_count",
        track + "_contextual_link_count",
    ])

CLASSIFICATION_FIELDS = [
    "Sample_tag",
    "ARO",
    "Category_type",
    "Category_ARO",
    "Category_name",
    "Mapping_status",
    "Candidate_category_AROs",
    "Index_record_numbers",
]

def summarize(tag, ontology, links):

    """Verify ontology links and export per-ARO annotations and official classification associations."""
    if ontology["sample_tag"] != tag:
        raise ValueError("Ontology sample mismatch")

    groups = defaultdict(list)
    unmapped = []
    seen = set()

    for row in links:
        key = row["Detection_ID"]

        if row["Sample_tag"] != tag or not key or key in seen:
            raise ValueError("Invalid detection linkage")

        seen.add(key)

        if row["ARO"]:
            groups[row["ARO"]].append(key)
        else:
            unmapped.append(key)

    profiles = ontology["profiles"]

    if set(groups) != set(profiles):
        raise ValueError("ARO profile inventory mismatch")

    if ontology["total_detections"] != len(links):
        raise ValueError("Detection count mismatch")

    if Counter(unmapped) != Counter(
        ontology["unmapped_detection_ids"]
    ):
        raise ValueError("Unmapped detection mismatch")

    summaries = []
    classifications = []

    for aro, profile in sorted(profiles.items()):

        if Counter(groups[aro]) != Counter(
            profile["detection_ids"]
        ):
            raise ValueError(f"Detection linkage mismatch: {aro}")

        official = profile["official_classifications"]
        comparison = profile["classification_comparison"]
        structural = profile["structural_comparison"]
        annotations = profile["existing_annotations"]

        associations = official["classification_associations"]

        categories = defaultdict(set)

        for association in associations:

            kind = association["category_type"]
            name = association["category_name"]

            if kind not in CATEGORY_TYPES:
                raise ValueError(
                    f"Unsupported official classification type: {kind}"
                )

            categories[kind].add(name)

            classifications.append({
                "Sample_tag": tag,
                "ARO": aro,
                "Category_type": kind,
                "Category_ARO": association["category_aro"] or "",
                "Category_name": name,
                "Mapping_status": association["mapping_status"],
                "Candidate_category_AROs": json.dumps(
                    association["candidate_category_aros"],
                    ensure_ascii=False
                ),
                "Index_record_numbers": json.dumps(
                    association["index_record_numbers"]
                ),
            })

        result = {
            "Sample_tag": tag,
            "ARO": aro,
            "Detection_count": len(groups[aro]),
            "Official_index_status": official["index_status"],
            "Classification_set_comparison": comparison[
                "set_comparison"
            ],
            "Ontology_annotation_comparison": annotations[
                "source_Ontology_annotation_comparison"
            ],
            "Structural_comparison_status": structural[
                "comparison_status"
            ],
            "Ontology_name_changed": (
                "" if structural["name_changed"] is None
                else structural["name_changed"]
            ),
        }

        for kind, field in CATEGORY_TYPES.items():
            result[field] = "; ".join(sorted(categories[kind]))

        for track in ("Original", "Updated_CARD"):

            for field in ANNOTATION_FIELDS:
                result[track + "_" + field] = annotations[
                    "source_" + track + "_" + field
                ]

            data = profile["ontology_tracks"][track]

            relationships = data["relationships"]
            associated = data["associated_evidence"]

            # Distinguish an unavailable term from an available term with no links.
            available = relationships["term_status"] == "available"

            for suffix, entries in (
                ("relationship_count", relationships["relationships"]),
                ("resistance_link_count", relationships["resistance_links"]),
                ("contextual_link_count", associated["associated_resistance_links"]),
            ):
                result[track + "_" + suffix] = (
                    len(entries) if available else ""
                )

        summaries.append(result)

    return summaries, classifications
