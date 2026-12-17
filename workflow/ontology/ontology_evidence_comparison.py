"""Compare ontology structures and official versus ontology-derived classifications."""

from functools import lru_cache


# Structural ontology evidence comparisons.
def edge_key(row):
    """Identify a relationship edge independently of display names."""
    return (
        row["source_aro"],
        row["relationship"],
        row["target_aro"],
    )


def support_key(row):
    """Identify a contextual resistance support relationship."""
    return (
        row["supporting_term_aro"],
        row["resistance_relationship"],
        row["resistance_target_aro"],
    )


def context_key(row):
    """Identify resistance support within its association context."""
    return (
        row["context_source_aro"],
        row["context_relationship"],
        row["context_target_aro"],
    ) + support_key(row)


def evidence_sets(base, associated):
    """Collect comparable identifier sets for each evidence category."""
    direct = {
        edge_key(row)
        for row in base["relationships"]
        if row["scope"] == "detected_term"
    }

    inherited = {
        edge_key(row)
        for row in base["relationships"]
        if row["scope"] == "superclass"
    }

    legacy = {
        edge_key(row)
        for row in base["resistance_links"]
    }

    legacy.update(
        support_key(row)
        for row in associated["associated_resistance_links"]
        if row["legacy_reachable"]
    )

    return {
        "outgoing_relationships": direct,
        "superclass_membership": {
            row["ARO"] for row in base["superclasses"]
        },
        "superclass_relationships": inherited,
        "hierarchy_edges": {
            edge_key(row) for row in base["hierarchy_edges"]
        },
        "reachable_resistance_support": legacy,
        "associated_contexts": {
            (
                row["source_aro"],
                row["relationship"],
                row["associated_aro"],
            )
            for row in associated["associated_contexts"]
        },
        "contextual_resistance_support": {
            context_key(row)
            for row in associated["associated_resistance_links"]
        },
        "representative_support_paths": {
            context_key(row) + (
                tuple(edge_key(edge) for edge in row["support_path"]),
            )
            for row in associated["associated_resistance_links"]
        },
    }


def compare_evidence(old, new, old_associated, new_associated):
    """Compare structural evidence between two ontology tracks."""
    aro = old["ARO"]

    if any(
        item["ARO"] != aro
        for item in (new, old_associated, new_associated)
    ):
        raise ValueError("Ontology profile ARO mismatch")

    result = {
        "ARO": aro,
        "original_term_status": old["term_status"],
        "updated_term_status": new["term_status"],
        "comparison_status": "",
        "name_changed": None,
        "changes": {},
    }

    if not aro:
        result["comparison_status"] = "missing_aro"
        return result

    first = old["term_status"] == "available"
    second = new["term_status"] == "available"

    if not first or not second:
        result["comparison_status"] = (
            "original_only" if first else
            "updated_only" if second else
            "neither_available"
        )
        return result

    result["comparison_status"] = "compared"
    result["name_changed"] = (
        old["term_name"] != new["term_name"]
    )

    before = evidence_sets(old, old_associated)
    after = evidence_sets(new, new_associated)

    for field in before:
        lost = sorted(before[field] - after[field])
        gained = sorted(after[field] - before[field])

        result["changes"][field] = {
            "changed": bool(lost or gained),
            "lost": lost,
            "gained": gained,
            "lost_count": len(lost),
            "gained_count": len(gained),
        }

    return result


# Official and ontology-derived classification comparisons.
def make_classification_comparator(ontology):

    """Build a drug-class comparator using one ontology hierarchy."""
    @lru_cache(maxsize=None)
    def ancestors(aro):
        """Retrieve and cache the superclass identifiers of a category."""
        return frozenset(
            term.id
            for term in ontology[aro].superclasses(
                with_self=False
            )
        )

    def describe_difference(aro, others):

        """Describe hierarchical relationships to opposing drug classes."""
        available = aro in ontology

        broader_than = sorted(
            other for other in others
            if available
            and other in ontology
            and aro in ancestors(other)
        )

        narrower_than = sorted(
            other for other in others
            if available
            and other in ontology
            and other in ancestors(aro)
        )

        if not others:
            status = "opposing_set_empty"
        elif broader_than or narrower_than:
            status = "hierarchically_related"
        elif not available or any(
            other not in ontology for other in others
        ):
            status = "hierarchy_lookup_incomplete"
        else:
            status = "no_ancestor_descendant_match"

        return {
            "category_aro": aro,
            "hierarchy_status": status,
            "broader_than": broader_than,
            "narrower_than": narrower_than,
        }

    def compare(classification, derived, derived_status):

        """Compare official and derived classes with availability checks."""
        associations = [
            row for row in
            classification["classification_associations"]
            if row["category_type"] == "Drug Class"
        ]

        official = {
            row["category_aro"]
            for row in associations
            if row["mapping_status"] == "mapped"
            and row["category_aro"]
        }

        derived = set(derived)

        result = {
            "ARO": classification["ARO"],
            "index_status": classification["index_status"],
            "derived_status": derived_status,
            "comparison_status": "compared",
            "set_comparison": None,
            "official_class_ids": sorted(official),
            "derived_class_ids": sorted(derived),
            "official_only": [],
            "derived_only": [],
            "shared_class_ids": [],
        }

        if classification["index_status"] not in (
            "unique_index_record",
            "multiple_index_records",
        ):
            result["comparison_status"] = (
                "official_index_unavailable"
            )
            return result

        if derived_status != "annotated":
            result["comparison_status"] = (
                "derived_annotation_unavailable"
            )
            return result

        if any(
            row["mapping_status"] != "mapped"
            for row in associations
        ):
            result["comparison_status"] = (
                "category_mapping_unresolved"
            )
            return result

        if not associations or any(
            row["category_type"] == "Drug Class"
            for row in classification[
                "empty_classification_fields"
            ]
        ):
            result["comparison_status"] = (
                "official_classification_incomplete"
            )
            return result

        if official == derived:
            state = "identical"
        elif not derived:
            state = "official_classes_only"
        elif official > derived:
            state = "official_superset"
        elif official < derived:
            state = "ontology_superset"
        elif official & derived:
            state = "partial_overlap"
        else:
            state = "disjoint"

        result["set_comparison"] = state
        result["shared_class_ids"] = sorted(
            official & derived
        )

        result["official_only"] = [
            describe_difference(aro, derived)
            for aro in sorted(official - derived)
        ]

        result["derived_only"] = [
            describe_difference(aro, official)
            for aro in sorted(derived - official)
        ]

        return result

    return compare
