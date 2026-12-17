"""Extract direct, inherited and contextual ontology evidence without phenotype inference."""

from collections import deque
from functools import lru_cache


RESISTANCE_RELATIONSHIPS = frozenset({
    "confers_resistance_to_antibiotic",
    "confers_resistance_to_drug_class",
})


def relationship_evidence(ontology, aro):
    """Extract direct and inherited relationships and resistance links."""
    result = {
        "ARO": aro,
        "term_status": "",
        "term_name": "",
        "superclasses": [],
        "hierarchy_edges": [],
        "relationships": [],
        "resistance_links": [],
    }

    if not aro:
        result["term_status"] = "missing_aro"
        return result

    if aro not in ontology:
        result["term_status"] = "not_in_ontology"
        return result

    term = ontology[aro]

    result["term_status"] = "available"
    result["term_name"] = term.name

    ancestors = sorted(
        term.superclasses(with_self=False),
        key=lambda item: item.id,
    )

    result["superclasses"] = [
        {"ARO": item.id, "name": item.name}
        for item in ancestors
    ]

    for supporting in [term] + ancestors:
        scope = (
            "detected_term"
            if supporting.id == aro
            else "superclass"
        )

        parents = sorted(
            supporting.superclasses(
                distance=1, with_self=False
            ),
            key=lambda item: item.id,
        )

        for parent in parents:
            result["hierarchy_edges"].append({
                "source_aro": supporting.id,
                "source_name": supporting.name,
                "relationship": "is_a",
                "target_aro": parent.id,
                "target_name": parent.name,
            })

        relationships = sorted(
            supporting.relationships.items(),
            key=lambda item: item[0].id,
        )

        for relation, targets in relationships:
            for associated in sorted(
                targets, key=lambda item: item.id
            ):
                evidence = {
                    "source_aro": supporting.id,
                    "source_name": supporting.name,
                    "relationship": relation.id,
                    "target_aro": associated.id,
                    "target_name": associated.name,
                    "scope": scope,
                }

                result["relationships"].append(evidence)

                if relation.id in RESISTANCE_RELATIONSHIPS:
                    result["resistance_links"].append(
                        dict(evidence)
                    )

    return result


# Contextual relationships and resistance support paths.
RELATIONSHIP_CATEGORIES = {
    "part_of": "membership",
    "inner_membrane_protein_of": "component",
    "outer_membrane_protein_of": "component",
    "periplasmic_adaptor_protein_of": "component",
    "regulates": "regulatory",
    "positively_regulates": "regulatory",
    "negatively_regulates": "regulatory",
    "indirectly_positively_regulates": "regulatory",
    "indirectly_negatively_regulates": "regulatory",
    "derepresses": "regulatory",
    "participates_in": "process",
}

# Legacy reachability uses argNorm 1.1.0 relationship types, not an exact replay of its traversal.
LEGACY_RELATIONSHIPS = frozenset({
    "regulates",
    "participates_in",
    "part_of",
})

EXTENDED_RELATIONSHIPS = frozenset(
    RELATIONSHIP_CATEGORIES
)


def shortest_paths(start, neighbors, blocked=()):
    """Return one deterministic shortest path to each reachable node."""

    excluded = set(blocked)

    if start in excluded:
        return {}

    paths = {start: ()}
    pending = deque([start])

    while pending:
        current = pending.popleft()

        for edge in sorted(neighbors(current)):
            source, relationship, destination = edge

            if source != current:
                raise ValueError("Invalid graph edge source")

            if destination in paths or destination in excluded:
                continue

            paths[destination] = paths[current] + (edge,)
            pending.append(destination)

    return paths


def make_associated_extractor(ontology):

    """Build a cached contextual evidence extractor for one ontology."""
    @lru_cache(maxsize=None)
    def term_edges(aro):
        """Retrieve sorted outgoing relationship edges for an ARO."""
        term = ontology[aro]

        return tuple(sorted(
            (aro, relation.id, destination.id)
            for relation, targets in term.relationships.items()
            for destination in targets
        ))

    @lru_cache(maxsize=None)
    def hierarchy_edges(aro):
        """Retrieve immediate superclass edges for an ARO."""
        return tuple(sorted(
            (aro, "is_a", parent.id)
            for parent in ontology[aro].superclasses(
                distance=1, with_self=False
            )
        ))

    @lru_cache(maxsize=None)
    def neighbors(aro, allowed):
        """Combine hierarchy edges with permitted relationship edges."""
        return hierarchy_edges(aro) + tuple(
            edge for edge in term_edges(aro)
            if edge[1] in allowed
        )

    def supporting_links(paths):
        """Collect resistance links reachable through representative paths."""
        result = {}

        for aro, path in paths.items():
            for edge in term_edges(aro):
                if edge[1] in RESISTANCE_RELATIONSHIPS:
                    result[edge] = path + (edge,)

        return result

    def describe_path(path):
        """Expand path edges with ontology identifiers and names."""
        return [
            {
                "source_aro": a,
                "source_name": ontology[a].name,
                "relationship": relation,
                "target_aro": b,
                "target_name": ontology[b].name,
            }
            for a, relation, b in path
        ]

    def extract(aro, profile=None):

        """Record contextual resistance support without phenotype inference."""
        if profile is None:
            profile = relationship_evidence(ontology, aro)

        if profile["ARO"] != aro:
            raise ValueError("Profile ARO mismatch")

        result = {
            "ARO": aro,
            "term_status": profile["term_status"],
            "associated_contexts": [],
            "associated_resistance_links": [],
        }

        if profile["term_status"] != "available":
            return result

        ancestor_paths = shortest_paths(
            aro, hierarchy_edges
        )

        for row in profile["relationships"]:
            relation = row["relationship"]

            if relation not in EXTENDED_RELATIONSHIPS:
                continue

            source = row["source_aro"]
            destination = row["target_aro"]

            hierarchy = ancestor_paths[source]
            first_edge = (source, relation, destination)

            prefix = hierarchy + (first_edge,)

            # Prevent contextual paths from returning to the detected term or its path prefix.
            blocked = {aro}
            blocked.update(edge[2] for edge in hierarchy)

            extended_paths = shortest_paths(
                destination,
                lambda node: neighbors(
                    node, EXTENDED_RELATIONSHIPS
                ),
                blocked,
            )

            expanded = supporting_links(extended_paths)

            legacy = {}

            if relation in LEGACY_RELATIONSHIPS:
                legacy_paths = shortest_paths(
                    destination,
                    lambda node: neighbors(
                        node, LEGACY_RELATIONSHIPS
                    ),
                    blocked,
                )

                legacy = supporting_links(legacy_paths)

            if not set(legacy).issubset(expanded):
                raise ValueError(
                    "Legacy support absent from extended evidence"
                )

            context = {
                "source_aro": source,
                "source_name": row["source_name"],
                "source_scope": row["scope"],
                "relationship": relation,
                "association_category":
                    RELATIONSHIP_CATEGORIES[relation],
                "associated_aro": destination,
                "associated_name": row["target_name"],
                "context_path": describe_path(prefix),
                "resistance_link_count": len(expanded),
                "legacy_resistance_link_count": len(legacy),
                "association_status": (
                    "cycle_to_prefix"
                    if destination in blocked else
                    "supporting_links_available"
                    if expanded else
                    "no_reachable_resistance_links"
                ),
            }

            result["associated_contexts"].append(context)

            for edge in sorted(expanded):
                supporting, resistance, drug = edge

                result["associated_resistance_links"].append({
                    "context_source_aro": source,
                    "context_relationship": relation,
                    "context_target_aro": destination,
                    "association_category":
                        RELATIONSHIP_CATEGORIES[relation],
                    "supporting_term_aro": supporting,
                    "supporting_term_name":
                        ontology[supporting].name,
                    "resistance_relationship": resistance,
                    "resistance_target_aro": drug,
                    "resistance_target_name":
                        ontology[drug].name,
                    "support_path": describe_path(
                        prefix + expanded[edge]
                    ),
                    "legacy_reachable": edge in legacy,
                    "legacy_support_path": (
                        describe_path(prefix + legacy[edge])
                        if edge in legacy else []
                    ),
                })

        return result

    return extract
