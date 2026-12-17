
"""Annotate AMR detections using two CARD ontology versions.

Accepts an already-normalized StarAMR or RGI TSV containing an ARO column.

For each ARO, run argNorm's drug-categorization functions independently
with:
    1. The original argNorm ontology.
    2. The newer project CARD ontology.

Preserve every existing input column and detection row.
Do not modify argNorm's installed files.

Tested approach for argNorm 1.1.0: changing its in-memory ontology
cache and reloading the drug-categorization module.
"""

import argparse
import hashlib
import importlib
from pathlib import Path

import pandas as pd
import pronto
from argnorm import lib


ANNOTATION_COLUMNS = [
    "ARO_name",
    "confers_resistance_to",
    "confers_resistance_to_names",
    "resistance_to_drug_classes",
    "resistance_to_drug_classes_names",
]

TRACKS = ["Original", "Updated_CARD"]

REGULATORY_FIELDS = [
    "Regulatory_relationship",
    "Regulated_target_ARO",
    "Regulated_target_name",
    "Target_associated_drugs_ARO",
    "Target_associated_drugs_names",
]

ANNOTATION_COLUMNS.extend(REGULATORY_FIELDS)


def standardise_aro(value):
    """Prepare an ARO for lookup without changing the input table."""

    accession = str(value).strip()

    if accession.lower() in {"", "nan", "none", "na", "n/a"}:
        return None

    if accession.startswith("ARO:"):
        return accession

    return f"ARO:{accession}"


def activate_ontology(ontology):
    """Activate an ontology for argNorm in the current Python process.

    argNorm caches its ontology and relationship definitions.
    Reloading the categorization module refreshes those definitions.

    This relies on argNorm 1.1.0 internals. Installed files are untouched.
    """

    lib._ARO = ontology

    categorization = importlib.import_module(
        "argnorm.drug_categorization"
    )

    categorization = importlib.reload(categorization)

    # argNorm 1.1.0 recognizes only immediate children of
    # antibiotic molecule as drug classes.
    #
    # Newer CARD ontologies can place recognized antibiotic
    # classes deeper in the hierarchy. Include terms explicitly
    # targeted by confers_resistance_to_drug_class relationships.
    class_relation = ontology.get_relationship(
        "confers_resistance_to_drug_class"
    )

    explicit_classes = {
        target.id
        for term in ontology.terms()
        for target in term.relationships.get(class_relation, [])
    }

    categorization._antibiotic_class_ids = frozenset(
        set(categorization._antibiotic_class_ids)
        | explicit_classes
    )

    return categorization


def empty_annotation(status):
    """Return empty annotation fields with an explicit status."""

    result = {
        column: ""
        for column in ANNOTATION_COLUMNS
    }

    result["status"] = status
    return result


def annotate_aro(accession, ontology, categorization):
    """Annotate one ARO using argNorm with the adjusted class handling."""

    if accession is None:
        return empty_annotation("missing_aro")

    # Distinguish an absent ontology term from an annotation failure.
    try:
        term = ontology[accession]

    except KeyError:
        return empty_annotation("not_in_ontology")

    try:
        drugs = categorization.confers_resistance_to(accession)

        # Classify each resistance target independently.
        # Keep the most specific applicable classes per target,
        # without discarding broader classes belonging to
        # different resistance targets.
        class_ids = set()

        for drug in drugs:
            candidates = set(
                categorization.drugs_to_drug_classes([drug])
            )

            ancestors = {
                candidate: {
                    ancestor.id
                    for ancestor in ontology[candidate].superclasses(
                        with_self=False
                    )
                }
                for candidate in candidates
            }

            most_specific = {
                candidate
                for candidate in candidates
                if not any(
                    candidate in ancestors[other]
                    for other in candidates
                    if other != candidate
                )
            }

            class_ids.update(most_specific)

        classes = sorted(class_ids)

        return {
            "status": "annotated",
            "ARO_name": term.name,
            "confers_resistance_to": ",".join(drugs),
            "confers_resistance_to_names": ",".join(
                ontology[item].name for item in drugs
            ),
            "resistance_to_drug_classes": ",".join(classes),
            "resistance_to_drug_classes_names": ",".join(
                ontology[item].name for item in classes
            ),
        }

    except KeyError as exc:
        # Do not silently treat broken annotation relationships as missing resistance information.
        raise RuntimeError(
            f"Annotation failed for {accession}: "
            f"missing related ontology term {exc}"
        ) from exc



def describe_regulation(accession, ontology, categorization):
    """Record regulatory links and indirect target-associated drugs.

    These relationships do not establish phenotypic resistance
    or prove that a resistance-conferring mutation is present.
    """
    links = []

    for relationship_name in (
        "regulates",
        "positively_regulates",
        "negatively_regulates",
    ):
        try:
            relationship = ontology.get_relationship(relationship_name)
        except KeyError:
            continue

        for target in ontology[accession].relationships.get(relationship, []):
            drugs = categorization.confers_resistance_to(target.id)

            links.append((
                relationship_name,
                target.id,
                target.name,
                ",".join(drugs),
                ",".join(ontology[drug].name for drug in drugs),
            ))

    links = sorted(set(links))

    return {
        field: " | ".join(
            link[i] if link[i] else "(none identified)"
            for link in links
        )
        for i, field in enumerate(REGULATORY_FIELDS)
    }


def annotate_track(ontology_path, accessions):
    """Annotate all unique AROs using one selected ontology."""

    ontology = pronto.Ontology(
        str(ontology_path),
        encoding="utf-8"
    )
    categorization = activate_ontology(ontology)

    results = {}

    for accession in accessions:
        annotation = annotate_aro(
            accession, ontology, categorization
        )

        # Only inspect relationships when the ARO exists
        # in this particular ontology.
        if annotation["status"] == "annotated":
            annotation.update(
                describe_regulation(accession, ontology, categorization)
            )

        results[accession] = annotation

    return results


def association_set(value):
    """Compare identifiers independent of order and duplicates."""

    return frozenset(
        item.strip()
        for item in value.split(",")
        if item.strip()
    )


def compare_annotations(original, updated):
    """Distinguish ontology coverage from actual annotation changes."""

    first = original["status"]
    second = updated["status"]

    if first == "missing_aro":
        return "missing_aro"

    if first == "not_in_ontology" and second == "not_in_ontology":
        return "not_in_either"

    if first == "not_in_ontology":
        return "newer_only"

    if second == "not_in_ontology":
        return "original_only"

    # Compare names and identifier sets here; contextual changes are assessed separately.
    same_name = (
        original["ARO_name"] == updated["ARO_name"]
    )

    same_drugs = (
        association_set(original["confers_resistance_to"])
        == association_set(updated["confers_resistance_to"])
    )

    same_classes = (
        association_set(original["resistance_to_drug_classes"])
        == association_set(updated["resistance_to_drug_classes"])
    )

    if same_name and same_drugs and same_classes:
        return "unchanged"

    return "different"


def file_sha256(path):
    """Record the exact ontology file used for reproducibility."""

    digest = hashlib.sha256()

    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)

    return digest.hexdigest()


def main():
    """Append independent ontology annotations, comparison statuses and resource checksums."""
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("input_file", type=Path)
    parser.add_argument("output_file", type=Path)

    # Find the original ontology bundled with the installed argNorm package.
    # This works independently of the user's Conda installation location.
    # The explicit option remains available for reproducibility and testing.
    parser.add_argument(
        "--original-ontology",
        type=Path,
        default=(
                Path(lib.__file__).resolve().parent
                / "data"
                / "aro.obo"
        )
    )
    parser.add_argument(
        "--updated-ontology", type=Path, required=True
    )

    args = parser.parse_args()

    # Verify that the input table and both ontology files exist.
    for path in [
        args.input_file,
        args.original_ontology,
        args.updated_ontology,
    ]:
        if not path.is_file():
            parser.error(f"File not found: {path}")

    # Prevent accidentally using the same ontology for both tracks.
    if file_sha256(args.original_ontology) == file_sha256(args.updated_ontology):
        raise RuntimeError(
            "The original argNorm and updated CARD ontology files are identical. "
            "Check that argNorm contains its own bundled aro.obo."
        )

    # Preserve strings such as NA, N/A and NULL in original evidence.
    df = pd.read_csv(
        args.input_file,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    if "ARO" not in df.columns:
        raise ValueError(
            f"Missing ARO column in {args.input_file}"
        )

    # Prepare accessions for annotation, leaving the source ARO intact.
    aro_values = df["ARO"].apply(standardise_aro)
    unique_aros = aro_values.dropna().unique().tolist()

    # Annotate every available ARO independently against both ontologies.
    original_annotations = annotate_track(
        args.original_ontology,
        unique_aros,
    )

    updated_annotations = annotate_track(
        args.updated_ontology,
        unique_aros,
    )

    # Keep both complete annotation sets in separate columns.
    records = []

    for accession in aro_values:
        # Pandas may represent missing identifiers as None or NaN.
        # pd.notna() handles both safely.
        original = (
            original_annotations[accession]
            if pd.notna(accession)
            else empty_annotation("missing_aro")
        )

        updated = (
            updated_annotations[accession]
            if pd.notna(accession)
            else empty_annotation("missing_aro")
        )

        row = {}

        for prefix, annotation in [
            ("Original", original),
            ("Updated_CARD", updated),
        ]:
            row[f"{prefix}_status"] = annotation["status"]

            for column in ANNOTATION_COLUMNS:
                row[f"{prefix}_{column}"] = annotation[column]

        row["Ontology_annotation_comparison"] = (
            compare_annotations(original, updated)
        )

        records.append(row)

    extra_columns = [
        f"{prefix}_{column}"
        for prefix in TRACKS
        for column in ["status"] + ANNOTATION_COLUMNS
    ] + [
        "Ontology_annotation_comparison",
        "Original_ontology_SHA256",
        "Updated_CARD_ontology_SHA256",
    ]

    # Prevent accidental overwriting if this script runs twice on the same output.
    collisions = set(df.columns) & set(extra_columns)

    if collisions:
        raise ValueError(
            f"Dual annotation columns already exist: "
            f"{sorted(collisions)}"
        )

    additions = pd.DataFrame(
        records,
        columns=extra_columns[:-2],
        index=df.index,
    )

    additions["Original_ontology_SHA256"] = file_sha256(
        args.original_ontology
    )

    additions["Updated_CARD_ontology_SHA256"] = file_sha256(
        args.updated_ontology
    )

    result = pd.concat([df, additions], axis=1)

    args.output_file.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    result.to_csv(
        args.output_file,
        sep="\t",
        index=False,
    )

    print(f"\nProcessed {len(result)} detections")
    print(f"Unique AROs: {len(unique_aros)}")

    print("\nOntology comparison:")
    print(
        result["Ontology_annotation_comparison"]
        .value_counts()
        .to_string()
    )

    print(f"\nOutput: {args.output_file}")


if __name__ == "__main__":
    main()
