"""Combine per-sample ontology evidence without modifying detections."""

import argparse
import hashlib
import json
from pathlib import Path
from collections import defaultdict

import pronto

from card_classification import (
    read_table,
    load_card_classifications,
    classify_aro,
)
from ontology_relationship_evidence import (
    relationship_evidence,
    make_associated_extractor,
)
from ontology_evidence_comparison import (
    compare_evidence,
    make_classification_comparator,
)


TRACKS = ("Original", "Updated_CARD")

ANNOTATION_FIELDS = (
    "status",
    "ARO_name",
    "confers_resistance_to",
    "confers_resistance_to_names",
    "resistance_to_drug_classes",
    "resistance_to_drug_classes_names",
    "Regulatory_relationship",
    "Regulated_target_ARO",
    "Regulated_target_name",
    "Target_associated_drugs_ARO",
    "Target_associated_drugs_names",
    "ontology_SHA256",
)

COLUMNS = [
    f"source_{track}_{field}"
    for track in TRACKS
    for field in ANNOTATION_FIELDS
] + ["source_Ontology_annotation_comparison"]


def digest(path):
    """Calculate the SHA-256 checksum of a resource file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()



def verify_card_correspondence(card_dir, updated, archive, manifest):
    """Verify loaded CARD resources against release and preparation provenance."""
    import tarfile

    metadata_path = card_dir / "localDB/loaded_databases.json"
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    preparation = json.loads(manifest.read_text(encoding="utf-8"))

    version = metadata["card_json"]["data_version"]

    if metadata["card_canonical"]["data_version"] != version:
        raise ValueError("Loaded CARD releases do not match")

    if preparation["loaded_card_version"] != version:
        raise ValueError("Prepared ontology release does not match CARD")

    if preparation["loaded_canonical_version"] != version:
        raise ValueError("Prepared canonical release does not match CARD")

    if preparation["loaded_database_metadata_sha256"] != digest(metadata_path):
        raise ValueError("Loaded database metadata differs from preparation")

    if preparation["prepared_sha256"] != digest(updated):
        raise ValueError("Prepared ontology checksum mismatch")

    expected = {
        "card.json": card_dir / "localDB/card.json",
        "aro_index.tsv": card_dir / "aro_index.tsv",
        "aro_categories.tsv": card_dir / "aro_categories.tsv",
    }

    archive_hash = digest(archive)
    verified = {}

    with tarfile.open(archive, "r|*") as handle:
        for member in handle:
            name = Path(member.name).name

            if not member.isfile() or name not in expected:
                continue

            if name in verified:
                raise ValueError(f"Duplicate archive resource: {name}")

            content = handle.extractfile(member).read()
            checksum = hashlib.sha256(content).hexdigest()

            if checksum != digest(expected[name]):
                raise ValueError(f"CARD archive resource mismatch: {name}")

            if name == "card.json":
                if json.loads(content)["_version"] != version:
                    raise ValueError("Archived CARD release does not match")

            verified[name] = checksum

    if set(verified) != set(expected):
        raise ValueError("Required CARD archive resources missing")

    if digest(archive) != archive_hash:
        raise RuntimeError("CARD archive changed during inspection")

    return {
        "loaded_card_version": version,
        "data_archive_sha256": archive_hash,
        "verified_archive_resources": verified,
        "preparation_manifest_sha256": digest(manifest),
        "status": "content_correspondence_checked",
    }


def build_evidence(
    tag, inputs, original, updated, card_dir,
    card_data_archive=None, preparation_manifest=None,
):
    """Combine detection links, independent ontology profiles, official classifications and comparisons."""
    correspondence = None

    if (card_data_archive is None) != (preparation_manifest is None):
        raise ValueError("Both CARD provenance resources are required")

    if card_data_archive is not None:
        correspondence = verify_card_correspondence(
            card_dir, updated, card_data_archive, preparation_manifest
        )

    resources = {
        "Original": original,
        "Updated_CARD": updated,
        "CARD_index": card_dir / "aro_index.tsv",
        "CARD_categories": card_dir / "aro_categories.tsv",
    }

    hashes = {
        name: digest(path)
        for name, path in resources.items()
    }

    # The evidence builder accepts identical ontology contents, but upstream dual annotation rejects them.

    input_hashes = {
        name: digest(path)
        for name, path in inputs.items()
    }

    annotations = {}
    detection_links = defaultdict(list)
    unmapped = []
    identifiers = set()
    counts = {}

    required = [
        "ARO", "Detection_ID",
        "Detection_source", "Sample_tag",
    ] + COLUMNS

    for method, path in inputs.items():
        rows = read_table(path, required)
        counts[method] = len(rows)

        for row in rows:
            identifier = row["Detection_ID"]
            aro = row["ARO"].strip()

            if (
                row["Sample_tag"] != tag
                or row["Detection_source"] != method
                or not identifier
                or identifier in identifiers
            ):
                raise ValueError(
                    f"Inconsistent detection metadata: {identifier}"
                )

            identifiers.add(identifier)

            for track in TRACKS:
                if row[
                    f"source_{track}_ontology_SHA256"
                ] != hashes[track]:
                    raise ValueError(
                        f"Ontology checksum mismatch: {identifier}"
                    )

            if not aro:
                unmapped.append(identifier)
                continue

            annotation = {
                field: row[field]
                for field in COLUMNS
            }

            if aro in annotations and annotations[aro] != annotation:
                raise ValueError(
                    f"Conflicting annotations for {aro}"
                )

            annotations[aro] = annotation
            detection_links[aro].append(identifier)

    ontologies = {
        "Original": pronto.Ontology(
            str(original), encoding="utf-8"
        ),
        "Updated_CARD": pronto.Ontology(
            str(updated), encoding="utf-8"
        ),
    }

    extractors = {
        track: make_associated_extractor(ontology)
        for track, ontology in ontologies.items()
    }

    index, categories = load_card_classifications(card_dir)

    compare_classes = make_classification_comparator(
        ontologies["Updated_CARD"]
    )

    profiles = {}

    for aro, annotation in sorted(annotations.items()):
        tracks = {}

        for track in TRACKS:
            base = relationship_evidence(ontologies[track], aro)

            expected_status = (
                "annotated"
                if base["term_status"] == "available"
                else base["term_status"]
            )

            if annotation[f"source_{track}_status"] != expected_status:
                raise ValueError(
                    f"Term availability mismatch: {aro}, {track}"
                )

            tracks[track] = {
                "relationships": base,
                "associated_evidence": extractors[track](aro, base),
            }

        official = classify_aro(aro, index, categories)

        old = tracks["Original"]
        new = tracks["Updated_CARD"]

        derived_classes = {
            value.strip()
            for value in annotation[
                "source_Updated_CARD_resistance_to_drug_classes"
            ].split(",")
            if value.strip()
        }

        profiles[aro] = {
            "detection_ids": sorted(detection_links[aro]),
            "existing_annotations": annotation,
            "official_classifications": official,
            "ontology_tracks": tracks,
            "structural_comparison": compare_evidence(
                old["relationships"],
                new["relationships"],
                old["associated_evidence"],
                new["associated_evidence"],
            ),
            "classification_comparison": compare_classes(
                official,
                derived_classes,
                annotation["source_Updated_CARD_status"],
            ),
        }

    for name, path in resources.items():
        if digest(path) != hashes[name]:
            raise RuntimeError(f"Resource changed: {path}")

    for name, path in inputs.items():
        if digest(path) != input_hashes[name]:
            raise RuntimeError(f"Input changed: {path}")

    return {
        "schema_version": 1,
        "sample_tag": tag,
        "detection_counts": counts,
        "total_detections": len(identifiers),
        "distinct_mapped_aros": len(profiles),
        "unmapped_detection_ids": sorted(unmapped),
        **(
            {"card_release_correspondence": correspondence}
            if correspondence is not None else {}
        ),
        "resource_sha256": hashes,
        "input_sha256": input_hashes,
        "profiles": profiles,
    }


def main(argv=None):
    """Read workflow arguments and publish the structured per-sample ontology evidence."""
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("--tag", required=True)
    parser.add_argument(
        "--card-data-archive", type=Path, required=True
    )
    parser.add_argument(
        "--preparation-manifest", type=Path, required=True
    )

    for name in (
        "staramr", "rgi-contig", "rgi-reads",
        "original-ontology", "updated-ontology",
        "card-dir", "output",
    ):
        parser.add_argument(
            f"--{name}", type=Path, required=True
        )

    args = parser.parse_args(argv)

    result = build_evidence(
        args.tag,
        {
            "staramr": args.staramr,
            "rgi_contig": args.rgi_contig,
            "rgi_reads": args.rgi_reads,
        },
        args.original_ontology,
        args.updated_ontology,
        args.card_dir,
        args.card_data_archive,
        args.preparation_manifest,
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)

    args.output.write_text(
        json.dumps(
            result, indent=2, sort_keys=True,
            ensure_ascii=False
        ) + "\n",
        encoding="utf-8",
    )

    print("Detections:", result["total_detections"])
    print("Distinct AROs:", result["distinct_mapped_aros"])
    print("Output:", args.output)


if __name__ == "__main__":
    main()
