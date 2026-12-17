"""Prepare a compatible ontology for a selected official CARD release."""

import argparse
import json
import os
import re
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory
from collections import Counter
from importlib.metadata import version
import hashlib
import pronto


# Ontology parser compatibility and resource checksums.
PROPERTY_PREFIX = b"property_value: classified_as_"

KNOWN_ERROR = (
    "expected QuotedString, Id, or UnquotedPropertyValueTarget"
)


def sha256(data):
    """Calculate the SHA-256 checksum of resource bytes."""
    return hashlib.sha256(data).hexdigest()


def inspect_ontology(data):
    """Check parser compatibility and return ontology counts."""

    with TemporaryDirectory(prefix="card_ontology_") as tmp:
        path = Path(tmp) / "aro.obo"
        path.write_bytes(data)

        ontology = pronto.Ontology(
            str(path), encoding="utf-8"
        )

        counts = {
            "terms": len(list(ontology.terms())),
            "relationships": len(list(ontology.relationships())),
        }

        if not counts["terms"]:
            raise ValueError("Ontology contains no terms")

        return counts


def known_property_error(error, lines):
    """Recognize the specific classification-property syntax error."""

    if not isinstance(error, SyntaxError):
        return False

    if KNOWN_ERROR not in str(error):
        return False

    number = getattr(error, "lineno", None)

    if number is None:
        match = re.search(r"line ([0-9]+)", str(error))

        if match:
            number = int(match.group(1))

    if not number or not 1 <= number <= len(lines):
        return False

    return lines[number - 1].startswith(PROPERTY_PREFIX)


def prepare_ontology(original):
    """Return compatible ontology bytes and preparation metadata."""

    original.decode("utf-8", errors="strict")

    lines = original.splitlines(keepends=True)
    removed = []
    parser_error = None

    try:
        counts = inspect_ontology(original)

    except SyntaxError as error:
        if not known_property_error(error, lines):
            raise

        parser_error = str(error)

        # Remove all classified_as properties only after recognizing the specific parser error.
        removed = [
            line for line in lines
            if line.startswith(PROPERTY_PREFIX)
        ]

        prepared = b"".join(
            line for line in lines
            if not line.startswith(PROPERTY_PREFIX)
        )

        counts = inspect_ontology(prepared)
        transformation = "remove_classified_as_properties"

    else:
        prepared = original
        transformation = "none"

    categories = Counter(
        line.decode("utf-8").split()[1]
        for line in removed
    )

    metadata = {
        "source_sha256": sha256(original),
        "prepared_sha256": sha256(prepared),
        "source_bytes": len(original),
        "prepared_bytes": len(prepared),
        "pronto_version": version("pronto"),
        "transformation": transformation,
        "removed_property_count": len(removed),
        "removed_property_types": dict(sorted(categories.items())),
        "original_parser_error": parser_error,
        "ontology_counts": counts,
    }

    return prepared, metadata


# CARD release selection and resource preparation.
ROOT = Path(__file__).resolve().parents[2]


def main(argv=None):
    """Prepare and publish the selected CARD ontology with provenance."""
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("--card-dir", type=Path)
    parser.add_argument("--config", type=Path,
                        default=ROOT / "config.yaml")
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--version")
    parser.add_argument("--source-sha256")
    parser.add_argument("--prepared-sha256")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--manifest", type=Path)

    args = parser.parse_args(argv)

    if args.card_dir is not None:
        card = args.card_dir.expanduser().resolve()
    else:
        import yaml

        config = yaml.safe_load(
            args.config.read_text(encoding="utf-8")
        )

        card = Path(os.path.expandvars(
            config["card"]["database_path"]
        )).expanduser()

        if not card.is_absolute():
            card = args.config.parent / card

        card = card.resolve()

    metadata_path = card / "localDB/loaded_databases.json"
    metadata_bytes = metadata_path.read_bytes()
    loaded = json.loads(metadata_bytes)

    version = loaded.get("card_json", {}).get("data_version")
    canonical = loaded.get("card_canonical", {}).get("data_version")

    if not version or version == "N/A" or canonical != version:
        raise ValueError("Inconsistent loaded CARD database versions")

    version = str(version)

    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", version):
        raise ValueError("Unsupported CARD version format")

    if args.version is not None and args.version != version:
        raise ValueError("Requested and loaded CARD versions differ")

    archive_path = (
        args.archive or card / f"ontology-v{version}.tar.bz2"
    ).resolve()

    output = (
        args.output or ROOT / "workflow/normalization/data"
        / "card" / version / "aro.obo"
    ).resolve()

    manifest = (
        args.manifest or output.with_suffix(".preparation.json")
    ).resolve()

    if output == manifest:
        raise ValueError("Output and manifest paths must differ")

    archive_hash = sha256(archive_path.read_bytes())

    with tarfile.open(archive_path, "r:*") as archive:
        members = [
            member for member in archive.getmembers()
            if member.isfile()
            and Path(member.name).name == "aro.obo"
        ]

        if len(members) != 1:
            raise ValueError("Expected exactly one aro.obo in archive")

        with archive.extractfile(members[0]) as handle:
            original = handle.read()

    if args.source_sha256:
        if sha256(original) != args.source_sha256.lower():
            raise ValueError("Source ontology checksum mismatch")

    prepared, provenance = prepare_ontology(original)

    if args.prepared_sha256:
        if sha256(prepared) != args.prepared_sha256.lower():
            raise ValueError("Prepared ontology checksum mismatch")

    provenance.update({
        "schema_version": 1,
        "loaded_card_version": version,
        "loaded_canonical_version": canonical,
        "loaded_database_metadata_sha256": sha256(metadata_bytes),
        "card_directory": str(card),
        "source_archive": str(archive_path),
        "source_archive_sha256": archive_hash,
        "source_archive_member": members[0].name,
        "prepared_path": str(output),
        "release_identity_basis": (
            "loaded_RGI_metadata_and_selected_archive"
        ),
        "source_checksum_verified": bool(args.source_sha256),
        "prepared_checksum_verified": bool(args.prepared_sha256),
    })

    manifest_data = (
        json.dumps(provenance, indent=2, sort_keys=True) + "\n"
    ).encode("utf-8")

    artifacts = (
        (output, prepared),
        (manifest, manifest_data),
    )

    # Check all destinations before writing anything.
    for path, data in artifacts:
        if path.exists() and path.read_bytes() != data:
            raise FileExistsError(
                f"Existing resource differs: {path}"
            )

    for path, data in artifacts:
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)

            with path.open("xb") as handle:
                handle.write(data)

    print("CARD release:", version)
    print("Transformation:", provenance["transformation"])
    print("Prepared SHA256:", provenance["prepared_sha256"])
    print("Prepared ontology:", output)
    print("Preparation manifest:", manifest)


if __name__ == "__main__":
    main()
