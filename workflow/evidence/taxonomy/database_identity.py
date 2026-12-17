"""Lightweight database identity and file inventories."""

import hashlib
import json
import re
import subprocess
from pathlib import Path


def canonical_digest(value):
    """Hash a deterministic JSON representation of a manifest."""
    encoded = json.dumps(
        value,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=True
    ).encode("utf-8")

    return hashlib.sha256(encoded).hexdigest()


def content_digest(path):
    """Calculate the SHA-256 digest of a file in bounded-size chunks."""
    digest = hashlib.sha256()

    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)

    return digest.hexdigest()


def file_record(path, hash_content=False):
    """Inventory local file identity and optionally hash the file contents."""
    path = Path(path).expanduser().absolute()

    if not path.is_file():
        raise FileNotFoundError(path)

    stat = path.stat()

    record = {
        "path": str(path),
        "resolved_path": str(path.resolve()),
        "size_bytes": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "ctime_ns": stat.st_ctime_ns,
        "device": stat.st_dev,
        "inode": stat.st_ino,
    }

    if hash_content:
        record["content_sha256"] = content_digest(path)

    return record


def manifest(kind, configured_path, files, **metadata):
    """Build a deterministic fingerprint of a local database installation."""
    # Fingerprint file metadata and selected content hashes, not the full database contents.
    payload = {
        "schema_version": 1,
        "identity_method": "filesystem_metadata_fingerprint",
        "database_kind": kind,
        "configured_path": str(
            Path(configured_path).expanduser().absolute()
        ),
        "files": sorted(files, key=lambda row: row["path"]),
        **metadata,
    }

    return {
        **payload,
        "identity_sha256": canonical_digest(payload),
    }


def locate_taxonomy_directory(directory):
    """Locate a directory containing both required NCBI taxonomy files."""
    directory = Path(directory).expanduser()

    for candidate in (
        directory,
        directory / "taxonomy",
    ):
        if all(
            (candidate / filename).is_file()
            for filename in ("names.dmp", "nodes.dmp")
        ):
            return candidate

    raise FileNotFoundError(
        f"No complete taxonomy hierarchy in {directory}"
    )


def locate_taxonomy_file(directory, filename):
    """Resolve a requested file within the complete taxonomy hierarchy."""
    path = locate_taxonomy_directory(directory) / filename

    if not path.is_file():
        raise FileNotFoundError(path)

    return path


def kraken_identity(directory):
    """Inventory Kraken2 classification and NCBI taxonomy resources separately."""
    directory = Path(directory).expanduser()

    classification = [
        file_record(
            directory / filename,
            hash_content=filename == "opts.k2d"
        )
        for filename in (
            "hash.k2d",
            "opts.k2d",
            "taxo.k2d",
        )
    ]

    taxonomy = [
        file_record(
            locate_taxonomy_file(directory, filename)
        )
        for filename in ("names.dmp", "nodes.dmp")
    ]

    return {
        "classification": manifest(
            "kraken2_classification",
            directory,
            classification
        ),
        "taxonomy": manifest(
            "ncbi_taxonomy",
            directory,
            taxonomy
        ),
    }


def blast_information(database):
    """Retrieve native nucleotide database information using blastdbcmd."""
    result = subprocess.run(
        [
            "blastdbcmd",
            "-db", str(database),
            "-dbtype", "nucl",
            "-info",
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    return result.stdout.strip()


def blast_volumes(database, information):
    """Resolve reported BLAST volumes and reject ambiguous paths."""
    lines = information.splitlines()

    headings = [
        index for index, line in enumerate(lines)
        if line.strip() == "Volumes:"
    ]

    if len(headings) != 1:
        raise ValueError("BLAST volume inventory unavailable")

    volumes = []

    for line in lines[headings[0] + 1:]:
        if not line.strip():
            continue

        volume = Path(line.strip()).expanduser()

        if not volume.is_absolute():
            candidates = {
                candidate.absolute()
                for candidate in (
                    volume,
                    Path(database).parent / volume,
                )
                if Path(str(candidate) + ".nin").is_file()
            }

            resolved = {
                candidate.resolve()
                for candidate in candidates
            }

            if len(resolved) != 1:
                raise ValueError(
                    f"Ambiguous BLAST volume path: {volume}"
                )

            volume = resolved.pop()

        volumes.append(volume.absolute())

    if not volumes or len(volumes) != len(set(volumes)):
        raise ValueError("Invalid BLAST volume inventory")

    return volumes


def blast_prefix_files(prefix):
    """Collect nucleotide database component files for an exact prefix."""
    prefix = Path(prefix).expanduser().absolute()

    files = set()

    for path in prefix.parent.glob(prefix.name + ".*"):
        suffix = path.name[len(prefix.name):]

        if (
            re.fullmatch(r"\.n[a-z0-9]+", suffix)
            and path.is_file()
        ):
            files.add(path)

    return files


def blast_identity(database, information=None):
    """Inventory BLAST volumes, components and native database information."""
    database = Path(database).expanduser().absolute()

    if information is None:
        information = blast_information(database)

    volumes = blast_volumes(database, information)

    paths = blast_prefix_files(database)

    for volume in volumes:
        for suffix in (".nhr", ".nin", ".nsq"):
            required = Path(str(volume) + suffix)

            if not required.is_file():
                raise FileNotFoundError(required)

        paths.update(blast_prefix_files(volume))

    files = [
        file_record(
            path,
            hash_content=path.suffix in {".nal", ".njs"}
        )
        for path in sorted(paths)
    ]

    return manifest(
        "blast_nucleotide",
        database,
        files,
        volumes=[str(volume) for volume in volumes],
        database_information=information,
    )
