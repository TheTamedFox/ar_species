import os
import re
import subprocess
import json

import sys
from functools import lru_cache

repository_module_dir = workflow.basedir

if repository_module_dir not in sys.path:
    sys.path.insert(0, repository_module_dir)

from workflow.evidence.taxonomy.database_identity import (
    kraken_identity as _taxonomy_kraken_identity,
    blast_identity as _taxonomy_blast_identity,
    locate_taxonomy_directory as _taxonomy_locate_directory,
)



def resolve_database_path(path, setting):
    """Resolve an explicitly configured database path."""

    if not isinstance(path, str) or not path.strip():
        raise ValueError(
            f"Missing database path for {setting}"
        )

    # Expand environment variables such as ${KRAKEN2_DB}.
    def expand_variable(match):
        variable = match.group(1)
        value = os.environ.get(variable)

        if not value:
            raise ValueError(
                f"{setting}: environment variable "
                f"{variable} is not defined"
            )

        return value

    path = re.sub(
        r"\$\{([A-Za-z_][A-Za-z0-9_]*)\}",
        expand_variable,
        path
    )

    # Support paths starting with ~.
    resolved_path = os.path.expanduser(path)

    # Validate the configured nucleotide BLAST database.
    # BLAST databases can contain multiple volumes or alias files, so use BLAST's own utility rather than checking filenames.
    if setting == "blast.db":
        result = subprocess.run(
            [
                "blastdbcmd",
                "-db", resolved_path,
                "-dbtype", "nucl",
                "-info"
            ],
            capture_output=True,
            text=True
        )

        if result.returncode != 0:
            raise ValueError(
                f"{setting}: invalid nucleotide BLAST database: "
                f"{resolved_path}\n{result.stderr.strip()}"
            )

        return resolved_path

    # Verify that the configured database directory exists.
    if not os.path.isdir(resolved_path):
        raise FileNotFoundError(
            f"{setting}: database directory not found: {resolved_path}"
        )

    # Validate the Kraken2 database files.
    if setting == "kraken2.db":
        required_files = [
            "hash.k2d",
            "opts.k2d",
            "taxo.k2d",
        ]

        for filename in required_files:
            file_path = os.path.join(resolved_path, filename)

            if not os.path.isfile(file_path):
                raise FileNotFoundError(
                    f"{setting}: required file missing: {file_path}"
                )
        _taxonomy_locate_directory(resolved_path)
    return resolved_path


# Resolve the three user-configurable database locations.
for section, key in [
    ("kraken2", "db"),
    ("blast", "db"),
    ("card", "database_path"),
]:
    config[section][key] = resolve_database_path(
        config[section][key],
        f"{section}.{key}"
    )

# Store detected software and database versions in the optional export configuration.
config.setdefault("hamronization", {})

# Read the actual CARD database version from RGI metadata.
card_dir = config["card"]["database_path"]

metadata_file = os.path.join(
    card_dir,
    "localDB",
    "loaded_databases.json"
)

if not os.path.isfile(metadata_file):
    raise FileNotFoundError(
        f"CARD metadata not found: {metadata_file}\n"
        "Make sure the CARD database has been loaded for RGI."
    )

with open(metadata_file, "r") as f:
    metadata = json.load(f)

# Require matching loaded CARD and canonical releases.
card_version = metadata.get("card_json", {}).get("data_version")
canonical_version = metadata.get("card_canonical", {}).get("data_version")

if not card_version or card_version == "N/A":
    raise ValueError("Cannot determine the loaded CARD database version.")

if canonical_version != card_version:
    raise ValueError(
        f"CARD database version mismatch: "
        f"card_json={card_version}, "
        f"card_canonical={canonical_version}"
    )

# Automatically use the detected version in downstream reports.
config["card"]["database_version"] = card_version

print(f"Detected CARD database version: {card_version}")

# Detect the installed StarAMR software version.
result = subprocess.run(
    ["staramr", "--version"],
    capture_output=True,
    text=True,
    check=True
)

version_output = result.stdout + result.stderr
version_match = re.search(r"\b\d+\.\d+\.\d+\b", version_output)

if not version_match:
    raise ValueError(
        f"Could not determine StarAMR version: {version_output}"
    )

staramr_version = version_match.group(0)

# Use the detected version in hAMRonization reports.
config["hamronization"]["analysis_software_version"] = staramr_version

print(f"Detected StarAMR version: {staramr_version}")

# Detect the RGI version from its Conda environment.
result = subprocess.run(
    ["conda", "run", "-n", "rgi", "rgi", "-h"],
    capture_output=True,
    text=True,
    check=True
)

version_output = result.stdout + result.stderr

version_match = re.search(
    r"Resistance Gene Identifier\s*-\s*(\d+\.\d+\.\d+)",
    version_output
)

if not version_match:
    raise ValueError(
        f"Could not determine RGI version: {version_output}"
    )

rgi_version = version_match.group(1)

config["hamronization"]["rgi_software_version"] = rgi_version

print(f"Detected RGI version: {rgi_version}")

# Detect the ResFinder database version bundled with StarAMR.
result = subprocess.run(
    ["staramr", "db", "info"],
    capture_output=True,
    text=True,
    check=True
)

version_match = re.search(
    r"^resfinder_db_commit\s*=\s*([0-9a-f]{40})",
    result.stdout,
    re.MULTILINE
)

if not version_match:
    raise ValueError(
        "Could not determine the installed ResFinder database version."
    )

resfinder_version = version_match.group(1)

config["hamronization"]["reference_database_version"] = resfinder_version

print(f"Detected ResFinder database version: {resfinder_version}")


# Reusable database identities for taxonomy workflow dependencies.
# Cache only within the current workflow invocation.



@lru_cache(maxsize=None)
def _cached_kraken_manifests(database):
    return _taxonomy_kraken_identity(database)


@lru_cache(maxsize=None)
def _cached_blast_manifest(database):
    return _taxonomy_blast_identity(database)


def taxonomy_database_manifest(kind):
    """Return the current identity of a taxonomy database component."""

    if kind == "kraken2":
        return _cached_kraken_manifests(
            config["kraken2"]["db"]
        )["classification"]

    if kind == "taxonomy":
        return _cached_kraken_manifests(
            config["kraken2"]["db"]
        )["taxonomy"]

    if kind == "blast":
        return _cached_blast_manifest(
            config["blast"]["db"]
        )

    raise ValueError(f"Unknown taxonomy database component: {kind}")


def taxonomy_database_files(kind):
    """Return the physical files for Snakemake input dependencies."""

    return [
        record["path"]
        for record in taxonomy_database_manifest(kind)["files"]
    ]


def taxonomy_database_fingerprint(kind):
    """Return the database identity for Snakemake parameter tracking."""

    return taxonomy_database_manifest(kind)["identity_sha256"]
