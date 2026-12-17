"""Run a taxonomy search with database identity tracking."""

import argparse
import json
import subprocess
import tempfile
from datetime import datetime, timezone
from pathlib import Path

from workflow.evidence.taxonomy.database_identity import (
    kraken_identity,
    blast_identity,
    content_digest,
)


def current_identity(tool, database):
    """Return the local database manifest relevant to the selected search tool."""
    if tool == "kraken2":
        return kraken_identity(database)["classification"]

    if tool == "blastn":
        return blast_identity(database)

    raise ValueError(f"Unknown taxonomy search tool: {tool}")


def has_sequences(fasta):
    """Check whether the selected FASTA contains any record headers."""
    with Path(fasta).open("rb") as handle:
        return any(line.startswith(b">") for line in handle)


def utc_now():
    """Return an offset-aware UTC timestamp for execution provenance."""
    return datetime.now(timezone.utc).isoformat()


def run_search(
    tool, database, fasta, output, provenance,
    threads, expected_identity,
    evalue=None, max_target=None
):
    """Run or skip a native search and publish its result with correspondence metadata."""
    fasta = Path(fasta).resolve()
    output = Path(output).resolve()
    provenance = Path(provenance).resolve()

    if len({fasta, output, provenance}) != 3:
        raise ValueError("Search input and outputs must be distinct")

    if threads < 1:
        raise ValueError("Thread count must be positive")

    if tool not in {"kraken2", "blastn"}:
        raise ValueError(f"Unknown search tool: {tool}")

    if tool == "blastn" and (
        evalue is None or max_target is None
        or max_target < 1
    ):
        raise ValueError("BLAST search parameters required")

    before = current_identity(tool, database)

    if before["identity_sha256"] != expected_identity:
        raise ValueError(
            "Database identity differs from workflow expectation"
        )

    input_digest = content_digest(fasta)
    start = utc_now()

    output.parent.mkdir(parents=True, exist_ok=True)
    provenance.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(
        prefix=".taxonomy_search_",
        dir=output.parent
    ) as temporary:

        native = Path(temporary) / output.name

        command = []
        version = None

        if has_sequences(fasta):
            if tool == "kraken2":
                command = [
                    "kraken2",
                    "--output", str(native),
                    "--db", str(database),
                    "--threads", str(threads),
                    str(fasta),
                ]

                version_command = ["kraken2", "--version"]

            else:
                command = [
                    "blastn",
                    "-query", str(fasta),
                    "-db", str(database),
                    "-out", str(native),
                    "-evalue", str(evalue),
                    "-outfmt",
                    "6 qseqid sseqid stitle pident length "
                    "qstart qend sstart send evalue bitscore",
                    "-num_threads", str(threads),
                    "-max_hsps", "1",
                    "-max_target_seqs", str(max_target),
                ]

                version_command = ["blastn", "-version"]

            version_result = subprocess.run(
                version_command,
                capture_output=True,
                text=True,
                check=True
            )

            version = (
                version_result.stdout.strip()
                or version_result.stderr.strip()
            )

            subprocess.run(command, check=True)

            status = "completed"

        else:
            native.touch()
            status = "skipped_empty_input"

        if not native.is_file():
            raise FileNotFoundError(
                "Search output was not generated"
            )

        after = current_identity(tool, database)

        if before != after:
            raise ValueError("Database changed during search")

        if content_digest(fasta) != input_digest:
            raise ValueError("Selected FASTA changed during search")

        record = {
            "schema_version": 1,
            "tool": tool,
            "tool_version": version,
            "execution_status": status,
            "start_utc": start,
            "end_utc": utc_now(),
            "database_manifest": before,
            "database_used_for_search": status == "completed",
            "threads": threads,
            "command": command,
            "input_fasta": str(fasta),
            "input_sha256": input_digest,
            "output_file": str(output),
            "output_sha256": content_digest(native),
            "output_size_bytes": native.stat().st_size,
        }

        with tempfile.TemporaryDirectory(
            prefix=".taxonomy_provenance_",
            dir=provenance.parent
        ) as record_directory:

            temporary_record = (
                Path(record_directory) / provenance.name
            )

            temporary_record.write_text(
                json.dumps(
                    record, indent=2, sort_keys=True
                ) + "\n",
                encoding="utf-8"
            )

            native.replace(output)
            temporary_record.replace(provenance)

    return record



def check_search_record(
    tool, fasta, output, provenance, expected_manifest
):
    """Check correspondence between a result and its execution record."""

    fasta = Path(fasta)
    output = Path(output)
    provenance = Path(provenance)

    record = json.loads(
        provenance.read_text(encoding="utf-8")
    )

    if record.get("schema_version") != 1:
        raise ValueError("Unsupported execution record schema")

    if record.get("tool") != tool:
        raise ValueError("Execution tool mismatch")

    if record.get("database_manifest") != expected_manifest:
        raise ValueError("Execution database identity mismatch")

    if record.get("input_sha256") != content_digest(fasta):
        raise ValueError("Execution FASTA checksum mismatch")

    if record.get("output_sha256") != content_digest(output):
        raise ValueError("Execution output checksum mismatch")

    if record.get("output_size_bytes") != output.stat().st_size:
        raise ValueError("Execution output size mismatch")

    if has_sequences(fasta):
        if (
            record.get("execution_status") != "completed"
            or record.get("database_used_for_search") is not True
        ):
            raise ValueError("Search completion not established")

    else:
        if (
            record.get("execution_status") != "skipped_empty_input"
            or record.get("database_used_for_search") is not False
            or output.stat().st_size != 0
        ):
            raise ValueError("Invalid empty-input execution record")

    return record


def main():
    """Parse search parameters and execute the requested taxonomy tool."""
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument(
        "--tool", choices=("kraken2", "blastn"), required=True
    )

    for name in (
        "database", "fasta", "output",
        "provenance", "expected-identity"
    ):
        parser.add_argument(f"--{name}", required=True)

    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--evalue")
    parser.add_argument("--max-target", type=int)

    args = vars(parser.parse_args())
    record = run_search(**args)

    print(
        f"{record['tool']}: "
        f"{record['execution_status']}"
    )


if __name__ == "__main__":
    main()
