"""Shared scaffold and genomic coordinate measurements."""

import re
from decimal import Decimal
from pathlib import Path


def positive_integer(value, field):
    """Parse a strictly positive integer measurement."""
    if not re.fullmatch(r"[0-9]+", str(value)):
        raise ValueError(f"Invalid {field}: {value}")

    number = int(value)

    if number < 1:
        raise ValueError(f"Invalid {field}: {value}")

    return number


def read_scaffold_lengths(fasta_path, required_ids):
    """Measure requested scaffold lengths in bases from assembly FASTA records.

    Use the first whitespace-delimited header identifier for correspondence.
    Reject missing or duplicate requested scaffold identifiers.
    """
    required_ids = set(required_ids)
    lengths = {}
    scaffold = None

    with Path(fasta_path).open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                identifiers = line[1:].split()

                if not identifiers:
                    raise ValueError("Empty FASTA identifier")

                scaffold = identifiers[0]

                if scaffold in required_ids:
                    if scaffold in lengths:
                        raise ValueError(
                            f"Duplicate scaffold: {scaffold}"
                        )

                    lengths[scaffold] = 0

            elif scaffold is None:
                raise ValueError("Sequence before FASTA header")

            elif scaffold in required_ids:
                if any(c.isspace() for c in line):
                    raise ValueError(
                        f"Invalid sequence line: {scaffold}"
                    )

                lengths[scaffold] += len(line)

    missing = required_ids - set(lengths)

    if missing:
        raise ValueError(
            f"Missing assembly scaffolds: {sorted(missing)}"
        )

    return lengths


def scaffold_measurements(scaffold_id, actual_length):
    """Check the metaSPAdes header length against the measured sequence length.

    Retain native scaffold k-mer coverage as a Decimal without rounding.
    Scaffold k-mer coverage is not read-alignment depth.
    """
    match = re.fullmatch(
        r"NODE_\d+_length_(\d+)_cov_([0-9]+(?:\.[0-9]+)?)",
        scaffold_id
    )

    if not match:
        raise ValueError(
            f"Unexpected scaffold identifier: {scaffold_id}"
        )

    length = positive_integer(match.group(1), "header length")
    actual_length = positive_integer(actual_length, "sequence length")

    if length != actual_length:
        raise ValueError(
            f"Scaffold length mismatch: {scaffold_id}"
        )

    return {
        "Scaffold_length_bp": length,
        "Scaffold_kmer_coverage": Decimal(match.group(2)),
    }


def interval_measurements(start, end, scaffold_length, *, include_boundary=False):
    """Measure a 1-based inclusive genomic interval in either coordinate order.

    The interval length includes both endpoints and must fit within the scaffold.
    Optional boundary distance counts bases outside the interval toward the nearer scaffold end.
    A distance of zero indicates boundary contact, not necessarily biological truncation.
    """
    start = positive_integer(start, "start")
    end = positive_integer(end, "end")
    length = positive_integer(scaffold_length, "scaffold length")

    low = min(start, end)
    high = max(start, end)

    if high > length:
        raise ValueError(
            f"Coordinates outside scaffold: {start}, {end}, {length}"
        )

    result = {
        "Coordinate_low": low,
        "Coordinate_high": high,
        "Coordinate_interval_length_bp": high - low + 1,
    }

    if include_boundary:
        result["Nearest_boundary_distance_bp"] = min(
            low - 1, length - high
        )

    return result
