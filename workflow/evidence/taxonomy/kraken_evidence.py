"""Quantitative and taxonomic evidence from native Kraken2 output.

Position evidence describes the reported classification runs and
their correspondence with the original scaffold sequence.

Clade evidence describes relationships between hit taxids and the
assigned taxon using the supplied taxonomy database.

These measurements describe classification evidence, not confirmed
AMR gene host identity or additional detection thresholds.
"""

import re
from collections import Counter
from decimal import Decimal
from pathlib import Path


KRAKEN_POSITION_FIELDS = (
    "Kraken2_reported_sequence_length_bp",
    "Kraken2_inferred_kmer_length_bp",
    "Kraken2_position_count",
    "Kraken2_native_ambiguous_positions",
    "Kraken2_nonambiguous_positions",
    "Kraken2_no_hit_positions",
    "Kraken2_hit_positions",
    "Kraken2_hit_pct_all_positions",
    "Kraken2_hit_pct_nonambiguous",
    "Kraken2_distinct_hit_taxids",
    "Kraken2_top_hit_taxids",
    "Kraken2_top_hit_positions",
    "Kraken2_top_hit_taxid_count",
    "Kraken2_top_hit_pct_of_hits",
    "Kraken2_sequence_ambiguous_windows",
    "Kraken2_native_minus_sequence_ambiguity",
    "Kraken2_sequence_only_ambiguous_windows",
    "Kraken2_native_only_ambiguous_positions",
    "Kraken2_sequence_only_no_hit_positions",
    "Kraken2_sequence_only_hit_positions",
    "Kraken2_ambiguity_correspondence",
)


def percentage(numerator, denominator):
    """Return a six-decimal percentage, or blank if undefined."""
    return (
        f"{Decimal(100 * numerator) / denominator:.6f}"
        if denominator else ""
    )


def parse_kraken_line(line):
    """Parse one native scaffold record and check position accounting."""
    fields = line.rstrip("\r\n").split("\t")

    if len(fields) != 5:
        raise ValueError("Expected five Kraken2 fields")

    status, identifier, assigned, length, evidence = fields

    if status not in {"C", "U"} or not identifier:
        raise ValueError("Invalid Kraken2 classification record")

    if not assigned.isdigit() or not length.isdigit():
        raise ValueError("Invalid Kraken2 taxid or length")

    assigned = int(assigned)
    length = int(length)

    if length < 1:
        raise ValueError("Invalid Kraken2 sequence length")

    if (status == "C") != (assigned > 0):
        raise ValueError("Classification and taxid disagree")

    runs = []
    counts = Counter()

    tokens = evidence.split()

    for token in tokens:
        match = re.fullmatch(r"(A|[0-9]+):([0-9]+)", token)

        if not match:
            raise ValueError(f"Invalid Kraken2 token: {token}")

        label, count = match.groups()
        count = int(count)

        if label != "A":
            label = str(int(label))

        if count == 0:
            if tokens != ["0:0"]:
                raise ValueError("Unexpected zero-length hit run")
            continue

        runs.append((label, count))
        counts[label] += count

    if sum(counts.values()) > length:
        raise ValueError("Too many reported positions")

    return {
        "id": identifier,
        "status": status,
        "assigned": assigned,
        "length": length,
        "runs": runs,
        "counts": counts,
    }


def read_kraken_records(path):
    """Read scaffold records without permitting duplicate identifiers."""
    records = {}

    with Path(path).open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue

            try:
                record = parse_kraken_line(line)
            except ValueError as error:
                raise ValueError(
                    f"Kraken2 line {number}: {error}"
                ) from error

            identifier = record["id"]

            if identifier in records:
                raise ValueError(
                    f"Duplicate Kraken2 scaffold: {identifier}"
                )

            records[identifier] = record

    return records


def ambiguous_intervals(sequence, k, positions):
    """Find merged half-open window intervals containing non-ACGT bases."""
    intervals = []

    for match in re.finditer(r"[^ACGT]+", sequence.upper()):
        low = max(0, match.start() - k + 1)
        high = min(positions, match.end())

        if low >= high:
            continue

        if intervals and low <= intervals[-1][1]:
            intervals[-1][1] = max(intervals[-1][1], high)
        else:
            intervals.append([low, high])

    return intervals


def ambiguity_metadata(record, sequence, k, positions):
    """Compare sequence-derived ambiguity with native Kraken2 labels."""
    fields = KRAKEN_POSITION_FIELDS[14:20]

    if not positions:
        result = dict.fromkeys(fields, "")
        result["Kraken2_ambiguity_correspondence"] = (
            "no_reported_positions"
        )
        return result

    intervals = ambiguous_intervals(sequence, k, positions)

    predicted = sum(high - low for low, high in intervals)

    intersections = Counter()

    offset = 0
    i = 0

    for label, count in record["runs"]:
        end = offset + count

        while i < len(intervals):
            low, high = intervals[i]

            if low >= end:
                break

            overlap = max(
                0, min(high, end) - max(low, offset)
            )

            intersections[label] += overlap

            if high <= end:
                i += 1
            else:
                break

        offset = end

    if sum(intersections.values()) != predicted:
        raise ValueError("Ambiguous interval accounting mismatch")

    native = record["counts"]["A"]
    shared = intersections["A"]

    predicted_only = predicted - shared
    native_only = native - shared

    predicted_no_hit = intersections["0"]

    predicted_hit = sum(
        count for label, count in intersections.items()
        if label not in {"A", "0"}
    )

    if predicted_no_hit + predicted_hit != predicted_only:
        raise ValueError("Ambiguity partition mismatch")

    return {
        "Kraken2_sequence_ambiguous_windows": predicted,
        "Kraken2_native_minus_sequence_ambiguity":
            native - predicted,
        "Kraken2_sequence_only_ambiguous_windows":
            predicted_only,
        "Kraken2_native_only_ambiguous_positions":
            native_only,
        "Kraken2_sequence_only_no_hit_positions":
            predicted_no_hit,
        "Kraken2_sequence_only_hit_positions":
            predicted_hit,
        "Kraken2_ambiguity_correspondence": (
            "agrees"
            if predicted_only == native_only == 0
            else "different"
        ),
    }


def position_metadata(record, sequence):
    """Summarize native position counts, hit support and inferred k-mer length."""
    length = record["length"]

    if len(sequence) != length:
        raise ValueError(
            f"Kraken2 sequence length mismatch: {record['id']}"
        )

    counts = record["counts"]

    positions = sum(counts.values())
    ambiguous = counts["A"]
    unmatched = counts["0"]

    hits = {
        label: count
        for label, count in counts.items()
        if label not in {"0", "A"}
    }

    matched = sum(hits.values())
    nonambiguous = positions - ambiguous

    if matched + unmatched != nonambiguous:
        raise ValueError("Kraken2 position accounting mismatch")

    # Infer window length from the native position count;
    # this is not an independent database parameter check.
    k = length - positions + 1 if positions else None

    top_count = max(hits.values(), default=0)

    top_taxids = sorted(
        (
            label for label, count in hits.items()
            if count == top_count
        ),
        key=int
    )

    result = {
        "Kraken2_reported_sequence_length_bp": length,
        "Kraken2_inferred_kmer_length_bp": k if k else "",
        "Kraken2_position_count": positions,
        "Kraken2_native_ambiguous_positions": ambiguous,
        "Kraken2_nonambiguous_positions": nonambiguous,
        "Kraken2_no_hit_positions": unmatched,
        "Kraken2_hit_positions": matched,
        "Kraken2_hit_pct_all_positions":
            percentage(matched, positions),
        "Kraken2_hit_pct_nonambiguous":
            percentage(matched, nonambiguous),
        "Kraken2_distinct_hit_taxids": len(hits),
        "Kraken2_top_hit_taxids": ",".join(top_taxids),
        "Kraken2_top_hit_positions": top_count,
        "Kraken2_top_hit_taxid_count": len(top_taxids),
        "Kraken2_top_hit_pct_of_hits":
            percentage(top_count, matched),
    }

    result.update(
        ambiguity_metadata(record, sequence, k, positions)
    )

    return result


# Taxonomic relationships and assigned-clade evidence.

KRAKEN_CLADE_FIELDS = (
    "Kraken2_assigned_taxonomy_status",
    "Kraken2_exact_assigned_positions",
    "Kraken2_exact_pct_nonambiguous",
    "Kraken2_exact_pct_of_hits",
    "Kraken2_descendant_positions",
    "Kraken2_ancestor_positions",
    "Kraken2_outside_lineage_positions",
    "Kraken2_unresolved_taxonomy_positions",
    "Kraken2_assigned_clade_positions",
    "Kraken2_clade_pct_nonambiguous",
    "Kraken2_clade_pct_of_hits",
    "Kraken2_ancestor_pct_of_hits",
    "Kraken2_outside_lineage_pct_of_hits",
    "Kraken2_unresolved_taxonomy_pct_of_hits",
    "Kraken2_clade_calculation_status",
)


def required_taxids(records):
    """Collect assigned and hit taxids needed for taxonomy lookup."""
    required = set()

    for record in records.values():
        if record["assigned"] > 0:
            required.add(record["assigned"])

        required.update(
            int(label)
            for label in record["counts"]
            if label not in {"0", "A"}
        )

    return required


def clade_metadata(record, taxonomy):
    """Partition hit positions by relationship to the assigned taxon."""
    result = dict.fromkeys(KRAKEN_CLADE_FIELDS, "")

    # An unclassified scaffold has no assigned clade to assess.
    if record["status"] == "U":
        result["Kraken2_assigned_taxonomy_status"] = (
            "not_applicable"
        )
        result["Kraken2_clade_calculation_status"] = (
            "unclassified"
        )
        return result

    assigned = record["assigned"]
    counts = record["counts"]

    hits = {
        int(label): count
        for label, count in counts.items()
        if label not in {"0", "A"}
    }

    matched = sum(hits.values())
    queried = sum(counts.values()) - counts["A"]

    assigned_metadata = taxonomy.metadata(assigned)

    categories = Counter()

    for taxid, count in hits.items():
        if taxid == assigned:
            categories["same_taxid"] += count
        else:
            relation, _ = taxonomy.relationship(
                assigned, taxid
            )
            categories[relation] += count

    exact = categories["same_taxid"]
    descendants = categories["other_descendant"]
    ancestors = categories["other_ancestor"]
    outside = categories["different_branches"]
    unresolved = categories["taxonomy_unavailable"]

    if (
        exact + descendants + ancestors +
        outside + unresolved != matched
    ):
        raise ValueError("Clade position accounting mismatch")

    complete = (
        assigned_metadata["lineage"] is not None
        and unresolved == 0
    )

    # Assigned-clade support excludes ancestors and other branches.
    # Aggregate clade measurements require complete taxonomy.
    clade = exact + descendants

    result.update({
        "Kraken2_assigned_taxonomy_status":
            assigned_metadata["status"],
        "Kraken2_exact_assigned_positions": exact,
        "Kraken2_exact_pct_nonambiguous":
            percentage(exact, queried),
        "Kraken2_exact_pct_of_hits":
            percentage(exact, matched),
        "Kraken2_descendant_positions": descendants,
        "Kraken2_ancestor_positions": ancestors,
        "Kraken2_outside_lineage_positions": outside,
        "Kraken2_unresolved_taxonomy_positions": unresolved,
        "Kraken2_assigned_clade_positions":
            clade if complete else "",
        "Kraken2_clade_pct_nonambiguous":
            percentage(clade, queried) if complete else "",
        "Kraken2_clade_pct_of_hits":
            percentage(clade, matched) if complete else "",
        "Kraken2_ancestor_pct_of_hits":
            percentage(ancestors, matched) if complete else "",
        "Kraken2_outside_lineage_pct_of_hits":
            percentage(outside, matched) if complete else "",
        "Kraken2_unresolved_taxonomy_pct_of_hits":
            percentage(unresolved, matched),
        "Kraken2_clade_calculation_status": (
            "complete"
            if complete else
            "incomplete_taxonomy"
        ),
    })

    return result
