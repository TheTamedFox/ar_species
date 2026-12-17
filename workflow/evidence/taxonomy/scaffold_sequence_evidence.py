"""Sequence composition evidence for AMR-associated scaffolds."""

from collections import Counter
from decimal import Decimal
from pathlib import Path

from workflow.evidence.genomic_coordinates import scaffold_measurements


SCAFFOLD_SEQUENCE_FIELDS = (
    "Scaffold_length_bp",
    "Scaffold_kmer_coverage",
    "Scaffold_A_bases",
    "Scaffold_C_bases",
    "Scaffold_G_bases",
    "Scaffold_T_bases",
    "Scaffold_canonical_bases",
    "Scaffold_N_bases",
    "Scaffold_other_noncanonical_bases",
    "Scaffold_noncanonical_characters",
    "Scaffold_ambiguous_bases",
    "Scaffold_ambiguous_pct",
    "Scaffold_GC_pct",
    "Scaffold_sequence_alphabet_status",
)


def read_scaffold_sequences(fasta_path, required_ids):
    """Read required assembly scaffolds and check identifier correspondence."""
    required = set(required_ids)
    sequences = {}
    identifier = None

    with Path(fasta_path).open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                identifiers = line[1:].split()

                if not identifiers:
                    raise ValueError("Empty FASTA identifier")

                identifier = identifiers[0]

                if identifier in required:
                    if identifier in sequences:
                        raise ValueError(
                            f"Duplicate scaffold: {identifier}"
                        )

                    sequences[identifier] = []

            elif identifier is None:
                raise ValueError("Sequence before FASTA header")

            elif identifier in required:
                if any(c.isspace() for c in line):
                    raise ValueError(
                        f"Invalid sequence line: {identifier}"
                    )

                sequences[identifier].append(line.upper())

    missing = required - set(sequences)

    if missing:
        raise ValueError(
            f"Missing assembly scaffolds: {sorted(missing)}"
        )

    return {
        identifier: "".join(parts)
        for identifier, parts in sequences.items()
    }


def sequence_metadata(scaffold_id, sequence):
    """Measure sequence composition, GC content and ambiguity."""
    sequence = sequence.upper()

    result = scaffold_measurements(
        scaffold_id, len(sequence)
    )

    counts = Counter(sequence)
    length = len(sequence)

    # GC percentage uses canonical bases; ambiguity uses total sequence length.
    canonical = sum(counts[base] for base in "ACGT")
    ambiguous = length - canonical

    other = ambiguous - counts["N"]

    noncanonical = set(counts) - set("ACGT")

    unexpected = set(counts) - set(
        "ACGTRYSWKMBDHVN"
    )

    result.update({
        "Scaffold_A_bases": counts["A"],
        "Scaffold_C_bases": counts["C"],
        "Scaffold_G_bases": counts["G"],
        "Scaffold_T_bases": counts["T"],
        "Scaffold_canonical_bases": canonical,
        "Scaffold_N_bases": counts["N"],
        "Scaffold_other_noncanonical_bases": other,
        "Scaffold_noncanonical_characters":
            "".join(sorted(noncanonical)),
        "Scaffold_ambiguous_bases": ambiguous,
        "Scaffold_ambiguous_pct":
            f"{Decimal(100 * ambiguous) / length:.6f}",
        "Scaffold_GC_pct": (
            f"{Decimal(100 * (counts['G'] + counts['C'])) / canonical:.6f}"
            if canonical else ""
        ),
        "Scaffold_sequence_alphabet_status": (
            "unexpected_characters"
            if unexpected else
            "canonical_or_IUPAC"
        ),
    })

    return result
