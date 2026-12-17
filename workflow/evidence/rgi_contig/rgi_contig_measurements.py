"""Native RGI measurements and independently checked protein alignments."""

import re
from decimal import Decimal, InvalidOperation

ALIGNMENT_FIELDS = [
    "RGI_alignment_evalue",
    "Alignment_identical_positions",
    "Alignment_length_columns",
    "Aligned_query_residues",
    "Aligned_reference_residues",
    "Query_alignment_coverage_pct",
    "Reference_alignment_coverage_pct",
    "Reference_alignment_start_aa",
    "Reference_alignment_end_aa",
    "CARD_reference_partial_flag",
    "RGI_aligned_query",
    "RGI_alignment_match",
    "RGI_aligned_reference",
]


def nonnegative_integer(value, field):
    """Parse an integer measurement without accepting negative or fractional values."""
    if not re.fullmatch(r"[0-9]+", str(value)):
        raise ValueError(f"Invalid {field}: {value}")

    return int(value)


def nonnegative_decimal(value, field):
    """Parse a finite nonnegative numerical measurement as Decimal."""
    try:
        number = Decimal(str(value))
    except InvalidOperation as error:
        raise ValueError(f"Invalid {field}: {value}") from error

    if not number.is_finite() or number < 0:
        raise ValueError(f"Invalid {field}: {value}")

    return number


def alignment_measurements(hit, protein, reference):
    """Check aligned protein sequences and derive coverage, coordinates and alignment evidence."""
    query = hit["query"]
    match = hit["match"]
    subject = hit["sequence_from_db"]

    if not all(
        isinstance(value, str) and value
        for value in (query, match, subject, protein, reference)
    ):
        raise ValueError("Missing or invalid alignment sequence")

    if not len(query) == len(match) == len(subject):
        raise ValueError("Alignment string lengths disagree")

    if any(
        a == "-" and b == "-"
        for a, b in zip(query, subject)
    ):
        raise ValueError("Alignment contains a double-gap column")

    query_ungapped = query.replace("-", "")
    subject_ungapped = subject.replace("-", "")

    query_residues = len(query_ungapped)
    reference_residues = len(subject_ungapped)

    if not 1 <= query_residues <= len(protein):
        raise ValueError("Invalid aligned query residue count")

    if not 1 <= reference_residues <= len(reference):
        raise ValueError("Invalid aligned reference residue count")

    identities = nonnegative_integer(
        hit["max_identities"], "identity count"
    )

    observed_identities = sum(
        a == b and a != "-"
        for a, b in zip(query, subject)
    )

    if identities != observed_identities:
        raise ValueError("Reported identity count disagrees")

    identity = nonnegative_decimal(
        hit["perc_identity"], "reported identity"
    )

    calculated_identity = (
        Decimal(identities) * 100 / len(query)
    )

    if (
        identity > 100
        or abs(identity - calculated_identity) > Decimal("0.02")
    ):
        raise ValueError("Reported identity percentage disagrees")

    hs = nonnegative_integer(
        hit["hit_start"], "native hit start"
    )

    he = nonnegative_integer(
        hit["hit_end"], "native hit end"
    )

    if hs % 3 != 0 or he % 3 != 0 or hs >= he:
        raise ValueError("Invalid reference alignment coordinates")

    # Convert native reference offsets to amino acid slice coordinates.
    ref_start = hs // 3
    ref_end = he // 3

    if ref_end - ref_start != reference_residues:
        raise ValueError("Reference alignment span disagrees")

    if ref_end > len(reference):
        raise ValueError("Reference alignment exceeds protein")

    if reference[ref_start:ref_end] != subject_ungapped:
        raise ValueError("Reference protein subsequence disagrees")

    evalue = nonnegative_decimal(
        hit["evalue"], "alignment E-value"
    )

    partial = str(hit["partial"])

    if partial not in ("0", "1"):
        raise ValueError("Unexpected CARD reference partial flag")

    # Calculate coverage from ungapped residues and the corresponding full protein length.
    query_coverage = (
        Decimal(query_residues) * 100 / len(protein)
    ).quantize(Decimal("0.0001"))

    reference_coverage = (
        Decimal(reference_residues) * 100 / len(reference)
    ).quantize(Decimal("0.0001"))

    return {
        "RGI_alignment_evalue": evalue,
        "Alignment_identical_positions": identities,
        "Alignment_length_columns": len(query),
        "Aligned_query_residues": query_residues,
        "Aligned_reference_residues": reference_residues,
        "Query_alignment_coverage_pct": query_coverage,
        "Reference_alignment_coverage_pct": reference_coverage,
        "Reference_alignment_start_aa": ref_start + 1,
        "Reference_alignment_end_aa": ref_end,
        "CARD_reference_partial_flag": partial,
        "RGI_aligned_query": query,
        "RGI_alignment_match": match,
        "RGI_aligned_reference": subject,
    }


NATIVE_FIELDS = [
    "RGI_bitscore_ratio",
    "RGI_bitscore_threshold_status",
    "Predicted_DNA_length_bp",
    "Predicted_protein_length_aa",
    "CARD_reference_protein_length_aa",
]


def native_measurements(row):
    """Retain native numerical semantics and derive sequence lengths and bitscore ratio."""
    identity = nonnegative_decimal(
        row["Best_Identities"],
        "reported protein identity"
    )

    if identity > 100:
        raise ValueError("Protein identity exceeds 100 percent")

    score = nonnegative_decimal(
        row["Best_Hit_Bitscore"],
        "observed bitscore"
    )

    # Compare the observed bitscore with the native model threshold without filtering detections.
    threshold_native = str(
        row["Pass_Bitscore"]
    ).strip()

    if threshold_native.lower() in ("", "n/a"):
        threshold = ""
        ratio = ""
        threshold_status = "unavailable"

    else:
        threshold = nonnegative_decimal(
            threshold_native,
            "model bitscore threshold"
        )


        if threshold == 0:
            ratio = ""
            threshold_status = "nonpositive_threshold"

        else:
            ratio = (
                score / threshold
            ).quantize(Decimal("0.000001"))

            if score > threshold:
                threshold_status = "above"

            elif score == threshold:
                threshold_status = "equal"

            else:
                threshold_status = "below"

    relative_length = nonnegative_decimal(
        row["Percentage Length of Reference Sequence"],
        "reported relative reference length"
    )

    dna = row["Predicted_DNA"]
    protein = row["Predicted_Protein"]
    reference = row["CARD_Protein_Sequence"]

    if not all(
        isinstance(value, str) and value
        for value in (dna, protein, reference)
    ):
        raise ValueError("Missing predicted or reference sequence")

    dna_length = len(dna)
    protein_length = len(protein)
    reference_length = len(reference)

    # Check relative reference length using full protein lengths rather than alignment coverage.
    calculated_length = (
        Decimal(protein_length) * 100
        / reference_length
    )

    if abs(
        relative_length - calculated_length
    ) > Decimal("0.02"):
        raise ValueError(
            "Reported relative reference length disagrees "
            "with predicted-to-reference protein length ratio"
        )

    return {
        "RGI_bitscore_ratio": ratio,
        "RGI_bitscore_threshold_status": threshold_status,
        "Predicted_DNA_length_bp": dna_length,
        "Predicted_protein_length_aa": protein_length,
        "CARD_reference_protein_length_aa": reference_length,
    }
