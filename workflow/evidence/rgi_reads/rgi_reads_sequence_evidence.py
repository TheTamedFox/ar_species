"""Extract supplementary KMA consensus DNA evidence. Describe native RGI consensus protein evidence."""

from decimal import Decimal
import warnings
from Bio.Seq import Seq
from Bio.Data.CodonTable import TranslationError


# Extract supplementary KMA consensus DNA evidence.

CONSENSUS_FIELDS = [
    "KMA_consensus_DNA",
    "KMA_consensus_length_bp",
    "KMA_uppercase_canonical_count",
    "KMA_lowercase_canonical_count",
    "KMA_lowercase_canonical_pct",
    "KMA_N_count",
    "KMA_other_ambiguous_count",
    "KMA_ambiguous_base_pct",
    "KMA_gap_count",
    "KMA_other_character_count",
    "KMA_consensus_alphabet_status",
    "KMA_consensus_length_correspondence",
    "RGI_consensus_reporting_status",
    "RGI_KMA_consensus_DNA_correspondence",
]


def read_consensus_fasta(path):
    """Read case-preserving KMA consensus sequences with unique reference identifiers."""
    sequences = {}
    reference = None

    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                reference = line[1:]

                if not reference:
                    raise ValueError("Empty FASTA identifier")

                if reference in sequences:
                    raise ValueError(
                        f"Duplicate FASTA reference: {reference}"
                    )

                sequences[reference] = []

            else:
                if reference is None:
                    raise ValueError("Sequence before FASTA header")

                sequences[reference].append(line)

    return {
        ref: "".join(parts)
        for ref, parts in sequences.items()
    }


def consensus_metadata(row, sequence, query_length):
    """Describe consensus DNA alphabet, length and native RGI reporting correspondence."""
    result = dict.fromkeys(CONSENSUS_FIELDS, "")

    length = len(sequence)

    upper = sum(c in "ACGT" for c in sequence)
    lower = sum(c in "acgt" for c in sequence)
    n_count = sum(c in "Nn" for c in sequence)

    other_ambiguous = sum(
        c.upper() in "RYSWKMBDHV"
        for c in sequence
    )

    ambiguous = n_count + other_ambiguous
    gaps = sequence.count("-")

    other = (
        length - upper - lower - ambiguous - gaps
    )

    result.update({
        "KMA_consensus_DNA": sequence,
        "KMA_uppercase_canonical_count": upper,
        "KMA_lowercase_canonical_count": lower,
        "KMA_N_count": n_count,
        "KMA_other_ambiguous_count": other_ambiguous,
        "KMA_gap_count": gaps,
        "KMA_other_character_count": other,
    })

    reference_length = int(row["Reference Length"])

    if reference_length <= 0:
        raise ValueError("Invalid reference length")

    if not sequence:
        alphabet_status = "empty_sequence"

    elif other:
        alphabet_status = "unexpected_characters"

    elif gaps:
        alphabet_status = "gap_characters_present"

    elif other_ambiguous:
        alphabet_status = "extended_IUPAC"

    else:
        alphabet_status = "canonical_and_N"

    result["KMA_consensus_alphabet_status"] = (
        alphabet_status
    )

    if sequence and not gaps and not other:
        result.update({
            "KMA_consensus_length_bp": length,
            "KMA_lowercase_canonical_pct": format(
                100 * lower / length, ".6f"
            ),
            "KMA_ambiguous_base_pct": format(
                100 * ambiguous / length, ".6f"
            ),
        })

        if length == query_length:
            length_status = "agrees"
        else:
            length_status = "different"

    else:
        length_status = "not_assessed_sequence_representation"

    result["KMA_consensus_length_correspondence"] = (
        length_status
    )

    depth = Decimal(row["Depth"])
    native = row["Consensus Sequence DNA"]

    if not depth.is_finite() or depth < 0:
        raise ValueError("Invalid native depth")

    # Check native consensus reporting against the existing RGI 5x depth convention.
    if native:
        reporting = (
            "reported"
            if depth >= 5
            else "reported_below_5_review"
        )

        correspondence = (
            "exact" if native == sequence else "different"
        )

    else:
        reporting = (
            "suppressed_below_5x"
            if depth < 5
            else "absent_at_depth_5_or_above"
        )

        correspondence = "not_applicable_RGI_absent"

    result.update({
        "RGI_consensus_reporting_status": reporting,
        "RGI_KMA_consensus_DNA_correspondence":
            correspondence,
    })

    return result


# Describe native RGI consensus protein evidence.

PROTEIN_FIELDS = [
    "RGI_consensus_protein_reporting_status",
    "RGI_consensus_DNA_length_remainder",
    "RGI_consensus_translation_method",
    "RGI_consensus_translation_fallback_reason",
    "RGI_consensus_translation_warning_count",
    "RGI_consensus_translation_error",
    "RGI_consensus_protein_residue_count",
    "RGI_consensus_internal_stop_count",
    "RGI_consensus_terminal_stop",
    "RGI_consensus_ambiguous_AA_count",
    "RGI_consensus_protein_starts_M",
    "RGI_consensus_translation_correspondence",
]


def protein_metadata(row):
    """Describe native protein evidence and check table-11 translation without changing the sequence."""
    result = dict.fromkeys(PROTEIN_FIELDS, "")

    dna = row["Consensus Sequence DNA"]
    protein = row["Consensus Sequence Protein"]
    depth = Decimal(row["Depth"])

    if not depth.is_finite() or depth < 0:
        raise ValueError("Invalid native depth")

    if dna:
        remainder = len(dna) % 3
        result["RGI_consensus_DNA_length_remainder"] = remainder

    if not protein:
        if depth < 5 and not dna:
            status = "suppressed_below_5x"
        elif dna:
            status = "protein_absent_DNA_available"
        else:
            status = "absent_at_depth_5_or_above"

        result["RGI_consensus_protein_reporting_status"] = (
            status
        )

        result["RGI_consensus_translation_correspondence"] = (
            "not_applicable_protein_absent"
        )

        return result

    result["RGI_consensus_protein_reporting_status"] = (
        "reported"
        if depth >= 5
        else "reported_below_5_review"
    )

    terminal = protein.endswith("*")

    stop_count = protein.count("*")
    internal = stop_count - int(terminal)

    result.update({
        "RGI_consensus_protein_residue_count":
            len(protein) - stop_count,
        "RGI_consensus_internal_stop_count": internal,
        "RGI_consensus_terminal_stop":
            "yes" if terminal else "no",
        "RGI_consensus_ambiguous_AA_count":
            protein.count("X"),
        "RGI_consensus_protein_starts_M":
            "yes" if protein.startswith("M") else "no",
    })

    if not dna:
        result["RGI_consensus_translation_correspondence"] = (
            "not_calculable_DNA_absent"
        )
        return result

    # Pad the DNA for translation comparison without altering the native sequence.
    padded = dna + "N" * ((3 - remainder) % 3)

    translated = None
    fallback_reason = ""
    error_message = ""

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")

        try:
            translated = Seq(padded).translate(
                table=11, to_stop=False, cds=True
            )
            method = "complete_CDS"

        except TranslationError as error:
            fallback_reason = str(error)

            try:
                translated = Seq(padded).translate(
                    table=11, to_stop=False, cds=False
                )
                method = "fallback"

            except TranslationError as error:
                method = "unsuccessful"
                error_message = str(error)

    result.update({
        "RGI_consensus_translation_method": method,
        "RGI_consensus_translation_fallback_reason":
            fallback_reason,
        "RGI_consensus_translation_warning_count":
            len(caught),
        "RGI_consensus_translation_error": error_message,
    })

    if translated is None:
        status = "not_calculable_translation_error"

    else:
        if remainder:
            translated = translated[:-1]

        status = (
            "exact"
            if str(translated) == protein
            else "different"
        )

    result["RGI_consensus_translation_correspondence"] = (
        status
    )

    return result
