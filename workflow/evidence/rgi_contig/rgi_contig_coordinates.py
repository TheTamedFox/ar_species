"""RGI ORF metadata, translation and physical alignment coordinates."""

import re
from decimal import Decimal, InvalidOperation
from itertools import product
from workflow.evidence.genomic_coordinates import positive_integer

ORF_FIELDS = [
    "Prodigal_ORF_name",
    "Prodigal_ORF_ID",
    "Prodigal_partial_code",
    "Prodigal_partial_left",
    "Prodigal_partial_right",
    "Prodigal_partial_ORF",
    "Prodigal_start_type",
    "Prodigal_RBS_motif",
    "Prodigal_RBS_spacer",
    "Prodigal_GC_fraction",
    "Prodigal_GC_pct",
]


def parse_prodigal_metadata(
    orf_id, scaffold_id, start, stop, strand
):
    """Extract native ORF annotations and cross-check scaffold, coordinates and orientation."""
    parts = [part.strip() for part in orf_id.split("#")]

    if len(parts) != 5:
        raise ValueError("Unexpected ORF identifier structure")

    name, embedded_start, embedded_stop, embedded_strand, annotation = parts

    if not re.fullmatch(
        re.escape(scaffold_id) + r"_[0-9]+",
        name
    ):
        raise ValueError("ORF name inconsistent with scaffold ID")

    start = positive_integer(start, "ORF start")
    stop = positive_integer(stop, "ORF stop")

    if start > stop:
        raise ValueError("Unexpected descending ORF coordinates")

    if (
        positive_integer(embedded_start, "embedded start") != start
        or positive_integer(embedded_stop, "embedded stop") != stop
    ):
        raise ValueError("Embedded ORF coordinates disagree")

    strand_map = {"1": "+", "-1": "-"}

    if (
        embedded_strand not in strand_map
        or strand_map[embedded_strand] != strand
    ):
        raise ValueError("Embedded ORF orientation disagrees")

    metadata = {}

    for item in annotation.split(";"):
        item = item.strip()

        if not item:
            continue

        if "=" not in item:
            raise ValueError("Malformed ORF metadata item")

        key, value = item.split("=", 1)

        key = key.strip()
        value = value.strip()

        if not key or not value:
            raise ValueError("Empty ORF metadata key or value")

        if key in metadata:
            raise ValueError(f"Duplicate ORF metadata key: {key}")

        metadata[key] = value

    required = {
        "ID",
        "partial",
        "start_type",
        "rbs_motif",
        "rbs_spacer",
        "gc_cont"
    }

    missing = required - set(metadata)

    if missing:
        raise ValueError(
            f"Missing ORF metadata: {sorted(missing)}"
        )

    partial = metadata["partial"]

    if partial not in ("00", "01", "10", "11"):
        raise ValueError(f"Invalid partial code: {partial}")

    try:
        gc = Decimal(metadata["gc_cont"])

    except InvalidOperation as error:
        raise ValueError("Invalid reported GC fraction") from error

    if not gc.is_finite() or not 0 <= gc <= 1:
        raise ValueError(f"GC fraction outside valid range: {gc}")

    return {
        "Prodigal_ORF_name": name,
        "Prodigal_ORF_ID": metadata["ID"],
        "Prodigal_partial_code": partial,
        "Prodigal_partial_left": partial[0] == "1",
        "Prodigal_partial_right": partial[1] == "1",
        "Prodigal_partial_ORF": partial != "00",
        "Prodigal_start_type": metadata["start_type"],
        "Prodigal_RBS_motif": metadata["rbs_motif"],
        "Prodigal_RBS_spacer": metadata["rbs_spacer"],
        "Prodigal_GC_fraction": gc,
        "Prodigal_GC_pct": gc * 100,
    }


CODONS = [
    "".join(codon)
    for codon in product("TCAG", repeat=3)
]

GENETIC_CODE = dict(zip(CODONS, (
    "FFLLSSSSYY**CC*W"
    "LLLLPPPPHHQQRRRR"
    "IIIMTTTTNNKKSSRR"
    "VVVVAAAADDEEGGGG"
)))

COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVN",
    "TGCAYRSWMKVHDBN"
)

QUERY_FIELDS = [
    "RGI_native_query_start",
    "RGI_native_query_end",
    "Query_alignment_start_aa",
    "Query_alignment_end_aa",
    "Physical_alignment_low_bp",
    "Physical_alignment_high_bp",
    "Physical_alignment_length_bp",
    "Native_query_interval_agrees",
    "Predicted_protein_translation_status",
    "Query_protein_correspondence",
    "Predicted_DNA_has_terminal_stop",
    "Physical_alignment_validation_status",
]


def translate(dna):
    """Translate complete codons using the existing genetic code and ambiguity convention."""
    if len(dna) % 3 != 0:
        raise ValueError("DNA length is not divisible by three")

    return "".join(
        GENETIC_CODE.get(dna[i:i+3], "X")
        for i in range(0, len(dna), 3)
    )


def orient_sequence(sequence, strand):
    """Return the forward sequence or reverse complement in the requested strand."""
    if strand == "+":
        return sequence

    if strand == "-":
        return sequence.translate(COMPLEMENT)[::-1]

    raise ValueError(f"Unknown orientation: {strand}")


def derive_query_alignment(
    *,
    dna,
    protein,
    aligned_query,
    start,
    stop,
    strand,
    start_type,
    query_start,
    query_end,
    scaffold_sequence
):
    """Check translation and map aligned amino acids to inclusive genomic base coordinates."""
    dna = dna.upper()
    scaffold_sequence = scaffold_sequence.upper()

    query = aligned_query.replace("-", "")

    start = positive_integer(start, "ORF start")
    stop = positive_integer(stop, "ORF stop")

    qs = positive_integer(query_start, "query start")
    qe = positive_integer(query_end, "query end")

    if not start <= stop <= len(scaffold_sequence):
        raise ValueError("Invalid ORF coordinates")

    if not dna or not protein or not query:
        raise ValueError("Missing predicted or aligned sequence")

    genomic_orf = orient_sequence(
        scaffold_sequence[start - 1:stop],
        strand
    )

    if genomic_orf != dna:
        raise ValueError("Predicted DNA differs from assembly")

    raw_translation = translate(dna)

    terminal_stop = raw_translation.endswith("*")

    if terminal_stop:
        raw_translation = raw_translation[:-1]

    if "*" in raw_translation:
        raise ValueError("Internal stop codon in predicted DNA")

    # Permit initiation methionine only when the reported start codon matches the DNA.
    allow_initiation = (
        start_type in ("ATG", "GTG", "TTG")
        and dna[:3] == start_type
    )

    adjusted_translation = raw_translation

    if allow_initiation:
        adjusted_translation = "M" + raw_translation[1:]

    if protein == raw_translation:
        translation_status = "ordinary_translation"

    elif allow_initiation and protein == adjusted_translation:
        translation_status = "initiation_adjusted"

    else:
        raise ValueError("Predicted protein translation mismatch")

    # Derive coding offsets from native query coordinates before strand conversion.
    dna_start = qs - start
    dna_end = dna_start + len(query) * 3

    if dna_start < 0 or dna_start % 3 != 0:
        raise ValueError("Invalid query alignment offset")

    if dna_end > len(protein) * 3:
        raise ValueError("Query alignment exceeds coding region")

    if qe - qs + 1 != len(query) * 3:
        raise ValueError("Query alignment span mismatch")

    if strand == "+":
        low = start + dna_start
        high = start + dna_end - 1

    else:
        low = stop - dna_end + 1
        high = stop - dna_start

    if not start <= low <= high <= stop:
        raise ValueError("Physical alignment outside ORF")

    aligned_dna = orient_sequence(
        scaffold_sequence[low - 1:high],
        strand
    )

    if aligned_dna != dna[dna_start:dna_end]:
        raise ValueError("Physical alignment DNA mismatch")

    aligned_translation = translate(aligned_dna)
    variants = {aligned_translation}

    if allow_initiation and dna_start == 0:
        variants.add("M" + aligned_translation[1:])

    if query not in variants:
        raise ValueError("Aligned query translation mismatch")

    offset = dna_start // 3
    expected = protein[offset:offset + len(query)]

    if query == expected:
        correspondence = "exact"

    elif (
        allow_initiation
        and offset == 0
        and len(query) == len(expected)
        and query[0] == "M"
        and expected[0] in ("V", "L")
        and query[1:] == expected[1:]
    ):
        correspondence = "initiation_equivalent"

    else:
        raise ValueError("Unexpected query/protein discrepancy")

    return {
        "RGI_native_query_start": qs,
        "RGI_native_query_end": qe,
        "Query_alignment_start_aa": offset + 1,
        "Query_alignment_end_aa": offset + len(query),
        "Physical_alignment_low_bp": low,
        "Physical_alignment_high_bp": high,
        "Physical_alignment_length_bp": high - low + 1,
        "Native_query_interval_agrees": (low, high) == (qs, qe),
        "Predicted_protein_translation_status": translation_status,
        "Query_protein_correspondence": correspondence,
        "Predicted_DNA_has_terminal_stop": terminal_stop,
        "Physical_alignment_validation_status": "validated",
    }
