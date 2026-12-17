"""Classify native KMA VCF and RGI SNP annotations. Connect KMA consensus positions to native VCF evidence."""

import gzip
from collections import Counter
from decimal import Decimal
from decimal import Decimal, InvalidOperation


# Classify native KMA VCF and RGI SNP annotations.

CATEGORY_FIELDS = {
    "uppercase_substitution":
        "KMA_uppercase_substitution_count",
    "lowercase_substitution":
        "KMA_lowercase_substitution_count",
    "uppercase_reference_match":
        "KMA_uppercase_reference_match_count",
    "lowercase_reference_match":
        "KMA_lowercase_reference_match_count",
    "ambiguous_nucleotide":
        "KMA_ambiguous_annotation_count",
    "ALT_not_specified":
        "KMA_ALT_unspecified_count",
    "symbolic_or_gap_related":
        "KMA_symbolic_gap_annotation_count",
    "other_or_complex":
        "KMA_other_VCF_annotation_count",
}


VCF_FIELDS = [
    "KMA_VCF_record_count",
] + list(CATEGORY_FIELDS.values()) + [
    "KMA_substitution_PASS_count",
    "KMA_substitution_LowQual_count",
    "KMA_position_zero_record_count",
    "KMA_VCF_FT_PASS_count",
    "KMA_VCF_FT_LowQual_count",
    "KMA_VCF_FT_FAIL_count",
    "KMA_VCF_FT_other_count",
    "RGI_native_SNP_annotation_count",
    "RGI_SNP_reporting_status",
    "RGI_VCF_annotation_correspondence_status",
]


def classify(ref, alt):
    """Classify native VCF REF and ALT representations, retaining case and ambiguity distinctions."""
    if alt == ".":
        return "ALT_not_specified"

    if alt in ("N", "n"):
        return "ambiguous_nucleotide"

    if any(c in ref + alt for c in "<>-*"):
        return "symbolic_or_gap_related"

    if (
        len(ref) == 1
        and ref.upper() in "ACGT"
        and len(alt) == 1
        and alt.upper() in "ACGT"
    ):
        case = (
            "lowercase"
            if alt.islower()
            else "uppercase"
        )

        relationship = (
            "reference_match"
            if ref.upper() == alt.upper()
            else "substitution"
        )

        return f"{case}_{relationship}"

    return "other_or_complex"


def parse_vcf_record(fields):
    """Parse one native KMA VCF record, including sample FT and support annotations."""
    if len(fields) != 10:
        raise ValueError("Unexpected VCF record width")

    ref = fields[3].strip()
    pos_text = fields[1].strip()
    alt = fields[4].strip()

    position = int(pos_text)

    if position < 0:
        raise ValueError("Negative VCF position")

    format_keys = fields[8].split(":")
    sample_values = fields[9].split(":")

    if len(format_keys) != len(sample_values):
        raise ValueError("Malformed VCF FORMAT values")

    if len(format_keys) != len(set(format_keys)):
        raise ValueError("Duplicate VCF FORMAT keys")

    sample = dict(zip(format_keys, sample_values))

    info = {}

    for item in fields[7].split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            if key in info:
                raise ValueError("Duplicate VCF INFO key")
            info[key] = value

    return {
        "reference": fields[0],
        "position": position,
        "ref": ref,
        "alt": alt,
        "annotation": ref + pos_text + alt,
        "category": classify(ref, alt),
        "QUAL": fields[5],
        "FILTER": fields[6],
        "FT": sample.get("FT", "missing"),
        "info": info,
        "sample": sample,
    }


def read_vcf_records(path):
    """Read single-sample compressed native KMA VCF records indexed by reference."""
    index = {}
    header_seen = False

    with gzip.open(
        path, "rt", encoding="utf-8"
    ) as handle:
        for line in handle:
            line = line.rstrip("\r\n")

            if not line:
                continue

            if line.startswith("#CHROM\t"):
                fields = line.split("\t")

                expected = [
                    "#CHROM", "POS", "ID", "REF",
                    "ALT", "QUAL", "FILTER",
                    "INFO", "FORMAT"
                ]

                if (
                    header_seen
                    or len(fields) != 10
                    or fields[:9] != expected
                ):
                    raise ValueError("Unexpected VCF header")

                header_seen = True
                continue

            if line.startswith("#"):
                continue

            if not header_seen:
                raise ValueError("VCF header unavailable")

            record = parse_vcf_record(line.split("\t"))

            index.setdefault(
                record["reference"], []
            ).append(record)

    if not header_seen:
        raise ValueError("VCF header unavailable")

    return index




def vcf_metadata(row, records):
    """Count VCF categories and check native RGI SNP annotation and reporting correspondence."""
    result = dict.fromkeys(VCF_FIELDS, "")

    reference = row["Reference Sequence"]

    if any(r["reference"] != reference for r in records):
        raise ValueError("Incorrect VCF reference")

    categories = Counter(
        r["category"] for r in records
    )

    if any(r["FILTER"] != "." for r in records):
        raise ValueError(
            "Unexpected FILTER for KMA VCF mode 1"
        )

    sample_filters = Counter(
        r["FT"] for r in records
    )

    substitutions = [
        r for r in records
        if r["category"] in (
            "uppercase_substitution",
            "lowercase_substitution"
        )
    ]

    result["KMA_VCF_record_count"] = len(records)

    for category, field in CATEGORY_FIELDS.items():
        result[field] = categories[category]

    result.update({
        "KMA_substitution_PASS_count":
            sum(r["FT"] == "PASS" for r in substitutions),
        "KMA_substitution_LowQual_count":
            sum(r["FT"] == "LowQual" for r in substitutions),
        "KMA_position_zero_record_count":
            sum(r["position"] == 0 for r in records),
        "KMA_VCF_FT_PASS_count":
            sample_filters["PASS"],
        "KMA_VCF_FT_LowQual_count":
            sample_filters["LowQual"],
        "KMA_VCF_FT_FAIL_count":
            sample_filters["FAIL"],
        "KMA_VCF_FT_other_count":
            sum(
                n for key, n in sample_filters.items()
                if key not in ("PASS", "LowQual", "FAIL")
            ),
    })

    depth = Decimal(row["Depth"])
    native = row["SNPs"]

    if not depth.is_finite() or depth < 0:
        raise ValueError("Invalid native depth")

    # Reconstruct native SNP annotation strings in VCF record order.
    reconstructed = "; ".join(
        r["annotation"] for r in records
    )

    if depth < 5:
        expected = ""

        if native:
            status = "reported_below_5_review"
        else:
            status = "suppressed_below_5x"

    else:
        expected = reconstructed

        if native:
            status = "reported"
        elif records:
            status = "unexpectedly_absent"
        else:
            status = "no_VCF_records"

    if native:
        result["RGI_native_SNP_annotation_count"] = (
            len(native.split("; "))
        )
    elif depth >= 5 and not records:
        result["RGI_native_SNP_annotation_count"] = 0

    result["RGI_SNP_reporting_status"] = status

    result["RGI_VCF_annotation_correspondence_status"] = (
        "agrees" if native == expected else "different"
    )

    return result


# Connect KMA consensus positions to native VCF evidence.

POSITION_FIELDS = [
    "KMA_alignment_template_length_bp",
    "KMA_alignment_query_length_bp",
    "KMA_alignment_reference_length_correspondence",
    "KMA_alignment_consensus_correspondence",
    "KMA_lowercase_inserted_count",
    "KMA_lowercase_VCF_matched_count",
    "KMA_lowercase_VCF_unmatched_count",
    "KMA_lowercase_VCF_nonunique_count",
    "KMA_lowercase_FT_PASS_count",
    "KMA_lowercase_FT_LowQual_count",
    "KMA_lowercase_FT_other_count",
    "KMA_uppercase_inserted_count",
    "KMA_uppercase_VCF_matched_count",
    "KMA_uppercase_VCF_unmatched_count",
    "KMA_uppercase_VCF_nonunique_count",
    "KMA_N_inserted_count",
    "KMA_N_VCF_matched_count",
    "KMA_N_VCF_unmatched_count",
    "KMA_N_VCF_nonunique_count",
    "KMA_lowercase_support_P_only_count",
    "KMA_lowercase_support_majority_only_count",
    "KMA_lowercase_support_both_count",
    "KMA_lowercase_support_neither_count",
    "KMA_lowercase_support_unavailable_count",
    "KMA_case_rule_evaluated_count",
    "KMA_case_rule_disagreement_count",
    "KMA_case_rule_unavailable_count",
    "KMA_positional_correspondence_status",
]


def read_kma_alignment(path):
    """Read paired template and query alignment blocks by reference."""
    index = {}
    reference = None
    pending = None

    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith("#"):
                if pending is not None:
                    raise ValueError("Incomplete alignment block")

                reference = line[1:].strip()

                if not reference or reference in index:
                    raise ValueError("Invalid alignment identifier")

                index[reference] = [[], []]

            elif line.startswith("template:"):
                if reference is None or pending is not None:
                    raise ValueError("Unexpected template line")

                pending = "".join(
                    line.split(":", 1)[1].split()
                )

            elif line.startswith("query:"):
                if reference is None or pending is None:
                    raise ValueError("Unexpected query line")

                query = "".join(
                    line.split(":", 1)[1].split()
                )

                if len(query) != len(pending):
                    raise ValueError("Alignment block length mismatch")

                index[reference][0].append(pending)
                index[reference][1].append(query)
                pending = None

    if pending is not None:
        raise ValueError("Incomplete final alignment block")

    result = {}

    for reference, (templates, queries) in index.items():
        if not templates:
            raise ValueError("Empty reference alignment")

        result[reference] = (
            "".join(templates),
            "".join(queries)
        )

    return result


def support_characteristics(record):
    """Return native FT and majority-support decisions, or None when not assessable."""
    try:
        dp = int(record["info"]["DP"])
        ad = int(record["info"]["AD"])
        p = Decimal(record["sample"]["P"])
    except (KeyError, ValueError, InvalidOperation):
        return None

    if (
        dp <= 0 or ad < 0 or ad > dp
        or not p.is_finite()
        or not 0 <= p <= 1
    ):
        return None

    # The support check assumes KMA bcd=1 and support=0.
    # Use native FT rather than the rounded P value for eligible records.
    ft = record.get("FT")
    if record.get("FILTER") != "." or ft not in (
        "PASS", "LowQual"
    ):
        return None

    return ft == "LowQual", 2 * ad <= dp


def positional_metadata(row, sequence, alignment, records, measurements):
    """Match consensus bases to VCF positions and preserve unavailable or nonunique support evidence."""
    result = dict.fromkeys(POSITION_FIELDS, "")

    template, query = alignment

    reference = row["Reference Sequence"]

    if any(r["reference"] != reference for r in records):
        raise ValueError("Incorrect VCF reference")

    template_length, ungapped_query, _ = measurements
    query_length = len(ungapped_query)

    length_agrees = (
        template_length == int(row["Reference Length"])
    )

    sequence_agrees = (
        ungapped_query == sequence
    )

    result.update({
        "KMA_alignment_template_length_bp": template_length,
        "KMA_alignment_query_length_bp": query_length,
        "KMA_alignment_reference_length_correspondence":
            "agrees" if length_agrees else "different",
        "KMA_alignment_consensus_correspondence":
            "exact" if sequence_agrees else "different",
    })

    if not length_agrees or not sequence_agrees:
        result["KMA_positional_correspondence_status"] = (
            "alignment_correspondence_review"
        )
        return result

    counts = Counter()
    lookup = {}

    for record in records:
        key = (
            record["position"],
            record["ref"].upper(),
            record["alt"]
        )

        lookup.setdefault(key, []).append(record)

        if (
            len(record["ref"]) == 1
            and record["ref"].upper() in "ACGT"
            and len(record["alt"]) == 1
            and record["alt"].upper() in "ACGT"
        ):
            support = support_characteristics(record)

            if support is None:
                counts["case_rule_unavailable"] += 1
            else:
                counts["case_rule_evaluated"] += 1

                predicted_lowercase = any(support)
                observed_lowercase = record["alt"].islower()

                if predicted_lowercase != observed_lowercase:
                    counts["case_rule_disagreement"] += 1

    # Advance reference coordinates only at nongap template positions.
    reference_position = 0

    for ref_base, query_base in zip(template, query):
        if ref_base != "-":
            reference_position += 1

        if query_base in "acgt":
            group = "lowercase"
        elif query_base in "ACGT":
            group = "uppercase"
        elif query_base in "Nn":
            group = "N"
        else:
            continue

        if ref_base == "-":
            counts[group + "_inserted"] += 1
            continue


        matches = lookup.get(
            (
                reference_position,
                ref_base.upper(),
                query_base
            ),
            []
        )

        if len(matches) != 1:
            status = "unmatched" if not matches else "nonunique"
            counts[group + "_VCF_" + status] += 1

            if group == "lowercase":
                counts["lowercase_support_unavailable"] += 1

            continue

        record = matches[0]
        counts[group + "_VCF_matched"] += 1

        if group != "lowercase":
            continue

        ft = record["FT"]

        if ft not in ("PASS", "LowQual"):
            ft = "other"

        counts["lowercase_FT_" + ft] += 1

        support = support_characteristics(record)

        if support is None:
            category = "unavailable"
        elif all(support):
            category = "both"
        elif support[0]:
            category = "P_only"
        elif support[1]:
            category = "majority_only"
        else:
            category = "neither"

        counts["lowercase_support_" + category] += 1

    for field in POSITION_FIELDS[4:-1]:
        key = field.removeprefix("KMA_").removesuffix("_count")
        result[field] = counts[key]

    issues = (
        counts["lowercase_VCF_unmatched"]
        + counts["lowercase_VCF_nonunique"]
        + counts["uppercase_VCF_nonunique"]
        + counts["N_VCF_unmatched"]
        + counts["N_VCF_nonunique"]
    )

    result["KMA_positional_correspondence_status"] = (
        "review" if issues else "agrees"
    )

    return result
