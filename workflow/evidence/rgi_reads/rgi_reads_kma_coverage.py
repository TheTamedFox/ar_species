"""Extract native KMA numerical evidence. Calculate positional depth evidence from native RGI histograms."""

import csv
from decimal import Decimal


# Extract native KMA numerical evidence.

NATIVE_FIELDS = {
    "Score": "KMA_score",
    "Expected": "KMA_expected_score",
    "Template_length": "KMA_template_length_bp",
    "Template_Identity": "KMA_template_identity_pct",
    "Template_Coverage": "KMA_template_coverage_pct",
    "Query_Identity": "KMA_query_identity_pct",
    "Query_Coverage": "KMA_query_coverage_pct",
    "Depth": "KMA_depth",
    "q_value": "KMA_q_value",
    "p_value": "KMA_p_value",
}


KMA_FIELDS = list(NATIVE_FIELDS.values()) + [
    "KMA_alignment_identical_bases",
    "KMA_reference_length_correspondence",
    "KMA_depth_correspondence",
    "KMA_alignment_percentage_correspondence",
]


TOLERANCE = Decimal("0.005")
HUNDRED = Decimal(100)


def numeric(value):
    """Parse a finite nonnegative native numerical measurement as Decimal."""
    result = Decimal(str(value))

    if not result.is_finite() or result < 0:
        raise ValueError(f"Invalid numerical value: {value}")

    return result


def read_kma_results(path):
    """Index native KMA result rows after exact schema and reference checks."""
    with open(
        path, encoding="utf-8-sig", newline=""
    ) as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        fields = [
            field.strip().lstrip("#")
            for field in (reader.fieldnames or [])
        ]

        if len(fields) != len(set(fields)):
            raise ValueError("Duplicate KMA columns")

        required = {"Template"} | set(NATIVE_FIELDS)

        if set(fields) != required:
            raise ValueError(
                f"Unexpected KMA schema: {fields}"
            )

        reader.fieldnames = fields

        index = {}

        for row in reader:
            if None in row or None in row.values():
                raise ValueError("Malformed KMA record")

            reference = row["Template"]

            if not reference:
                raise ValueError("Empty KMA reference")

            if reference in index:
                raise ValueError(
                    f"Duplicate KMA reference: {reference}"
                )

            index[reference] = row

    return index


def agrees(calculated, reported):
    """Compare calculated and reported KMA values within the existing rounding tolerance."""
    return abs(calculated - reported) <= TOLERANCE


def alignment_measurements(alignment):
    """Return ungapped template length, ungapped query and canonical identical-base count."""
    template, query = alignment

    if len(template) != len(query):
        raise ValueError("Alignment length mismatch")

    template_length = len(template.replace("-", ""))
    ungapped_query = query.replace("-", "")

    if not template_length or not ungapped_query:
        raise ValueError("Empty ungapped alignment")

    identical = sum(
        a == b and a in "ACGT"
        for a, b in zip(template.upper(), query.upper())
    )

    return template_length, ungapped_query, identical


def kma_metadata(row, record, measurements):
    """Preserve native KMA values and check reconstructed alignment percentages, length and depth."""
    if row["Reference Sequence"] != record["Template"]:
        raise ValueError("Incorrect KMA reference")

    values = {
        field: numeric(record[field])
        for field in NATIVE_FIELDS
    }

    length = values["Template_length"]

    if length <= 0 or length != int(length):
        raise ValueError("Invalid KMA template length")

    if values["p_value"] > 1:
        raise ValueError("Invalid KMA p-value")

    template_length, ungapped_query, identical = measurements
    alignment_length = len(ungapped_query)

    calculated = {
        "Template_Identity": HUNDRED * identical / template_length,
        "Template_Coverage": HUNDRED * alignment_length / template_length,
        "Query_Identity": HUNDRED * identical / alignment_length,
        "Query_Coverage": HUNDRED * template_length / alignment_length,
    }

    status = (
        "agrees_within_rounding"
        if all(
            agrees(value, values[field])
            for field, value in calculated.items()
        )
        else "different"
    )

    # Check native coverage even without histogram evidence.
    numeric(row["Percent Coverage"])

    # Retain native KMA values even when the reconstructed percentages differ.
    result = {
        output: record[native]
        for native, output in NATIVE_FIELDS.items()
    }

    result.update({
        "KMA_alignment_identical_bases":
            identical,
        "KMA_reference_length_correspondence": (
            "agrees"
            if length == numeric(row["Reference Length"])
            else "different"
        ),
        "KMA_depth_correspondence": (
            "agrees"
            if values["Depth"] == numeric(row["Depth"])
            else "different"
        ),
        "KMA_alignment_percentage_correspondence": status,
    })

    return result


# Calculate positional depth evidence from native RGI histograms.

HISTOGRAM_FIELDS = [
    "Histogram_mean_depth",
    "Histogram_median_depth",
    "Histogram_max_depth",
    "Histogram_depth_SD",
    "Histogram_breadth_5x_pct",
    "Histogram_breadth_10x_pct",
    "Histogram_breadth_20x_pct",
    "Histogram_reference_length_correspondence",
    "Histogram_covered_length_correspondence",
    "Histogram_breadth_correspondence",
    "Histogram_status",
]


def read_depth_histograms(path):
    """Read per-reference depth bins and verify complete reference-position counts."""
    index = {}

    with open(path, encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue

            fields = line.rstrip("\r\n").split("\t")

            if len(fields) != 5:
                raise ValueError(
                    f"Malformed histogram row: {number}"
                )

            reference, depth, count, length, fraction = fields

            if reference == "genome":
                continue

            depth = int(depth)
            count = int(count)
            length = int(length)
            fraction = Decimal(fraction)

            if (
                not reference
                or depth < 0
                or count <= 0
                or length <= 0
                or count > length
                or not fraction.is_finite()
                or not 0 <= fraction <= 1
            ):
                raise ValueError(
                    f"Invalid histogram row: {number}"
                )

            entry = index.setdefault(
                reference,
                {"length": length, "bins": {}}
            )

            if entry["length"] != length:
                raise ValueError(
                    f"Inconsistent reference length: {reference}"
                )

            if depth in entry["bins"]:
                raise ValueError(
                    f"Duplicate depth bin: {reference}, {depth}"
                )

            entry["bins"][depth] = count

    for reference, entry in index.items():
        if sum(entry["bins"].values()) != entry["length"]:
            raise ValueError(
                f"Histogram position count mismatch: {reference}"
            )

    return index


def weighted_median(bins, length):
    """Calculate median positional depth using histogram bin frequencies."""
    rank1 = (length + 1) // 2
    rank2 = (length + 2) // 2

    cumulative = 0
    first = None

    for depth, count in sorted(bins.items()):
        cumulative += count

        if first is None and cumulative >= rank1:
            first = depth

        if cumulative >= rank2:
            return Decimal(first + depth) / 2

    raise ValueError("Histogram median not calculable")


def histogram_metadata(row, histogram):
    """Calculate depth distribution and breadth percentages, preserving missing histogram status."""
    result = dict.fromkeys(HISTOGRAM_FIELDS, "")

    if histogram is None:
        result["Histogram_status"] = "missing_reference"
        return result

    length = histogram["length"]
    bins = histogram["bins"]

    if (
        length <= 0
        or any(d < 0 or n <= 0 for d, n in bins.items())
        or sum(bins.values()) != length
    ):
        raise ValueError("Inconsistent histogram counts")

    covered = length - bins.get(0, 0)

    depth_sum = sum(
        depth * count
        for depth, count in bins.items()
    )

    squared_sum = sum(
        depth * depth * count
        for depth, count in bins.items()
    )

    mean = Decimal(depth_sum) / length

    variance = Decimal(
        length * squared_sum - depth_sum ** 2
    ) / (length ** 2)

    sd = variance.sqrt()

    median = weighted_median(bins, length)

    native_depth = Decimal(row["Depth"])
    native_breadth = Decimal(row["Percent Coverage"])

    if (
        not native_depth.is_finite()
        or native_depth < 0
        or not native_breadth.is_finite()
        or native_breadth < 0
    ):
        raise ValueError("Invalid native RGI measurement")

    breadth = Decimal(100 * covered) / length

    result.update({
        "Histogram_mean_depth": format(mean, ".6f"),
        "Histogram_median_depth": format(median, ".1f"),
        "Histogram_max_depth": max(bins),
        "Histogram_depth_SD": format(sd, ".6f"),
        "Histogram_reference_length_correspondence": (
            "agrees"
            if length == int(row["Reference Length"])
            else "different"
        ),
        "Histogram_covered_length_correspondence": (
            "agrees"
            if covered == int(row["Length Coverage (bp)"])
            else "different"
        ),
        "Histogram_breadth_correspondence": (
            "agrees_within_rounding"
            if abs(breadth - native_breadth)
            <= Decimal("0.005")
            else "different"
        ),
        "Histogram_status": "available",
    })

    for threshold in (5, 10, 20):
        positions = sum(
            count
            for depth, count in bins.items()
            if depth >= threshold
        )

        percentage = Decimal(100 * positions) / length

        result[f"Histogram_breadth_{threshold}x_pct"] = (
            format(percentage, ".6f")
        )

    return result
