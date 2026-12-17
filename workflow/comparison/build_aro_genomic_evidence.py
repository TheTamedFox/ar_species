"""Compare StarAMR intervals and RGI contig ORF/aligned-query intervals without equating ARO agreement with physical locus identity."""

from collections import defaultdict
from decimal import Decimal

FIELDS = [
    "Sample_tag",
    "StarAMR_Detection_ID", "RGI_Detection_ID",
    "StarAMR_ARO", "RGI_ARO", "ARO_correspondence",
    "StarAMR_scaffold", "RGI_scaffold",
    "Same_scaffold", "Same_strand",
    "StarAMR_orientation", "RGI_orientation",
    "StarAMR_low_bp", "StarAMR_high_bp",
    "RGI_ORF_low_bp", "RGI_ORF_high_bp",
    "RGI_aligned_low_bp", "RGI_aligned_high_bp",
    "ORF_overlap_bp", "ORF_overlap_StarAMR_pct",
    "ORF_overlap_RGI_pct",
    "Aligned_overlap_bp", "Aligned_overlap_StarAMR_pct",
    "Aligned_overlap_RGI_pct",
    "ORF_interval_relationship",
    "Native_query_interval_agrees",
]

def interval(row, low, high):
    """Read a valid one-based inclusive genomic interval in base pairs."""
    a, b = int(row[low]), int(row[high])

    if not 1 <= a <= b:
        raise ValueError(f"Invalid interval: {row['Detection_ID']}")

    return a, b

def length(x):
    """Return inclusive interval length in base pairs."""
    return x[1] - x[0] + 1

def overlap(a, b):
    """Return inclusive intersection length in base pairs, or zero for disjoint intervals."""
    return max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1)

def percentage(n, denominator):
    """Express overlap relative to its specified interval length to six decimal places."""
    return (
        Decimal(n) * 100 / Decimal(denominator)
    ).quantize(Decimal("0.000001"))

def relationship(a, b):
    """Describe the positional relationship of StarAMR and RGI intervals."""
    if a == b:
        return "identical"
    if not overlap(a, b):
        return "disjoint"
    if a[0] <= b[0] and a[1] >= b[1]:
        return "RGI_within_StarAMR"
    if b[0] <= a[0] and b[1] >= a[1]:
        return "StarAMR_within_RGI"
    return "partial_overlap"

def build_pairs(tag, star, contig, links):

    """Retain exact ARO pairs or same-scaffold overlapping pairs with separate ORF and aligned-query measurements."""
    expected = {}

    for row in links:
        if row["Method"] not in ("StarAMR", "RGI_contig"):
            continue

        key = row["Detection_ID"]

        if key in expected or row["Sample_tag"] != tag:
            raise ValueError("Invalid detection linkage")

        expected[key] = (
            row["Method"], row["ARO"], row["Scaffold_ID"]
        )

    observed = {}
    coordinates = {}
    by_aro = defaultdict(list)
    by_scaffold = defaultdict(list)

    for method, rows in (
        ("StarAMR", star), ("RGI_contig", contig)
    ):
        for row in rows:
            key = row["Detection_ID"]
            aro = row["ARO"].strip()
            scaffold = row["Scaffold_ID"]

            if key in observed or row["Sample_tag"] != tag:
                raise ValueError("Invalid evidence identifier")

            if not scaffold:
                raise ValueError(f"Missing scaffold: {key}")

            observed[key] = (method, aro, scaffold)

            region = interval(
                row, "Coordinate_low", "Coordinate_high"
            )

            aligned = None

            if method == "RGI_contig":

                aligned = interval(
                    row,
                    "Physical_alignment_low_bp",
                    "Physical_alignment_high_bp"
                )

                if not (
                    region[0] <= aligned[0]
                    <= aligned[1] <= region[1]
                ):
                    raise ValueError(
                        f"Alignment outside ORF: {key}"
                    )

                if aro:
                    by_aro[aro].append(row)

                by_scaffold[scaffold].append(row)

            coordinates[key] = (region, aligned)

    if observed != expected:
        raise ValueError("Evidence/link correspondence mismatch")

    output = []

    for s in star:
        sid = s["Detection_ID"]
        sa = s["ARO"].strip()
        ss = s["Scaffold_ID"]

        s_interval, _ = coordinates[sid]

        candidates = {
            r["Detection_ID"]: r
            for r in by_scaffold[ss]
        }

        if sa:
            candidates.update({
                r["Detection_ID"]: r
                for r in by_aro[sa]
            })

        for rid, r in sorted(candidates.items()):

            ra = r["ARO"].strip()
            rs = r["Scaffold_ID"]

            r_interval, aligned = coordinates[rid]

            same_scaffold = ss == rs

            same_aro = bool(sa and ra and sa == ra)

            # Intervals on different scaffolds are not comparable, rather than disjoint.
            n = overlap(s_interval, r_interval) if same_scaffold else ""

            if not same_aro and not (
                same_scaffold and n > 0
            ):
                continue

            m = overlap(s_interval, aligned) if same_scaffold else ""

            so = s["Coordinate_orientation"]
            ro = r["Coordinate_orientation"]

            same_strand = (
                so == ro
                if same_scaffold
                and so in ("forward", "reverse")
                and ro in ("forward", "reverse")
                else ""
            )

            output.append({
                "Sample_tag": tag,
                "StarAMR_Detection_ID": sid,
                "RGI_Detection_ID": rid,
                "StarAMR_ARO": sa,
                "RGI_ARO": ra,
                "ARO_correspondence": (
                    "exact" if same_aro else
                    "different" if sa and ra else
                    "unavailable"
                ),
                "StarAMR_scaffold": ss,
                "RGI_scaffold": rs,
                "Same_scaffold": same_scaffold,
                "Same_strand": same_strand,
                "StarAMR_orientation": so,
                "RGI_orientation": ro,
                "StarAMR_low_bp": s_interval[0],
                "StarAMR_high_bp": s_interval[1],
                "RGI_ORF_low_bp": r_interval[0],
                "RGI_ORF_high_bp": r_interval[1],
                "RGI_aligned_low_bp": aligned[0],
                "RGI_aligned_high_bp": aligned[1],
                "ORF_overlap_bp": n,
                "ORF_overlap_StarAMR_pct": percentage(
                    n, length(s_interval)
                ) if same_scaffold else "",
                "ORF_overlap_RGI_pct": percentage(
                    n, length(r_interval)
                ) if same_scaffold else "",
                "Aligned_overlap_bp": m,
                "Aligned_overlap_StarAMR_pct": percentage(
                    m, length(s_interval)
                ) if same_scaffold else "",
                "Aligned_overlap_RGI_pct": percentage(
                    m, length(aligned)
                ) if same_scaffold else "",
                "ORF_interval_relationship": relationship(
                    s_interval, r_interval
                ) if same_scaffold else "different_scaffolds",
                "Native_query_interval_agrees": r[
                    "Native_query_interval_agrees"
                ],
            })

    return output
