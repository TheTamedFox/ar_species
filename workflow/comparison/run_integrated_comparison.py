"""Build per-sample integrated ARO evidence and serialize eight TSV tables; retain individual detections and existing integrity checks without new thresholds."""

import csv
from collections import Counter, defaultdict
import build_aro_genomic_evidence as genomic
import build_aro_host_evidence as host
import build_aro_ontology_summary as annotation
import argparse
import json
from pathlib import Path


# ARO grouping and detection links.
METHODS = ("StarAMR", "RGI_contig", "RGI_reads")

COMPARISON_FIELDS = [
    "Sample_tag", "ARO", "Preferred_name", "Name_source",
    "Original_ARO_name", "Updated_CARD_ARO_name",
    "StarAMR_count", "RGI_contig_count", "RGI_reads_count",
    "Total_detections", "Method_count", "Agreement_pattern",
    "Associated_scaffold_count",
]

LINK_FIELDS = [
    "Sample_tag", "Detection_ID", "ARO", "Method",
    "Normalization_status",
    "Scaffold_ID",
]

def read_table(path):
    """Read a TSV with required detection identity fields (standalone helper)."""
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Sample_tag", "Detection_ID", "ARO"}
        if not required <= set(reader.fieldnames or []):
            raise ValueError(f"Missing required fields: {path}")
        return list(reader)

def build_aro_groups(tag, inputs, ontology):
    """Group mapped detections by ARO; retain unmapped records and verify ontology detection correspondence."""
    if set(inputs) != set(METHODS):
        raise ValueError("Unexpected method inventory")

    if ontology["sample_tag"] != tag:
        raise ValueError("Ontology sample mismatch")

    groups = defaultdict(list)
    links = []
    unmapped = []
    seen = set()

    for method in METHODS:
        for row in inputs[method]:
            identifier = row["Detection_ID"]
            aro = row["ARO"].strip()

            if row["Sample_tag"] != tag:
                raise ValueError("Detection sample mismatch")

            if not identifier or identifier in seen:
                raise ValueError(f"Invalid detection ID: {identifier}")

            seen.add(identifier)

            scaffold = (
                row.get("source_Contig", "").strip()
                if method != "RGI_reads" else ""
            )

            link = {
                "Sample_tag": tag,
                "Detection_ID": identifier,
                "ARO": aro,
                "Method": method,
                # Method already identifies the ARO assignment route.
                # Preserve normalization outcome independently.
                "Normalization_status": (
                    row.get("source_Normalization_status", "")
                    or "not_recorded"
                    if method == "StarAMR"
                    else "not_applicable_native_ARO"
                ),
                "Scaffold_ID": scaffold,
            }

            # Check known StarAMR normalization outcomes before
            # allowing detections into standardized ARO groups.
            # These are integrity checks, not detection filters.
            if method == "StarAMR":
                status = link["Normalization_status"]

                if status in (
                    "argnorm_mapped",
                    "argnorm_mapping_recovered",
                ) and not aro:
                    raise ValueError(
                        f"Successful normalization without ARO: {identifier}"
                    )

                if status == "argnorm_not_normalized" and aro:
                    raise ValueError(
                        f"Failed normalization with populated ARO: {identifier}"
                    )

            links.append(link)

            if aro:
                groups[aro].append(link)
            else:
                unmapped.append(link)

    profiles = ontology["profiles"]

    if set(groups) != set(profiles):
        raise ValueError("ARO profile inventory mismatch")

    if ontology["total_detections"] != len(links):
        raise ValueError("Detection count mismatch")

    if Counter(r["Detection_ID"] for r in unmapped) != Counter(
        ontology["unmapped_detection_ids"]
    ):
        raise ValueError("Unmapped detection mismatch")

    comparison = []

    for aro in sorted(groups):
        rows = groups[aro]
        profile = profiles[aro]

        if Counter(r["Detection_ID"] for r in rows) != Counter(
            profile["detection_ids"]
        ):
            raise ValueError(f"Detection linkage mismatch: {aro}")

        annotations = profile["existing_annotations"]
        original = annotations.get("source_Original_ARO_name", "")
        updated = annotations.get("source_Updated_CARD_ARO_name", "")

        counts = Counter(r["Method"] for r in rows)
        methods = [m for m in METHODS if counts[m]]

        scaffolds = {
            r["Scaffold_ID"] for r in rows if r["Scaffold_ID"]
        }

        comparison.append({
            "Sample_tag": tag,
            "ARO": aro,
            "Preferred_name": updated or original,
            "Name_source": (
                "Updated_CARD" if updated else
                "Original" if original else "unavailable"
            ),
            "Original_ARO_name": original,
            "Updated_CARD_ARO_name": updated,
            "StarAMR_count": counts["StarAMR"],
            "RGI_contig_count": counts["RGI_contig"],
            "RGI_reads_count": counts["RGI_reads"],
            "Total_detections": len(rows),
            "Method_count": len(methods),
            "Agreement_pattern": " + ".join(methods),
            "Associated_scaffold_count": len(scaffolds),
        })

    return comparison, links, unmapped

def write_table(path, fields, rows):
    """Write TSV records and headers to a new file without overwriting."""
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields,
            delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


# Native RGI contig categories.
CATEGORICAL_FIELDS = [
    "Sample_tag",
    "ARO",
    "RGI_contig_count",
    "Perfect_count",
    "Strict_count",
    "Other_category_count",
    "Missing_category_count",
    "Model_type",
]

def summarize_categories(tag, rows, links):

    """Count native RGI contig categories by ARO and check consistent CARD model identity."""
    expected = {}

    for link in links:
        if link["Method"] != "RGI_contig":
            continue

        identifier = link["Detection_ID"]

        if identifier in expected or link["Sample_tag"] != tag:
            raise ValueError("Invalid detection linkage")

        expected[identifier] = link["ARO"]

    observed = {}
    groups = defaultdict(list)

    for row in rows:
        identifier = row["Detection_ID"]
        aro = row["ARO"].strip()

        if identifier in observed or row["Sample_tag"] != tag:
            raise ValueError("Invalid detection evidence")

        observed[identifier] = aro

        category = row["source_Cut_Off"].strip()
        model = row["source_Model_type"].strip()

        if aro:
            groups[aro].append((category, model, row["source_Model_ID"].strip()))

    if observed != expected:
        raise ValueError("Detection linkage mismatch")

    output = []

    for aro, entries in sorted(groups.items()):


        categories = Counter(c for c, m, i in entries)
        model_types = {m for c, m, i in entries}
        model_ids = {i for c, m, i in entries}

        if len(model_types) != 1 or len(model_ids) != 1:
            raise ValueError(f"Inconsistent CARD model: {tag} {aro}")

        model_type = next(iter(model_types))

        other = sum(
            n for c, n in categories.items()
            if c not in ("Perfect", "Strict", "")
        )

        output.append({
            "Sample_tag": tag,
            "ARO": aro,
            "RGI_contig_count": len(entries),
            "Perfect_count": categories["Perfect"],
            "Strict_count": categories["Strict"],
            "Other_category_count": other,
            "Missing_category_count": categories[""],
            "Model_type": model_type,
        })

    return output


# Integrated ARO summaries.
OFFICIAL_FIELDS = [
    "Official_gene_families",
    "Official_drug_classes",
    "Official_resistance_mechanisms",
    "Classification_set_comparison",
    "Ontology_annotation_comparison",
]

CATEGORY_FIELDS = [
    "Perfect_count",
    "Strict_count",
    "Other_category_count",
    "Missing_category_count",
]

GENOMIC_FIELDS = [
    "Exact_ARO_pair_count",
    "Exact_ARO_same_strand_aligned_overlap_pair_count",
    "Different_ARO_overlapping_pair_count",
]

HOST_FIELDS = [
    "Host_evidence_status",
    "Kraken2_assignments",
    "Kraken2_hit_pct_nonambiguous_min",
    "Kraken2_hit_pct_nonambiguous_max",
    "Primary_BLAST_reference_taxa",
    "Full_overlap_detection_count",
    "Partial_overlap_detection_count",
    "No_overlap_detection_count",
]

MAIN_FIELDS = (
    COMPARISON_FIELDS[:6]
    + OFFICIAL_FIELDS
    + COMPARISON_FIELDS[6:]
    + CATEGORY_FIELDS
    + GENOMIC_FIELDS
    + HOST_FIELDS
)

def index(rows, fields):
    """Index summary rows by the requested unique composite key."""
    result = {}

    for row in rows:
        key = tuple(row[f] for f in fields)

        if key in result:
            raise ValueError(f"Duplicate summary key: {key}")

        result[key] = row

    return result


# Measurement inventory retained for integrity QC only.
MEASUREMENT_FIELDS = {'StarAMR': ('source_%Identity',
             'source_%Overlap',
             'Coordinate_interval_length_bp',
             'Scaffold_kmer_coverage'),
 'RGI_contig': ('source_Best_Identities',
                'source_Best_Hit_Bitscore',
                'source_Pass_Bitscore',
                'RGI_bitscore_ratio',
                'source_Percentage Length of Reference Sequence',
                'Reference_alignment_coverage_pct',
                'Query_alignment_coverage_pct',
                'Coordinate_interval_length_bp',
                'Scaffold_kmer_coverage'),
 'RGI_reads': ('source_All Mapped Reads',
               'source_Average Percent Coverage',
               'source_Average MAPQ (Completely Mapped Reads)',
               'Reads_KMA_depth',
               'Reads_histogram_mean_depth',
               'Reads_breadth_10x_pct')}

def read_evidence(path, method):
    """Load individual analytical evidence with required-field checks.

    Preserve native values and units. Required columns remain checked
    even when the file contains no detections.
    """
    import csv

    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=chr(9))
        required = set(MEASUREMENT_FIELDS[method]) | {
            "Sample_tag", "Detection_ID", "ARO"
        }

        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing fields {missing}")

        return list(reader)


def check_evidence_links(tag, evidence, links):
    """Check individual evidence without computing ARO statistics.

    Preserve detection inventory, method, sample and assigned ARO
    correspondence. For mapped detections, retain the previous
    numerical parsing and finite-value safeguards.

    Blank measurements remain permissible. A trailing percentage
    symbol is accepted as before. No biological range, detection
    threshold or exclusion rule is introduced.
    """
    from decimal import Decimal, InvalidOperation

    expected = {}

    for link in links:
        identifier = link["Detection_ID"]
        if identifier in expected or link["Sample_tag"] != tag:
            raise ValueError("Invalid detection linkage")

        expected[identifier] = (link["Method"], link["ARO"])

    if set(evidence) != set(MEASUREMENT_FIELDS):
        raise ValueError("Unexpected method inventory")

    observed = {}

    for method, rows in evidence.items():
        for row in rows:
            identifier = row["Detection_ID"]
            aro = row["ARO"].strip()

            if identifier in observed or row["Sample_tag"] != tag:
                raise ValueError("Invalid evidence identifier")

            observed[identifier] = (method, aro)

    if observed != expected:
        raise ValueError("Evidence/link correspondence mismatch")

    # The historical numerical producer checked values for mapped
    # detections only. Preserve that scope rather than introducing
    # a new rejection rule for unmapped observations.
    for method, rows in evidence.items():
        for row in rows:
            if not row["ARO"].strip():
                continue

            for field in MEASUREMENT_FIELDS[method]:
                if field not in row:
                    raise ValueError(f"Missing measurement field: {field}")

                raw = row[field].strip()
                if not raw:
                    continue

                try:
                    value = Decimal(raw.removesuffix("%"))
                except InvalidOperation as exc:
                    raise ValueError(
                        f"Invalid measurement: {row['Detection_ID']}, {field}"
                    ) from exc

                if not value.is_finite():
                    raise ValueError(
                        f"Nonfinite measurement: {row['Detection_ID']}, {field}"
                    )


def build_tables(
    tag, common, ontology, evidence,
    taxonomy, scaffolds, blast
):
    """Join existing ARO summaries and verify evidence correspondence to produce eight analytical tables."""
    base, links, unmapped = build_aro_groups(
        tag, common, ontology
    )

    check_evidence_links(tag, evidence, links)

    categories = summarize_categories(
        tag, evidence["RGI_contig"], links
    )

    pairs = genomic.build_pairs(
        tag, evidence["StarAMR"],
        evidence["RGI_contig"], links
    )

    hosts = host.summarize(
        tag, links, taxonomy, scaffolds, blast
    )

    annotations, official = annotation.summarize(
        tag, ontology, links
    )

    category_index = index(categories, ("ARO",))
    host_index = index(hosts, ("ARO",))
    annotation_index = index(annotations, ("ARO",))

    keys = {(r["ARO"],) for r in base}

    if set(host_index) != keys or set(annotation_index) != keys:
        raise ValueError("Incomplete ARO summary linkage")

    expected_categories = {
        (r["ARO"],) for r in base if r["RGI_contig_count"]
    }

    if set(category_index) != expected_categories:
        raise ValueError("Categorical summary mismatch")

    genomic_counts = defaultdict(Counter)

    for pair in pairs:

        sa = pair["StarAMR_ARO"]
        ra = pair["RGI_ARO"]

        if pair["ARO_correspondence"] == "exact":
            genomic_counts[sa]["Exact_ARO_pair_count"] += 1

            if (
                pair["Same_scaffold"]
                and pair["Same_strand"] is True
                and pair["Aligned_overlap_bp"] > 0
            ):
                genomic_counts[sa][
                    "Exact_ARO_same_strand_aligned_overlap_pair_count"
                ] += 1

        elif pair["ARO_correspondence"] == "different":
            # Count a different-ARO pair under both of its ARO groups.
            for aro in {sa, ra}:
                genomic_counts[aro][
                    "Different_ARO_overlapping_pair_count"
                ] += 1

    main = []

    for row in base:
        aro = row["ARO"]
        key = (aro,)

        result = dict(row)

        for field in OFFICIAL_FIELDS:
            result[field] = annotation_index[key][field]

        for field in CATEGORY_FIELDS:
            result[field] = category_index.get(key, {}).get(field, "")

        for field in GENOMIC_FIELDS:
            result[field] = genomic_counts[aro][field]

        for field in HOST_FIELDS:
            result[field] = host_index[key][field]

        main.append(result)

    tables = {
        "amr_comparison.tsv": (MAIN_FIELDS, main),
        "aro_categorical_evidence.tsv": (
            CATEGORICAL_FIELDS, categories
        ),
        "aro_genomic_evidence.tsv": (genomic.FIELDS, pairs),
        "aro_host_evidence.tsv": (host.FIELDS, hosts),
        "aro_ontology_summary.tsv": (
            annotation.SUMMARY_FIELDS, annotations
        ),
        "aro_official_classifications.tsv": (
            annotation.CLASSIFICATION_FIELDS, official
        ),
        "detection_links.tsv": (LINK_FIELDS, links),
        "unmapped_detections.tsv": (LINK_FIELDS, unmapped),
    }

    return tables


# Workflow entry point.
def read_tsv(path):
    """Read analytical records without changing native field values."""
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=chr(9))

        if not reader.fieldnames:
            raise ValueError(f"Missing TSV header: {path}")

        rows = list(reader)

        if any(None in row or None in row.values() for row in rows):
            raise ValueError(f"Malformed TSV record: {path}")

        return rows


def main():
    """Load workflow inputs, invoke the integrated producer and write the eight declared TSV outputs."""
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("--tag", required=True)

    # Common-format inputs preserve individual detection identities
    # and assigned AROs, including normalization exceptions.
    for name in (
        "common-staramr",
        "common-contig",
        "common-reads",
        "staramr-evidence",
        "contig-evidence",
        "reads-evidence",
        "ontology",
        "taxonomy",
        "scaffolds",
        "blast",
        "output-dir",
    ):
        parser.add_argument("--" + name, required=True, type=Path)

    args = parser.parse_args()

    common = {
        "StarAMR": read_tsv(args.common_staramr),
        "RGI_contig": read_tsv(args.common_contig),
        "RGI_reads": read_tsv(args.common_reads),
    }

    # The producer's loader checks the required measurement fields.
    # Preserve missing values and all native measurement units.
    evidence = {
        "StarAMR": read_evidence(
            args.staramr_evidence, "StarAMR"
        ),
        "RGI_contig": read_evidence(
            args.contig_evidence, "RGI_contig"
        ),
        "RGI_reads": read_evidence(
            args.reads_evidence, "RGI_reads"
        ),
    }

    ontology = json.loads(
        args.ontology.read_text(encoding="utf-8")
    )

    # Reuse the shared producer, including its detection-link
    # correspondence and finite-measurement integrity checks.
    tables = build_tables(
        args.tag,
        common,
        ontology,
        evidence,
        read_tsv(args.taxonomy),
        read_tsv(args.scaffolds),
        read_tsv(args.blast),
    )

    # Check the expected output inventory before writing anything.
    expected = {
        "amr_comparison.tsv",
        "aro_categorical_evidence.tsv",
        "aro_genomic_evidence.tsv",
        "aro_host_evidence.tsv",
        "aro_ontology_summary.tsv",
        "aro_official_classifications.tsv",
        "detection_links.tsv",
        "unmapped_detections.tsv",
    }

    if set(tables) != expected:
        raise ValueError("Unexpected integrated output inventory")

    args.output_dir.mkdir(parents=True, exist_ok=True)

    # Refuse to overwrite existing files during standalone use.
    # Snakemake manages removal of outdated declared outputs.
    for filename in tables:
        path = args.output_dir / filename
        if path.exists():
            raise FileExistsError(path)

    # Empty tables retain headers. Blank measurements remain blank.
    for filename, (fields, rows) in tables.items():
        path = args.output_dir / filename

        with path.open("x", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=fields,
                delimiter=chr(9),
                lineterminator=chr(10),
            )
            writer.writeheader()
            writer.writerows(rows)

        print(f"{filename}: {len(rows)} rows")

    print(f"PASS: Eight integrated tables generated for {args.tag}")


if __name__ == "__main__":
    main()
