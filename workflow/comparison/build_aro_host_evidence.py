"""Summarize assembly-associated Kraken2 and BLAST evidence by ARO without assigning definitive hosts."""

from collections import Counter, defaultdict
from decimal import Decimal

RELATIONSHIPS = (
    "same_taxid",
    "ancestor",
    "descendant",
    "different_branches",
    "correspondence_unavailable",
    "reference_taxid_unavailable",
)

METRICS = (
    "Kraken2_hit_pct_nonambiguous",
    "Kraken2_clade_pct_nonambiguous",
)

FIELDS = [
    "Sample_tag",
    "ARO",
    "Assembly_detection_count",
    "Associated_scaffold_count",
    "Associated_scaffolds",
    "Kraken2_classified_scaffold_count",
    "Kraken2_unclassified_scaffold_count",
    "Kraken2_other_status_scaffold_count",
    "Kraken2_assigned_taxids",
    "Kraken2_assignments",
]

for metric in METRICS:
    FIELDS.extend([
        metric + "_available_scaffolds",
        metric + "_min",
        metric + "_max",
    ])

FIELDS.extend([
    "BLAST_unassessed_detection_count",
    "Full_overlap_detection_count",
    "Partial_overlap_detection_count",
    "No_overlap_detection_count",
    "Primary_BLAST_distinct_accession_count",
    "Primary_BLAST_reference_accessions",
    "Primary_BLAST_distinct_taxid_count",
    "Primary_BLAST_reference_taxids",
    "Primary_BLAST_reference_taxa",
])

FIELDS.extend(
    "Primary_BLAST_" + name + "_association_count"
    for name in RELATIONSHIPS
)

FIELDS.append("Host_evidence_status")

def split_ids(value):
    """Parse nonempty semicolon-separated identifiers into a set."""
    return {
        item.strip()
        for item in value.split(";")
        if item.strip()
    }

def joined(values):
    """Serialize unique values in sorted order."""
    return "; ".join(sorted(set(values)))

def unique_index(rows, field, tag):
    """Index nonempty unique identifiers and verify sample correspondence."""
    result = {}

    for row in rows:
        key = row[field]

        if not key or key in result:
            raise ValueError(f"Invalid or duplicate {field}: {key}")

        if row["Sample_tag"] != tag:
            raise ValueError(f"Sample mismatch: {key}")

        result[key] = row

    return result

def summarize(tag, links, summaries, scaffolds, blast):

    """Summarize scaffold and detection-level taxonomy evidence, distinguishing unassessed and reads-only groups."""
    link_index = unique_index(links, "Detection_ID", tag)
    summary_index = unique_index(summaries, "Detection_ID", tag)
    scaffold_index = unique_index(scaffolds, "Scaffold_ID", tag)

    assembly = {
        key: row
        for key, row in link_index.items()
        if row["Method"] in ("StarAMR", "RGI_contig")
    }

    if set(assembly) != set(summary_index):
        raise ValueError("Taxonomy/detection linkage mismatch")

    for key, link in assembly.items():
        evidence = summary_index[key]

        if evidence["Scaffold_ID"] != link["Scaffold_ID"]:
            raise ValueError(f"Scaffold mismatch: {key}")

        if link["Scaffold_ID"] not in scaffold_index:
            raise ValueError(f"Missing scaffold evidence: {key}")

        expected_kind = (
            "staramr_detection"
            if link["Method"] == "StarAMR"
            else "rgi_aligned_query"
        )

        if evidence["Scaffold_BLAST_assessment_status"] == "assessed":
            if evidence["Primary_interval_kind"] != expected_kind:
                raise ValueError(f"Primary interval mismatch: {key}")

    taxon_names = defaultdict(set)

    for row in blast:
        if row["Sample_tag"] != tag:
            raise ValueError("BLAST sample mismatch")

        taxid = row["BLAST_reference_taxid"].strip()
        name = row["BLAST_reference_scientific_name"].strip()
        rank = row["BLAST_reference_taxonomic_rank"].strip()

        if taxid and name:
            taxon_names[taxid].add((name, rank))

    groups = defaultdict(list)

    for row in links:
        if row["ARO"]:
            groups[row["ARO"]].append(row)

    output = []

    for aro, rows in sorted(groups.items()):

        local_assembly = [
            row for row in rows
            if row["Method"] in ("StarAMR", "RGI_contig")
        ]

        # Count each scaffold once per ARO, even when it carries multiple detections.
        scaffold_ids = {
            row["Scaffold_ID"] for row in local_assembly
        }

        local_scaffolds = [
            scaffold_index[key] for key in sorted(scaffold_ids)
        ]

        result = {field: "" for field in FIELDS}

        result.update({
            "Sample_tag": tag,
            "ARO": aro,
            "Assembly_detection_count": len(local_assembly),
            "Associated_scaffold_count": len(scaffold_ids),
            "Associated_scaffolds": joined(scaffold_ids),
        })

        if not local_assembly:
            result["Host_evidence_status"] = (
                "not_applicable_reads_only"
            )
            output.append(result)
            continue

        kraken = Counter(
            row["Kraken2_status"] for row in local_scaffolds
        )

        result.update({
            "Kraken2_classified_scaffold_count": kraken["C"],
            "Kraken2_unclassified_scaffold_count": kraken["U"],
            "Kraken2_other_status_scaffold_count": (
                len(local_scaffolds) - kraken["C"] - kraken["U"]
            ),
        })

        assigned_ids = set()
        assignments = set()

        for row in local_scaffolds:
            if row["Kraken2_status"] != "C":
                continue

            taxid = row["Kraken2_taxid"]
            name = row["Kraken2_scientific_name"]
            rank = row["Kraken2_rank"]

            if taxid:
                assigned_ids.add(taxid)

            assignments.add(
                f"{taxid or '?'} | {name or 'unavailable'}"
                f" ({rank or 'rank unavailable'})"
            )

        result["Kraken2_assigned_taxids"] = joined(assigned_ids)
        result["Kraken2_assignments"] = joined(assignments)

        for metric in METRICS:

            values = [
                Decimal(row[metric])
                for row in local_scaffolds
                if row[metric].strip()
            ]

            if any(not v.is_finite() or not 0 <= v <= 100
                   for v in values):
                raise ValueError(f"Invalid percentage: {metric}")

            result[metric + "_available_scaffolds"] = len(values)
            result[metric + "_min"] = min(values) if values else ""
            result[metric + "_max"] = max(values) if values else ""

        statuses = Counter()
        relationships = Counter()
        relationship_available = Counter()

        accessions = set()
        taxids = set()

        for link in local_assembly:

            row = summary_index[link["Detection_ID"]]

            if row["Scaffold_BLAST_assessment_status"] != "assessed":
                statuses["unassessed"] += 1
                continue

            prefix = (
                "Detection_interval"
                if link["Method"] == "StarAMR"
                else "RGI_aligned_query"
            )

            status = row[prefix + "_summary_status"]

            if status not in (
                "full_single_alignment",
                "partial_overlap",
                "no_overlap",
            ):
                raise ValueError(f"Unexpected interval status: {status}")

            statuses[status] += 1

            accessions.update(
                split_ids(row["Primary_BLAST_reference_accessions"])
            )

            taxids.update(
                split_ids(row["Primary_BLAST_reference_taxids"])
            )

            for name in RELATIONSHIPS:
                field = "Primary_BLAST_" + name + "_hit_count"
                value = row[field].strip()

                if value:
                    n = int(value)
                    if n < 0:
                        raise ValueError(f"Invalid count: {field}")

                    relationships[name] += n
                    relationship_available[name] += 1

        full = statuses["full_single_alignment"]
        partial = statuses["partial_overlap"]
        none = statuses["no_overlap"]
        unassessed = statuses["unassessed"]
        assessed = full + partial + none

        result.update({
            "BLAST_unassessed_detection_count": unassessed,
            "Full_overlap_detection_count": full if assessed else "",
            "Partial_overlap_detection_count": partial if assessed else "",
            "No_overlap_detection_count": none if assessed else "",
        })

        if assessed:
            taxa = []

            for taxid in sorted(taxids):

                names = sorted(taxon_names[taxid])

                if names:
                    taxa.extend(
                        f"{taxid} | {name} ({rank or 'rank unavailable'})"
                        for name, rank in names
                    )
                else:
                    taxa.append(f"{taxid} | name unavailable")

            result.update({
                "Primary_BLAST_distinct_accession_count": len(accessions),
                "Primary_BLAST_reference_accessions": joined(accessions),
                "Primary_BLAST_distinct_taxid_count": len(taxids),
                "Primary_BLAST_reference_taxids": joined(taxids),
                "Primary_BLAST_reference_taxa": joined(taxa),
            })

            for name in RELATIONSHIPS:

                # Report association totals only when every assessed detection supplies a count.
                if relationship_available[name] == assessed:
                    result[
                        "Primary_BLAST_" + name + "_association_count"
                    ] = relationships[name]

        if unassessed:
            status = "assessment_incomplete"
        elif full == len(local_assembly):
            status = "all_detections_full_overlap"
        elif full:
            status = "some_detections_full_overlap"
        elif partial:
            status = "partial_overlap_without_full"
        else:
            status = "no_detection_overlap"

        result["Host_evidence_status"] = status

        output.append(result)

    return output
