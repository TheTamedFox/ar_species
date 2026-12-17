#!/usr/bin/env python3
# Collect scaffold-level Kraken2 and BLAST results.
# Preserve each StarAMR/RGI detection as an independent record.
# Join taxonomy using the original MetaSPAdes scaffold identifier.
# Preserve BLAST hit order and all alignment fields without sorting.
# Taxonomic classifications and reference alignments do not establish AMR gene host identity.
# Run without Python optimization because correspondence checks use assertions.

"""Join scaffold-level taxonomy to individual AMR detections."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from Bio import SeqIO

BLAST_FIELDS = [
    "qseqid", "sseqid", "stitle", "pident", "length",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore",
]

ADDED_FIELDS = [
    "Taxonomy_analysis_status",
    "Kraken2_status",
    "Kraken2_taxid",
    "Kraken2_scientific_name",
    "Kraken2_rank",
    "Kraken2_lineage",
    "BLAST_status",
    "BLAST_hit_count",
    "BLAST_first_subject",
    "BLAST_first_title",
    "BLAST_first_evalue",
    "BLAST_first_bitscore",
]



# Build scientific-name and lineage lookups from the Kraken2 database.
# Use only NCBI "scientific name" entries, never synonyms or common names.
# Intermediate unranked taxa must not truncate the parent lineage.
def load_scientific_taxonomy(taxonomy_dir, assigned_taxids):

    """Build strict scientific-name and display-lineage records for classified taxids."""
    if not assigned_taxids:
        return {}

    nodes_file = taxonomy_dir / "nodes.dmp"
    names_file = taxonomy_dir / "names.dmp"

    parents = {}
    ranks = {}

    with nodes_file.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t|\t")

            if len(fields) < 3:
                continue

            taxid = fields[0].strip()
            parents[taxid] = fields[1].strip()
            # Remove the trailing NCBI field delimiter as well as whitespace.
            ranks[taxid] = fields[2].strip().rstrip("|").strip()

    # Find the complete ancestor path for each classified taxon.
    paths = {}
    needed_names = set()

    for taxid in assigned_taxids:
        lineage_ids = []
        seen = set()
        current = taxid

        while current != "1":
            if current in seen:
                raise ValueError(f"Taxonomy cycle: {taxid}")

            if current not in parents:
                raise ValueError(
                    f"Missing taxonomy node: {current}"
                )

            seen.add(current)
            lineage_ids.append(current)
            needed_names.add(current)

            current = parents[current]

        paths[taxid] = list(reversed(lineage_ids))

    if "1" in assigned_taxids:
        needed_names.add("1")

    # Read scientific names only for relevant ancestors.
    scientific_names = {}

    with names_file.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t|\t")

            if len(fields) < 4:
                continue

            taxid = fields[0].strip()

            if taxid not in needed_names:
                continue

            name_class = fields[3].strip().rstrip("|").strip()

            if name_class == "scientific name":
                name = fields[1].strip()

                if (
                    taxid in scientific_names
                    and scientific_names[taxid] != name
                ):
                    raise ValueError(
                        f"Conflicting scientific names: {taxid}"
                    )

                scientific_names[taxid] = name

    missing = needed_names - set(scientific_names)

    if missing:
        raise ValueError(
            f"Missing scientific names: {sorted(missing)}"
        )

    # Display major taxonomic ranks while still traversing every intermediate ancestor, including "no rank" nodes.
    displayed_ranks = {
        "domain", "superkingdom", "kingdom",
        "phylum", "class", "order", "family",
        "genus", "species", "subspecies", "strain",
    }

    result = {}

    for taxid, lineage_ids in paths.items():
        displayed_ids = [
            node for node in lineage_ids
            if ranks[node] in displayed_ranks or node == taxid
        ]

        result[taxid] = {
            "name": scientific_names[taxid],
            "rank": ranks[taxid],
            "lineage": " > ".join(
                scientific_names[node]
                for node in displayed_ids
            ),
        }

    if "1" in assigned_taxids:
        result["1"] = {
            "name": scientific_names["1"],
            "rank": ranks.get("1", "no rank"),
            "lineage": scientific_names["1"],
        }

    return result


def run(tag, links_path, selected_fasta, kraken_path, blast_path,
        report_path, details_path, taxonomy_dir, allow_partial=False):


    """Join native taxonomy evidence to every contig detection, preserving BLAST order."""
    with links_path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames
        assert columns is not None
        detections = list(reader)

    required = {
        "Sample_tag", "Detection_ID", "Tool",
        "Gene", "ARO", "Scaffold_ID",
    }
    assert required <= set(columns)
    assert not set(ADDED_FIELDS) & set(columns)

    assert all(r["Sample_tag"] == tag for r in detections)
    assert len({r["Detection_ID"] for r in detections}) == len(detections)

    # Every detected scaffold remains represented in the evidence table, regardless of whether it qualifies for taxonomic analysis.
    scaffolds = {r["Scaffold_ID"] for r in detections}

    if "" in scaffolds:
        raise ValueError("Detection without a scaffold identifier")

    # Read the FASTA produced by our separate raw-input selector.
    # This contains ONLY scaffolds eligible for Kraken2 and BLAST.
    selected_records = list(SeqIO.parse(selected_fasta, "fasta"))
    selected = {record.id for record in selected_records}

    if len(selected) != len(selected_records):
        raise ValueError("Duplicate scaffold IDs in selected FASTA")

    if not selected <= scaffolds:
        raise ValueError(
            "Selected FASTA contains scaffolds without AMR detections"
        )

    kraken = {}

    with kraken_path.open() as handle:
        for line in handle:
            if not line.strip():
                continue

            fields = line.rstrip("\r\n").split("\t")
            assert len(fields) >= 3

            status, scaffold, taxid = fields[:3]

            assert status in {"C", "U"}
            assert scaffold in selected
            assert scaffold not in kraken

            kraken[scaffold] = (status, taxid)

    # Kraken2 must report every selected scaffold, including scaffolds that Kraken2 could not classify (status U).
    # In production, a missing result is an error.
    if not allow_partial:
        if set(kraken) != selected:
            raise ValueError(
                "Kraken2 results do not cover all selected scaffolds"
            )

    blast = defaultdict(list)
    detailed = []

    with blast_path.open() as handle:
        for input_line, line in enumerate(handle, start=1):
            if not line.strip():
                continue

            fields = line.rstrip("\r\n").split("\t")
            assert len(fields) == len(BLAST_FIELDS), (
                f"Invalid BLAST line {input_line}"
            )

            hit = dict(zip(BLAST_FIELDS, fields))
            scaffold = hit["qseqid"]

            assert scaffold in selected

            # Preserve native BLAST output order rather than independently ranking alignments.
            blast[scaffold].append(hit)

            detailed.append({
                "Sample_tag": tag,
                "BLAST_input_line": str(input_line),
                "BLAST_output_order": str(len(blast[scaffold])),
                **hit,
            })

    assert set(blast) <= set(kraken), (
        "BLAST hits exist without corresponding Kraken2 records"
    )

    classified_taxids = {
        taxid for status, taxid in kraken.values()
        if status == "C"
    }

    taxonomy = load_scientific_taxonomy(
        taxonomy_dir, classified_taxids
    )

    joined = []

    for detection in detections:
        scaffold = detection["Scaffold_ID"]
        k = kraken.get(scaffold)
        hits = blast.get(scaffold, [])

        # Use the first reported BLAST alignment for the compact summary.
        first = hits[0] if hits else {}
        taxon = (
            taxonomy.get(k[1])
            if k and k[0] == "C" else None
        )

        joined.append({
            **detection,
            # A scaffold excluded by the selection policy is different from a selected scaffold whose analysis has not run.
            "Taxonomy_analysis_status": (
                "available" if k
                else "not_run" if scaffold in selected
                else "excluded_by_cutoff"
            ),
            "Kraken2_status": k[0] if k else "",
            "Kraken2_taxid": k[1] if k else "",
            "Kraken2_scientific_name": (
                taxon["name"] if taxon else ""
            ),
            "Kraken2_rank": (
                taxon["rank"] if taxon else ""
            ),
            "Kraken2_lineage": (
                taxon["lineage"] if taxon else ""
            ),
            # Interpret absent BLAST rows for scaffolds with Kraken2 records as no hits.
            # This interpretation assumes that the upstream BLAST search is complete.
            "BLAST_status": (
                "hits" if hits else
                "no_hits" if k else
                "not_run" if scaffold in selected else
                "excluded_by_cutoff"
            ),
            "BLAST_hit_count": str(len(hits)) if k else "",
            "BLAST_first_subject": first.get("sseqid", ""),
            "BLAST_first_title": first.get("stitle", ""),
            "BLAST_first_evalue": first.get("evalue", ""),
            "BLAST_first_bitscore": first.get("bitscore", ""),
        })

    report_path.parent.mkdir(parents=True, exist_ok=True)
    details_path.parent.mkdir(parents=True, exist_ok=True)

    with report_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns + ADDED_FIELDS,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(joined)

    with details_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "Sample_tag",
                "BLAST_input_line",
                "BLAST_output_order",
                *BLAST_FIELDS,
            ],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(detailed)

    # Report analyzed and excluded scaffolds separately.
    print(
        f"Collector: {len(joined)} detections, "
        f"{len(scaffolds)} unique associated scaffolds"
    )

    print(
        f"Selected for taxonomy: {len(selected)}, "
        f"Kraken2 analyzed: {len(kraken)}, "
        f"selected but not run: {len(selected - set(kraken))}, "
        f"excluded by cutoff: {len(scaffolds - selected)}"
    )

    print(f"Ordered BLAST alignment rows: {len(detailed)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--tag", required=True)
    parser.add_argument(
        "--taxonomy", type=Path, required=True
    )
    parser.add_argument("--links", type=Path, required=True)
    parser.add_argument("--kraken", type=Path, required=True)
    parser.add_argument("--blast", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    parser.add_argument("--details", type=Path, required=True)
    parser.add_argument("--allow-partial", action="store_true")
    parser.add_argument("--selected-fasta", type=Path, required=True)

    args = parser.parse_args()

    run(
        args.tag, args.links, args.selected_fasta,
        args.kraken, args.blast,
        args.report, args.details,
        args.taxonomy, args.allow_partial
    )
