"""Individual BLAST alignment evidence and reference correspondence.

Preserve inclusive coordinates, native order and maximum-score ties.
Retrieve reference metadata using blastdbcmd, not a new BLAST search.
Compare reference taxonomy with Kraken2 without inferring host identity.
"""

import json
import re
import subprocess
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from workflow.evidence.genomic_coordinates import positive_integer, interval_measurements


# Coordinates and native ordering

BLAST_COORDINATE_FIELDS = (
    "BLAST_query_low",
    "BLAST_query_high",
    "BLAST_query_span_bp",
    "BLAST_query_orientation",
    "BLAST_subject_low",
    "BLAST_subject_high",
    "BLAST_subject_span_bp",
    "BLAST_subject_orientation",
    "BLAST_scaffold_length_bp",
    "BLAST_query_span_coverage_pct",
    "BLAST_relative_orientation",
    "BLAST_alignment_minus_query_span",
    "BLAST_alignment_minus_subject_span",
)

BLAST_ORDER_FIELDS = (
    "BLAST_scaffold_hit_order",
    "BLAST_is_first_hit",
    "BLAST_has_maximum_bitscore",
    "BLAST_maximum_bitscore_tie_count",
)


def numeric(value, field, maximum=None):
    """Parse finite nonnegative Decimal measurements within optional bounds."""
    try:
        number = Decimal(str(value))
    except InvalidOperation as error:
        raise ValueError(f"Invalid {field}: {value}") from error

    if not number.is_finite() or number < 0:
        raise ValueError(f"Invalid {field}: {value}")

    if maximum is not None and number > maximum:
        raise ValueError(f"Invalid {field}: {value}")

    return number


def orientation(start, end):
    """Describe direction; a single-base interval is indeterminate."""
    if start == end:
        return "indeterminate"

    return "forward" if start < end else "reverse"


def coordinate_metadata(row, scaffold_length):
    """Measure inclusive spans and scaffold-relative query coverage."""
    qstart = positive_integer(row["qstart"], "query start")
    qend = positive_integer(row["qend"], "query end")
    sstart = positive_integer(row["sstart"], "subject start")
    send = positive_integer(row["send"], "subject end")

    scaffold_length = positive_integer(
        scaffold_length, "scaffold length"
    )

    query = interval_measurements(
        qstart, qend, scaffold_length
    )

    slow, shigh = sorted((sstart, send))

    qspan = query["Coordinate_interval_length_bp"]
    sspan = shigh - slow + 1

    alignment_length = positive_integer(
        row["length"], "alignment length"
    )

    if alignment_length < max(qspan, sspan):
        raise ValueError(
            "Alignment length shorter than coordinate span"
        )

    numeric(row["pident"], "identity", maximum=100)
    numeric(row["bitscore"], "bitscore")
    numeric(row["evalue"], "E-value")

    qdirection = orientation(qstart, qend)
    sdirection = orientation(sstart, send)

    if "indeterminate" in {qdirection, sdirection}:
        relative = "indeterminate"
    else:
        relative = (
            "same" if qdirection == sdirection else "opposite"
        )

    return {
        "BLAST_query_low": query["Coordinate_low"],
        "BLAST_query_high": query["Coordinate_high"],
        "BLAST_query_span_bp": qspan,
        "BLAST_query_orientation": qdirection,
        "BLAST_subject_low": slow,
        "BLAST_subject_high": shigh,
        "BLAST_subject_span_bp": sspan,
        "BLAST_subject_orientation": sdirection,
        "BLAST_scaffold_length_bp": scaffold_length,
        "BLAST_query_span_coverage_pct":
            f"{Decimal(100 * qspan) / scaffold_length:.6f}",
        "BLAST_relative_orientation": relative,
        "BLAST_alignment_minus_query_span":
            alignment_length - qspan,
        "BLAST_alignment_minus_subject_span":
            alignment_length - sspan,
    }


def ordering_metadata(rows):
    """Preserve native hit order and all maximum-bitscore ties."""
    grouped = defaultdict(list)
    identifiers = set()

    for row in rows:
        identifier = row["BLAST_alignment_ID"]
        scaffold = row["Scaffold_ID"]

        if not identifier or identifier in identifiers:
            raise ValueError("Missing or duplicate alignment ID")

        if not scaffold or row["qseqid"] != scaffold:
            raise ValueError("Query and scaffold identifiers disagree")

        identifiers.add(identifier)

        order = positive_integer(
            row["BLAST_output_order"], "BLAST output order"
        )

        score = numeric(row["bitscore"], "bitscore")

        grouped[scaffold].append(
            (order, identifier, score)
        )

    result = {}

    for scaffold, hits in grouped.items():
        hits.sort(key=lambda hit: hit[0])

        if len({hit[0] for hit in hits}) != len(hits):
            raise ValueError(
                f"Duplicate output order: {scaffold}"
            )

        # Native first-hit ordering is independent of score ties.
        maximum = max(hit[2] for hit in hits)

        ties = sum(
            hit[2] == maximum for hit in hits
        )

        for rank, (_, identifier, score) in enumerate(hits, 1):
            result[identifier] = {
                "BLAST_scaffold_hit_order": rank,
                "BLAST_is_first_hit": rank == 1,
                "BLAST_has_maximum_bitscore": score == maximum,
                "BLAST_maximum_bitscore_tie_count": ties,
            }

    return result


# Reference metadata

BLAST_REFERENCE_FIELDS = (
    "BLAST_reference_accession",
    "BLAST_reference_identifier_status",
    "BLAST_reference_metadata_record_count",
    "BLAST_reference_metadata_status",
    "BLAST_reference_length_bp",
    "BLAST_reference_taxid_raw",
    "BLAST_reference_leaf_taxids_raw",
    "BLAST_reference_taxid",
    "BLAST_reference_taxonomy_status",
    "BLAST_reference_title",
    "BLAST_reference_title_correspondence",
    "BLAST_subject_coordinate_status",
    "BLAST_subject_span_coverage_pct",
    "BLAST_reference_alternative_records",
)


def reference_accession(subject):
    """Extract a recognized accession from the subject identifier."""
    match = re.search(
        r"(?:^|\|)(ref|gb|emb|dbj)\|([^|\s]+)",
        subject
    )

    if match:
        return match.group(2), match.group(1)

    if re.fullmatch(
        r"[A-Za-z][A-Za-z0-9_]*[0-9](?:\.[0-9]+)?",
        subject
    ):
        return subject, "plain_accession"

    return "", "unrecognized_identifier"


def parse_metadata_output(output, requested):
    """Parse requested metadata and retain alternative records."""
    requested = set(requested)
    records = defaultdict(list)

    for number, line in enumerate(output.splitlines(), 1):
        if not line.strip():
            continue

        fields = line.split("\t", 4)

        if len(fields) != 5:
            raise ValueError(
                f"Malformed reference metadata line {number}"
            )

        accession, taxid, leaves, length, title = fields

        if accession not in requested:
            raise ValueError(
                f"Unexpected returned accession: {accession}"
            )

        records[accession].append({
            "accession": accession,
            "taxid": taxid,
            "leaf_taxids": leaves,
            "length": positive_integer(
                length, "reference length"
            ),
            "title": title,
        })

    return dict(records)


def retrieve_reference_metadata(database, accessions):
    """Retrieve existing reference metadata using blastdbcmd."""
    requested = sorted(set(accessions) - {""})

    if not requested:
        return {}

    if any(
        not accession or any(c.isspace() for c in accession)
        for accession in requested
    ):
        raise ValueError("Invalid reference lookup identifier")

    result = subprocess.run(
        [
            "blastdbcmd",
            "-db", str(database),
            "-dbtype", "nucl",
            "-entry_batch", "-",
            "-target_only",
            "-outfmt", "%a\t%T\t%X\t%l\t%t",
        ],
        input="\n".join(requested) + "\n",
        capture_output=True,
        text=True,
    )

    if result.returncode != 0:
        raise RuntimeError(
            "BLAST reference metadata lookup failed:\n"
            + result.stderr.strip()
        )

    if result.stderr.strip():
        print(
            "BLAST reference lookup messages:",
            result.stderr.strip()
        )

    return parse_metadata_output(
        result.stdout, requested
    )


def parse_taxids(value):
    """Parse positive taxids; distinguish malformed and absent values."""
    value = value.strip()

    if not value:
        return set()

    tokens = re.split(r"[,;\s]+", value)

    if any(not token.isdigit() for token in tokens):
        return None

    return {
        int(token)
        for token in tokens
        if int(token) > 0
    }


def taxid_metadata(record):
    """Resolve a single primary taxid consistent with available leaf taxids."""
    primary = parse_taxids(record["taxid"])
    leaves = parse_taxids(record["leaf_taxids"])

    if primary is None or leaves is None:
        return "", "unrecognized_taxids"

    if len(primary) > 1 or len(leaves) > 1:
        return "", "multiple_taxids"

    if not primary:
        return "", "primary_taxid_unavailable"

    if leaves and primary != leaves:
        return "", "taxid_leaf_disagree"

    taxid = next(iter(primary))

    return (
        taxid,
        "single_taxid" if leaves else
        "single_taxid_leaf_unavailable"
    )


def reference_metadata(row, coordinates, metadata):
    """Check reference correspondence, bounds and subject coverage."""
    accession, identifier_status = reference_accession(
        row["sseqid"]
    )

    result = dict.fromkeys(BLAST_REFERENCE_FIELDS, "")

    result["BLAST_reference_accession"] = accession
    result["BLAST_reference_identifier_status"] = (
        identifier_status
    )

    if not accession:
        result["BLAST_reference_metadata_status"] = (
            "not_requested_unrecognized_identifier"
        )
        return result

    records = metadata.get(accession, [])

    result["BLAST_reference_metadata_record_count"] = (
        len(records)
    )

    if not records:
        result["BLAST_reference_metadata_status"] = (
            "not_returned"
        )
        return result

    if len(records) > 1:
        result["BLAST_reference_metadata_status"] = (
            "multiple_records"
        )

        result["BLAST_reference_alternative_records"] = (
            json.dumps(
                records,
                ensure_ascii=False,
                sort_keys=True
            )
        )

        return result

    record = records[0]

    length = positive_integer(
        record["length"], "reference length"
    )

    low = coordinates["BLAST_subject_low"]
    high = coordinates["BLAST_subject_high"]
    span = coordinates["BLAST_subject_span_bp"]

    if span != high - low + 1:
        raise ValueError("Inconsistent subject span")

    # Subject coverage requires matching title and coordinate bounds.
    bounds_agree = 1 <= low <= high <= length
    title_agrees = row["stitle"] == record["title"]

    taxid, taxonomy_status = taxid_metadata(record)

    result.update({
        "BLAST_reference_metadata_status": "available",
        "BLAST_reference_length_bp": length,
        "BLAST_reference_taxid_raw": record["taxid"],
        "BLAST_reference_leaf_taxids_raw":
            record["leaf_taxids"],
        "BLAST_reference_taxid": taxid,
        "BLAST_reference_taxonomy_status":
            taxonomy_status,
        "BLAST_reference_title": record["title"],
        "BLAST_reference_title_correspondence": (
            "agrees" if title_agrees else "different"
        ),
        "BLAST_subject_coordinate_status": (
            "within_reference" if bounds_agree else
            "outside_reference"
        ),
        "BLAST_subject_span_coverage_pct": (
            f"{Decimal(100 * span) / length:.6f}"
            if bounds_agree and title_agrees else ""
        ),
    })

    return result


# Taxonomic correspondence

BLAST_TAXONOMY_FIELDS = (
    "BLAST_reference_scientific_name",
    "BLAST_reference_taxonomic_rank",
    "BLAST_reference_lineage_taxids",
    "BLAST_reference_lineage_names",
    "BLAST_reference_taxonomy_lookup_status",
    "Kraken_BLAST_assigned_taxonomy_lookup_status",
    "Kraken_BLAST_relationship",
    "Kraken_BLAST_LCA_taxid",
    "Kraken_BLAST_LCA_name",
    "Kraken_BLAST_LCA_rank",
    "Kraken_BLAST_LCA_lookup_status",
    "Kraken_BLAST_correspondence_status",
)


RELATIONSHIPS = {
    "same_taxid": "same_taxid",
    "other_descendant": "BLAST_descendant_of_Kraken",
    "other_ancestor": "BLAST_ancestor_of_Kraken",
    "different_branches": "different_branches",
}


def taxonomic_metadata(scaffold, reference, taxonomy):
    """Describe reference taxonomy and its relationship to Kraken2."""
    result = dict.fromkeys(BLAST_TAXONOMY_FIELDS, "")

    blast_taxid = reference["BLAST_reference_taxid"]

    if blast_taxid:
        blast_taxid = int(blast_taxid)
        metadata = taxonomy.metadata(blast_taxid)

        result.update({
            "BLAST_reference_scientific_name":
                metadata["name"],
            "BLAST_reference_taxonomic_rank":
                metadata["rank"],
            "BLAST_reference_taxonomy_lookup_status":
                metadata["status"],
        })

        chain = metadata["lineage"]

        if chain is not None:
            ordered = list(reversed(chain))

            result["BLAST_reference_lineage_taxids"] = (
                ";".join(str(taxid) for taxid in ordered)
            )

            result["BLAST_reference_lineage_names"] = (
                " > ".join(
                    taxonomy.names.get(
                        taxid, f"[taxid {taxid}]"
                    )
                    for taxid in ordered
                )
            )
    else:
        result["BLAST_reference_taxonomy_lookup_status"] = (
            "taxid_unavailable"
        )

    kraken_status = scaffold["Kraken2_status"]
    kraken_taxid = scaffold["Kraken2_taxid"]

    if kraken_status == "C" and kraken_taxid:
        kraken_taxid = int(kraken_taxid)

        result[
            "Kraken_BLAST_assigned_taxonomy_lookup_status"
        ] = taxonomy.metadata(kraken_taxid)["status"]
    else:
        result[
            "Kraken_BLAST_assigned_taxonomy_lookup_status"
        ] = "not_applicable"

    def unavailable(status):
        """Record why the taxonomic comparison is unavailable."""
        result["Kraken_BLAST_correspondence_status"] = status
        return result

    if kraken_status == "U":
        return unavailable("kraken_unclassified")

    if kraken_status != "C":
        return unavailable("kraken_classification_unavailable")

    if not kraken_taxid or int(kraken_taxid) <= 0:
        return unavailable("kraken_taxid_unavailable")

    if not blast_taxid:
        return unavailable("blast_taxid_unavailable")

    if (
        reference["BLAST_reference_title_correspondence"]
        != "agrees"
        or
        reference["BLAST_subject_coordinate_status"]
        != "within_reference"
    ):
        return unavailable("reference_correspondence_unresolved")

    # Taxonomic correspondence does not prove AMR host identity.
    relation, common = taxonomy.relationship(
        kraken_taxid, blast_taxid
    )

    if relation == "taxonomy_unavailable" or common is None:
        return unavailable("incomplete_taxonomy")

    lca = taxonomy.metadata(common)

    result.update({
        "Kraken_BLAST_relationship":
            RELATIONSHIPS[relation],
        "Kraken_BLAST_LCA_taxid": common,
        "Kraken_BLAST_LCA_name": lca["name"],
        "Kraken_BLAST_LCA_rank": lca["rank"],
        "Kraken_BLAST_LCA_lookup_status": lca["status"],
        "Kraken_BLAST_correspondence_status": "available",
    })

    return result
