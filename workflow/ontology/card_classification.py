"""Retrieve official CARD classifications by ARO accession."""

from collections import defaultdict
import csv


CLASSIFICATION_FIELDS = (
    "AMR Gene Family",
    "Drug Class",
    "Resistance Mechanism",
)


def read_table(path, required):
    """Read a TSV with strict header and row correspondence checks."""
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        headers = reader.fieldnames or []

        if len(headers) != len(set(headers)):
            raise ValueError(f"Duplicate columns: {path}")

        missing = set(required) - set(headers)

        if missing:
            raise ValueError(
                f"Missing columns in {path}: {sorted(missing)}"
            )

        rows = []

        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed table row: {path}")

            rows.append(row)

        return rows


def load_card_classifications(card_dir):
    """Index official CARD records and classification category accessions."""
    categories = defaultdict(set)
    index = defaultdict(list)

    category_rows = read_table(
        card_dir / "aro_categories.tsv",
        ("ARO Category", "ARO Accession", "ARO Name"),
    )

    for row in category_rows:
        key = (row["ARO Category"], row["ARO Name"])
        categories[key].add(row["ARO Accession"])

    index_rows = read_table(
        card_dir / "aro_index.tsv",
        ("ARO Accession", "Model ID", "Model Sequence ID")
        + CLASSIFICATION_FIELDS,
    )

    for number, row in enumerate(index_rows, 1):
        index[row["ARO Accession"]].append({
            "index_record_number": number,
            "fields": row,
        })

    return index, categories


def classify_aro(aro, index, categories):
    """Collect official classifications while preserving mapping ambiguity and reference records."""
    if not aro:
        records = []
        status = "missing_aro"
    else:
        records = index.get(aro, [])

        if not records:
            status = "not_in_card_index"
        elif len(records) == 1:
            status = "unique_index_record"
        else:
            status = "multiple_index_records"

    associations = defaultdict(set)
    empty_fields = []

    for record in records:
        number = record["index_record_number"]

        for field in CLASSIFICATION_FIELDS:
            values = {
                value.strip()
                for value in record["fields"][field].split(";")
                if value.strip()
            }

            if not values:
                empty_fields.append({
                    "index_record_number": number,
                    "category_type": field,
                })

            for value in values:
                associations[(field, value)].add(number)

    evidence = []

    for (field, name), numbers in sorted(associations.items()):
        candidates = sorted(categories.get((field, name), set()))

        if len(candidates) == 1:
            mapping = "mapped"
        elif not candidates:
            mapping = "category_not_found"
        else:
            mapping = "ambiguous_category"

        evidence.append({
            "category_type": field,
            "category_name": name,
            "category_aro": candidates[0]
                if len(candidates) == 1 else "",
            "candidate_category_aros": candidates,
            "mapping_status": mapping,
            "index_record_numbers": sorted(numbers),
        })

    return {
        "ARO": aro,
        "index_status": status,
        "reference_records": records,
        "classification_associations": evidence,
        "empty_classification_fields": empty_fields,
    }
