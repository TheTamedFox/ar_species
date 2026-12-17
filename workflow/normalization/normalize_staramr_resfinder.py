
"""Normalize StarAMR/ResFinder detections using argNorm in one batch.

StarAMR detections are kept even when argNorm cannot assign a CARD ARO ID.
Use argNorm's original mapping table to correct only verified accession-format mismatches.
This script never modifies argNorm or its reference files.
"""

import csv
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import pandas as pd


# Keep the annotation fields expected by our downstream comparison reports.
ANNOTATION_COLUMNS = [
    "ARO",
    "ARO_name",
    "Cut_Off",
    "confers_resistance_to",
    "confers_resistance_to_names",
    "resistance_to_drug_classes",
    "resistance_to_drug_classes_names",
]

# Temporary row IDs let us align the argNorm output without relying on row order.
ROW_ID = "__amr_normalization_row_id"


def has_value(value):
    """True for a nonempty annotation (rather than NaN/None)."""
    return pd.notna(value) and str(value).strip().lower() not in ("", "nan", "none")


def load_mapping_entries():
    """Find and read argNorm's bundled ResFinder mapping table, read-only."""
    # Locate the mapping table in the installed argNorm environment without assuming an installation path.
    locator = (
        "from importlib.util import find_spec; from pathlib import Path; "
        "print(Path(find_spec('argnorm').origin).resolve().parent / "
        "'data' / 'resfinder_ARO_mapping.tsv')"
    )
    completed = subprocess.run(
        ["conda", "run", "-n", "argnorm", "python", "-c", locator],
        capture_output=True, text=True, check=True,
    )
    mapping_file = Path(completed.stdout.strip().splitlines()[-1])

    with mapping_file.open(newline="") as handle:
        entries = list(csv.DictReader(handle, delimiter="\t"))
    return entries


def safe_recovery_candidates(original, entries):
    """Find safe accession corrections before making the single argNorm call.

    Require an absent original lookup key and exactly one curated entry matching the gene and full accession.
    """
    # Reproduce the installed argNorm lookup key using the first and last underscore-delimited components.
    by_argnorm_key = defaultdict(list)
    for entry in entries:
        parts = (entry.get("Original ID") or "").strip().split("_")
        if len(parts) >= 3:
            by_argnorm_key[parts[0] + "_" + parts[-1]].append(entry)

    candidates = {}
    for i, row in original.iterrows():
        gene = row["Gene"]
        accession = row["Accession"]
        if not has_value(gene) or not has_value(accession):
            continue
        gene, accession = str(gene).strip(), str(accession).strip()

        # Don't interfere with identifiers already recognized by argNorm.
        if gene + "_" + accession in by_argnorm_key:
            continue

        # Only address the known underscore problem (e.g. NG_067192).
        if "_" not in accession:
            continue

        # Require an exact gene name AND the complete original accession.
        exact_matches = []
        prefix = gene + "_"
        for entry in entries:
            reference = (entry.get("Original ID") or "").strip()
            if not reference.startswith(prefix) or not has_value(entry.get("ARO")):
                continue
            remainder = reference[len(prefix):].split("_", 1)
            if (len(remainder) == 2
                    and remainder[0].isdigit()
                    and remainder[1] == accession):
                exact_matches.append(entry)

        # Leave missing or ambiguous mapping entries unrecovered.
        if len(exact_matches) != 1:
            continue

        corrected = accession.rsplit("_", 1)[-1]
        corrected_key = gene + "_" + corrected

        # The shortened key itself must uniquely identify that exact entry.
        matches_for_key = by_argnorm_key.get(corrected_key, [])
        if len(matches_for_key) != 1 or matches_for_key[0] is not exact_matches[0]:
            continue

        candidates[i] = (corrected, exact_matches[0])

    return candidates


def run_argnorm(frame, directory):
    """Run native argNorm ONCE; verify its result rows using temporary IDs."""
    source = directory / "argnorm_input.tsv"
    target = directory / "argnorm_output.tsv"
    frame.to_csv(source, sep="\t", index=False)

    subprocess.run(
        ["conda", "run", "--no-capture-output", "-n", "argnorm",
         "argnorm", "resfinder", "-i", str(source), "-o", str(target)],
        check=True,
    )

    annotated = pd.read_csv(target, sep="\t", comment="#", dtype=str)
    required = [ROW_ID, *ANNOTATION_COLUMNS]
    missing = [column for column in required if column not in annotated.columns]
    if missing:
        raise ValueError(f"argNorm output missing columns: {missing}")

    expected = frame[ROW_ID].astype(str).tolist()
    received = annotated[ROW_ID].astype(str).tolist()
    if (len(received) != len(expected)
            or len(set(received)) != len(received)
            or set(received) != set(expected)):
        raise ValueError("argNorm changed, duplicated, or dropped rows; cannot safely align")

    # Return only argNorm annotations, restored to the original row order.
    return annotated.set_index(ROW_ID).loc[expected, ANNOTATION_COLUMNS].copy()


def main():
    """Normalize one StarAMR ResFinder table while preserving native detections and mapping status."""
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python normalize_staramr_resfinder.py INPUT.tsv OUTPUT.tsv")

    input_path, output_path = map(Path, sys.argv[1:])
    df = pd.read_csv(input_path, sep="\t", dtype=str)
    if not {"Gene", "Accession"}.issubset(df.columns):
        raise ValueError("StarAMR input must contain Gene and Accession columns")
    if ROW_ID in df.columns:
        raise ValueError(f"Reserved temporary column already exists: {ROW_ID}")

    # Keep all original StarAMR columns, including identity and contig evidence.
    result = df.copy()
    result["Detection"] = "Detected"
    result["Normalization_method"] = "argNorm ResFinder"

    if df.empty:
        # Empty samples still get valid headers; argNorm is not invoked.
        for col in ANNOTATION_COLUMNS + ["Normalization_status", "Normalization_note"]:
            result[col] = pd.Series(dtype="object")
        output_path.parent.mkdir(parents=True, exist_ok=True)
        result.to_csv(output_path, sep="\t", index=False)
        print(f"No ResFinder detections: {input_path.name}")
        return

    # Only the temporary argNorm input gets renamed columns or corrections.
    argnorm_input = df.rename(columns={
        "Gene": "Resistance gene", "Accession": "Accession no."
    }).copy()
    argnorm_input[ROW_ID] = [str(i) for i in range(len(df))]

    # Identify safe corrections using argNorm's unchanged curated mapping table.
    entries = load_mapping_entries()
    candidates = safe_recovery_candidates(df, entries)
    for i, (corrected, _) in candidates.items():
        argnorm_input.at[i, "Accession no."] = corrected

    with tempfile.TemporaryDirectory() as temp_name:
        annotations = run_argnorm(argnorm_input, Path(temp_name))

    # Verify recovered ARO assignments against the exact curated mapping entry.
    statuses = []
    notes = []
    for i in range(len(df)):
        row_id = str(i)
        observed = annotations.at[row_id, "ARO"]

        if i in candidates:
            corrected, entry = candidates[i]
            expected_aro = str(entry["ARO"]).removeprefix("ARO:")
            observed_aro = str(observed).removeprefix("ARO:") if has_value(observed) else ""

            if observed_aro == expected_aro:
                statuses.append("argnorm_mapping_recovered")
                notes.append(
                    f"argNorm lookup used {corrected}; original accession "
                    f"{df.at[i, 'Accession']} preserved"
                )
            else:
                # Never preserve an unverified ARO produced by a correction.
                for col in ANNOTATION_COLUMNS:
                    annotations.at[row_id, col] = pd.NA
                statuses.append("argnorm_not_normalized")
                notes.append("Accession-format recovery could not be verified")
        elif has_value(observed):
            statuses.append("argnorm_mapped")
            notes.append("")
        else:
            statuses.append("argnorm_not_normalized")
            notes.append("StarAMR detected the gene; argNorm assigned no CARD ARO")

    # Append argNorm outputs and explicit statuses to the untouched StarAMR data.
    for col in ANNOTATION_COLUMNS:
        result[col] = annotations[col].tolist()
    result["Normalization_status"] = statuses
    result["Normalization_note"] = notes

    output_path.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output_path, sep="\t", index=False)
    print(
        f"Processed {len(result)} StarAMR detections: "
        f"{statuses.count('argnorm_mapped')} native, "
        f"{statuses.count('argnorm_mapping_recovered')} recovered, "
        f"{statuses.count('argnorm_not_normalized')} without argNorm ARO"
    )


if __name__ == "__main__":
    main()
