"""Convert normalized AMR detections to a shared schema while preserving source evidence."""

# Convert normalized AMR detection results into a common table format for comparison across StarAMR/ResFinder, RGI contig and RGI reads.
# Preserve all original source columns for detailed evidence reporting.

import re
import sys
from pathlib import Path

import pandas as pd

def main():
    """Assign common detection fields and identifiers without discarding method-specific evidence."""
    # Read the input/output paths and detection source labels from Snakemake.
    input_file = Path(sys.argv[1])
    output_file = Path(sys.argv[2])
    tool = sys.argv[3]
    analysis = sys.argv[4]

    # Create the output directory if necessary.
    output_file.parent.mkdir(parents=True, exist_ok=True)

    # Read the normalized input table while preserving identifiers as strings and keeping empty fields as empty strings rather than NaN.
    df = pd.read_csv(input_file, sep="\t", dtype=str, keep_default_na=False)

    # Derive the sample identifier from the normalized input filename.
    sample = input_file.name

    # Remove the tool-specific filename suffix.
    for suffix in [
        "_staramr_argnorm_resfinder.tsv",
        "_rgi_argnorm_contig.tsv",
        "_rgi_argnorm_reads.tsv",
    ]:
        if sample.endswith(suffix):
            sample = sample[:-len(suffix)]
            break

    # Retain the full sequencing sample tag for record linkage.
    sample_tag = sample

    detection_sources = {
        ("StarAMR", "ResFinder"): "staramr",
        ("RGI", "contig"): "rgi_contig",
        ("RGI", "reads"): "rgi_reads",
    }

    if (tool, analysis) not in detection_sources:
        raise ValueError(f"Unknown detection source: {tool}/{analysis}")

    detection_source = detection_sources[(tool, analysis)]

    # Remove Illumina sample and lane suffixes for consistent report names.
    # For example, Sample01_S1_L001 becomes Sample01.
    sample = re.sub(r"_S\d+_L\d+$", "", sample)

    # Identify a gene name from the available source columns.
    # Use the first non-empty value in the listed priority order.
    gene_columns = [
        "Gene",
        "ARO Term",
        "Best_Hit_ARO",
        "AMR Gene Family",
    ]

    # Initialize empty gene names for all detections.
    gene = pd.Series("", index=df.index, dtype=str)

    # Fill missing gene names using alternative source columns.
    for column in gene_columns:
        if column in df.columns:
            gene = gene.mask(gene.eq(""), df[column])

    # Standardize ARO identifiers so non-empty accessions use the ARO: prefix.
    if "ARO" in df.columns:
        aro = df["ARO"].copy()
    else:
        aro = pd.Series("", index=df.index, dtype=str)

    # Remove surrounding whitespace and add the prefix when necessary.
    # Preserve empty values without creating invalid accessions.
    aro = aro.str.strip()
    aro = aro.where(aro.eq("") | aro.str.startswith("ARO:"), "ARO:" + aro)

    # Create shared columns for comparing detections by exact ARO.
    # Ontology annotations are preserved separately in source_ columns.
    common = pd.DataFrame({
        "Sample": sample,
        "Tool": tool,
        "Analysis": analysis,
        "ARO": aro,
        "Gene": gene,
        "Detection": "Detected",
        "Source_file": input_file.name,
    })

    # Distinguish argNorm mapping cutoffs from native RGI detection categories.
    is_staramr = tool == "StarAMR" and analysis == "ResFinder"
    is_rgi_contig = tool == "RGI" and analysis == "contig"

    if is_staramr or is_rgi_contig:
        required = {"Contig", "Cut_Off"}
        missing = required - set(df.columns)
        if missing:
            raise ValueError(f"Missing source columns: {sorted(missing)}")

    # Retain assembly scaffold identifiers only for assembly-based detections.
    common["Scaffold_ID"] = (
        df["Contig"].str.strip()
        if is_staramr or is_rgi_contig else ""
    )

    common["argNorm_mapping_cutoff"] = (
        df["Cut_Off"] if is_staramr else ""
    )

    common["RGI_detection_cutoff"] = (
        df["Cut_Off"] if is_rgi_contig else ""
    )

    # Preserve every normalized input column with a source_ prefix.
    source = df.add_prefix("source_")

    # Combine the shared comparison columns with the original detection evidence.
    result = pd.concat(
        [common.reset_index(drop=True), source.reset_index(drop=True)],
        axis=1,
    )

    # Assign execution-local detection identifiers using the full sample tag, method and one-based row number.
    result["Sample_tag"] = sample_tag
    result["Detection_source"] = detection_source
    result["Detection_ID"] = [
        f"{sample_tag}:{detection_source}:{number}"
        for number in range(1, len(result) + 1)
    ]

    # Save the complete common-format table.
    result.to_csv(output_file, sep="\t", index=False)

    # Report the number of converted detections and the sample identifier.
    print(
        f"Converted {len(result)} detections "
        f"from {input_file.name} for sample {sample}"
    )

if __name__ == "__main__":
    main()
