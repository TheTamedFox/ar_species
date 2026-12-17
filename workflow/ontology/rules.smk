# Snakemake rules: ontology



# Reuse one annotation script for all three detection methods.
DUAL_ANNOTATION_SCRIPT = os.path.join(
    workflow.basedir,
    "workflow", "ontology",
    "annotate_dual_ontology.py"
)




# Locate the original ontology bundled with the argNorm environment.
# Resolve lazily and cache once per workflow invocation.

from functools import lru_cache as _ontology_cache
import subprocess as _ontology_subprocess


@_ontology_cache(maxsize=1)
def argnorm_original_ontology():
    path = _ontology_subprocess.check_output(
        [
            "conda", "run", "--no-capture-output",
            "-n", "argnorm", "python", "-B", "-c",
            "from pathlib import Path; "
            "from argnorm import lib; "
            "print((Path(lib.__file__).resolve().parent "
            "/ 'data' / 'aro.obo').resolve())"
        ],
        text=True,
    ).strip()

    if not os.path.isabs(path) or not os.path.isfile(path):
        raise ValueError(
            f"Cannot locate argNorm ontology: {path}"
        )

    return path



# Track the ResFinder-specific resources bundled with argNorm.
# Do not include unrelated database mappings or backup files.

@_ontology_cache(maxsize=1)
def argnorm_resfinder_resources():
    data = os.path.dirname(argnorm_original_ontology())

    mapping = os.path.join(data, "resfinder_ARO_mapping.tsv")

    if not os.path.isfile(mapping):
        raise ValueError(
            f"Missing argNorm ResFinder mapping: {mapping}"
        )

    resources = [mapping]

    curation = os.path.join(
        data, "manual_curation", "resfinder_curation.tsv"
    )

    if os.path.isfile(curation):
        resources.append(curation)

    return resources



# Prepare a parser-compatible ontology from an official CARD release.
# The complete source archive remains unchanged.

CARD_ONTOLOGY_RESOURCE_DIR = os.path.join(
    workflow.basedir,
    "workflow", "normalization", "data", "card",
    str(config["card"]["database_version"])
)

CARD_PREPARED_ONTOLOGY = os.path.join(
    CARD_ONTOLOGY_RESOURCE_DIR, "aro.obo"
)

CARD_PREPARATION_MANIFEST = os.path.join(
    CARD_ONTOLOGY_RESOURCE_DIR, "aro.preparation.json"
)




# Verify expected ontology checksums when explicitly configured.
# The expected values must correspond to the selected CARD release.
def card_ontology_checksum_args():
    arguments = []

    for key, option in (
        ("ontology_source_sha256", "--source-sha256"),
        ("ontology_prepared_sha256", "--prepared-sha256"),
    ):
        value = config["card"].get(key)

        if value is None:
            continue

        if (
            not isinstance(value, str)
            or len(value) != 64
            or any(c not in "0123456789abcdefABCDEF" for c in value)
        ):
            raise ValueError(f"Invalid CARD ontology SHA256: {key}")

        arguments.extend([option, value.lower()])

    return arguments


rule ontology_prepare:
    input:
        archive=os.path.join(
            config["card"]["database_path"],
            "ontology-v"
            + str(config["card"]["database_version"])
            + ".tar.bz2"
        ),
        metadata=os.path.join(
            config["card"]["database_path"],
            "localDB", "loaded_databases.json"
        ),
        script=os.path.join(
            workflow.basedir,
            "workflow", "setup",
            "prepare_card_ontology.py"
        ),
    output:
        ontology=CARD_PREPARED_ONTOLOGY,
        manifest=CARD_PREPARATION_MANIFEST
    params:
        card_dir=config["card"]["database_path"],
        version=str(config["card"]["database_version"]),
        checksum_args=card_ontology_checksum_args()
    threads: 1
    shell:
        """
        conda run --no-capture-output -n argnorm \
            python -B {input.script:q} \
            --card-dir {params.card_dir:q} \
            --version {params.version:q} \
            --archive {input.archive:q} \
            --output {output.ontology:q} \
            --manifest {output.manifest:q} \
            {params.checksum_args:q}
        """




# Annotate normalized detections independently against the original argNorm and prepared CARD ontologies.
# Preserve all original detection evidence and annotations.
rule ontology_annotate:
    input:
        normalized = "{output_folder}/argnorm/{subpath}.tsv",
        original_ontology = lambda wildcards: argnorm_original_ontology(),
        updated_ontology = lambda wildcards: CARD_PREPARED_ONTOLOGY,
        preparation_manifest = lambda wildcards: CARD_PREPARATION_MANIFEST,
        script = DUAL_ANNOTATION_SCRIPT
    output:
        "{output_folder}/dual_ontology/{subpath}.tsv"
    shell:
        """
        # Add two independent ontology annotation tracks.
        # Both ontology resources are explicit workflow dependencies. 
        conda run --no-capture-output -n argnorm python "{input.script}" \
            "{input.normalized}" "{output}" \
            --original-ontology "{input.original_ontology}" --updated-ontology "{input.updated_ontology}"
        """




# Combine ontology evidence into one structured resource per sample.

rule ontology_evidence:
    input:
        staramr="{output_folder}/comparison/staramr/{tag}.tsv",
        rgi_contig="{output_folder}/comparison/rgi/contig/{tag}.tsv",
        rgi_reads="{output_folder}/comparison/rgi/reads/{tag}.tsv",
        original_ontology=lambda wildcards: argnorm_original_ontology(),
        updated_ontology=CARD_PREPARED_ONTOLOGY,
        preparation_manifest=CARD_PREPARATION_MANIFEST,
        # Track the official CARD classification resources separately from ontology relationships.
        card_data_archive=lambda wildcards: config["card"].get(
            "data_archive",
            os.path.join(config["card"]["database_path"], "card_data.tar.bz2")
        ),
        loaded_card=os.path.join(
            config["card"]["database_path"], "localDB", "card.json"
        ),
        loaded_metadata=os.path.join(
            config["card"]["database_path"], "localDB", "loaded_databases.json"
        ),
        card_index=os.path.join(
            config["card"]["database_path"], "aro_index.tsv"
        ),
        card_categories=os.path.join(
            config["card"]["database_path"], "aro_categories.tsv"
        ),
        script=os.path.join(
            workflow.basedir, "workflow", "ontology",
            "build_ontology_evidence.py"
        ),
        modules=[
            os.path.join(
                workflow.basedir, "workflow", "ontology",
                filename
            )
            for filename in (
                "card_classification.py",
                "ontology_relationship_evidence.py",
                "ontology_evidence_comparison.py",
            )
        ]
    output:
        "{output_folder}/analytical/{tag}/ontology_evidence.json"
    params:
        card_dir=config["card"]["database_path"]
    threads: 1
    shell:
        """
        conda run --no-capture-output -n argnorm \
            python -B {input.script:q} \
            --tag {wildcards.tag:q} \
            --staramr {input.staramr:q} \
            --rgi-contig {input.rgi_contig:q} \
            --rgi-reads {input.rgi_reads:q} \
            --original-ontology {input.original_ontology:q} \
            --updated-ontology {input.updated_ontology:q} \
            --card-dir {params.card_dir:q} \
            --card-data-archive {input.card_data_archive:q} \
            --preparation-manifest {input.preparation_manifest:q} \
            --output {output:q}
        """
