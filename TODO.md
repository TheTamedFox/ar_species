# TODO

## Reproducibility and deployment

- [ ] Recreate the Conda environments on a clean installation.
- [ ] Verify database installation, version compatibility and resource provenance.
- [ ] Confirm CARD licensing and usage permissions.
- [ ] Test the complete workflow from paired-end reads to final reports on a clean deployment.
- [ ] Test optional hAMRonization exports.
- [ ] Complete repository preparation and Git deployment.

## Scientific QC

- [ ] Complete AMR detection and normalization QC across all samples.
- [ ] Independently check ARO assignments and review ambiguous gene mappings.
- [ ] Investigate differences between native, adjusted and official ontology annotations.
- [ ] Review StarAMR and RGI contig alignment measurements and genomic correspondence.
- [ ] Investigate RGI reads coverage, depth, mapping quality and consensus discrepancies.
- [ ] Review Kraken2 and BLAST taxonomic evidence and scaffold associations.
- [ ] Complete numerical integrity, missing-value and cross-method correspondence QC.

## Reporting and data integration

- [ ] Complete the scientific and visual review of all Excel worksheets.
- [ ] Improve report readability, terminology and measurement explanations.
- [ ] Develop sample-level summaries and resource provenance reporting.
- [ ] Improve structured JSON outputs and reduce redundant data storage.
- [ ] Provide a field dictionary and analysis-ready output formats.

## Operational improvements

- [ ] Review tool warnings, encoding issues and log readability.
- [ ] Improve interrupted-job recovery and output integrity checks.
- [ ] Review CPU, memory and disk usage monitoring.
- [ ] Improve safe handling of temporary and superseded outputs.
- [ ] Review computational resource requirements for larger datasets and databases.

## Future development

- [ ] Evaluate and discuss additional AMR detection and evidence interpretation criteria.
- [ ] Evaluate alternative AMR normalization tools and reference resources.
- [ ] Extend the workflow to support PointFinder results and resistance-associated mutations.
- [ ] Complete the comparative assessment of hAMRonization and custom analytical outputs.

## Troubleshooting

| Issue | Recommended check |
|---|---|
| Missing input files | Check sample tags, FASTQ filenames and input paths. |
| Database errors | Check configured paths, installed resources and database versions. |
| Unexpected reruns | Inspect the Snakemake dry run before execution. |
| Interrupted jobs | Inspect logs and incomplete outputs before restarting. |
| Memory or disk limitations | Check available resources and adjust execution settings. |

Preserve original inputs and native tool outputs when investigating errors.
