#!/usr/bin/env python3
"""Generate the installed V34 per-sample AMR workbook and redundancy audit.

Read eight integrated TSVs, four individual analytical evidence TSVs and
one ontology JSON; never execute native tools or modify analytical inputs.
The integrated comparison supplies authoritative mapped ARO groups and
names. Individual evidence supplies paired measurements and traceability.
No new ARO assignments, biological filters, or host inference are performed.

Navigation (section headings below):
  01-02: input schemas, worksheet definitions and input integrity helpers.
  03-05: individual detections, genomic pairs and ontology evidence.
  06-07: detection links, exceptions and direct paired ARO measurements.
  08-09: report preparation, audit, visibility and numeric presentation.
  10-11: workbook rendering, output QC and command-line execution.

The prepare stage returns (tag, specs, summary, patterns). Each worksheet
spec is (name, fields, headers, widths, rows). The renderer consumes this
ordered contract; the audit inspects raw prepared values, not Excel display.
Requires openpyxl for workbook generation, not check-only preparation.
"""
import argparse
from decimal import Decimal
from itertools import combinations
import textwrap
import csv
import json
import math
import re
from collections import Counter
from pathlib import Path

# ===========================================================================
# 01 — Integrated schemas and report definitions
# ===========================================================================
SCHEMAS = {'amr_comparison': ['Sample_tag',
                    'ARO',
                    'Preferred_name',
                    'Name_source',
                    'Original_ARO_name',
                    'Updated_CARD_ARO_name',
                    'Official_gene_families',
                    'Official_drug_classes',
                    'Official_resistance_mechanisms',
                    'Classification_set_comparison',
                    'Ontology_annotation_comparison',
                    'StarAMR_count',
                    'RGI_contig_count',
                    'RGI_reads_count',
                    'Total_detections',
                    'Method_count',
                    'Agreement_pattern',
                    'Associated_scaffold_count',
                    'Perfect_count',
                    'Strict_count',
                    'Other_category_count',
                    'Missing_category_count',
                    'Exact_ARO_pair_count',
                    'Exact_ARO_same_strand_aligned_overlap_pair_count',
                    'Different_ARO_overlapping_pair_count',
                    'Host_evidence_status',
                    'Kraken2_assignments',
                    'Kraken2_hit_pct_nonambiguous_min',
                    'Kraken2_hit_pct_nonambiguous_max',
                    'Primary_BLAST_reference_taxa',
                    'Full_overlap_detection_count',
                    'Partial_overlap_detection_count',
                    'No_overlap_detection_count'],
 'aro_host_evidence': ['Sample_tag',
                       'ARO',
                       'Assembly_detection_count',
                       'Associated_scaffold_count',
                       'Associated_scaffolds',
                       'Kraken2_classified_scaffold_count',
                       'Kraken2_unclassified_scaffold_count',
                       'Kraken2_other_status_scaffold_count',
                       'Kraken2_assigned_taxids',
                       'Kraken2_assignments',
                       'Kraken2_hit_pct_nonambiguous_available_scaffolds',
                       'Kraken2_hit_pct_nonambiguous_min',
                       'Kraken2_hit_pct_nonambiguous_max',
                       'Kraken2_clade_pct_nonambiguous_available_scaffolds',
                       'Kraken2_clade_pct_nonambiguous_min',
                       'Kraken2_clade_pct_nonambiguous_max',
                       'BLAST_unassessed_detection_count',
                       'Full_overlap_detection_count',
                       'Partial_overlap_detection_count',
                       'No_overlap_detection_count',
                       'Primary_BLAST_distinct_accession_count',
                       'Primary_BLAST_reference_accessions',
                       'Primary_BLAST_distinct_taxid_count',
                       'Primary_BLAST_reference_taxids',
                       'Primary_BLAST_reference_taxa',
                       'Primary_BLAST_same_taxid_association_count',
                       'Primary_BLAST_ancestor_association_count',
                       'Primary_BLAST_descendant_association_count',
                       'Primary_BLAST_different_branches_association_count',
                       'Primary_BLAST_correspondence_unavailable_association_count',
                       'Primary_BLAST_reference_taxid_unavailable_association_count',
                       'Host_evidence_status'],
 'aro_genomic_evidence': ['Sample_tag',
                          'StarAMR_Detection_ID',
                          'RGI_Detection_ID',
                          'StarAMR_ARO',
                          'RGI_ARO',
                          'ARO_correspondence',
                          'StarAMR_scaffold',
                          'RGI_scaffold',
                          'Same_scaffold',
                          'Same_strand',
                          'StarAMR_orientation',
                          'RGI_orientation',
                          'StarAMR_low_bp',
                          'StarAMR_high_bp',
                          'RGI_ORF_low_bp',
                          'RGI_ORF_high_bp',
                          'RGI_aligned_low_bp',
                          'RGI_aligned_high_bp',
                          'ORF_overlap_bp',
                          'ORF_overlap_StarAMR_pct',
                          'ORF_overlap_RGI_pct',
                          'Aligned_overlap_bp',
                          'Aligned_overlap_StarAMR_pct',
                          'Aligned_overlap_RGI_pct',
                          'ORF_interval_relationship',
                          'Native_query_interval_agrees'],
 'aro_ontology_summary': ['Sample_tag',
                          'ARO',
                          'Detection_count',
                          'Official_index_status',
                          'Official_gene_families',
                          'Official_drug_classes',
                          'Official_resistance_mechanisms',
                          'Classification_set_comparison',
                          'Ontology_annotation_comparison',
                          'Structural_comparison_status',
                          'Ontology_name_changed',
                          'Original_ARO_name',
                          'Original_status',
                          'Original_confers_resistance_to',
                          'Original_confers_resistance_to_names',
                          'Original_resistance_to_drug_classes',
                          'Original_resistance_to_drug_classes_names',
                          'Original_relationship_count',
                          'Original_resistance_link_count',
                          'Original_contextual_link_count',
                          'Updated_CARD_ARO_name',
                          'Updated_CARD_status',
                          'Updated_CARD_confers_resistance_to',
                          'Updated_CARD_confers_resistance_to_names',
                          'Updated_CARD_resistance_to_drug_classes',
                          'Updated_CARD_resistance_to_drug_classes_names',
                          'Updated_CARD_relationship_count',
                          'Updated_CARD_resistance_link_count',
                          'Updated_CARD_contextual_link_count'],
 'aro_official_classifications': ['Sample_tag',
                                  'ARO',
                                  'Category_type',
                                  'Category_ARO',
                                  'Category_name',
                                  'Mapping_status',
                                  'Candidate_category_AROs',
                                  'Index_record_numbers'],
 'detection_links': ['Sample_tag',
                     'Detection_ID',
                     'ARO',
                     'Method',
                     'Normalization_status',
                     'Scaffold_ID'],
 'unmapped_detections': ['Sample_tag',
                         'Detection_ID',
                         'ARO',
                         'Method',
                         'Normalization_status',
                         'Scaffold_ID'],
 'aro_categorical_evidence': ['Sample_tag',
                              'ARO',
                              'RGI_contig_count',
                              'Perfect_count',
                              'Strict_count',
                              'Other_category_count',
                              'Missing_category_count',
                              'Model_type']}

LAYOUTS = {'AMR determinants': {'file': None,
                      'fields': [],
                      'headers': ['Determinant',
                                  'ARO',
                                  'StarAMR\ncount',
                                  'RGI contig\ncount',
                                  'RGI reads\ncount',
                                  'StarAMR identity\n% · median',
                                  'StarAMR overlap\n% · median',
                                  'RGI protein identity\n% · median',
                                  'RGI ref. alignment\n% · median',
                                  'KMA depth\nmedian (×)',
                                  '10× breadth\n% · median',
                                  'Official CARD drug classes'],
                      'widths': [26.0, 16.0, 10.0, 10.0, 10.0, 13.0, 13.0, 14.0, 14.0, 15.0, 15.0, 34.0]},
 'Potential hosts': {'file': None,
                     'fields': [],
                     'headers': ['Determinant',
                                 'ARO',
                                 'Scaffolds',
                                 'Kraken2 assignment(s)',
                                 'K-mer hits\nmin %',
                                 'Assigned clade\nmin %',
                                 'Full interval\ncount',
                                 'Partial interval\ncount',
                                 'No overlap\ncount',
                                 'BLAST reference\nTaxIDs count',
                                 'Overlapping BLAST reference taxa',
                                 'Interval evidence status'],
                     'widths': [26.0, 16.0, 10.0, 29.0, 13.0, 13.0, 10.0, 10.0, 10.0, 12.0, 40.0, 22.0]},
 'StarAMR evidence': {'file': None},
 'RGI contig evidence': {'file': None},
 'RGI reads evidence': {'file': None},
 'Genomic pairs': {'file': 'aro_genomic_evidence',
                   'fields': ['Sample_tag',
                              'StarAMR_Detection_ID',
                              'RGI_Detection_ID',
                              'StarAMR_ARO',
                              'RGI_ARO',
                              'ARO_correspondence',
                              'StarAMR_scaffold',
                              'RGI_scaffold',
                              'Same_scaffold',
                              'Same_strand',
                              'StarAMR_orientation',
                              'RGI_orientation',
                              'StarAMR_low_bp',
                              'StarAMR_high_bp',
                              'RGI_ORF_low_bp',
                              'RGI_ORF_high_bp',
                              'RGI_aligned_low_bp',
                              'RGI_aligned_high_bp',
                              'ORF_overlap_bp',
                              'ORF_overlap_StarAMR_pct',
                              'ORF_overlap_RGI_pct',
                              'Aligned_overlap_bp',
                              'Aligned_overlap_StarAMR_pct',
                              'Aligned_overlap_RGI_pct',
                              'ORF_interval_relationship',
                              'Native_query_interval_agrees'],
                   'headers': ['Sample',
                               'StarAMR Detection ID',
                               'RGI Detection ID',
                               'StarAMR ARO',
                               'RGI ARO',
                               'ARO correspondence',
                               'StarAMR scaffold',
                               'RGI scaffold',
                               'Same scaffold',
                               'Same strand',
                               'StarAMR orientation',
                               'RGI orientation',
                               'StarAMR low (bp)',
                               'StarAMR high (bp)',
                               'RGI ORF low (bp)',
                               'RGI ORF high (bp)',
                               'RGI aligned low (bp)',
                               'RGI aligned high (bp)',
                               'ORF overlap (bp)',
                               'ORF overlap / StarAMR interval (%)',
                               'ORF overlap / RGI ORF (%)',
                               'Aligned overlap (bp)',
                               'Aligned overlap / StarAMR interval (%)',
                               'Aligned overlap / RGI aligned interval (%)',
                               'ORF interval relationship',
                               'Native query interval agrees'],
                   'widths': [24.0,
                              35.0,
                              35.0,
                              16.0,
                              16.0,
                              19.0,
                              35.0,
                              35.0,
                              35.0,
                              19.0,
                              19.0,
                              19.0,
                              15.0,
                              15.0,
                              15.0,
                              15.0,
                              15.0,
                              15.0,
                              15.0,
                              15.0,
                              15.0,
                              15.0,
                              15.0,
                              15.0,
                              19.0,
                              19.0]},
 'Ontology evidence': {'file': 'aro_ontology_summary',
                       'fields': ['Sample_tag',
 'ARO',
 'Detection_count',
 'Official_index_status',
 'Official_gene_families',
 'Official_drug_classes',
 'Official_resistance_mechanisms',
 'Classification_set_comparison',
 'Ontology_annotation_comparison',
 'Structural_comparison_status',
 'Ontology_name_changed',
 'Original_ARO_name',
 'Original_status',
 'Original_confers_resistance_to',
 'Original_confers_resistance_to_names',
 'Original_resistance_to_drug_classes',
 'Original_resistance_to_drug_classes_names',
 'Original_relationship_count',
 'Original_resistance_link_count',
 'Original_contextual_link_count',
 'Updated_CARD_ARO_name',
 'Updated_CARD_status',
 'Updated_CARD_confers_resistance_to',
 'Updated_CARD_confers_resistance_to_names',
 'Updated_CARD_resistance_to_drug_classes',
 'Updated_CARD_resistance_to_drug_classes_names',
 'Updated_CARD_relationship_count',
 'Updated_CARD_resistance_link_count',
 'Updated_CARD_contextual_link_count'],
                       'headers': ['Sample',
 'ARO',
 'Detections',
 'Official index status',
 'Official CARD gene families',
 'Official CARD drug classes',
 'Official CARD resistance mechanisms',
 'Official vs derived classes',
 'Ontology annotation change',
 'Ontology structure comparison',
 'Ontology name changed',
 'Original ontology name',
 'Original: status',
 'Original: resistance associations (AROs)',
 'Original: resistance associations (names)',
 'Original: derived drug classes (AROs)',
 'Original: derived drug classes (names)',
 'Original: relationship count',
 'Original: resistance link count',
 'Original: contextual link count',
 'Updated CARD name',
 'Updated CARD: status',
 'Updated CARD: resistance associations (AROs)',
 'Updated CARD: resistance associations (names)',
 'Updated CARD: derived drug classes (AROs)',
 'Updated CARD: derived drug classes (names)',
 'Updated CARD: relationship count',
 'Updated CARD: resistance link count',
 'Updated CARD: contextual link count'],
                       'widths': [24.0,
 16.0,
 15.0,
 19.0,
 39.0,
 39.0,
 39.0,
 21.0,
 19.0,
 19.0,
 19.0,
 26.0,
 19.0,
 39.0,
 39.0,
 39.0,
 39.0,
 15.0,
 15.0,
 15.0,
 26.0,
 19.0,
 39.0,
 39.0,
 39.0,
 39.0,
 15.0,
 15.0,
 15.0]},
 'Official classifications': {'file': 'aro_official_classifications',
                              'fields': ['Sample_tag',
                                         'ARO',
                                         'Category_type',
                                         'Category_ARO',
                                         'Category_name',
                                         'Mapping_status',
                                         'Candidate_category_AROs',
                                         'Index_record_numbers'],
                              'headers': ['Sample',
                                          'ARO',
                                          'Classification type',
                                          'Classification ARO',
                                          'Classification name',
                                          'Mapping status',
                                          'Candidate classification AROs',
                                          'CARD index record numbers'],
                              'widths': [24.0, 16.0, 20.0, 16.0, 39.0, 19.0, 19.0, 19.0]},
 'Detection links': {
     'file': 'detection_links',
     'fields': [
         'Preferred_name', 'ARO', 'Method',
         'Normalization_status', 'Scaffold_ID', 'Detection_ID'
     ],
     'headers': [
         'Resistance determinant', 'ARO', 'Detection method',
         'Normalization status', 'Scaffold ID', 'Detection ID'
     ],
     'widths': [32, 16, 20, 32, 48, 48]},
 'Normalization exceptions': {
     'file': 'unmapped_detections',
     'fields': [
         'Native_name', 'Method', 'Normalization_status',
         'Reference_type', 'Reference_ID', 'Normalization_note',
         'Scaffold_ID', 'Detection_ID'
     ],
     'headers': [
         'Native determinant', 'Detection method',
         'Normalization status', 'Reference type',
         'Reference ID', 'Normalization note',
         'Scaffold ID', 'Detection ID'
     ],
     'widths': [22, 18, 25, 21, 18, 34, 32, 34]},
 }

GUIDE = [['ARO and preferred name',
  'Antibiotic Resistance Ontology identifier; RGI supplies native AROs, StarAMR is mapped through argNorm. '
  'Display name uses updated CARD, falling back to the original ontology.'],
 ['Detection and method counts',
  'Individual detection records per method; reporting methods = number of methods with at least one '
  'detection. Counts are not physical gene-copy counts.'],
 ['Exact ARO agreement',
  'Grouping by identical standardized ARO within this sample, across StarAMR, RGI contig and RGI reads.'],
 ['Available / missing',
  'Available and missing counts, where shown, describe records with and without an available measurement. Individual numerical evidence is preserved in the analytical evidence TSVs. AMR determinants uses direct paired measurements.'],
 ['StarAMR identity / overlap (%)',
  'Native ResFinder %Identity and %Overlap fields. Overlap is the native reference-length measure; preserve '
  'values above 100 where reported.'],
 ['RGI contig identity (%)',
  'Native Best_Identities field (protein-level alignment identity); distinct from StarAMR nucleotide '
  'identity.'],
 ['RGI bitscores / ratio',
  'Best_Hit_Bitscore and Pass_Bitscore are native RGI fields. Ratio = best-hit bitscore / model-specific '
  'pass bitscore.'],
 ['Relative reference length (%)',
  'RGI native Percentage Length of Reference Sequence; a length ratio, not the same as alignment coverage.'],
 ['Reference / query alignment coverage (%)',
  'Derived from RGI supplementary protein alignment: covered positions on the relevant reference or '
  'predicted query, divided by its respective sequence length × 100.'],
 ['Interval length (bp)',
  'Inclusive genomic coordinate interval: high − low + 1. RGI complete ORF and reconstructed aligned region '
  'are separate intervals.'],
 ['Scaffold k-mer coverage',
  'Coverage value encoded in the metaSPAdes scaffold identifier; not read-mapping depth or organism '
  'abundance.'],
 ['RGI categories / models',
  'Native Cut_Off categories are counted across individual contig detections. Model type is shared by detections of the same ARO under the current CARD configuration. Other and missing category counts remain expandable when all counts are zero.'],
 ['Native mapped reads / MAPQ',
  'RGI gene mapping report: All Mapped Reads and Average MAPQ (Completely Mapped Reads). Native mapping '
  'counts and mapping-quality scale; not counts of distinct organisms.'],
 ['Native reference coverage (%)',
  'RGI gene mapping report: Average Percent Coverage. Keep separate from KMA depth and other breadth '
  'measures.'],
 ['KMA depth (×)',
  'Native depth from the KMA result for the reported reference allele. Statistics summarize available detection records.'],
 ['Histogram mean depth (×)',
  'Sum of depth × number of positions at that depth, divided by reference length, using the mapping coverage '
  'histogram. Includes zero-depth positions.'],
 ['10× breadth (%)',
  '100 × number of reference positions with depth ≥10 / reference length. Calculated for the reported reference allele. Statistics summarize available detection records.'],
 ['Scaffold count',
  'Number of distinct scaffold IDs linked to an ARO by assembly-based detections. RGI reads alone provide no '
  'scaffold association.'],
 ['Kraken2 assignments',
  'Native scaffold classification TaxID, name and rank, with taxonomy lookup. Classified and unclassified '
  'scaffold counts use distinct scaffold IDs.'],
 ['Kraken2 hit positions (%)',
  '100 × database-hit positions / nonambiguous k-mer positions. Min/max are across distinct associated '
  'scaffolds.'],
 ['Assigned clade positions (%)',
  "100 × positions assigned to the scaffold's taxon or its descendants / nonambiguous positions. Min/max are "
  'across distinct scaffolds.'],
 ['BLAST reference taxa',
  'TaxIDs and names from retained alignments overlapping the primary AMR interval, not necessarily the '
  'organism carrying the determinant.'],
 ['Primary interval overlap',
  'StarAMR uses the detection interval; RGI contig uses the reconstructed aligned region. Full = covered by '
  'one alignment; partial = some overlap but no single full alignment; no overlap = none in retained hits.'],
 ['Overlap (%) and genomic pairs',
  'Inclusive coordinate intersection / indicated interval length × 100. Exact ARO and physical overlap are '
  'separate; different-ARO overlapping pairs retain both assignments.'],
 ['Taxonomic correspondence',
  'Counts of detection–alignment associations by Kraken2/BLAST taxonomic relationship. Repeated associations '
  'are not independent reference taxa.'],
 ['Official CARD classifications',
  'Gene families, drug classes and mechanisms from CARD classification index/category resources. These are '
  'reference annotations.'],
 ['Original / updated ontology',
  'Adjusted annotations from the original argNorm ontology and updated CARD ontology are kept separately. Class-set '
  'comparisons use ARO identifiers. Contextual associations are not direct phenotype assignments. Expand the relevant ontology column groups for supporting evidence. Full relationships and paths remain in the analytical JSON.'],
 ['Normalization and traceability',
  'Detection IDs link the individual native records and derived evidence. Unmapped records are retained '
  'separately; RGI native AROs are not argNorm mappings.'],
 ['Numerical display',
  'Percentages are stored in percentage units (100 = 100%). Display precision is rounded for reading; '
  'technical TSVs retain their original numerical representation.']]

# Display-only column selection. Technical source names remain unchanged.
MAIN_FIELDS = ['Preferred_name', 'ARO', 'StarAMR_count', 'RGI_contig_count', 'RGI_reads_count', 'StarAMR_identity_direct_pct', 'StarAMR_overlap_direct_pct', 'RGI_contig_identity_direct_pct', 'RGI_contig_reference_coverage_direct_pct', 'RGI_reads_KMA_depth_direct', 'RGI_reads_10x_breadth_direct_pct', 'Official_drug_classes', 'Official_resistance_mechanisms', 'Official_gene_families', 'Original_confers_resistance_to_names', 'Updated_CARD_confers_resistance_to_names', 'Original_contextual_link_count', 'Updated_CARD_contextual_link_count']
HOST_FIELDS = ['Preferred_name',
 'ARO',
 'Associated_scaffold_count',
 'Kraken2_assignments',
 'Full_overlap_detection_count',
 'Partial_overlap_detection_count',
 'No_overlap_detection_count',
 'Primary_BLAST_reference_taxa',
 'Primary_BLAST_distinct_taxid_count',
 'Host_evidence_status',
 'Kraken2_hit_pct_nonambiguous_min',
 'Kraken2_hit_pct_nonambiguous_max',
 'Kraken2_clade_pct_nonambiguous_min',
 'Kraken2_clade_pct_nonambiguous_max',
 'Assembly_detection_count',
 'Associated_scaffolds',
 'Kraken2_classified_scaffold_count',
 'Kraken2_unclassified_scaffold_count',
 'Kraken2_other_status_scaffold_count',
 'Kraken2_assigned_taxids',
 'Kraken2_hit_pct_nonambiguous_available_scaffolds',
 'Kraken2_clade_pct_nonambiguous_available_scaffolds',
 'BLAST_unassessed_detection_count',
 'Primary_BLAST_distinct_accession_count',
 'Primary_BLAST_reference_accessions',
 'Primary_BLAST_reference_taxids',
 'Primary_BLAST_same_taxid_association_count',
 'Primary_BLAST_ancestor_association_count',
 'Primary_BLAST_descendant_association_count',
 'Primary_BLAST_different_branches_association_count',
 'Primary_BLAST_correspondence_unavailable_association_count',
 'Primary_BLAST_reference_taxid_unavailable_association_count']
HOST_LABELS = ['Resistance determinant',
 'ARO',
 'Distinct scaffolds',
 'Kraken2 assignments',
 'Full overlap count',
 'Partial overlap count',
 'No overlap count',
 'Overlapping BLAST reference taxa',
 'Distinct BLAST TaxIDs',
 'Interval evidence status',
 'K-mer hits min (%)',
 'K-mer hits max (%)',
 'Assigned clade min (%)',
 'Assigned clade max (%)',
 'Assembly detections',
 'Scaffold IDs',
 'Classified scaffolds',
 'Unclassified scaffolds',
 'Other scaffold status',
 'Kraken2 TaxIDs',
 'Scaffolds with hit %',
 'Scaffolds with clade %',
 'BLAST unassessed',
 'Distinct accessions',
 'BLAST reference accessions',
 'BLAST reference TaxIDs',
 'Same TaxID associations',
 'Ancestor associations',
 'Descendant associations',
 'Different branches',
 'Correspondence unavailable',
 'Reference TaxID unavailable']
HOST_NOTES = {'ARO': 'Standardized resistance ontology accession.',
 'Assembly_detection_count': 'Number of assembly-based detection records '
                             'associated with this ARO.',
 'Associated_scaffold_count': 'Unique associated scaffolds, not gene copies or '
                              'organisms.',
 'Associated_scaffolds': 'Full identifiers of distinct associated scaffolds.',
 'BLAST_unassessed_detection_count': 'Assembly detections without an available '
                                     'BLAST interval assessment.',
 'Full_overlap_detection_count': 'Detections with a primary BLAST alignment '
                                 'covering the full detected interval.',
 'Host_evidence_status': 'Summary of interval overlap and assessment '
                         'availability.',
 'Kraken2_assigned_taxids': 'Taxonomy identifiers assigned by Kraken2.',
 'Kraken2_assignments': 'Taxonomic assignments of associated assembly '
                        'scaffolds.',
 'Kraken2_clade_pct_nonambiguous_available_scaffolds': 'Integer count of '
                                                       'scaffolds with an '
                                                       'available '
                                                       'assigned-clade '
                                                       'percentage.',
 'Kraken2_clade_pct_nonambiguous_max': 'Maximum assigned-taxon and descendant '
                                       'hit percentage across associated '
                                       'scaffolds.',
 'Kraken2_clade_pct_nonambiguous_min': 'Minimum assigned-taxon and descendant '
                                       'hit percentage across associated '
                                       'scaffolds.',
 'Kraken2_classified_scaffold_count': 'Number of scaffolds classified by '
                                      'Kraken2.',
 'Kraken2_hit_pct_nonambiguous_available_scaffolds': 'Integer count of '
                                                     'scaffolds with an '
                                                     'available hit '
                                                     'percentage.',
 'Kraken2_hit_pct_nonambiguous_max': 'Maximum database-hit positions / '
                                     'nonambiguous positions across associated '
                                     'scaffolds.',
 'Kraken2_hit_pct_nonambiguous_min': 'Minimum database-hit positions / '
                                     'nonambiguous positions across associated '
                                     'scaffolds.',
 'Kraken2_other_status_scaffold_count': 'Scaffolds in other Kraken2 status '
                                        'categories.',
 'Kraken2_unclassified_scaffold_count': 'Number of scaffolds reported as '
                                        'unclassified by Kraken2.',
 'No_overlap_detection_count': 'Assessed detections without primary BLAST '
                               'interval overlap.',
 'Partial_overlap_detection_count': 'Detections with partial but no full '
                                    'primary BLAST interval overlap.',
 'Preferred_name': 'Preferred resistance determinant name.',
 'Primary_BLAST_ancestor_association_count': 'Primary overlapping associations '
                                             'in the ancestor correspondence '
                                             'category.',
 'Primary_BLAST_correspondence_unavailable_association_count': 'Primary '
                                                               'overlapping '
                                                               'associations '
                                                               'without '
                                                               'assessable '
                                                               'taxonomic '
                                                               'correspondence.',
 'Primary_BLAST_descendant_association_count': 'Primary overlapping '
                                               'associations in the descendant '
                                               'correspondence category.',
 'Primary_BLAST_different_branches_association_count': 'Primary overlapping '
                                                       'associations assigned '
                                                       'to different taxonomic '
                                                       'branches.',
 'Primary_BLAST_distinct_accession_count': 'Number of distinct overlapping '
                                           'primary BLAST reference '
                                           'accessions.',
 'Primary_BLAST_distinct_taxid_count': 'Number of distinct overlapping '
                                       'reference taxonomy identifiers.',
 'Primary_BLAST_reference_accessions': 'Full overlapping primary BLAST '
                                       'reference accessions.',
 'Primary_BLAST_reference_taxa': 'Taxa of reference sequences with overlapping '
                                 'primary BLAST alignments. Not confirmed '
                                 'hosts.',
 'Primary_BLAST_reference_taxid_unavailable_association_count': 'Primary '
                                                                'overlapping '
                                                                'associations '
                                                                'lacking '
                                                                'reference '
                                                                'TaxID '
                                                                'evidence.',
 'Primary_BLAST_reference_taxids': 'Taxonomy identifiers associated with '
                                   'overlapping primary BLAST references.',
 'Primary_BLAST_same_taxid_association_count': 'Primary overlapping '
                                               'associations classified as '
                                               'same TaxID.'}
STATUS_LABELS = {'all_detections_full_overlap':'All full', 'some_detections_full_overlap':'Some full',
                 'partial_overlap_without_full':'Partial only', 'no_detection_overlap':'No overlap',
                 'assessment_incomplete':'Assessment incomplete', 'not_applicable_reads_only':'Reads only — N/A'}
PATTERNS = [(1,0,0,'StarAMR only'),(0,1,0,'RGI contig only'),(0,0,1,'RGI reads only'),
            (1,1,0,'StarAMR + contig'),(1,0,1,'StarAMR + reads'),(0,1,1,'Contig + reads'),(1,1,1,'All three')]
EXTRA_GUIDE = [
    ('Distinct scaffolds', 'Each scaffold ID is counted once per ARO, even when StarAMR and RGI contig report it separately or when multiple detections share it. This is not a gene-copy or organism count. Potential hosts includes AROs with assembly-based detections, even when taxonomic evidence is unavailable. Reads-only AROs remain in all applicable evidence tables.'),
    ('Kraken2 min / max', 'Both extrema summarize available measurements across distinct scaffolds linked to the ARO, not across detection records. They may come from different scaffolds. Neither is a probability or a criterion for inclusion. Expand the supporting columns in Potential hosts for the remaining host evidence.'),
    ('Interval count and status', 'Full, partial and no overlap are counts of assembly detection records, each classified by its best overlap with retained BLAST alignments. All full = every assessed detection fully covered and none unassessed; some full = full overlap for only part of the group; partial only = partial but no full overlap; no overlap = none. Incomplete assessment is kept distinct. Status is a summary, not a host confidence rating.'),
    ('Reference TaxID count', 'Number of distinct available TaxIDs among BLAST reference alignments overlapping the primary AMR interval. Multiple alignments or detection–alignment associations to one taxon do not increase this count.'),
    ('Main-sheet StarAMR / RGI contig measurements', 'StarAMR identity and overlap use native ResFinder percentages. RGI identity is protein-level Best_Identities; reference alignment coverage is reconstructed from aligned reference positions over reference length. Direct paired values are displayed for single or identical profiles. Multiple indicates differing profiles; individual observations remain in the method evidence worksheets.'),
    ('Main-sheet KMA depth / 10× breadth', 'Native KMA depth and calculated 10× breadth are displayed directly for single or identical detection profiles. Our current CARD reference configuration supplies one reference allele per detection. Depth shading is relative to the sample maximum. 10× defines the breadth measure; it is not an exclusion rule.'),
    ('Contextual resistance links', 'Original and updated ontology contextual link counts come from associated_resistance_links in the underlying ontology evidence. These summarize relationships through associated terms, not necessarily direct resistance annotations of the detected determinant. Full paths and target-level detail remain in the analytical ontology JSON; planned detailed evidence report will expose them.'),
    ('Expandable columns', 'Use Excel outline + / − controls above the table to show or hide additional CARD annotations or host summary metrics. All values remain stored; all technical TSV and JSON evidence remains unchanged.'),
]

# ===========================================================================
# 02 — Input loading and identifier integrity
# ===========================================================================
def load_tables(source):
    """Load all eight integrated TSVs with exact ordered schemas.

    Reject malformed rows and mixed sample tags. Empty inputs use the directory
    name as the sample tag, matching the existing report contract."""
    tables = {}
    for stem, expected in SCHEMAS.items():
        path = source / (stem + '.tsv')
        with path.open(encoding='utf-8-sig', newline='') as f:
            reader = csv.DictReader(f, delimiter='\t')
            if reader.fieldnames != expected:
                raise ValueError(f'Unexpected schema: {path.name}. No report written.')
            data = list(reader)
            if any(None in r or None in r.values() for r in data):
                raise ValueError(f'Malformed row: {path.name}')
            tables[stem] = data
    tags = {r['Sample_tag'] for data in tables.values() for r in data}
    if len(tags) > 1:
        raise ValueError(f'Multiple samples in input: {tags}')
    return (next(iter(tags)) if tags else source.name), tables


def unique(rows, key):
    """Index rows by a required identifier; reject duplicate keys rather than silently overwrite evidence."""
    result = {r[key]: r for r in rows}
    if len(result) != len(rows):
        raise ValueError(f'Duplicate {key} in lookup')
    return result






# ===========================================================================
# 03 — Individual method evidence: StarAMR, RGI contig and RGI reads
# ===========================================================================
CONTIG_COLUMNS = [('Preferred_name', 'Resistance determinant', 29),
 ('ARO', 'ARO', 16),
 ('source_Cut_Off', 'Detection category', 13),
 ('source_Model_type', 'Model type', 23),
 ('source_SNPs_in_Best_Hit_ARO', 'Reported SNPs', 25),
 ('source_Best_Identities', 'Protein identity (%)', 14),
 ('Reference_alignment_coverage_pct', 'Reference alignment coverage (%)', 18),
 ('Query_alignment_coverage_pct', 'Query alignment coverage (%)', 18),
 ('RGI_bitscore_ratio', 'Bitscore ratio', 14),
 ('Scaffold_ID', 'Scaffold ID', 29),
 ('source_Best_Hit_Bitscore', 'Best-hit bitscore', 15),
 ('source_Pass_Bitscore', 'Pass bitscore', 15),
 ('source_Percentage Length of Reference Sequence',
  'Relative reference length (%)',
  18),
 ('RGI_alignment_evalue', 'Alignment E-value', 16),
 ('Prodigal_ORF_name', 'Prodigal ORF name', 32),
 ('Prodigal_partial_code', 'Prodigal partial code', 14),
 ('source_Start', 'Native start (bp)', 15),
 ('source_Stop', 'Native stop (bp)', 15),
 ('source_Orientation', 'Native orientation', 14),
 ('Coordinate_interval_length_bp', 'Genomic interval (bp)', 17),
 ('Scaffold_kmer_coverage', 'Scaffold k-mer coverage', 17),
 ('Detection_ID', 'Detection ID', 32),
 ('Sample_tag', 'Sample tag', 26)]

CONTIG_NUMERIC_FIELDS = {'Coordinate_interval_length_bp',
 'Query_alignment_coverage_pct',
 'RGI_alignment_evalue',
 'RGI_bitscore_ratio',
 'Reference_alignment_coverage_pct',
 'Scaffold_kmer_coverage',
 'source_Best_Hit_Bitscore',
 'source_Best_Identities',
 'source_Pass_Bitscore',
 'source_Percentage Length of Reference Sequence',
 'source_Start',
 'source_Stop'}

CONTIG_SUPPORTING_FIELDS = set(['source_Best_Hit_Bitscore',
 'source_Pass_Bitscore',
 'source_Percentage Length of Reference Sequence',
 'RGI_alignment_evalue',
 'Prodigal_ORF_name',
 'Prodigal_partial_code',
 'source_Start',
 'source_Stop',
 'source_Orientation',
 'Coordinate_interval_length_bp',
 'Scaffold_kmer_coverage',
 'Detection_ID',
 'Sample_tag'])


# One worksheet row represents one reported detection.
# ARO assignment is not required for numerical evidence.
STARAMR_COLUMNS = [
    ("Preferred_name", "Resistance determinant", 32),
    ("ARO", "ARO", 16),
    ("source_%Identity", "Nucleotide identity (%)", 19),
    ("source_%Overlap", "Reference overlap (%)", 19),
    ("Coordinate_interval_length_bp", "Interval length (bp)", 18),
    ("Scaffold_kmer_coverage", "Scaffold k-mer coverage", 20),
    ("Scaffold_ID", "Scaffold ID", 48),
    ("source_Gene", "Native gene name", 26),
    ("source_Accession", "Reference accession", 21),
    ("HSP_length_bp", "HSP length (bp)", 17),
    ("Reference_length_bp", "Reference length (bp)", 18),
    ("source_Start", "Native start (bp)", 17),
    ("source_End", "Native end (bp)", 17),
    ("Coordinate_orientation", "Orientation", 15),
    ("Scaffold_length_bp", "Scaffold length (bp)", 19),
    ("Nearest_boundary_distance_bp", "Nearest boundary distance (bp)", 23),
    ("Normalization_status", "Normalization status", 30),
    ("Detection_ID", "Detection ID", 48),
]



# Keep numerical measurements separate from textual identifiers.
STARAMR_NUMERIC_FIELDS = {
    "source_%Identity", "source_%Overlap", "Scaffold_kmer_coverage",
    "Coordinate_interval_length_bp", "HSP_length_bp",
    "Reference_length_bp", "source_Start", "source_End",
    "Scaffold_length_bp", "Nearest_boundary_distance_bp",
}

# The primary view ends at Scaffold ID; supporting evidence is expandable.
STARAMR_SUPPORTING_FIELDS = {key for key, _, _ in STARAMR_COLUMNS[7:]}

STARAMR_NOTES = {
    "Preferred_name": "Preferred assigned ARO name; native gene name when unmapped.",
    "ARO": "Assigned ARO identifier. Blank means unassigned, not absent detection.",
    "source_%Identity": "Native ResFinder nucleotide alignment identity, in percent.",
    "source_%Overlap": "Native ResFinder reference overlap, in percent. Values above 100 may occur.",
    "Coordinate_interval_length_bp": "Inclusive genomic interval length in base pairs.",
    "Scaffold_kmer_coverage": "Assembly-derived scaffold k-mer coverage, not read-mapping depth.",
    "Scaffold_ID": "Full identifier of the assembly scaffold containing this detection.",
    "source_Gene": "Native ResFinder gene name before ARO name substitution.",
    "source_Accession": "Native ResFinder reference accession.",
    "HSP_length_bp": "Native reported HSP length, in base pairs.",
    "Reference_length_bp": "Native reported reference sequence length, in base pairs.",
    "source_Start": "Native genomic start coordinate, in base pairs.",
    "source_End": "Native genomic end coordinate, in base pairs.",
    "Coordinate_orientation": "Orientation derived from native genomic coordinates.",
    "Scaffold_length_bp": "Assembly scaffold length in base pairs.",
    "Nearest_boundary_distance_bp": "Distance to the nearest scaffold boundary, in base pairs. Not proof of completeness.",
    "Normalization_status": "ARO mapping outcome from the corresponding detection link.",
    "Detection_ID": "Unique detection identifier linking this row to supporting evidence.",
}


def staramr_value(key, text):
    """Convert measurements to Excel numbers, preserving missing and zero.

    Reference accessions and other identifiers remain text.
    No scientific filtering or measurement rounding is performed.
    """
    from decimal import Decimal

    if text == "":
        return None
    if key not in STARAMR_NUMERIC_FIELDS:
        return text

    native = Decimal(text)
    if not native.is_finite():
        raise ValueError(f"Nonfinite StarAMR measurement: {key}")

    if key.endswith("_bp") or key in ("source_Start", "source_End"):
        if native != native.to_integral_value():
            raise ValueError(f"Noninteger StarAMR coordinate or length: {key}")

    return int(native) if native == native.to_integral_value() else float(native)


def staramr_format(key, text, value):
    """Apply display precision without changing the stored measurement."""
    from decimal import Decimal

    if value is None or key not in STARAMR_NUMERIC_FIELDS:
        return "General"
    if isinstance(value, int):
        return "0"

    native = Decimal(text)
    places = max(2, 1 - native.adjusted()) if native else 2
    return "0." + "0" * places


def staramr_spec(path, tag, byaro, links):
    """Construct individual StarAMR evidence without ARO aggregation.

    Identity and overlap retain native percentage units.
    Genomic lengths and distances are in bp.
    K-mer coverage is assembly-derived, not mapping depth.
    Unmapped detections retain native names and measurements.
    """
    import csv

    fields, labels, widths = map(list, zip(*STARAMR_COLUMNS))
    required = (
        set(fields) - {"Preferred_name", "Normalization_status"}
    ) | {"Sample_tag", "Gene", "Detection_source"}

    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=chr(9))
        if not required <= set(reader.fieldnames or []):
            raise ValueError("Missing StarAMR evidence fields")
        observed = unique(list(reader), "Detection_ID")

    expected = {
        identifier: link for identifier, link in links.items()
        if link["Method"] == "StarAMR"
    }

    if set(observed) != set(expected):
        raise ValueError("StarAMR detection linkage mismatch")

    rows = []
    for identifier, row in observed.items():
        link = expected[identifier]

        # Require correspondence to the integrated detection inventory.
        if (
            row["Sample_tag"] != tag
            or link["Sample_tag"] != tag
            or row["Detection_source"].casefold() != "staramr"
            or row["ARO"] != link["ARO"]
            or row["Scaffold_ID"] != link["Scaffold_ID"]
        ):
            raise ValueError(
                f"StarAMR evidence correspondence mismatch: {identifier}"
            )

        record = dict(row)
        record["Preferred_name"] = (
            byaro[row["ARO"]]["Preferred_name"]
            if row["ARO"] else row["Gene"]
        )
        record["Normalization_status"] = link["Normalization_status"]
        rows.append(record)

    rows.sort(key=lambda row: (
        row["Preferred_name"].casefold(),
        row["ARO"],
        row["Detection_ID"],
    ))

    return "StarAMR evidence", fields, labels, widths, rows


def contig_spec(path, tag, byaro, links):
    """Prepare one row per reported RGI contig detection.

    Check the detection inventory, sample and ARO against integrated links.
    Retain native gene names for unmapped records; preserve protein identity,
    alignment coverage and genomic evidence as separate fields."""
    import csv

    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=chr(9))
        fields, labels, widths = map(list, zip(*CONTIG_COLUMNS))
        required = set(fields) - {"Preferred_name"}
        if not required <= set(reader.fieldnames or []):
            raise ValueError("Missing contig evidence fields")
        records = list(reader)

    expected = {
        identifier: link
        for identifier, link in links.items()
        if link["Method"] == "RGI_contig"
    }

    observed = unique(records, "Detection_ID")

    if set(observed) != set(expected):
        raise ValueError("Contig detection linkage mismatch")

    rows = []

    for identifier, row in observed.items():
        link = expected[identifier]

        if row["Sample_tag"] != tag or row["ARO"] != link["ARO"]:
            raise ValueError("Contig sample or ARO mismatch")

        record = dict(row)
        record["Preferred_name"] = (
            byaro[row["ARO"]]["Preferred_name"]
            if row["ARO"]
            else row["Gene"]
        )
        rows.append(record)

    rows.sort(key=lambda r: (
        r["Preferred_name"].casefold(),
        r["ARO"],
        r["Detection_ID"]
    ))

    return "RGI contig evidence", fields, labels, widths, rows

READS_COLUMNS = [('Preferred_name',
  'Resistance determinant',
  29,
  't',
  'Preferred determinant name from integrated AMR evidence.'),
 ('ARO', 'ARO', 16, 't', 'Antibiotic Resistance Ontology accession.'),
 ('KMA_template_identity_pct',
  'Template identity (%)',
  16,
  'd',
  'Native KMA identity relative to template length.'),
 ('KMA_template_coverage_pct',
  'Template coverage (%)',
  17,
  'd',
  'Native KMA assembled alignment length relative to template length. May '
  'exceed 100%.'),
 ('Percent Coverage',
  'Native reference breadth (%)',
  18,
  'd',
  'Native RGI percentage of reference positions with mapped coverage. Distinct '
  'from KMA template coverage.'),
 ('Completely Mapped Reads',
  'Mapped segments',
  16,
  'i',
  'Native RGI Completely Mapped Reads: reference-associated mapped BAM '
  'records, not necessarily complete read pairs.'),
 ('Average MAPQ (Completely Mapped Reads)',
  'Native mean MAPQ',
  17,
  'd',
  'Native RGI mean of KMA mapping-quality values. Not a percentage and not '
  'restricted to 60.'),
 ('KMA_depth',
  'KMA depth (×)',
  15,
  'd',
  'Native KMA assembly-derived depth. Distinct from BAM histogram mean depth.'),
 ('Histogram_breadth_10x_pct',
  '10× breadth (%)',
  16,
  'd',
  'Percentage of reference positions with BAM histogram depth at least 10. '
  'Descriptive, not an exclusion threshold.'),
 ('KMA_query_identity_pct',
  'Query identity (%)',
  17,
  'd',
  'Native KMA identity relative to assembled query length.'),
 ('KMA_query_coverage_pct',
  'Query coverage (%)',
  17,
  'd',
  'Native KMA template-to-query length percentage. May exceed 100%.'),
 ('Reference Length',
  'Reference length (bp)',
  18,
  'i',
  'Native RGI reference sequence length.'),
 ('Length Coverage (bp)',
  'Covered reference length (bp)',
  19,
  'i',
  'Native number of reference positions with mapped coverage.'),
 ('KMA_alignment_query_length_bp',
  'Aligned query length (bp)',
  19,
  'i',
  'Ungapped query length measured directly from the KMA alignment. '
  'Correspondence with native KMA consensus length is checked.'),
 ('KMA_alignment_identical_bases',
  'Identical aligned bases',
  18,
  'i',
  'Identical canonical bases measured from the KMA alignment.'),
 ('KMA_score',
  'KMA score',
  16,
  'i',
  'Native reported KMA score. In the assembled branch this is the assembly '
  'score, whereas expected score and q/p originate from template scoring.'),
 ('KMA_expected_score',
  'KMA expected score',
  18,
  'i',
  'Native expected score from pre-assembly template scoring. Not an expected '
  'sequencing depth.'),
 ('KMA_q_value',
  'KMA q-value',
  16,
  'd',
  'Native KMA template-level chi-square statistic. Not an FDR-adjusted '
  'p-value.'),
 ('KMA_p_value',
  'KMA p-value',
  17,
  'p',
  'Native approximate KMA statistical p-value. Very small values can be '
  'reported at its numerical limit of 1E-26. Not a phenotype probability.'),
 ('Mapped Reads with Flanking Sequence',
  'Reference-associated unmapped segments',
  24,
  'i',
  'Native RGI field labelled Mapped Reads with Flanking Sequence. Obtained '
  'from reference-associated unmapped BAM counts.'),
 ('Alignment_MAPQ_min',
  'Minimum MAPQ',
  15,
  'i',
  'Minimum mapping-quality value among the inspected alignment records.'),
 ('Alignment_MAPQ_median',
  'Median MAPQ',
  15,
  'd',
  'Median mapping-quality value among the inspected alignment records.'),
 ('Alignment_MAPQ_max',
  'Maximum MAPQ',
  15,
  'i',
  'Maximum mapping-quality value among the inspected alignment records.'),
 ('Alignment_MAPQ_zero_count',
  'MAPQ 0 records',
  16,
  'i',
  'Number of inspected records with MAPQ zero.'),
 ('Alignment_MAPQ_255_count',
  'MAPQ 255 records',
  17,
  'i',
  'Number of records with unavailable mapping quality represented by MAPQ '
  '255.'),
 ('Histogram_mean_depth',
  'Histogram mean depth (×)',
  19,
  'd',
  'Mean per-position BAM histogram depth, including uncovered reference '
  'positions.'),
 ('Histogram_median_depth',
  'Histogram median depth (×)',
  19,
  'd',
  'Median per-position BAM histogram depth.'),
 ('Histogram_max_depth',
  'Histogram maximum depth (×)',
  19,
  'i',
  'Maximum per-position BAM histogram depth.'),
 ('Histogram_depth_SD',
  'Histogram depth SD (×)',
  19,
  'd',
  'Standard deviation of per-position BAM histogram depth.'),
 ('Histogram_breadth_5x_pct',
  '5× breadth (%)',
  16,
  'd',
  'Percentage of reference positions with histogram depth at least 5.'),
 ('Histogram_breadth_20x_pct',
  '20× breadth (%)',
  16,
  'd',
  'Percentage of reference positions with histogram depth at least 20.'),
 ('RGI_consensus_reporting_status',
  'Native DNA reporting status',
  27,
  't',
  'Availability of native RGI consensus DNA. Suppression does not necessarily '
  'mean KMA consensus is absent.'),
 ('KMA_lowercase_canonical_pct',
  'Lowercase canonical bases (%)',
  20,
  'd',
  'Percentage of consensus canonical bases represented in lowercase by KMA. '
  'Reflects native base-calling support rules.'),
 ('KMA_ambiguous_base_pct',
  'Ambiguous bases (%)',
  19,
  'd',
  'Percentage of consensus characters classified as ambiguous nucleotide '
  'bases.'),
 ('RGI_consensus_protein_reporting_status',
  'Native protein reporting status',
  27,
  't',
  'Availability of native RGI consensus protein.'),
 ('RGI_consensus_translation_method',
  'Translation method',
  23,
  't',
  'Reconstructed native translation procedure. complete_CDS denotes CDS '
  'translation mode, not proof of biological coding completeness.'),
 ('RGI_consensus_internal_stop_count',
  'Internal stop symbols',
  18,
  'i',
  'Internal stop symbols in the reported consensus protein. Blank means '
  'unassessed. Does not alone establish loss of biological function.'),
 ('RGI_consensus_ambiguous_AA_count',
  'Ambiguous amino acids (X)',
  20,
  'i',
  'Number of X residues in the reported consensus protein. Missing when not '
  'assessed.'),
 ('Reference Model Type',
  'Model type',
  25,
  't',
  'Native CARD resistance detection model type.'),
 ('Reference_encoded_ID',
  'CARD model ID',
  16,
  't',
  'Model identifier encoded in the native CARD reference header.'),
 ('Reference_NCBI_accession',
  'Source NCBI accession',
  23,
  't',
  'Accession encoded in the reference header. Not independently verified '
  'against NCBI.'),
 ('Reference Sequence',
  'Reference identifier',
  48,
  't',
  'Full native reference sequence identifier.'),
 ('Detection_ID',
  'Detection ID',
  36,
  't',
  'Pipeline identifier linking the individual detection to other evidence '
  'tables.')]


READS_TYPES = {field: kind for field, _, _, kind, _ in READS_COLUMNS}
READS_NOTES = {field: note for field, _, _, _, note in READS_COLUMNS}
READS_SUPPORTING_FIELDS = {row[0] for row in READS_COLUMNS[9:]}
READS_SHADED_FIELDS = {
    "KMA_template_identity_pct",
    "KMA_template_coverage_pct",
    "Percent Coverage",
    "Histogram_breadth_10x_pct",
}

def reads_value(field, raw):
    """Convert declared reads fields to Excel text, integers or floats.

    Blank means unavailable, not zero. Reject negative, nonfinite, noninteger
    counts and floats that overflow or underflow a nonzero measurement."""
    if raw == "":
        return None
    kind = READS_TYPES[field]
    if kind == "t":
        return raw
    value = Decimal(raw)
    if not value.is_finite() or value < 0:
        raise ValueError(f"Invalid reads measurement: {field}: {raw}")
    if kind == "i":
        if value != value.to_integral_value():
            raise ValueError(f"Noninteger reads count: {field}: {raw}")
        return int(value)
    result = float(value)
    if not math.isfinite(result) or (value != 0 and result == 0):
        raise ValueError(f"Unrepresentable reads measurement: {field}: {raw}")
    return result

def reads_format(field, raw, value):
    """Choose display precision from the native reads value and declared type.

    Keep scientific notation for p-values and avoid displaying small nonzero
    measurements as zero in the primary view; do not round the stored value."""
    if value is None or READS_TYPES[field] == "t":
        return "General"
    if READS_TYPES[field] == "i" or value == 0:
        return "0"
    native = Decimal(raw).normalize()
    if READS_TYPES[field] == "p":
        digits = len(native.as_tuple().digits)
        return "0" + ("." + "0" * (digits - 1) if digits > 1 else "") + "E+00"
    places = max(0, -native.as_tuple().exponent)
    if field not in READS_SUPPORTING_FIELDS:
        places = max(2, places) if round(value, 2) == 0 else 2
    else:
        places = min(places, max(2, 1 - native.adjusted()))
    return "0" + ("." + "0" * places if places else "")

def reads_spec(gene_path, allele_path, tag, byaro, links):
    """Join gene and allele evidence for one row per reported reads detection.

    Require one allele per detection in the current CARD configuration, exact
    ID coverage, matching sample/ARO, and equal query and consensus lengths.
    Preserve the allele measurements and adapt the reference identifier width."""
    import csv

    def load(path, required):
        """Load a reads evidence TSV with required fields and unique detection IDs."""
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter=chr(9))
            if not required <= set(reader.fieldnames or []):
                raise ValueError(f"Missing reads evidence fields: {path}")
            return unique(list(reader), "Detection_ID")

    fields, labels, widths = map(list, zip(
        *((f, h, w) for f, h, w, _, _ in READS_COLUMNS)
    ))

    genes = load(gene_path, {
        "Detection_ID", "Sample_tag", "ARO", "Gene"
    })

    alleles = load(
        allele_path,
        (set(fields) - {"Preferred_name"}) | {"Sample_tag", "KMA_consensus_length_bp"}
    )

    expected = {
        identifier: link
        for identifier, link in links.items()
        if link["Method"] == "RGI_reads"
    }

    if set(genes) != set(alleles) or set(genes) != set(expected):
        raise ValueError("Reads detection linkage mismatch")

    rows = []
    for identifier, gene in genes.items():
        allele = alleles[identifier]
        link = expected[identifier]

        if not (
            gene["Sample_tag"] == allele["Sample_tag"] == tag
            and gene["ARO"] == allele["ARO"] == link["ARO"]
        ):
            raise ValueError(f"Reads sample or ARO mismatch: {identifier}")

        if allele["KMA_alignment_query_length_bp"] != allele["KMA_consensus_length_bp"]:
            raise ValueError(f"Reads query/consensus length mismatch: {identifier}")
        record = dict(allele)
        record["Preferred_name"] = (
            byaro[gene["ARO"]]["Preferred_name"]
            if gene["ARO"] else gene["Gene"]
        )
        rows.append(record)

    rows.sort(key=lambda r: (
        r["Preferred_name"].casefold(), r["ARO"], r["Detection_ID"]
    ))

    longest = max(
        (len(row["Reference Sequence"]) for row in rows),
        default=0
    )
    widths[fields.index("Reference Sequence")] = min(
        90, max(48, math.ceil(longest * 1.15) + 4)
    )
    return "RGI reads evidence", fields, labels, widths, rows

# ===========================================================================
# 04 — Genomic pair correspondence
# ===========================================================================
PAIR_COLUMNS = [('Pair_StarAMR_name',
  'StarAMR determinant',
  27,
  'Preferred determinant name for the StarAMR detection.'),
 ('Pair_RGI_name',
  'RGI determinant',
  27,
  'Preferred determinant name for the RGI contig detection.'),
 ('ARO_correspondence',
  'ARO correspondence',
  18,
  'Exact means equal nonempty ARO accessions. Different means unequal '
  'accessions. Unavailable means at least one accession is missing.'),
 ('ORF_interval_relationship',
  'Interval relationship',
  24,
  'Relationship between the StarAMR interval and RGI predicted ORF. Different '
  'scaffolds have no directly comparable genomic coordinates.'),
 ('Same_strand',
  'Strand correspondence',
  20,
  'Orientation correspondence on the same scaffold. Blank means not '
  'assessable.'),
 ('ORF_overlap_bp',
  'ORF overlap (bp)',
  15,
  'Inclusive genomic overlap between StarAMR and the predicted RGI ORF. Blank '
  'for different scaffolds.'),
 ('ORF_overlap_StarAMR_pct',
  'ORF overlap / StarAMR (%)',
  20,
  'ORF overlap divided by the StarAMR interval length, multiplied by 100.'),
 ('ORF_overlap_RGI_pct',
  'ORF overlap / RGI (%)',
  19,
  'ORF overlap divided by the predicted RGI ORF length, multiplied by 100.'),
 ('Aligned_overlap_StarAMR_pct',
  'Aligned overlap / StarAMR (%)',
  21,
  'Physical RGI alignment overlap divided by the StarAMR interval length, '
  'multiplied by 100.'),
 ('Aligned_overlap_RGI_pct',
  'Aligned overlap / RGI (%)',
  20,
  'Physical RGI alignment overlap divided by the RGI aligned interval length, '
  'multiplied by 100.'),
 ('StarAMR_ARO',
  'StarAMR ARO',
  17,
  'Standardized ARO accession of the StarAMR detection.'),
 ('RGI_ARO', 'RGI ARO', 17, 'Standardized ARO accession of the RGI detection.'),
 ('StarAMR_scaffold',
  'StarAMR scaffold',
  47,
  'Full scaffold identifier associated with StarAMR.'),
 ('RGI_scaffold',
  'RGI scaffold',
  47,
  'Full scaffold identifier associated with RGI. May differ from the StarAMR '
  'scaffold.'),
 ('StarAMR_orientation',
  'StarAMR orientation',
  19,
  'Normalized genomic orientation of StarAMR.'),
 ('RGI_orientation',
  'RGI orientation',
  19,
  'Normalized genomic orientation of RGI.'),
 ('StarAMR_low_bp',
  'StarAMR low (bp)',
  17,
  'Lower inclusive genomic coordinate of the StarAMR interval.'),
 ('StarAMR_high_bp',
  'StarAMR high (bp)',
  17,
  'Upper inclusive genomic coordinate of the StarAMR interval.'),
 ('RGI_ORF_low_bp',
  'RGI ORF low (bp)',
  17,
  'Lower inclusive genomic coordinate of the predicted RGI ORF.'),
 ('RGI_ORF_high_bp',
  'RGI ORF high (bp)',
  17,
  'Upper inclusive genomic coordinate of the predicted RGI ORF.'),
 ('RGI_aligned_low_bp',
  'RGI aligned low (bp)',
  18,
  'Lower coordinate of the independently reconstructed physical aligned '
  'interval.'),
 ('RGI_aligned_high_bp',
  'RGI aligned high (bp)',
  18,
  'Upper coordinate of the independently reconstructed physical aligned '
  'interval.'),
 ('Aligned_overlap_bp',
  'Aligned overlap (bp)',
  18,
  'Inclusive overlap with the physical RGI aligned interval.'),
 ('Native_query_interval_agrees',
  'Native query interval correspondence',
  25,
  'Whether native RGI query coordinates equal reconstructed physical alignment '
  'coordinates. A difference does not itself indicate failed sequence '
  'correspondence QC.'),
 ('StarAMR_Detection_ID',
  'StarAMR Detection ID',
  40,
  'Pipeline identifier linking the individual StarAMR detection.'),
 ('RGI_Detection_ID',
  'RGI Detection ID',
  40,
  'Pipeline identifier linking the individual RGI detection.')]

PAIR_NOTES = {f: n for f, h, w, n in PAIR_COLUMNS}
PAIR_SUPPORTING_FIELDS = {x[0] for x in PAIR_COLUMNS[10:]}
PAIR_SHADED_FIELDS = {
    "ORF_overlap_StarAMR_pct",
    "ORF_overlap_RGI_pct",
    "Aligned_overlap_StarAMR_pct",
    "Aligned_overlap_RGI_pct",
}

def load_pair_names(star_path, contig_path, tag, links):
    """Recover native assembly detection names for genomic pair labels.

    Check unique IDs, sample, method, ARO and scaffold against integrated links.
    Require complete StarAMR and RGI contig detection coverage."""
    import csv

    names = {}

    expected = {
        identifier for identifier, link in links.items()
        if link["Method"] in ("StarAMR", "RGI_contig")
    }

    for method, path in (
        ("StarAMR", star_path),
        ("RGI_contig", contig_path),
    ):
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter=chr(9))

            required = {
                "Detection_ID", "Sample_tag", "ARO",
                "Scaffold_ID", "Gene"
            }

            if not required <= set(reader.fieldnames or []):
                raise ValueError(f"Missing gene-label fields: {path}")

            for row in reader:
                identifier = row["Detection_ID"]
                link = links[identifier]

                if identifier in names or not (
                    row["Sample_tag"] == link["Sample_tag"] == tag
                    and row["ARO"] == link["ARO"]
                    and row["Scaffold_ID"] == link["Scaffold_ID"]
                    and link["Method"] == method
                ):
                    raise ValueError(
                        f"Gene-label linkage mismatch: {identifier}"
                    )

                names[identifier] = row["Gene"]

    if set(names) != expected:
        raise ValueError("Incomplete genomic gene-label linkage")

    return names


def pair_spec(data, tag, byaro, links, native_names):
    """Present integrated StarAMR/RGI contig genomic pairs without recomputing overlap.

    Keep assigned ARO correspondence separate from physical interval evidence.
    Check pair uniqueness, detection linkage and scaffold consistency; retain
    native names for unmapped detections and blank unassessed strand values."""
    fields, labels, widths = map(list, zip(
        *((f, h, w) for f, h, w, n in PAIR_COLUMNS)
    ))

    rows = []
    seen = set()

    for raw in data:
        row = dict(raw)
        assert row["Sample_tag"] == tag

        sid = row["StarAMR_Detection_ID"]
        rid = row["RGI_Detection_ID"]

        if (sid, rid) in seen:
            raise ValueError("Duplicate genomic pair")

        seen.add((sid, rid))

        for prefix, method, identifier in (
            ("StarAMR", "StarAMR", sid),
            ("RGI", "RGI_contig", rid),
        ):
            link = links[identifier]
            aro = row[prefix + "_ARO"]

            if not (
                link["Method"] == method
                and link["Sample_tag"] == tag
                and link["ARO"] == aro
                and link["Scaffold_ID"] == row[prefix + "_scaffold"]
            ):
                raise ValueError("Genomic pair linkage mismatch")

            row["Pair_" + prefix + "_name"] = (
                byaro[aro]["Preferred_name"] if aro
                else native_names[identifier] or "Unmapped ARO"
            )

        same = row["StarAMR_scaffold"] == row["RGI_scaffold"]

        if str(row["Same_scaffold"]) != str(same):
            raise ValueError("Scaffold correspondence mismatch")

        if same == (
            row["ORF_interval_relationship"] == "different_scaffolds"
        ):
            raise ValueError("Interval relationship mismatch")

        row["Same_strand"] = {
            "True": "Same strand",
            "False": "Opposite strands",
            "": "",
        }[str(row["Same_strand"])]

        row["Native_query_interval_agrees"] = {
            "True": "Agrees",
            "False": "Differs",
            "": "",
        }[str(row["Native_query_interval_agrees"])]

        rows.append(row)

    return "Genomic pairs", fields, labels, widths, rows


# ===========================================================================
# 05 — Ontology, native annotation and official classifications
# ===========================================================================
ONTOLOGY_PRIMARY = {
    "Ontology evidence": [
        "Preferred_name",
        "ARO",
        "Ontology_annotation_comparison",
        "Original_confers_resistance_to_names",
        "Updated_CARD_confers_resistance_to_names",
        "Updated_context_summary",
        "Classification_set_comparison",
    ],
    "Official classifications": [
        "Preferred_name",
        "ARO",
        "Category_type",
        "Category_name",
        "Category_ARO",
        "Mapping_status",
    ],
}

ONTOLOGY_NOTES = {'Updated_context_summary': 'Contextual relationships with reachable resistance support in the '
                            'updated ontology. Inherited relationships are marked Via. These are '
                            'not direct phenotypic resistance assignments. Complete relationships, '
                            'including those without resistance support, remain in '
                            'ontology_evidence.json.',
 'Preferred_name': 'Preferred determinant name from the integrated AMR evidence.',
 'ARO': 'Antibiotic Resistance Ontology identifier; not a unique physical gene copy.',
 'Ontology_annotation_comparison': 'Comparison of annotation availability, determinant name and '
                                   'extracted resistance target and class ID sets. Not a complete '
                                   'structural comparison.',
 'Classification_set_comparison': 'Compares official CARD drug classes with updated '
                                  'ontology-derived classes by ARO ID.',
 'Category_type': 'Official CARD classification category: gene family, drug class or resistance '
                  'mechanism.',
 'Category_name': 'Official CARD classification name.',
 'Category_ARO': 'Mapped classification identifier in the CARD category resources.',
 'Mapping_status': 'Availability and ambiguity status of the category identifier mapping.',
 'Candidate_category_AROs': 'All candidate classification identifiers retained for provenance.',
 'Index_record_numbers': 'Source CARD index record numbers supporting the association.',
 'Structural_comparison_status': 'Availability status of the independent structural ontology '
                                 'comparison.',
 'Ontology_name_changed': 'Whether the original and updated term names differ, where comparable.',
 'Detection_count': 'Number of individual detections assigned this ARO in the sample.',
 'Official_index_status': 'Availability and multiplicity of matching official CARD index records.'}

for _track in ("Original", "Updated_CARD"):
    ONTOLOGY_NOTES.update({
        _track + "_status":
            "Ontology annotation availability. Annotated does not imply resistance targets were extracted.",
        _track + "_ARO_name":
            "Term name in this specific ontology resource.",
        _track + "_confers_resistance_to":
            "Extracted resistance target ARO identifiers using the custom annotation algorithm.",
        _track + "_confers_resistance_to_names":
            "Extracted resistance target names using adjusted argNorm categorization. May include drug categories. Blank does not establish susceptibility.",
        _track + "_resistance_to_drug_classes":
            "Derived class identifiers after custom class recognition and per-target selection.",
        _track + "_resistance_to_drug_classes_names":
            "Derived drug-class names, distinct from official CARD index classifications.",
        _track + "_relationship_count":
            "Number of extracted outgoing relationships of the term and its superclasses.",
        _track + "_resistance_link_count":
            "Number of explicit resistance relationships from the term and its superclasses.",
        _track + "_contextual_link_count":
            "Number of contextual resistance associations, not unique drug targets. Full supporting paths remain in the ontology JSON.",
    })



def load_report_ontology(path, tag, byaro, links, onto):
    """Load ontology JSON profiles and cross-check integrated annotation evidence.

    Require schema version 1, exact sample/ARO and detection inventories,
    matching annotation fields and ontology resource hash declarations, and
    consistent contextual link counts. Return profiles keyed by assigned ARO."""
    import json

    data = json.loads(path.read_text(encoding="utf-8"))
    profiles = data["profiles"]

    if data["schema_version"] != 1:
        raise ValueError("Unsupported ontology JSON schema")

    if data["sample_tag"] != tag or set(profiles) != set(byaro):
        raise ValueError("Ontology JSON sample/ARO mismatch")

    groups = {aro: set() for aro in byaro}
    unmapped = set()

    for detection_id, row in links.items():
        if row["ARO"]:
            groups[row["ARO"]].add(detection_id)
        else:
            unmapped.add(detection_id)

    if data["total_detections"] != len(links):
        raise ValueError("Ontology JSON detection count mismatch")

    if set(data["unmapped_detection_ids"]) != unmapped:
        raise ValueError("Unmapped detection mismatch")

    for aro, profile in profiles.items():
        ids = profile["detection_ids"]

        if len(ids) != len(set(ids)) or set(ids) != groups[aro]:
            raise ValueError(f"Ontology detection linkage mismatch: {aro}")

        annotation = profile["existing_annotations"]

        for track in ("Original", "Updated_CARD"):
            for field in (
                "status", "ARO_name",
                "confers_resistance_to",
                "confers_resistance_to_names",
                "resistance_to_drug_classes",
                "resistance_to_drug_classes_names",
            ):
                key = track + "_" + field

                if annotation["source_" + key] != onto[aro][key]:
                    raise ValueError(f"Ontology annotation mismatch: {aro}, {key}")

            if annotation["source_" + track + "_ontology_SHA256"] != data["resource_sha256"][track]:
                raise ValueError(f"Ontology resource mismatch: {aro}")

            associated = profile["ontology_tracks"][track]["associated_evidence"]

            expected = (
                str(len(associated["associated_resistance_links"]))
                if associated["term_status"] == "available"
                else ""
            )

            if onto[aro][track + "_contextual_link_count"] != expected:
                raise ValueError(f"Contextual count mismatch: {aro}")

        if annotation["source_Ontology_annotation_comparison"] != onto[aro]["Ontology_annotation_comparison"]:
            raise ValueError(f"Annotation comparison mismatch: {aro}")

    return profiles


def updated_context_summary(profile):
    """Describe stored updated-ontology contexts with reachable resistance links.

    Mark inherited context with Via and distinguish unavailable terms from no
    resistance-linked context. Do not assign direct resistance to a subunit."""
    associated = profile["ontology_tracks"]["Updated_CARD"]["associated_evidence"]

    if associated["term_status"] != "available":
        return "Term unavailable"

    labels = {
        "inner_membrane_protein_of": "Inner membrane component of",
        "outer_membrane_protein_of": "Outer membrane component of",
        "periplasmic_adaptor_protein_of": "Periplasmic adaptor of",
        "part_of": "Part of",
        "participates_in": "Participates in",
    }

    descriptions = []

    for context in associated["associated_contexts"]:
        if context["resistance_link_count"] == 0:
            continue

        relation = context["relationship"]
        label = labels.get(
            relation, relation.replace("_", " ").capitalize()
        )

        text = label + ": " + context["associated_name"]

        if context["source_scope"] != "detected_term":
            text = "Via " + context["source_name"] + ": " + text

        descriptions.append(text)

    return "\n".join(descriptions) if descriptions else "No resistance-linked context"


def ontology_display(key, value, record):
    """Render ontology values and availability labels for Excel only.

    Keep unavailable terms distinct from no extracted targets. Reformat parallel
    ID/name lists only when the separator count permits correspondence."""
    if key in CLASS_DIFFERENCE_FIELDS:
        return value
    if key.startswith("Native_"):
        return native_display(key, value, record)
    if key == "Ontology_name_changed":
        return {
            True: "Name changed",
            False: "Same name",
            None: "Not comparable",
        }.get(value, value)

    if key == "Ontology_annotation_comparison":
        return {
            "unchanged": "Unchanged",
            "different": "Changed",
            "newer_only": "Updated only",
            "original_only": "Original only",
            "not_in_either": "Absent from both",
        }.get(value, value)

    if key == "Classification_set_comparison":
        return value.replace("_", " ").capitalize() if value else "Not compared"

    if key.endswith("_confers_resistance_to_names"):
        track = key.removesuffix("_confers_resistance_to_names")

        if value is None:
            status = record[track + "_status"]
            return (
                "None extracted" if status == "annotated"
                else "Term unavailable" if status == "not_in_ontology"
                else "Unavailable: " + status
            )

    if key.endswith((
        "_confers_resistance_to_names",
        "_resistance_to_drug_classes_names"
    )) and isinstance(value, str):

        ids = record[key.removesuffix("_names")]
        names = value.split(",")

        # Require matching ID and name counts before changing list separators.
        if ids and len(ids.split(",")) == len(names):
            return "; ".join(names)

    return value



ONTOLOGY_OMITTED = {'Detection_count',
 'Official_drug_classes',
 'Official_gene_families',
 'Official_resistance_mechanisms'}

ONTOLOGY_GROUPS = {'Ontology_annotation_comparison': ['Structural_comparison_status', 'Ontology_name_changed'],
 'Original_confers_resistance_to_names': ['Original_ARO_name',
                                          'Original_status',
                                          'Original_confers_resistance_to',
                                          'Original_resistance_to_drug_classes',
                                          'Original_resistance_to_drug_classes_names',
                                          'Original_relationship_count',
                                          'Original_resistance_link_count',
                                          'Original_contextual_link_count'],
 'Updated_CARD_confers_resistance_to_names': ['Updated_CARD_ARO_name',
                                              'Updated_CARD_status',
                                              'Updated_CARD_confers_resistance_to',
                                              'Updated_CARD_resistance_to_drug_classes',
                                              'Updated_CARD_resistance_to_drug_classes_names',
                                              'Updated_CARD_relationship_count',
                                              'Updated_CARD_resistance_link_count',
                                              'Updated_CARD_contextual_link_count'],
 'Classification_set_comparison': ['Official_index_status']}






NATIVE_FIELDS = (
    "ARO_name",
    "confers_resistance_to",
    "confers_resistance_to_names",
    "resistance_to_drug_classes",
    "resistance_to_drug_classes_names",
)

NATIVE_GROUP = [
    "Native_ARO_name",
    "Native_confers_resistance_to_names",
    "Native_confers_resistance_to",
    "Native_resistance_to_drug_classes_names",
    "Native_resistance_to_drug_classes",
]

NATIVE_METADATA = {
    "Native_annotation_comparison":
        ("Native vs adjusted Original", 26),
    "Native_ARO_name":
        ("Native argNorm name", 26),
    "Native_confers_resistance_to_names":
        ("Native resistance associations", 40),
    "Native_confers_resistance_to":
        ("Native resistance target IDs", 40),
    "Native_resistance_to_drug_classes_names":
        ("Native derived drug classes", 40),
    "Native_resistance_to_drug_classes":
        ("Native derived class IDs", 40),
}

ONTOLOGY_NOTES.update({
    "Native_annotation_comparison":
        "Compares stored unmodified argNorm categorization with adjusted Original annotations using determinant name and resistance target and class ARO sets. Both use the original ontology resource by pipeline design. Repeated class entries do not affect set comparison.",
    "Native_ARO_name":
        "Stored determinant name from native argNorm categorization. For RGI, categorization uses the native RGI-assigned ARO.",
    "Native_confers_resistance_to_names":
        "Stored native argNorm resistance target names, distinct from adjusted annotations.",
    "Native_confers_resistance_to":
        "Native argNorm resistance target identifiers. Original lists remain in the detection-level analytical TSVs.",
    "Native_resistance_to_drug_classes_names":
        "Native argNorm derived drug classes. Repeated IDs are displayed once when identifier/name correspondence permits. Exact original lists remain in the analytical TSVs.",
    "Native_resistance_to_drug_classes":
        "Native derived class identifiers. Repeated memberships may be consolidated for display only.",
})


def native_annotation_profiles(paths, tag, links):
    """Collect stored native argNorm annotations per assigned ARO.

    Require complete unique detection coverage across methods and consistent
    sample, method and ARO linkage. Reject conflicting native profiles for the
    same ARO; unmapped records do not become annotation groups."""
    profiles = {}
    seen = set()

    required = {
        "Sample_tag", "ARO", "Detection_ID",
        *("source_" + f for f in NATIVE_FIELDS)
    }

    for path, method in paths:
        with path.open(encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")

            if not required.issubset(reader.fieldnames or ()):
                raise ValueError(f"Missing native annotation fields: {path}")

            if len(reader.fieldnames) != len(set(reader.fieldnames)):
                raise ValueError(f"Duplicate input headers: {path}")

            for row in reader:
                identifier = row["Detection_ID"]
                aro = row["ARO"]

                if identifier in seen or identifier not in links:
                    raise ValueError(f"Unexpected detection: {identifier}")

                if (
                    row["Sample_tag"] != tag
                    or links[identifier]["ARO"] != aro
                    or links[identifier]["Method"] != method
                ):
                    raise ValueError(f"Native linkage mismatch: {identifier}")

                seen.add(identifier)

                if not aro:
                    continue

                values = {
                    "Native_" + field: row["source_" + field]
                    for field in NATIVE_FIELDS
                }

                if aro in profiles and profiles[aro] != values:
                    raise ValueError(f"Conflicting native annotations: {aro}")

                profiles[aro] = values

    if seen != set(links):
        raise ValueError("Incomplete native annotation detection inventory")

    return profiles


def native_comparison(row):
    """Compare native argNorm categorization with adjusted Original annotations.

    Compare availability, exact term names, and sets of target and class AROs.
    This compares annotations, not independent ARO assignments or phenotypes."""
    native_available = bool(row["Native_ARO_name"])
    adjusted_available = row["Original_status"] == "annotated"

    if not native_available and any(
        row["Native_" + field]
        for field in NATIVE_FIELDS
        if field != "ARO_name"
    ):
        raise ValueError("Partial native annotation without term name")

    if not native_available and not adjusted_available:
        return "Both unavailable"

    if not native_available:
        return "Native unavailable"

    if not adjusted_available:
        return "Adjusted unavailable"

    def ids(field):
        """Read comma-separated ARO identifiers as a set for annotation comparison."""
        return {
            value.strip()
            for value in row[field].split(",")
            if value.strip()
        }

    changes = []

    if row["Native_ARO_name"] != row["Original_ARO_name"]:
        changes.append("Name")

    if ids("Native_confers_resistance_to") != ids(
        "Original_confers_resistance_to"
    ):
        changes.append("Targets")

    if ids("Native_resistance_to_drug_classes") != ids(
        "Original_resistance_to_drug_classes"
    ):
        changes.append("Classes")

    return (
        "Same name and sets"
        if not changes
        else " + ".join(changes) + " differ"
    )


def add_native_spec(spec, profiles):
    """Extend the ontology worksheet with checked native annotation profiles.

    Require exact ARO coverage and retain the existing column order and widths
    with the native comparison and supporting fields inserted after identifiers."""
    name, fields, headers, widths, data = spec

    if {row["ARO"] for row in data} != set(profiles):
        raise ValueError("Native annotation ARO coverage mismatch")

    metadata = dict(zip(fields, zip(headers, widths)))
    metadata.update(NATIVE_METADATA)

    metadata["Original_confers_resistance_to_names"] = (
        "Adjusted Original associations", 37
    )

    metadata["Updated_CARD_confers_resistance_to_names"] = (
        "Adjusted updated associations", 37
    )

    new_fields = (
        fields[:2]
        + ["Native_annotation_comparison", *NATIVE_GROUP]
        + fields[2:]
    )

    rows = []

    for row in data:
        revised = {**row, **profiles[row["ARO"]]}
        revised["Native_annotation_comparison"] = native_comparison(revised)
        rows.append(revised)

    return (
        name, new_fields,
        [metadata[k][0] for k in new_fields],
        [metadata[k][1] for k in new_fields],
        rows,
    )


def native_display(key, value, record):
    """Format native argNorm annotation values while preserving availability.

    Consolidate repeated ID/name pairs for display only when the stored lists
    can be paired consistently; otherwise retain the original value."""
    if key == "Native_annotation_comparison":
        return value

    if not record["Native_ARO_name"]:
        return "Unavailable"

    if value is None:
        return "None extracted"

    if key == "Native_ARO_name":
        return value

    base = key.removesuffix("_names")
    ids = record[base].split(",")
    names = record[base + "_names"].split(",")

    # Reformat only when the stored parallel lists can
    # be paired consistently. Otherwise preserve the
    # exact source text instead of guessing.
    if len(ids) != len(names) or not all(ids) or not all(names):
        return value

    pairs = {}

    for identifier, name in zip(ids, names):
        if identifier in pairs and pairs[identifier] != name:
            return value
        pairs[identifier] = name

    return "; ".join(
        pairs.values() if key.endswith("_names") else pairs
    )





CLASS_DIFFERENCE_FIELDS = [
    "Classification_comparison_availability",
    "Official_only_class_evidence",
    "Derived_only_class_evidence",
]

CLASS_DIFFERENCE_METADATA = {
    "Classification_comparison_availability":
        ("Class comparison availability", 27),
    "Official_only_class_evidence":
        ("Official-only classes", 52),
    "Derived_only_class_evidence":
        ("Derived-only classes", 52),
}

ONTOLOGY_NOTES.update({
    "Classification_comparison_availability":
        "Availability of the stored official-versus-derived class comparison. An unavailable comparison is not an empty difference set.",
    "Official_only_class_evidence":
        "Official CARD classes absent from the adjusted updated derived set. Shows names, exact AROs and stored hierarchy relationships. These are annotation differences, not experimentally established phenotype differences.",
    "Derived_only_class_evidence":
        "Adjusted updated derived classes absent from the official CARD set. Hierarchy relationships are taken directly from the existing classification comparison JSON.",
})


def classification_difference_fields(profile, row):
    """Present stored official-only and derived-only class evidence and hierarchy.

    Use names only where supported by source ID/name associations. Preserve
    comparison availability and broader/narrower relationships; these are
    annotation differences, not experimentally established phenotypes."""
    comparison = profile["classification_comparison"]
    status = comparison["comparison_status"]

    result = {
        "Classification_comparison_availability":
            status.replace("_", " ").capitalize()
    }

    if status != "compared":
        result["Official_only_class_evidence"] = "Not compared"
        result["Derived_only_class_evidence"] = "Not compared"
        return result

    official_names = {}

    for association in profile["official_classifications"][
        "classification_associations"
    ]:
        if (
            association["category_type"] == "Drug Class"
            and association["mapping_status"] == "mapped"
        ):
            official_names.setdefault(
                association["category_aro"], set()
            ).add(association["category_name"])

    derived_ids = row[
        "Updated_CARD_resistance_to_drug_classes"
    ].split(",")

    derived_names = row[
        "Updated_CARD_resistance_to_drug_classes_names"
    ].split(",")

    derived_lookup = {}

    if len(derived_ids) == len(derived_names):
        for identifier, name in zip(derived_ids, derived_names):
            if identifier and name:
                derived_lookup.setdefault(identifier, set()).add(name)

    def format_entries(entries, names):
        """Format stored class-difference entries with names and hierarchy status."""

        if not entries:
            return "None"

        lines = []

        for entry in entries:

            identifier = entry["category_aro"]
            known_names = names.get(identifier, set())

            label = (
                " / ".join(sorted(known_names))
                if known_names else "Name unavailable"
            )

            line = f"{label} [{identifier}]"

            relationships = []

            if entry["broader_than"]:
                relationships.append(
                    "Broader than: " + "; ".join(entry["broader_than"])
                )

            if entry["narrower_than"]:
                relationships.append(
                    "Narrower than: " + "; ".join(entry["narrower_than"])
                )

            if not relationships:
                state = entry["hierarchy_status"]

                if state != "opposing_set_empty":
                    relationships.append(
                        state.replace("_", " ").capitalize()
                    )

            if relationships:
                line += " — " + "; ".join(relationships)

            lines.append(line)

        return "\n".join(lines)

    result["Official_only_class_evidence"] = format_entries(
        comparison["official_only"], official_names
    )

    result["Derived_only_class_evidence"] = format_entries(
        comparison["derived_only"], derived_lookup
    )

    return result


# Preferred-name provenance is already calculated by the
# analytical comparison producer. Expose it without recomputation.
ONTOLOGY_GROUPS["Ontology_annotation_comparison"] = [
    *ONTOLOGY_GROUPS["Ontology_annotation_comparison"],
    "Name_source",
]

NAME_SOURCE_LABELS = {
    "Updated_CARD": "Updated CARD",
    "Original": "Original ontology",
    "unavailable": "Unavailable",
}


def ontology_spec(name, layout, data, byaro, profiles):
    """Build ontology or official classification worksheet specifications.

    Use integrated preferred names and stored name provenance, check supported
    classification categories and ontology field coverage, and display context
    and class differences from the existing profiles rather than reassign AROs."""
    metadata = dict(zip(
        layout["fields"],
        zip(layout["headers"], layout["widths"])
    ))

    metadata["Preferred_name"] = (
        "Resistance determinant",
        26 if name == "Ontology evidence" else 29
    )

    metadata["Updated_context_summary"] = (
        "Updated resistance context", 40
    )

    primary = ONTOLOGY_PRIMARY[name]

    if name == "Ontology evidence":

        allowed_categories = {
            "AMR Gene Family",
            "Drug Class",
            "Resistance Mechanism",
        }

        for profile in profiles.values():
            for association in profile["official_classifications"][
                "classification_associations"
            ]:
                if association["category_type"] not in allowed_categories:
                    raise ValueError(
                        "Unexpected official classification type"
                    )

        fields = [
            field
            for key in primary
            for field in [key, *ONTOLOGY_GROUPS.get(key, [])]
        ]

        expected = (
            set(layout["fields"])
            - {"Sample_tag"}
            - ONTOLOGY_OMITTED
            | {"Preferred_name", "Updated_context_summary", "Name_source"}
        )

        if set(fields) != expected or len(fields) != len(expected):
            raise ValueError(
                "Incomplete or duplicate ontology layout fields"
            )

        fields += CLASS_DIFFERENCE_FIELDS

    else:
        fields = primary + [
            key for key in layout["fields"]
            if key not in primary and key != "Sample_tag"
        ]

    metadata.update({
        "Ontology_annotation_comparison":
            ("Adjusted Original vs updated", 26),
        "Original_status":
            ("Original annotation status", 22),
        "Updated_CARD_status":
            ("Updated annotation status", 22),
        "Original_confers_resistance_to_names":
            ("Original associations", 37),
        "Updated_CARD_confers_resistance_to_names":
            ("Updated associations", 37),
        "Original_contextual_link_count":
            ("Original contextual associations", 22),
        "Updated_CARD_contextual_link_count":
            ("Updated contextual associations", 22),
    })

    if name == "Ontology evidence":
        metadata["Name_source"] = (
            "Preferred name source", 23
        )
        metadata.update(CLASS_DIFFERENCE_METADATA)
        metadata["Official_index_status"] = (
            "Official index status", 27
        )

    rows = []

    for row in data:

        revised = {
            **row,
            "Preferred_name": byaro[row["ARO"]]["Preferred_name"],
        }

        if name == "Ontology evidence":
            # Use the authoritative name-selection provenance.
            # Do not infer the source from coincidentally equal names.
            revised["Name_source"] = byaro[row["ARO"]]["Name_source"]

            profile = profiles[row["ARO"]]

            revised["Updated_context_summary"] = (
                updated_context_summary(profile)
            )

            revised.update(
                classification_difference_fields(profile, revised)
            )

        rows.append(revised)

    return (
        name, fields,
        [metadata[k][0] for k in fields],
        [metadata[k][1] for k in fields],
        rows,
    )



def ontology_row_height(values, widths):
    """Estimate Excel row height in points from wrapped strings and column widths.

    Include supporting columns; this affects presentation, not evidence values."""
    required = 20

    for value, width in zip(values, widths):
        if not isinstance(value, str) or not value:
            continue

        capacity = max(8, int(width * 0.85) - 3)

        lines = sum(
            max(1, len(textwrap.wrap(part, width=capacity)))
            for part in value.splitlines()
        )

        required = max(required, 15 * lines + 5)

    return required


# ===========================================================================
# 06 — Detection traceability and normalization exceptions
# ===========================================================================
def detection_link_display(key, value):
    """Present readable method and normalization labels in Excel.

    ARO assignment is distinct from subsequent ontology annotation.
    Unknown status codes remain visible rather than being discarded.
    """
    labels = {
        "Method": {
            "StarAMR": "StarAMR",
            "RGI_contig": "RGI contig",
            "RGI_reads": "RGI reads",
        },
        "Normalization_status": {
            "argnorm_mapped": "argNorm mapped",
            "argnorm_mapping_recovered": "argNorm mapping recovered",
            "argnorm_not_normalized": "No verified ARO mapping",
            "not_applicable_native_ARO": "Native RGI ARO",
            "not_recorded": "Not recorded",
        },
    }

    return labels.get(key, {}).get(value, value)


def detection_link_names(rows, byaro, tag, sources,
                         exception_details=None):
    """Resolve readable names without changing analytical identities.

    Prefer the integrated ontology name for mapped AROs.
    Retain the native reported gene name when no preferred
    name exists, including detections without an assigned ARO.
    Verify detection correspondence before using native names.
    """
    import csv

    native = {}

    for method, path in sources.items():
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")

            for record in reader:
                identifier = record["Detection_ID"]
                if identifier in native:
                    raise ValueError(f"Duplicate evidence ID: {identifier}")

                if record["Sample_tag"] != tag:
                    raise ValueError(f"Evidence sample mismatch: {identifier}")

                native[identifier] = (method, record)

    if set(native) != {row["Detection_ID"] for row in rows}:
        raise ValueError("Detection link and evidence inventories disagree")

    result = []

    for row in rows:
        identifier = row["Detection_ID"]
        method, record = native[identifier]
        aro = row["ARO"]

        # Native names must belong to the same detection,
        # not merely another record with the same ARO.
        if row["Sample_tag"] != tag or row["Method"] != method:
            raise ValueError(f"Detection link mismatch: {identifier}")

        if record["ARO"].strip() != aro:
            raise ValueError(f"ARO mismatch: {identifier}")

        if method != "RGI_reads":
            if record["source_Contig"].strip() != row["Scaffold_ID"]:
                raise ValueError(f"Scaffold mismatch: {identifier}")

        preferred = byaro[aro]["Preferred_name"] if aro else ""
        name = preferred or record["Gene"]

        # Add a display name only; preserve the original link fields.
        # Retain diagnostic provenance only for unmapped
        # records. This does not assign a new ARO or modify
        # the underlying analytical detection.
        if exception_details is not None and not aro:
            if method == "StarAMR":
                reference_type = "ResFinder accession"
                reference_id = record["source_Accession"]
                note = record["source_Normalization_note"]
            elif method == "RGI_contig":
                reference_type = "CARD model ID"
                reference_id = record["source_Model_ID"]
                note = "Native ARO missing"
            else:
                # RGI reads allele linkage requires a valid ARO
                # before analytical evidence can be generated.
                # An unmapped read detection therefore indicates
                # inconsistent inputs under the current configuration.
                raise ValueError(
                    f"RGI reads detection without required ARO: {identifier}"
                )

            exception_details[identifier] = {
                **row,
                "Native_name": record["Gene"],
                "Reference_type": reference_type,
                "Reference_ID": reference_id,
                "Normalization_note": note,
            }

        result.append({**row, "Preferred_name": name})

    return result



# ===========================================================================
# 07 — Central ARO comparison: direct paired measurements
# ===========================================================================
# Both measurements describe the same individual observation.
# StarAMR and contig measurements originate from assembly evidence;
# reads measurements use the checked single-reference gene evidence.
DIRECT_PROFILE_FIELDS = {
    "StarAMR": (
        "StarAMR_count",
        ("source_%Identity", "source_%Overlap"),
        ("StarAMR_identity_direct_pct", "StarAMR_overlap_direct_pct"),
    ),
    "RGI_contig": (
        "RGI_contig_count",
        ("source_Best_Identities", "Reference_alignment_coverage_pct"),
        ("RGI_contig_identity_direct_pct",
         "RGI_contig_reference_coverage_direct_pct"),
    ),
    "RGI_reads": (
        "RGI_reads_count",
        ("Reads_KMA_depth", "Reads_breadth_10x_pct"),
        ("RGI_reads_KMA_depth_direct",
         "RGI_reads_10x_breadth_direct_pct"),
    ),
}


# These fields may contain a number, a missing/variation label or blank.
DIRECT_REPORT_FIELDS = {
    key
    for _, _, targets in DIRECT_PROFILE_FIELDS.values()
    for key in targets
}


def direct_profile(profiles):
    """Return two report values without constructing representative medians.

    Empty groups produce blank cells. Identical numerical profiles
    share their actual values. Differing profiles are marked in both
    columns to preserve the relationship between measurements.
    Missing values are distinguished from absence and numerical zero.

    Inputs are pairs of finite Decimal values or None.
    Output strings are converted to Excel values during presentation.
    """
    if not profiles:
        return "", ""

    if len(set(profiles)) == 1:
        return tuple(
            "Unavailable" if value is None else format(value, "f")
            for value in profiles[0]
        )

    label = (
        "Multiple / missing"
        if any(None in profile for profile in profiles)
        else "Multiple"
    )
    return label, label


def determinant_measurements(base, paths, tag, links):
    """Build report-only paired numerical profiles from analytical records.

    Validate sample, detection ID, method and assigned ARO correspondence.
    Unmapped detections remain in individual evidence sheets but cannot
    contribute to mapped determinant groups.

    Percentages retain percentage units; KMA depth retains native depth.
    No filters, thresholds or representative detections are introduced.
    """
    from collections import defaultdict
    from decimal import Decimal
    import csv

    result = {row["ARO"]: {} for row in base}

    for method, (count_key, sources, targets) in DIRECT_PROFILE_FIELDS.items():
        path = paths[method]

        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter=chr(9))
            required = {"Sample_tag", "ARO", "Detection_ID"} | set(sources)
            if method != "RGI_reads":
                required.add("Scaffold_ID")
            if not required <= set(reader.fieldnames or []):
                raise ValueError(f"Missing direct-profile fields: {method}")
            records = unique(list(reader), "Detection_ID")

        expected = {
            identifier: link for identifier, link in links.items()
            if link["Method"] == method
        }
        if set(records) != set(expected):
            raise ValueError(f"Direct-profile linkage mismatch: {method}")

        groups = defaultdict(list)

        for identifier, row in records.items():
            link = expected[identifier]
            if (
                row["Sample_tag"] != tag
                or link["Sample_tag"] != tag
                or row["ARO"] != link["ARO"]
                or (
                    method != "RGI_reads"
                    and row["Scaffold_ID"] != link["Scaffold_ID"]
                )
            ):
                raise ValueError(f"Direct-profile mismatch: {identifier}")

            if not row["ARO"]:
                continue
            if row["ARO"] not in result:
                raise ValueError(f"Unexpected mapped ARO: {identifier}")

            profile = []
            for key in sources:
                text = row[key]
                value = Decimal(text) if text != "" else None
                if value is not None and not value.is_finite():
                    raise ValueError(f"Nonfinite measurement: {identifier}, {key}")
                profile.append(value)

            groups[row["ARO"]].append(tuple(profile))

        for row in base:
            aro = row["ARO"]
            profiles = groups.get(aro, [])

            if len(profiles) != int(row[count_key]):
                raise ValueError(f"Direct-profile count mismatch: {method}, {aro}")

            result[aro].update(zip(targets, direct_profile(profiles)))

    return result


# ===========================================================================
# 08 — Report preparation and sample summary
# ===========================================================================
def prepare(source, contig_evidence, reads_gene, reads_allele, star_evidence, ontology_path):
    """Assemble the ordered worksheet specifications and sample summary.

    Use the authoritative integrated ARO groups; cross-check linked detection
    counts, scaffold counts, ontology profiles and individual evidence. Keep
    reads-only AROs out of Potential hosts and retain unmapped detection rows.
    Return (tag, specs, summary, patterns) without writing outputs."""
    tag, t = load_tables(source)
    base = t['amr_comparison']
    byaro = unique(base, 'ARO')
    host = unique(t['aro_host_evidence'], 'ARO')
    onto = unique(t['aro_ontology_summary'], 'ARO')
    cat = unique(t['aro_categorical_evidence'], 'ARO')
    links = unique(t['detection_links'], 'Detection_ID')
    if set(byaro) != set(host) or set(byaro) != set(onto):
        raise ValueError('ARO groups disagree across integrated tables')
    mapped = Counter(r['ARO'] for r in links.values() if r['ARO'])
    if mapped != Counter({r['ARO']:int(r['Total_detections']) for r in base}):
        raise ValueError('Detection links disagree with grouped counts')
    for r in base:
        a = r['ARO']
        if int(r['Associated_scaffold_count']) != int(host[a]['Associated_scaffold_count']):
            raise ValueError(f'Scaffold counts disagree: {a}')
    profiles = load_report_ontology(ontology_path, tag, byaro, links, onto)
    specs = []
    main = LAYOUTS['AMR determinants']
    headers = main['headers'] + ['Official CARD resistance mechanisms','Official CARD gene families',
                'Original antibiotic associations','Updated antibiotic associations',
                'Original contextual link count','Updated contextual link count']
    # Report actual paired observations rather than analytical medians.
    measurements = determinant_measurements(
        base,
        {
            "StarAMR": star_evidence,
            "RGI_contig": contig_evidence,
            "RGI_reads": reads_gene,
        },
        tag, links,
    )
    headers[5:11] = [
        "StarAMR identity (%)",
        "StarAMR overlap (%)",
        "RGI protein identity (%)",
        "RGI ref. alignment (%)",
        "KMA depth (×)",
        "10× breadth (%)",
    ]
    widths = main['widths'] + [34,36,40,40,16,16]
    widths[5:11] = [21, 21, 23, 23, 21, 21]
    specs.append(('AMR determinants', MAIN_FIELDS, headers, widths,
                  [{**r, **onto[r['ARO']], **measurements[r['ARO']]} for r in base]))
    hrows = []
    for r in base:
        if int(host[r['ARO']]['Assembly_detection_count']) == 0:
            continue
        h = {**r, **host[r['ARO']]}
        h['Host_evidence_status'] = STATUS_LABELS.get(h['Host_evidence_status'], h['Host_evidence_status'])
        hrows.append(h)
    specs.append(('Potential hosts', HOST_FIELDS, HOST_LABELS, [26, 16, 15, 36, 15, 15, 15, 65, 17, 23, 17, 17, 18, 18, 17, 58, 18, 19, 19, 20, 20, 20, 18, 19, 65, 32, 20, 20, 20, 19, 22, 22], hrows))
    for name, layout in LAYOUTS.items():
        # Method sheets use individual analytical evidence.
        if name == 'StarAMR evidence':
            specs.append(staramr_spec(star_evidence, tag, byaro, links))
            continue
        if name == 'RGI contig evidence':
            specs.append(contig_spec(contig_evidence, tag, byaro, links))
            continue
        if name == 'RGI reads evidence':
            specs.append(reads_spec(reads_gene, reads_allele, tag, byaro, links))
            continue
        if not layout['file']:
            continue
        data = t[layout['file']]
        if name == 'Detection links':
            exception_details = {}
            data = detection_link_names(
                data, byaro, tag, {
                    "StarAMR": star_evidence,
                    "RGI_contig": contig_evidence,
                    "RGI_reads": reads_gene,
                },
                exception_details=exception_details,
            )
        if name == 'Normalization exceptions':
            # Verify that the diagnostic sheet contains
            # exactly the analytically unmapped detections.
            ids = [row["Detection_ID"] for row in data]

            if (
                len(ids) != len(set(ids))
                or set(ids) != set(exception_details)
            ):
                raise ValueError("Exception inventory mismatch")

            resolved = []

            for row in data:
                details = exception_details[row["Detection_ID"]]

                if row["ARO"] or any(
                    details[key] != value
                    for key, value in row.items()
                ):
                    raise ValueError("Exception correspondence mismatch")

                resolved.append(details)

            data = resolved

        if name == 'Genomic pairs':
            specs.append(pair_spec(
                data, tag, byaro, links,
                load_pair_names(star_evidence, contig_evidence, tag, links)
            ))
            continue
        if name in ONTOLOGY_PRIMARY:
            specs.append(ontology_spec(name, layout, data, byaro, profiles))
            continue
        specs.append((name,layout['fields'],layout['headers'],layout['widths'],data))
    for name, fields, labels, widths, data in specs:
        if len(set(labels)) != len(labels) or not len(fields)==len(labels)==len(widths):
            raise ValueError(f'Invalid columns for {name}')
        for r in data:
            for k in fields:
                if k not in r:
                    raise ValueError(f'Missing {k} in {name}')
    native_profiles = native_annotation_profiles(
        [
            (star_evidence, "StarAMR"),
            (contig_evidence, "RGI_contig"),
            (reads_gene, "RGI_reads"),
        ],
        tag, links,
    )

    specs = [
        add_native_spec(spec, native_profiles)
        if spec[0] == "Ontology evidence" else spec
        for spec in specs
    ]

    counts = Counter(r['Method'] for r in links.values())
    patterns = Counter(tuple(int(int(r[k])>0) for k in ('StarAMR_count','RGI_contig_count','RGI_reads_count')) for r in base)
    summary = [len(base),len(links),counts['StarAMR'],counts['RGI_contig'],counts['RGI_reads'],len(hrows),len(base)-len(hrows)]
    return tag, specs, summary, patterns


# ===========================================================================
# 09 — Column visibility, redundancy audit and numeric presentation
# ===========================================================================
METHOD_SHEETS = {'StarAMR evidence', 'StarAMR summary', 'RGI contig evidence', 'RGI reads evidence'}




def hidden_columns(name, fields, rows):
    """Return one-based supporting column indices for the accepted V34 layout.

    Hiding a column changes the initial view only; its evidence remains stored."""
    if name in ONTOLOGY_PRIMARY:
        return {
            j for j, key in enumerate(fields, 1)
            if key not in ONTOLOGY_PRIMARY[name]
            and key != "Native_annotation_comparison"
        }
    if name == 'Genomic pairs':
        return {i for i, k in enumerate(fields, 1)
                if k in PAIR_SUPPORTING_FIELDS}
    if name == 'StarAMR evidence':
        return {i for i, k in enumerate(fields, 1)
                if k in STARAMR_SUPPORTING_FIELDS}
    if name == 'RGI reads evidence':
        return {i for i, k in enumerate(fields, 1)
                if k in READS_SUPPORTING_FIELDS}
    if name == 'RGI contig evidence':
        return {i for i, k in enumerate(fields, 1)
                if k in CONTIG_SUPPORTING_FIELDS}

    if name == 'AMR determinants':
        return set(range(14, 19))
    if name == 'Potential hosts':
        return set(range(11, 33))


    return set()


def audit_redundancy(specs):
    """Identify exact raw-value redundancy candidates in prepared worksheet rows.

    Report empty sheets, constant/blank/zero fields and nonconstant equal
    column vectors. Findings are descriptive, not scientific deletion criteria."""
    # Exact raw values, not rounded Excel display. Findings are candidates only.
    result = []
    for name, fields, labels, widths, rows in specs:
        if not rows:
            result.append((name, 'empty_sheet', '', '', 0, 'No data rows; retain schema'))
            continue
        vectors = {k: tuple(r[k] for r in rows) for k in fields}
        for k, values in vectors.items():
            if len(set(values)) == 1:
                kind = 'all_blank' if values[0] == '' else 'all_zero' if values[0] == '0' else 'constant'
                result.append((name, kind, k, '', len(rows), 'Review only; meaning may differ from other columns'))
        if len(rows) > 1:
            for a,b in combinations(fields,2):
                if len(set(vectors[a])) > 1 and vectors[a] == vectors[b]:
                    result.append((name, 'equal_columns', a, b, len(rows), 'Exact source-text equality; not proof of semantic equivalence'))
    return result


def number_value(key, text):
    """Convert report fields to Excel values using the existing field-name rules.

    Preserve blanks and text labels, handle selected boolean fields and reject
    nonfinite parsed numbers. Method-specific conversion is handled separately."""
    if text == '':
        return None
    if key in ('Same_scaffold','Same_strand','Native_query_interval_agrees','Ontology_name_changed'):
        return {'True':True,'False':False}.get(text,text)
    numeric = key in DIRECT_REPORT_FIELDS or key in CONTIG_NUMERIC_FIELDS or ('pct' in key.lower() or key.endswith(('_count','_bp','_median','_available_scaffolds')))
    if numeric and re.fullmatch(r'[+-]?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?',text):
        v = float(text) if any(c in text for c in '.eE') else int(text)
        if not math.isfinite(v):
            raise ValueError(f'Nonfinite value: {key}')
        return v
    return text


def display_format(key, value):
    """Choose an Excel number format without changing the stored measurement.

    Use the established precision rules for direct profiles, counts, coordinates,
    percentages, bitscores, ratios and alignment E-values."""
    # Display precision must not change stored measurement values.
    if key in DIRECT_REPORT_FIELDS and isinstance(value, (int, float)):
        from decimal import Decimal

        native = Decimal(str(value))
        if native == native.to_integral_value():
            return "0"
        places = max(2, 1 - native.adjusted())
        return "0." + "0" * places

    if isinstance(value,bool) or not isinstance(value,(int,float)):
        return 'General'
    if key.endswith('_count'):
        return '0'
    if 'clade_pct' in key.lower() or 'hit_pct_nonambiguous' in key:
        return '0.000000'
    if key in ('source_Start', 'source_Stop'):
        return '0'
    if key == 'RGI_alignment_evalue':
        return '0.000E+00'
    if key == 'source_Pass_Bitscore':
        return '0' if float(value).is_integer() else '0.000'
    if 'ratio' in key.lower():
        return '0.0000'
    if 'bitscore' in key.lower():
        return '0.000'
    if key.endswith('_bp') or 'interval_length_bp' in key.lower():
        return '0' if float(value).is_integer() else '0.0'
    return '0.00'


# ===========================================================================
# 10 — Excel rendering and saved-workbook QC
# ===========================================================================
def generate(source, output, prepared):
    """Render the prepared V34 workbook and check it after saving.

    Preserve worksheet order, values, units, notes, formatting and expandable
    evidence. Write native strings as text, reject overlong Excel text and refuse
    to overwrite. Reopen the workbook to check values and layout; remove a
    newly created incomplete workbook if writing or the local checks fail."""
    # Import Excel dependencies only when rendering a workbook.
    from openpyxl import Workbook, load_workbook
    from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
    from openpyxl.worksheet.table import Table, TableStyleInfo
    from openpyxl.formatting.rule import DataBarRule, ColorScaleRule
    from openpyxl.comments import Comment
    from openpyxl.utils import get_column_letter as col
    tag, specs, summary, patterns = prepared
    purple, blue, teal = '684A91','426B9B','277C73'
    wb = Workbook()
    overview = wb.active
    overview.title = 'Overview'
    overview.sheet_view.showGridLines = False
    overview.freeze_panes = 'A5'
    for i,w in enumerate([33,15,4,36,16,19],1):
        overview.column_dimensions[col(i)].width=w
    def write(ws, r, c, value):
        """Write an Excel cell without interpreting native strings as formulas.

        Reject text exceeding the Excel UTF-16 cell limit rather than truncate it."""
        if isinstance(value,str) and len(value.encode('utf-16-le'))//2 > 32767:
            raise ValueError(f'Excel text limit exceeded: {ws.title}!{col(c)}{r}; original TSV retained')
        cell=ws.cell(r,c,value)
        if isinstance(value,str):
            cell.data_type='s'  # Never interpret native text as formulas.
        return cell
    def band(ws,r,c1,c2,text):
        """Write a purple Overview section heading, merging the specified cells."""
        if c2>c1:
            ws.merge_cells(start_row=r,start_column=c1,end_row=r,end_column=c2)
        c=write(ws,r,c1,text); c.fill=PatternFill('solid',fgColor=purple); c.font=Font(name='Calibri',bold=True,color='FFFFFF',size=12); c.alignment=Alignment(vertical='center',wrap_text=True)
        for j in range(c1,c2+1): ws.cell(r,j).fill=PatternFill('solid',fgColor=purple)
        ws.row_dimensions[r].height=25
    band(overview,1,1,6,f'{tag}  |  AMR comparison review')
    overview.merge_cells('A2:F2'); write(overview,2,1,'AMR detection and evidence review')
    for c,text in [(1,'Sample summary'),(2,'Count'),(4,'Exact ARO agreement'),(5,'ARO groups')]: band(overview,4,c,c,text)
    for i,(label,v) in enumerate(zip(['Distinct mapped AROs','Individual detection records','StarAMR records','RGI contig records','RGI reads records','Assembly-based AROs','Reads-only AROs'],summary),5):
        write(overview,i,1,label); write(overview,i,2,v)
    for i,(s,c,r,label) in enumerate(PATTERNS,5):
        write(overview,i,4,label); write(overview,i,5,patterns[(s,c,r)])
    overview.conditional_formatting.add('E5:E11',DataBarRule(start_type='num',start_value=0,end_type='max',color='9674C9',showValue=True))
    band(overview,14,1,6,'START HERE')
    intro=[('AMR determinants','Method counts, selected numerical evidence, official drug classes and mechanisms. Expand the CARD columns for additional annotation.'),('Potential hosts','Assembly-based AROs only. Expand the supporting columns for scaffold statistics, Kraken2 extrema, BLAST references and taxonomic correspondence.'),('Method evidence','One row per reported detection. Expand supporting columns for reference identity, genomic context and detection traceability.'),('Supporting sheets','Genomic pairs, ontology, classifications, links and exceptions.'),('Analytical tables','The integrated 33-field comparison remains in amr_comparison.tsv. Specialized worksheets present the selected scientific evidence.')]
    def guide_row(i, label, text):
        """Write one Overview guide entry and estimate its row height in points."""
        write(overview,i,1,label).font=Font(name='Calibri',bold=True,color=purple)
        overview.merge_cells(start_row=i,start_column=2,end_row=i,end_column=6)
        write(overview,i,2,text).alignment=Alignment(wrap_text=True,vertical='top')
        overview.cell(i,1).alignment=Alignment(wrap_text=True,vertical='top')
        overview.row_dimensions[i].height=max(32,15*math.ceil(len(text)/86))
        if i%2==0:
            for c in (1,2): overview.cell(i,c).fill=PatternFill('solid',fgColor='F2F4F6')
    for i,(label,text) in enumerate(intro,15): guide_row(i,label,text)
    band(overview,21,1,6,'HOW TO READ THE RESULTS')
    # Keep the accepted guide ordering and expanded definitions.
    replace={'Scaffold count':'Distinct scaffolds','KMA depth (×)':'KMA depth (×)','10× breadth (%)':'10× breadth (%)'}
    newguide=[(replace.get(label,label),text) for label,text in GUIDE if label!='Scaffold count']+EXTRA_GUIDE
    newguide += [('Detection-level method evidence', 'Method evidence worksheets contain individual detections, including unmapped observations where supported. Missing measurements remain blank, not zero. AMR determinants displays direct paired measurements for single or identical profiles. Multiple indicates differing profiles; Multiple / missing indicates variation involving missing evidence. Unavailable indicates an unavailable measurement. Blank means no detection by that method. Consult the method evidence worksheets for individual observations. Full individual measurements remain in the analytical evidence TSVs. RGI reads uses single-reference measurements in the current CARD configuration. Independent depth and breadth measures remain separate.')]
    for i,(label,text) in enumerate(newguide,22): guide_row(i,label,text)
    notes={
        'StarAMR_identity_direct_pct': 'Native ResFinder nucleotide identity (%). Direct values are shown for one detection or identical profiles. Multiple indicates differing paired profiles. Unavailable indicates missing measurements. Blank indicates no detection by this method.',
        'StarAMR_overlap_direct_pct': 'Native ResFinder reference overlap (%); values above 100 may occur. Direct values are shown for one detection or identical profiles. Multiple indicates differing paired profiles. Unavailable indicates missing measurements. Blank indicates no detection by this method.',
        'RGI_contig_identity_direct_pct': 'Native RGI Best_Identities, protein-level identity (%). Direct values are shown for one detection or identical profiles. Multiple indicates differing paired profiles. Unavailable indicates missing measurements. Blank indicates no detection by this method.',
        'RGI_contig_reference_coverage_direct_pct': 'Covered reference protein positions / reference length × 100. Direct values are shown for one detection or identical profiles. Multiple indicates differing paired profiles. Unavailable indicates missing measurements. Blank indicates no detection by this method.',
        'RGI_reads_KMA_depth_direct': 'Native KMA depth (×). Shading is relative to the sample maximum. Direct values are shown for one detection or identical profiles. Multiple indicates differing paired profiles. Unavailable indicates missing measurements. Blank indicates no detection by this method.',
        'RGI_reads_10x_breadth_direct_pct': 'Percentage of reference positions with depth at least 10. Direct values are shown for one detection or identical profiles. Multiple indicates differing paired profiles. Unavailable indicates missing measurements. Blank indicates no detection by this method.',
        'Associated_scaffold_count':'Distinct scaffold IDs per ARO; duplicate detection records do not increase this count.',
        'Kraken2_hit_pct_nonambiguous_min':'Min across distinct scaffolds: database-hit positions / nonambiguous positions × 100.',
        'Kraken2_hit_pct_nonambiguous_max':'Max across distinct scaffolds: database-hit positions / nonambiguous positions × 100.',
        'Kraken2_clade_pct_nonambiguous_min':'Min across distinct scaffolds: exact + descendant hit positions / nonambiguous positions × 100.',
        'Kraken2_clade_pct_nonambiguous_max':'Max across distinct scaffolds: exact + descendant hit positions / nonambiguous positions × 100.',
        'Host_evidence_status':'Derived from primary interval overlap counts and assessment availability; not a confidence score.',
        'Original_contextual_link_count':'Contextual links in original ontology. Full target/path evidence is in analytical ontology JSON.',
        'Updated_CARD_contextual_link_count':'Contextual links in updated CARD ontology. Full target/path evidence is in analytical ontology JSON.',
    }
    contig_notes = {'ARO': 'Antibiotic Resistance Ontology accession identifying the resistance '
        'determinant.',
 'Alignment E-value': 'Native alignment expectation value. A reported zero can '
                      'reflect numerical precision limits.',
 'Best-hit bitscore': 'Native RGI alignment bitscore for the selected hit.',
 'Bitscore ratio': 'Native best-hit bitscore divided by the CARD model pass '
                   'bitscore. Relative score, not a probability.',
 'Detection ID': 'Pipeline identifier linking this individual detection to '
                 'other evidence tables.',
 'Detection category': 'Native RGI detection category, such as Perfect or '
                       'Strict. Not a clinical susceptibility result.',
 'Genomic interval (bp)': 'Inclusive genomic interval length associated with '
                          'the predicted ORF.',
 'Model type': 'Native CARD resistance detection model type. Determines how '
               'RGI assesses the sequence.',
 'Native orientation': 'Native RGI strand orientation of the predicted ORF.',
 'Native start (bp)': 'Start coordinate reported by RGI for the predicted ORF '
                      'on its scaffold.',
 'Native stop (bp)': 'Stop coordinate reported by RGI for the predicted ORF on '
                     'its scaffold.',
 'Pass bitscore': 'Native CARD model bitscore threshold. Model-specific rather '
                  'than a universal cutoff.',
 'Prodigal ORF name': 'Original Prodigal predicted open reading frame '
                      'identifier.',
 'Prodigal partial code': 'Native two-character partial prediction code. 00 '
                          'indicates neither end marked partial; 01 or 10 one '
                          'end; 11 both ends.',
 'Protein identity (%)': 'Native RGI Best_Identities: protein alignment '
                         'identity, expressed as a percentage.',
 'Query alignment coverage (%)': 'Percentage of the predicted query protein '
                                 'covered by the alignment.',
 'Reference alignment coverage (%)': 'Percentage of the CARD reference protein '
                                     'covered by the alignment. Distinct from '
                                     'protein identity and relative protein '
                                     'length.',
 'Relative reference length (%)': 'Native RGI predicted protein length '
                                  'relative to the reference protein length. '
                                  'May exceed 100%.',
 'Reported SNPs': 'Native SNP annotations associated with the selected RGI '
                  'hit. Blank does not establish absence of mutations.',
 'Resistance determinant': 'Preferred determinant name from the integrated AMR '
                           'evidence.',
 'Sample tag': 'Full sample identifier used by the analytical workflow.',
 'Scaffold ID': 'Full assembly scaffold identifier associated with this '
                'detection.',
 'Scaffold k-mer coverage': 'Assembly scaffold k-mer coverage. Not equivalent '
                            'to AMR gene sequencing depth.'}
    expected={}
    for i,(name,fields,headers,widths,data) in enumerate(specs,1):
        ws=wb.create_sheet(name); ws.freeze_panes='C2'; ws.sheet_view.showGridLines=False
        ws.sheet_properties.outlinePr.summaryRight=False
        for j,(key,label,width) in enumerate(zip(fields,headers,widths),1):
            color=blue if name=='RGI contig evidence' else teal if name=='RGI reads evidence' else purple
            if name == 'StarAMR evidence' and key in STARAMR_SUPPORTING_FIELDS:
                color = '77698B'
            if name == 'RGI contig evidence' and key in CONTIG_SUPPORTING_FIELDS:
                color = '586F89'
            if name == 'RGI reads evidence' and key in READS_SUPPORTING_FIELDS:
                color = '527E79'
            if name == 'Genomic pairs':
                if key in PAIR_SUPPORTING_FIELDS:
                    color = '77698B'
                elif key == 'Pair_RGI_name':
                    color = blue
            if name=='AMR determinants':
                if j in (4,8,9): color=blue
                elif j in (5,10,11): color=teal
            if name == 'Potential hosts':
                if key.startswith("Kraken2_"):
                    color = blue
                elif key.startswith("Primary_BLAST_") or key.startswith("BLAST_") or key in (
                    "Full_overlap_detection_count",
                    "Partial_overlap_detection_count",
                    "No_overlap_detection_count",
                ):
                    color = teal
                elif key in ("Assembly_detection_count", "Associated_scaffolds", "Associated_scaffold_count"):
                    color = "737B88"
            if name in ONTOLOGY_PRIMARY:
                if (
                    key not in ONTOLOGY_PRIMARY[name]
                    and key != "Native_annotation_comparison"
                ):
                    color = '77698B'
                elif key.startswith("Original_"):
                    color = '586F89'
            c=write(ws,1,j,label); c.fill=PatternFill('solid',fgColor=color); c.font=Font(name='Calibri',bold=True,color='FFFFFF',size=11); c.alignment=Alignment(wrap_text=True,vertical='center',horizontal='center')
            ws.column_dimensions[col(j)].width=width
            if name == 'Ontology evidence' and key == "Name_source":
                note_text = (
                    "Ontology resource supplying the preferred determinant "
                    "name. Updated CARD is preferred when its name is "
                    "available; otherwise the original ontology is used. "
                    "This does not indicate biological superiority or "
                    "independent ARO assignment."
                )
                c.comment = Comment(note_text, 'AMR report guide')
                c.comment.width = 330
                c.comment.height = 140
            elif name == 'Potential hosts':
                note_text = HOST_NOTES[key]
                c.comment = Comment(note_text, 'AMR report guide')
                c.comment.width = 330
                c.comment.height = max(
                    75, 24 + 18*len(textwrap.wrap(note_text, width=42))
                )
            elif name == 'Detection links':
                # Explain identity, mapping provenance and localization.
                link_notes = {
                    "Preferred_name": (
                        "Preferred ontology name, or native reported gene "
                        "name when the preferred name is unavailable."
                    ),
                    "ARO": (
                        "Assigned Antibiotic Resistance Ontology identifier. "
                        "Blank means no ARO assignment; not no detection."
                    ),
                    "Method": (
                        "StarAMR uses argNorm for ARO mapping. RGI contig "
                        "and RGI reads supply native RGI ARO identifiers."
                    ),
                    "Normalization_status": (
                        "Native mapping outcome, including successful, "
                        "recovered, failed and unrecorded argNorm mapping. "
                        "Native RGI AROs do not require argNorm mapping."
                    ),
                    "Scaffold_ID": (
                        "Full assembly scaffold identifier. Not applicable "
                        "to reads-only detections. Not a confirmed host."
                    ),
                    "Detection_ID": (
                        "Unique analytical record identifier linking the "
                        "detection to its source and supporting evidence. "
                        "Not a biological gene-copy identifier."
                    ),
                }
                note_text = link_notes[key]
                c.comment = Comment(note_text, 'AMR report guide')
                c.comment.width = 330
                c.comment.height = max(
                    75, 24 + 18*len(textwrap.wrap(note_text, width=42))
                )
            elif name == 'Normalization exceptions':
                exception_notes = {
                    "Native_name": (
                        "Original determinant name reported by the "
                        "detection tool, without inferred ARO assignment."
                    ),
                    "Method": "Native AMR detection method.",
                    "Normalization_status": (
                        "Recorded ARO assignment outcome. "
                        "Not a biological detection confidence measure."
                    ),
                    "Reference_type": (
                        "Identifier system used by the native tool."
                    ),
                    "Reference_ID": (
                        "Original reference identifier. A blank means "
                        "the identifier is unavailable in this report."
                    ),
                    "Normalization_note": (
                        "Recorded mapping explanation or missing native "
                        "ARO description. Not an inferred biological cause."
                    ),
                    "Scaffold_ID": (
                        "Original assembly scaffold identifier. "
                        "Not applicable to read-based detections."
                    ),
                    "Detection_ID": (
                        "Unique detection identifier linking this exception "
                        "to the complete analytical evidence."
                    ),
                }
                note_text = exception_notes[key]
                c.comment = Comment(note_text, 'AMR report guide')
                c.comment.width = 330
                c.comment.height = max(
                    75, 24 + 18*len(textwrap.wrap(note_text, width=42))
                )
            elif name == 'AMR determinants' and key in notes:
                note_text = notes[key] + ' See Overview for details.'
                c.comment = Comment(note_text, 'AMR report guide')
                c.comment.width = 340
                c.comment.height = max(90, 30 + 19 * len(textwrap.wrap(note_text, width=38)))
            elif name == 'StarAMR evidence':
                note_text = STARAMR_NOTES[key]
                c.comment = Comment(note_text, 'AMR report guide')
                c.comment.width = 330
                c.comment.height = max(75, 24 + 18 * len(textwrap.wrap(note_text, width=42)))
            elif name == 'RGI contig evidence':
                note_text = contig_notes[label]
                c.comment = Comment(note_text, 'AMR report guide')
                c.comment.width = 330
                c.comment.height = max(
                    75,
                    24 + 18 * len(textwrap.wrap(note_text, width=42))
                )
            elif name == 'RGI reads evidence':
                note_text = READS_NOTES[key]
                c.comment = Comment(note_text, 'AMR report guide')
                c.comment.width = 330
                c.comment.height = max(
                    75, 24 + 18 * len(textwrap.wrap(note_text, width=42))
                )
            elif name in ONTOLOGY_PRIMARY:
                note_text = ONTOLOGY_NOTES.get(
                    key,
                    "Supporting classification evidence: " + label
                )
                c.comment = Comment(note_text, 'AMR report guide')
                c.comment.width = 330
                c.comment.height = max(
                    75, 24 + 18*len(textwrap.wrap(note_text, width=42))
                )
            elif name == 'Genomic pairs':
                note_text = PAIR_NOTES[key]
                c.comment = Comment(note_text, 'AMR report guide')
                c.comment.width = 330
                c.comment.height = max(
                    75, 24 + 18 * len(textwrap.wrap(note_text, width=42))
                )
        ws.row_dimensions[1].height=58 if name == 'Potential hosts' or name in ONTOLOGY_PRIMARY else 44
        hidden = hidden_columns(name, fields, data)
        for j in hidden:
            d=ws.column_dimensions[col(j)]; d.hidden=True; d.outlineLevel=1
        for j in sorted(hidden):
            if j-1 not in hidden:
                ws.column_dimensions[col(j-1)].collapsed=True
        matrix=[]
        for r,record in enumerate(data,2):
            height=20; line=[]
            for j,(key,width) in enumerate(zip(fields,widths),1):
                if name == 'StarAMR evidence':
                    value = staramr_value(key, record[key])
                elif name == 'RGI reads evidence':
                    value = reads_value(key, record[key])
                elif name == 'RGI contig evidence' and key in ('source_Start', 'source_Stop'):
                    value = int(record[key]) if record[key] != '' else None
                else:
                    value = number_value(key, record[key])
                if name == 'Ontology evidence':
                    if key == "Name_source":
                        value = NAME_SOURCE_LABELS.get(value, value)
                    else:
                        value = ontology_display(key, value, record)
                if name in (
                    'Detection links', 'Normalization exceptions'
                ):
                    value = detection_link_display(key, value)

                    # A missing native RGI ARO is not evidence
                    # that a native ARO assignment succeeded.
                    if (
                        key == "Normalization_status"
                        and record["Method"] in ("RGI_contig", "RGI_reads")
                        and not record["ARO"]
                    ):
                        value = "Native ARO missing"

                    # Reference identifiers are text, even
                    # when a native model ID is purely numeric.
                    if key == "Reference_ID":
                        value = record[key] or None
                line.append(value)
                c=write(ws,r,j,value); c.number_format=display_format(key,value); c.font=Font(name='Calibri',size=11,color='262138'); c.alignment=Alignment(vertical='top',wrap_text=True,horizontal='right' if isinstance(value,(int,float)) else 'left')
                if r%2==0: c.fill=PatternFill('solid',fgColor='F2F4F6')
                if name == 'AMR determinants' and key in DIRECT_REPORT_FIELDS:
                    if isinstance(value, (int, float)):
                        separator = Side(style='thin', color='FFFFFF')
                        c.border = Border(
                            left=separator, right=separator,
                            top=separator, bottom=separator
                        )
                    elif isinstance(value, str):
                        c.alignment = Alignment(
                            vertical='center', horizontal='center',
                            wrap_text=True
                        )
                if name == 'StarAMR evidence':
                    c.number_format = staramr_format(key, record[key], value)
                    c.alignment = Alignment(vertical='center', wrap_text=True,
                        horizontal='right' if isinstance(value, (int, float)) else 'left')
                    # Match the existing RGI measurement-cell separators.
                    if key in ('source_%Identity', 'source_%Overlap'):
                        star_separator = Side(style='thin', color='FFFFFF')
                        c.border = Border(
                            left=star_separator, right=star_separator,
                            top=star_separator, bottom=star_separator
                        )
                if name == 'RGI contig evidence':
                    horizontal = (
                        'center'
                        if headers[j-1] in (
                            'Detection category',
                            'Prodigal partial code',
                            'Native orientation',
                        )
                        else 'right'
                        if isinstance(value, (int, float))
                        else 'left'
                    )
                    c.alignment = Alignment(
                        horizontal=horizontal,
                        vertical='center',
                        wrap_text=True
                    )
                    if key == 'RGI_alignment_evalue' and value is not None:
                        native = Decimal(record[key])
                        if native == 0:
                            c.number_format = '0'
                        else:
                            digits = len(native.normalize().as_tuple().digits)
                            c.number_format = (
                                '0' + ('.' + '0' * (digits - 1)
                                if digits > 1 else '') + 'E+00'
                            )
                    if headers[j-1] in (
                        'Protein identity (%)',
                        'Reference alignment coverage (%)',
                        'Query alignment coverage (%)',
                    ):
                        separator = Side(
                            style='thin', color='FFFFFF'
                        )
                        c.border = Border(
                            left=separator,
                            right=separator,
                            top=separator,
                            bottom=separator
                        )
                if name == 'RGI reads evidence':
                    c.number_format = reads_format(key, record[key], value)
                    c.alignment = Alignment(
                        vertical='center', wrap_text=True,
                        horizontal='right' if isinstance(value, (int, float)) else 'left'
                    )
                    if key in READS_SHADED_FIELDS:
                        separator = Side(style='thin', color='FFFFFF')
                        c.border = Border(
                            left=separator, right=separator,
                            top=separator, bottom=separator
                        )
                if name == 'RGI reads evidence' and key == 'Reference Sequence' and isinstance(value, str):
                    required_lines = max(1, math.ceil(len(value)*1.15/max(10,width-4)))
                    height = max(height, min(120, 17*required_lines+3))
                if name == 'Genomic pairs':
                    c.alignment = Alignment(
                        vertical='center', wrap_text=True,
                        horizontal=(
                            'center' if key in (
                                'ARO_correspondence',
                                'Same_strand',
                                'StarAMR_orientation',
                                'RGI_orientation',
                                'Native_query_interval_agrees',
                            )
                            else 'right' if isinstance(value, (int, float))
                            else 'left'
                        )
                    )
                    if key in PAIR_SHADED_FIELDS:
                        separator = Side(style='thin', color='FFFFFF')
                        c.border = Border(
                            left=separator, right=separator,
                            top=separator, bottom=separator
                        )
                    if isinstance(value, str):
                        height = max(
                            height, min(120, 17*math.ceil(
                                len(value)*1.15/max(10,width-4)
                            )+3)
                        )
                if name == 'Potential hosts':
                    is_count = key.endswith(('_count', '_available_scaffolds'))
                    is_pct = key.endswith(('_min', '_max')) and '_pct_' in key
                    c.alignment = Alignment(
                        vertical='center', wrap_text=True,
                        horizontal=(
                            'center' if is_count
                            else 'right' if isinstance(value, (int, float))
                            else 'left'
                        )
                    )
                    if isinstance(value, (int, float)):
                        if is_count:
                            if not float(value).is_integer():
                                raise ValueError(f'Noninteger host count: {key}')
                            c.number_format = '0'
                        elif is_pct:
                            places = 2
                            if 0 < abs(value) < 0.1:
                                places = max(2, 1-math.floor(math.log10(abs(value))))
                            c.number_format = '0' if value == 0 else '0.' + '0'*places
                    if isinstance(value, str):
                        required_lines = sum(
                            max(1, len(textwrap.wrap(part, width=max(10,int(width)-4))))
                            for part in value.splitlines()
                        )
                        height = max(height, min(409, 15*required_lines+4))
                if name in ONTOLOGY_PRIMARY:
                    c.alignment = Alignment(
                        vertical='center',
                        wrap_text=True,
                        horizontal='center' if key.endswith('_count') else 'left'
                    )
                    if isinstance(value, str) and j not in hidden:
                        required_lines = sum(
                            max(1, len(textwrap.wrap(
                                part, width=max(10, int(width)-4)
                            )))
                            for part in value.splitlines()
                        )
                        height = max(height, min(409, 15*required_lines+4))
                if name != 'Potential hosts' and name not in ONTOLOGY_PRIMARY and j not in hidden and isinstance(value,str): height=max(height,min(120,15*math.ceil(len(value)/max(10,width-2))))
            if name in ("Ontology evidence", "Official classifications"):
                required = ontology_row_height(line, widths)
                height = min(409, max(height, required))
            ws.row_dimensions[r].height=height; matrix.append(line)
        if name == 'AMR determinants' and data:
            # Percentage scales have fixed visual endpoints.
            # Depth uses a sample-relative scale because its unit is ×.
            # Textual variation/missing labels are not numerical values.
            palettes = [
                ('F8F5FC', 'B69BD9'),
                ('F8F5FC', 'B69BD9'),
                ('F3F7FC', '96B9D9'),
                ('F3F7FC', '96B9D9'),
                ('F2F9F7', 'ACD8D0'),
                ('F2F9F7', 'ACD8D0'),
            ]

            for index, (start_color, end_color) in enumerate(palettes, 5):
                values = [
                    row[index] for row in matrix
                    if isinstance(row[index], (int, float))
                ]
                if not values:
                    continue

                upper = 100
                if fields[index] == 'RGI_reads_KMA_depth_direct':
                    upper = max(values) or 1

                letter = col(index + 1)
                ws.conditional_formatting.add(
                    f'{letter}2:{letter}{len(data)+1}',
                    ColorScaleRule(
                        start_type='num', start_value=0,
                        end_type='num', end_value=upper,
                        start_color=start_color, end_color=end_color
                    )
                )

        if name == 'StarAMR evidence' and data:
            # Match RGI full-cell shading using the StarAMR palette.
            # Colour endpoints are visual only; values may exceed 100%.
            for key in ('source_%Identity', 'source_%Overlap'):
                letter = col(fields.index(key) + 1)
                ws.conditional_formatting.add(
                    f'{letter}2:{letter}{len(data)+1}',
                    ColorScaleRule(start_type='num', start_value=0, start_color='F8F5FC', end_type='num', end_value=100, end_color='B69BD9')
                )
        if name == 'RGI contig evidence' and data:
            for label in ('Protein identity (%)',
                          'Reference alignment coverage (%)',
                          'Query alignment coverage (%)'):
                letter = col(headers.index(label) + 1)
                ws.conditional_formatting.add(
                    f'{letter}2:{letter}{len(data)+1}',
                    ColorScaleRule(
                        start_type='num', start_value=0,
                        start_color='F3F7FC',
                        end_type='num', end_value=100,
                        end_color='96B9D9'
                    )
                )
        if name == 'RGI reads evidence' and data:
            for j, key in enumerate(fields, 1):
                if key in READS_SHADED_FIELDS:
                    letter = col(j)
                    ws.conditional_formatting.add(
                        f'{letter}2:{letter}{len(data)+1}',
                        ColorScaleRule(
                            start_type='num', start_value=0,
                            start_color='F2F9F7',
                            end_type='num', end_value=100,
                            end_color='ACD8D0'
                        )
                    )
        if name == 'Genomic pairs' and data:
            for j, key in enumerate(fields, 1):
                if key in PAIR_SHADED_FIELDS:
                    letter = col(j)
                    if not (name == 'AMR determinants' and fields[j-1] in DIRECT_REPORT_FIELDS):
                        ws.conditional_formatting.add(
                            f'{letter}2:{letter}{len(data)+1}',
                            ColorScaleRule(
                                start_type='num', start_value=0,
                                start_color='F8F5FC',
                                end_type='num', end_value=100,
                                end_color='CBB6E4'
                            )
                        )
        expected[name]=matrix
        if data:
            tab=Table(displayName=f'AMRReviewTable{i}',ref=f'A1:{col(len(fields))}{len(data)+1}')
            tab.tableStyleInfo=TableStyleInfo(name=None,showFirstColumn=False,showLastColumn=False,showRowStripes=False,showColumnStripes=False)
            ws.add_table(tab)
        else:
            ws.auto_filter.ref=f'A1:{col(len(fields))}1'
    if output.exists(): raise FileExistsError(f'Refusing to overwrite {output}')
    output.parent.mkdir(parents=True,exist_ok=True)
    # Exclusive creation; remove incomplete output if writing or the local checks fail.
    created=False
    try:
        with output.open('xb') as f:
            created=True; wb.save(f)
        check=load_workbook(output)
        assert len(check.sheetnames)==len(specs)+1 and check.sheetnames==wb.sheetnames
        for name, fields, headers, widths, data in specs:
            ws=check[name]
            assert ws.freeze_panes=='C2'
            assert all(ws.column_dimensions[col(j)].hidden and ws.column_dimensions[col(j)].outlineLevel==1 for j in hidden_columns(name, fields, data))
            assert [c.value for c in ws[1]]==headers
            actual=[[ws.cell(r,j).value for j in range(1,len(fields)+1)] for r in range(2,len(data)+2)]
            for arow,erow in zip(actual,expected[name]):
                for a,e in zip(arow,erow):
                    if isinstance(e,float): assert isinstance(a,(int,float)) and math.isclose(a,e,rel_tol=1e-14,abs_tol=0)
                    else: assert a==e,(name,a,e)
            assert ws.max_row==len(data)+1
            assert not any(c.data_type=='f' for row in ws for c in row)
        for name,indices in [('AMR determinants',range(14,19)),('Potential hosts',range(11,33))]:
            assert all(check[name].column_dimensions[col(j)].hidden and check[name].column_dimensions[col(j)].outlineLevel==1 for j in indices)
        assert check['AMR determinants']['F1'].comment is not None
        assert len(check['Overview'].conditional_formatting)>0
        check.close()
    except BaseException:
        if created: output.unlink(missing_ok=True)
        raise


# ===========================================================================
# 11 — CLI and input integrity
# ===========================================================================
def main():
    """Run the existing V34 CLI, optionally preparing and auditing without output.

    Hash all 13 inputs before preparation and after generation, refuse existing
    output paths, and write the descriptive redundancy TSV when requested."""
    parser=argparse.ArgumentParser(description='Per-sample AMR workbook and redundancy audit. Requires openpyxl.')
    parser.add_argument('--input',required=True,type=Path,help='Sample directory containing integrated TSVs')
    parser.add_argument('--output',type=Path)
    parser.add_argument('--check-only',action='store_true')
    parser.add_argument("--contig-evidence", type=Path, required=True)
    parser.add_argument("--reads-gene", type=Path, required=True)
    parser.add_argument("--reads-allele", type=Path, required=True)
    parser.add_argument("--staramr-evidence", type=Path, required=True)
    parser.add_argument("--ontology-evidence", type=Path, required=True)
    args=parser.parse_args()
    import hashlib
    def hashes():
        """Return SHA256 digests for every declared analytical input."""
        return {s:hashlib.sha256((args.input/(s+'.tsv')).read_bytes()).hexdigest() for s in SCHEMAS} | {'contig_analytical': hashlib.sha256(args.contig_evidence.read_bytes()).hexdigest(),
        'reads_gene_analytical': hashlib.sha256(args.reads_gene.read_bytes()).hexdigest(),
        'reads_allele_analytical': hashlib.sha256(args.reads_allele.read_bytes()).hexdigest(),
        'staramr_analytical': hashlib.sha256(args.staramr_evidence.read_bytes()).hexdigest(),
        'ontology_analytical': hashlib.sha256(args.ontology_evidence.read_bytes()).hexdigest()}
    before=hashes(); prepared=prepare(args.input, args.contig_evidence, args.reads_gene, args.reads_allele, args.staramr_evidence, args.ontology_evidence); tag,original_specs,summary,patterns=prepared
    findings = audit_redundancy(original_specs)
    specs = original_specs
    audit_path = None
    if args.output is not None and not args.check_only:
        audit_path = args.output.with_suffix('.redundancy.tsv')
        if audit_path.exists(): raise FileExistsError(audit_path)
    if not args.check_only:
        if args.output is None: parser.error('--output is required unless --check-only')
        generate(args.input,args.output,prepared)
    if before!=hashes(): raise RuntimeError('Input TSV content changed during report generation')
    print(f'=== AMR REVIEW v34: {tag} ===')
    print('Method evidence (detection-level columns):')
    for name, fields, *_ in specs:
        if name in METHOD_SHEETS:
            print(f'  {name}: {len(fields)}')
    print('Redundancy audit (original layout; candidates, not automatic deletions):')
    for name, *_ in original_specs:
        counts = Counter(r[1] for r in findings if r[0] == name)
        print(f'  {name}: ' + (', '.join(f'{k}={v}' for k,v in sorted(counts.items())) or 'none'))
    if audit_path is not None:
        with audit_path.open('x',encoding='utf-8',newline='') as f:
            writer=csv.writer(f,delimiter='\t')
            writer.writerow(('Sheet','Finding','Field_1','Field_2','Rows','Interpretation'))
            writer.writerows(findings)
        print(f'Redundancy audit: {audit_path.resolve()}')
    print(f'All mapped AROs: {summary[0]} | Detection links: {summary[1]} | Assembly-associated: {summary[5]} | Reads only: {summary[6]}')
    for name,fields,headers,widths,rows in specs: print(f'{name:26} {len(rows):4} rows × {len(fields):2} columns')
    print(f'PASS: {len(before)} input files unchanged (12 TSVs + 1 JSON); source schema and ARO/detection correspondence checked')
    if args.check_only: print('Check only: no workbook written')
    else:
        print('PASS: Workbook reopened; values, sheet order, frozen panes, collapsed groups, notes and data bars checked')
        print(f'Output: {args.output.resolve()}')

if __name__=='__main__': main()
