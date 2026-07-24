# Supplementary materials build report

- Repository: `/mnt/R0/Projects/POIAZ/gmorgan/gremln-tcells/btla-gremln-benchmark`
- Commit: `1c11f5f1721761c1c0aa0ee3577c61df74105934`
- Command: `python scripts/build_supplementary_materials.py`
- Conditional Figure S7 included: **False**
- Conditional Figure S7 reason: Pruned edges are not a subset of the canonical 50k graph

## Assertions

- PASS: seed_excluded_universe=318 (expected 318)
- PASS: common_candidates=334 (expected 334)
- PASS: unique_candidate_union=43 (expected 43)
- PASS: top25_overlap=7 (expected 7)
- PASS: seed_regulators=16 (expected 16)
- PASS: btla_panel=249 (expected 249)
- PASS: common_seeds=103 (expected 103)
- PASS: paperclip_rows=430 (expected 430)
- PASS: paperclip_papers=318 (expected 318)
- PASS: genie3_edges=50000 (expected 50000)
- PASS: mapped_edges=49774 (expected 49774)
- PASS: dropped_edges=226 (expected 226)
- PASS: genie3_regulators=335 (expected 335)
- PASS: genie3_targets=3572 (expected 3572)
- PASS: mapped_regulators=334 (expected 334)
- PASS: mapped_targets=3557 (expected 3557)
- PASS: embedded_genes=3586 (expected 3586)
- PASS: embedding_dim=512 (expected 512)
- PASS: targeting_model_construction_cells=50000 (expected 50000)
- PASS: cells_per_donor_D1=12500 (expected 12500)
- PASS: cells_per_donor_D2=12500 (expected 12500)
- PASS: cells_per_donor_D3=12500 (expected 12500)
- PASS: cells_per_donor_D4=12500 (expected 12500)
- PASS: shared top-25 identity
- PASS: exists figure_S1_cd4_dataset_use_map.svg
- PASS: exists figure_S1_cd4_dataset_use_map.pdf
- PASS: exists figure_S1_cd4_dataset_use_map.png
- PASS: caption figure_S1_cd4_dataset_use_map_caption.txt
- PASS: exists figure_S2_btla_dataset_use_map.svg
- PASS: exists figure_S2_btla_dataset_use_map.pdf
- PASS: exists figure_S2_btla_dataset_use_map.png
- PASS: caption figure_S2_btla_dataset_use_map_caption.txt
- PASS: exists figure_S3_batch_correction.svg
- PASS: exists figure_S3_batch_correction.pdf
- PASS: exists figure_S3_batch_correction.png
- PASS: caption figure_S3_batch_correction_caption.txt
- PASS: exists figure_S4_seed_inclusion_sensitivity.svg
- PASS: exists figure_S4_seed_inclusion_sensitivity.pdf
- PASS: exists figure_S4_seed_inclusion_sensitivity.png
- PASS: caption figure_S4_seed_inclusion_sensitivity_caption.txt
- PASS: exists figure_S5_crispri_sensitivity.svg
- PASS: exists figure_S5_crispri_sensitivity.pdf
- PASS: exists figure_S5_crispri_sensitivity.png
- PASS: caption figure_S5_crispri_sensitivity_caption.txt
- PASS: exists figure_S6_evidence_triangulation.svg
- PASS: exists figure_S6_evidence_triangulation.pdf
- PASS: exists figure_S6_evidence_triangulation.png
- PASS: caption figure_S6_evidence_triangulation_caption.txt
- PASS: exists table_S1_genie3_model_card.csv
- PASS: exists table_S1_genie3_model_card.xlsx
- PASS: caption table_S1_genie3_model_card_caption.txt
- PASS: exists table_S2_gremln_model_card.csv
- PASS: exists table_S2_gremln_model_card.xlsx
- PASS: caption table_S2_gremln_model_card_caption.txt
- PASS: exists table_S3_dataset_contrast_thresholds.csv
- PASS: exists table_S3_dataset_contrast_thresholds.xlsx
- PASS: caption table_S3_dataset_contrast_thresholds_caption.txt
- PASS: exists table_S4_paperclip_rubric_audit.csv
- PASS: exists table_S4_paperclip_rubric_audit.xlsx
- PASS: caption table_S4_paperclip_rubric_audit_caption.txt
- PASS: exists table_S5A_seed_excluded_rankings.csv
- PASS: exists table_S5A_seed_excluded_rankings.xlsx
- PASS: caption table_S5A_seed_excluded_rankings_caption.txt
- PASS: exists table_S5B_seed_inclusive_rankings.csv
- PASS: exists table_S5B_seed_inclusive_rankings.xlsx
- PASS: caption table_S5B_seed_inclusive_rankings_caption.txt
- PASS: exists table_S6A_btla_response_gene_universe.csv
- PASS: exists table_S6A_btla_response_gene_universe.xlsx
- PASS: caption table_S6A_btla_response_gene_universe_caption.txt
- PASS: exists table_S6B_candidate_regulator_universe.csv
- PASS: exists table_S6B_candidate_regulator_universe.xlsx
- PASS: caption table_S6B_candidate_regulator_universe_caption.txt
- PASS: exists table_S7_complete_crispri_evidence.csv
- PASS: exists table_S7_complete_crispri_evidence.xlsx
- PASS: caption table_S7_complete_crispri_evidence_caption.txt
- PASS: exists table_S8A_paperclip_candidate_summary.csv
- PASS: exists table_S8A_paperclip_candidate_summary.xlsx
- PASS: caption table_S8A_paperclip_candidate_summary_caption.txt
- PASS: exists table_S8B_paperclip_record_level_review.csv
- PASS: exists table_S8B_paperclip_record_level_review.xlsx
- PASS: caption table_S8B_paperclip_record_level_review_caption.txt
- PASS: exists table_S9_complete_btla_multiomics_evidence.csv
- PASS: exists table_S9_complete_btla_multiomics_evidence.xlsx
- PASS: caption table_S9_complete_btla_multiomics_evidence_caption.txt
- PASS: exists table_S10_reproducibility_provenance_manifest.csv
- PASS: exists table_S10_reproducibility_provenance_manifest.xlsx
- PASS: caption table_S10_reproducibility_provenance_manifest_caption.txt
- PASS: exists BTLA_GREmLN_GENIE3_Supplementary_Information.docx
- PASS: exists BTLA_GREmLN_GENIE3_Supplementary_Information.pdf
- PASS: DOCX contains Figure S1
- PASS: DOCX contains Figure S2
- PASS: DOCX contains Figure S3
- PASS: DOCX contains Figure S4
- PASS: DOCX contains Figure S5
- PASS: DOCX contains Figure S6
- PASS: DOCX contains Table S1
- PASS: DOCX contains Table S2
- PASS: DOCX contains Table S3
- PASS: DOCX contains Table S4
- PASS: DOCX contains Table S5A
- PASS: DOCX contains Table S7
- PASS: DOCX contains Table S8A
- PASS: DOCX contains Table S9
- PASS: DOCX contains Table S10
- PASS: DOCX embedded images=6
- PASS: DOCX native tables=13
- INFO: conditional Figure S7 omitted
- PASS: language check table_S7_complete_crispri_evidence_caption.txt
- PASS: language check figure_S2_btla_dataset_use_map_caption.txt
- PASS: language check table_S3_dataset_contrast_thresholds_caption.txt
- PASS: language check figure_S1_cd4_dataset_use_map_caption.txt
- PASS: language check table_S5A_seed_excluded_rankings_caption.txt
- PASS: language check table_S6B_candidate_regulator_universe_caption.txt
- PASS: language check table_S5B_seed_inclusive_rankings_caption.txt
- PASS: language check figure_S6_evidence_triangulation_caption.txt
- PASS: language check table_S9_complete_btla_multiomics_evidence_caption.txt
- PASS: language check table_S4_paperclip_rubric_audit_caption.txt
- PASS: language check table_S8B_paperclip_record_level_review_caption.txt
- PASS: language check figure_S4_seed_inclusion_sensitivity_caption.txt
- PASS: language check table_S6A_btla_response_gene_universe_caption.txt
- PASS: language check figure_S3_batch_correction_caption.txt
- PASS: language check figure_S5_crispri_sensitivity_caption.txt
- PASS: language check table_S8A_paperclip_candidate_summary_caption.txt
- PASS: language check table_S1_genie3_model_card_caption.txt
- PASS: language check table_S10_reproducibility_provenance_manifest_caption.txt
- PASS: language check table_S2_gremln_model_card_caption.txt
- PASS: language check table_S10_reproducibility_provenance_manifest.md
- PASS: language check table_S6A_btla_response_gene_universe.md
- PASS: language check table_S8B_paperclip_record_level_review.md
- PASS: language check table_S7_complete_crispri_evidence.md
- PASS: language check table_S2_gremln_model_card.md
- PASS: language check table_S1_genie3_model_card.md
- PASS: language check table_S3_dataset_contrast_thresholds.md
- PASS: language check table_S9_complete_btla_multiomics_evidence.md
- PASS: language check table_S5A_seed_excluded_rankings.md
- PASS: language check table_S5B_seed_inclusive_rankings.md
- PASS: language check table_S4_paperclip_rubric_audit.md
- PASS: language check table_S6B_candidate_regulator_universe.md
- PASS: language check table_S8A_paperclip_candidate_summary.md
- PASS: CRISPRi absent/failed QC not converted to zero

## Figures created

- Figure S1: figure_S1_cd4_dataset_use_map.svg, figure_S1_cd4_dataset_use_map.pdf, figure_S1_cd4_dataset_use_map.png, figure_S1_cd4_dataset_use_map_caption.txt
- Figure S2: figure_S2_btla_dataset_use_map.svg, figure_S2_btla_dataset_use_map.pdf, figure_S2_btla_dataset_use_map.png, figure_S2_btla_dataset_use_map_caption.txt
- Figure S3: figure_S3_batch_correction.svg, figure_S3_batch_correction.pdf, figure_S3_batch_correction.png, figure_S3_batch_correction_caption.txt, figure_S3_batch_correction_metrics.csv
- Figure S4: figure_S4_seed_inclusion_sensitivity.svg, figure_S4_seed_inclusion_sensitivity.pdf, figure_S4_seed_inclusion_sensitivity.png, figure_S4_seed_inclusion_sensitivity_caption.txt, figure_S4_seed_inclusion_changes.csv
- Figure S5: figure_S5_crispri_sensitivity.svg, figure_S5_crispri_sensitivity.pdf, figure_S5_crispri_sensitivity.png, figure_S5_crispri_sensitivity_caption.txt
- Figure S6: figure_S6_evidence_triangulation.svg, figure_S6_evidence_triangulation.pdf, figure_S6_evidence_triangulation.png, figure_S6_evidence_triangulation_caption.txt

## Tables created

- Table S1
- Table S2
- Table S3
- Table S4
- table_S5A_seed_excluded_rankings
- table_S5B_seed_inclusive_rankings
- table_S6A_btla_response_gene_universe
- table_S6B_candidate_regulator_universe
- Table S7
- table_S8A_paperclip_candidate_summary
- table_S8B_paperclip_record_level_review
- Table S9
- Table S10

## Restricted-source dependencies

- Parent-repo expression matrices and embeddings are read-only inputs.
- Multiomics effect sizes may be restricted depending on data-use terms. Public status flags are recorded in the manifest.

## Unresolved issues

- None.

## Output directories

- Figures: `results/supplementary/figures`
- Tables: `results/supplementary/tables`
- Captions: `results/supplementary/captions`
- Documents: `results/supplementary/documents`
- Manifests: `results/supplementary/manifests`
