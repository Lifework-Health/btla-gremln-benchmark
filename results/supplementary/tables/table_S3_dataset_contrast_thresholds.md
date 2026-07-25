# Table S3. Dataset, contrast and analysis-threshold definitions.

Table S3. Dataset, contrast and analysis-threshold definitions.

| analysis_component | resource_or_assay | contrast | time_point | statistical_threshold | effect_threshold | role_in_study | primary_or_sensitivity | missingness_and_qc_handling |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BTLA response-panel definition | BTLA multiomics transcriptomics | BTLA+TCR vs TCR | 4 h | adjusted p < 0.05 | \|log2FC\| ≥ 0.585 | Seed / response gene panel (249 genes) | primary | Genes must pass both statistical and effect thresholds |
| Common scorable BTLA response set | BTLA multiomics ∩ model universes | BTLA+TCR vs TCR | 4 h | as panel | as panel | Shared seeds available to both methods (103) | primary | Panel genes absent from either model universe excluded from common set |
| CRISPRi response definition | CD4 Perturb-seq DE stats | targeting vs NTC within condition | Stim8hr primary | resource-native DE thresholds | resource-native | Internal perturbational corroboration of predicted targets | primary | Absent from screen and failed on-target QC remain distinct from zero response |
| Stim8hr CRISPRi primary | CD4 Perturb-seq | as above | Stim8hr | as above | as above | Primary CRISPRi assessment | primary | QC-failed guides not scored as zero |
| Stim48hr CRISPRi sensitivity | CD4 Perturb-seq | as above | Stim48hr | as above | as above | Time-point sensitivity | sensitivity | Same coverage rules as Stim8hr |
| Stim8hr ∪ Stim48hr sensitivity | CD4 Perturb-seq | as above | union | as above | as above | Time-point sensitivity | sensitivity | Union of responsive targets across conditions |
| Paperclip evidence tiers | literature retrieval + LLM judge | query: <TF> TCR inhibition | n/a | rubric tiers strong/moderate/weak/none | n/a | Audited and human-reviewed literature annotation | primary | Identity gate before tier assignment. All final candidate-level tiers human reviewed |
| Activation-associated mRNA context | BTLA transcriptomics | TCR vs unstimulated | primary 4 h | adjusted p < 0.05 | \|log2FC\| ≥ 0.585 | Contextual mRNA only | primary | Not an incremental BTLA effect |
| Incremental BTLA mRNA | BTLA transcriptomics | BTLA+TCR vs TCR | 4 h | adjusted p < 0.05 | \|log2FC\| ≥ 0.585 | Incremental BTLA transcriptomic effect | primary | Combined BTLA+TCR vs unstimulated contrast unavailable and not reconstructed |
| Whole-protein association | BTLA proteomics | BTLA+TCR vs TCR | primary time points per assay | adjusted p < 0.05 | \|log2FC\| > log2(1.3) | Separate molecular association | primary | Missing coverage ≠ measured without signal |
| Phosphosite association | BTLA phosphoproteomics | BTLA+TCR vs TCR | primary time points per assay | adjusted p < 0.05 | \|log2FC\| > log2(1.3) | Separate molecular association | primary | Direction not interpreted as activation or inhibition |
| Harmonised log2(1.5) sensitivity | protein/phospho | BTLA+TCR vs TCR | as assay | adjusted p < 0.05 | \|log2FC\| ≥ 0.585 | Threshold sensitivity | sensitivity | Reported alongside source-native thresholds |
| CRISPRi top-five target budget | CD4 Perturb-seq | as CRISPRi | Stim8hr | as CRISPRi | as CRISPRi | Matched predicted-target budget sensitivity | sensitivity | Shared regulators assessed per model |
| CRISPRi top-ten target budget | CD4 Perturb-seq | as CRISPRi | Stim8hr | as CRISPRi | as CRISPRi | Matched predicted-target budget sensitivity | sensitivity | Shared regulators assessed per model |
| Seed-excluded ranking | GENIE3 + GREmLN | BTLA response neighbourhood | n/a | n/a | n/a | Primary ranking (318 candidates) | primary | 16 seed regulators excluded |
| Seed-inclusive ranking | GENIE3 + GREmLN | BTLA response neighbourhood | n/a | n/a | n/a | Biological-context sensitivity (334 candidates) | sensitivity | Seed regulators flagged |
