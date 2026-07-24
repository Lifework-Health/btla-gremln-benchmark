# Table S1. GENIE3 model card. GENIE3 generated the directed graph subsequently supplied to GREmLN.

Table S1. GENIE3 model card. GENIE3 generated the directed graph subsequently supplied to GREmLN.

## Notes

Model construction used Stim8hr targeting cells only. Non-targeting controls were not used. CRISPRi outputs from the same resource provide internal perturbational corroboration only.

| Field | Value |
| --- | --- |
| Model name and version | GENIE3_CD4_masked_raw (masked CD4 targeting Stim8hr run 2026-07-07) |
| Intended task | Infer a directed regulator-to-target gene regulatory network from single-cell expression |
| Role in benchmark | Tree-based graph prior and primary ranking method. GENIE3 generated the graph subsequently supplied to GREmLN |
| Dataset and cell selection | CZI CD4 Perturb-seq Stim8hr targeting cells only (non-targeting controls excluded) |
| Donor composition | D1–D4, 12,500 cells per donor (50,000 total) |
| Gene selection | 4,000 highly variable genes (seurat_v3) selected on targeting Stim8hr cells |
| Expression preprocessing | Counts per million then log1p |
| Batch correction | ComBat adjustment on donor_id before GENIE3 fitting |
| Candidate-regulator definition | Intersection of human TF list with genes present as regulators in the fitted graph and GREmLN embeddings (common universe n=334) |
| Target-gene definition | HVG panel genes predicted as GENIE3 targets (3,572 unique targets in kept graph) |
| Algorithm | GENIE3 random-forest / ExtraTrees gene-wise regression |
| Fitted parameters | ExtraTrees/RandomForest, ntrees=1000, K=sqrt |
| Number of trees | 1000 |
| Random seed | 1 (matrix assembly); GENIE3 forest defaults as configured in tcell.genie3_grn |
| Output graph dimensions | 50,000 edges, 335 regulators, 3,572 targets |
| Ranking score | BTLA response-gene neighbourhood enrichment on directed edges (seed-excluded primary) |
| Shared candidate universe | 334 common candidates |
| Shared BTLA response universe | 103 common scorable response genes from the 249-gene panel |
| Seed-excluded top-25 rule | Exclude 16 BTLA response-panel regulators from ranking. Display ordinal positions after dense-rank and score tie-break |
| Persisted paths | runs/genie3_cd4/2026-07-07_cd4_perturb_targeting_masked_v01/grn_edges.tsv |
| Software versions | See Table S10 and model registry |
| Checksums | graph_md5=d9ba82b1370e84e718ab2e1e38568d07; tf_list_md5=7b70a0e2fb2761243c8371fb7790c381 |
| Known limitations | Unsigned tree-based associations. ComBat can alter expression geometry. CRISPRi corroboration is internal to the same Perturb-seq resource |
| Appropriate interpretation | Comparative prioritisation of candidate regulators relative to the BTLA response panel under a shared universe |
| Inappropriate interpretation | Do not treat the graph as experimentally validated edges. Do not claim independence from GREmLN. Do not equate absence of CRISPRi coverage with absence of biology |
