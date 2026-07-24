# Table S2. GREmLN model card. GREmLN did not infer an independent graph and received the mapped GENIE3 graph as its prior.

Table S2. GREmLN model card. GREmLN did not infer an independent graph and received the mapped GENIE3 graph as its prior.

## Notes

Expression used for inference is pre-ComBat log1p-CPM for the same 50,000 barcodes used to fit GENIE3. The regulatory prior is the ComBat-derived GENIE3 graph after HUGO-to-Ensembl mapping.

| Field | Value |
| --- | --- |
| Model name and version | GREmLN_CD4_masked_raw_prior |
| Intended task | Generate contextual gene embeddings conditioned on a regulatory graph prior |
| Role in benchmark | Graph-aware embedding method ranked by CSLS neighbourhood of BTLA response genes |
| Repository commit and checkpoint | submodule=e1c5d8edbe2fe96568ff5451f15bc691722bb6a1; checkpoint_md5=6e57cecf494365214b379118091bfc9f |
| Frozen or fine-tuned status | Frozen checkpoint used without fine tuning |
| Graph-prior source | Masked CD4 GENIE3 50,000-edge graph (ComBat-donor GENIE3) |
| HUGO-to-Ensembl mapping | Endpoints mapped to Ensembl identifiers required by the GREmLN vocabulary |
| Original graph edges | 50,000 |
| Retained mapped edges | 49,774 |
| Dropped edges | 226 (endpoint outside kept vocabulary or unmappable) |
| Mapped regulator and target counts | 334 regulators, 3,557 targets |
| Exact barcode identity with GENIE3 | Identical observation names and ordering relative to the GENIE3 cohort matrices |
| Expression input | pre-ComBat log1p-CPM (tokenizer requires non-negative values, ranks and zero structure) |
| Tokenizer requirements | only_expressed_genes=True; only_network_genes=True; non-negative expression |
| Embedding dimension | 512 |
| Number of embedded genes | 3,586 |
| CSLS parameters | CSLS (k=10) top-100 neighbour BTLA-seed count; dense rank |
| 100-neighbour ranking rule | Count BTLA response-panel neighbours among the 100 nearest CSLS neighbours |
| Tie-break rule | Dense rank on neighbour count with continuous CSLS seed-sum tie-break then stable gene order |
| Persisted paths | embeddings=/mnt/R0/Projects/POIAZ/gmorgan/gremln-tcells/runs/gremln_cd4_masked_raw_prior/2026-07-11_masked_raw_prior_v01/gremln_gene_emb.h5ad; graph=/mnt/R0/Projects/POIAZ/gmorgan/gremln-tcells/runs/gremln_cd4_masked_raw_prior/2026-07-11_masked_raw_prior_v01/gremln_inputs/graph.tsv; expr=/mnt/R0/Projects/POIAZ/gmorgan/gremln-tcells/runs/gremln_cd4_masked_raw_prior/2026-07-11_masked_raw_prior_v01/gremln_inputs/expr.h5ad |
| Software versions | python=3.12.12; torch=2.4.1; anndata=0.12.10 |
| Checksums | prior_graph_md5=d9ba82b1370e84e718ab2e1e38568d07; embedding_h5ad_md5=2184dc18aa0fb659315bd57f01865818 |
| Known limitations | GREmLN did not infer an independent graph. Embedding geometry depends on the supplied prior and tokenizer constraints |
| Appropriate interpretation | Comparative prioritisation under a shared candidate universe using a frozen graph-aware model |
| Inappropriate interpretation | Do not claim an independently inferred GREmLN network. Do not treat embeddings as causal edge weights |
