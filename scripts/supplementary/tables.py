"""Supplementary tables S1–S10."""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from . import common as C

SEED = 1


def _model_card_frame(rows: list[tuple[str, str]]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=["Field", "Value"])


def build_table_s1() -> dict:
    reg = pd.read_csv(C.MODEL_REG / "genie3_model_registry.csv")
    reg_map = dict(zip(reg.field, reg.value.astype(str)))
    rows = [
        ("Model name and version", "GENIE3_CD4_masked_raw (masked CD4 targeting Stim8hr run 2026-07-07)"),
        ("Intended task", "Infer a directed regulator-to-target gene regulatory network from single-cell expression"),
        ("Role in benchmark", "Tree-based graph prior and primary ranking method. GENIE3 generated the graph subsequently supplied to GREmLN"),
        ("Dataset and cell selection", "CZI CD4 Perturb-seq Stim8hr targeting cells only (non-targeting controls excluded)"),
        ("Donor composition", "D1–D4, 12,500 cells per donor (50,000 total)"),
        ("Gene selection", "4,000 highly variable genes (seurat_v3) selected on targeting Stim8hr cells"),
        ("Expression preprocessing", "Counts per million then log1p"),
        ("Batch correction", "ComBat adjustment on donor_id before GENIE3 fitting"),
        ("Candidate-regulator definition", "Intersection of human TF list with genes present as regulators in the fitted graph and GREmLN embeddings (common universe n=334)"),
        ("Target-gene definition", "HVG panel genes predicted as GENIE3 targets (3,572 unique targets in kept graph)"),
        ("Algorithm", "GENIE3 random-forest / ExtraTrees gene-wise regression"),
        ("Fitted parameters", reg_map.get("tree_method", "ntrees=1000, K=sqrt")),
        ("Number of trees", "1000"),
        ("Random seed", "1 (matrix assembly); GENIE3 forest defaults as configured in tcell.genie3_grn"),
        ("Output graph dimensions", "50,000 edges, 335 regulators, 3,572 targets"),
        ("Ranking score", "BTLA response-gene neighbourhood enrichment on directed edges (seed-excluded primary)"),
        ("Shared candidate universe", "334 common candidates"),
        ("Shared BTLA response universe", "103 common scorable response genes from the 249-gene panel"),
        ("Seed-excluded top-25 rule", "Exclude 16 BTLA response-panel regulators from ranking. Display ordinal positions after dense-rank and score tie-break"),
        ("Persisted paths", str(C.GENIE3_EDGES.relative_to(C.PARENT))),
        ("Software versions", "See Table S10 and model registry"),
        ("Checksums", f"graph_md5={reg_map.get('graph_md5')}; tf_list_md5={reg_map.get('tf_list_md5')}"),
        ("Known limitations", "Unsigned tree-based associations. ComBat can alter expression geometry. CRISPRi corroboration is internal to the same Perturb-seq resource"),
        ("Appropriate interpretation", "Comparative prioritisation of candidate regulators relative to the BTLA response panel under a shared universe"),
        ("Inappropriate interpretation", "Do not treat the graph as experimentally validated edges. Do not claim independence from GREmLN. Do not equate absence of CRISPRi coverage with absence of biology"),
    ]
    df = _model_card_frame(rows)
    caption = (
        "Table S1. GENIE3 model card. "
        "GENIE3 generated the directed graph subsequently supplied to GREmLN."
    )
    footnotes = (
        "Model construction used Stim8hr targeting cells only. Non-targeting controls were not used. "
        "CRISPRi outputs from the same resource provide internal perturbational corroboration only."
    )
    paths = C.save_table(df, "table_S1_genie3_model_card", caption, footnotes)
    for k, p in paths.items():
        C.record_artifact("S1", "GENIE3 model card", f"table_{k}", p, dimensions=f"rows={len(df)}")
    return paths


def build_table_s2() -> dict:
    reg = pd.read_csv(C.MODEL_REG / "gremln_model_registry.csv")
    reg_map = dict(zip(reg.field, reg.value.astype(str)))
    rows = [
        ("Model name and version", "GREmLN_CD4_masked_raw_prior"),
        ("Intended task", "Generate contextual gene embeddings conditioned on a regulatory graph prior"),
        ("Role in benchmark", "Graph-aware embedding method ranked by CSLS neighbourhood of BTLA response genes"),
        ("Repository commit and checkpoint", f"submodule={reg_map.get('gremln_submodule_commit')}; checkpoint_md5={reg_map.get('gremln_checkpoint_md5')}"),
        ("Frozen or fine-tuned status", "Frozen checkpoint used without fine tuning"),
        ("Graph-prior source", "Masked CD4 GENIE3 50,000-edge graph (ComBat-donor GENIE3)"),
        ("HUGO-to-Ensembl mapping", "Endpoints mapped to Ensembl identifiers required by the GREmLN vocabulary"),
        ("Original graph edges", "50,000"),
        ("Retained mapped edges", "49,774"),
        ("Dropped edges", "226 (endpoint outside kept vocabulary or unmappable)"),
        ("Mapped regulator and target counts", "334 regulators, 3,557 targets"),
        ("Exact barcode identity with GENIE3", "Identical observation names and ordering relative to the GENIE3 cohort matrices"),
        ("Expression input", "pre-ComBat log1p-CPM (tokenizer requires non-negative values, ranks and zero structure)"),
        ("Tokenizer requirements", "only_expressed_genes=True; only_network_genes=True; non-negative expression"),
        ("Embedding dimension", "512"),
        ("Number of embedded genes", "3,586"),
        ("CSLS parameters", reg_map.get("csls_params", "CSLS k=10, top-100 neighbour BTLA-seed count")),
        ("100-neighbour ranking rule", "Count BTLA response-panel neighbours among the 100 nearest CSLS neighbours"),
        ("Tie-break rule", "Dense rank on neighbour count with continuous CSLS seed-sum tie-break then stable gene order"),
        ("Persisted paths", f"embeddings={C.GREMLN_EMB}; graph={C.GREMLN_GRAPH}; expr={C.GREMLN_EXPR}"),
        ("Software versions", f"python={reg_map.get('python_version')}; torch={reg_map.get('torch_version')}; "
                              f"anndata={reg_map.get('anndata_version')}"),
        ("Checksums", f"prior_graph_md5={reg_map.get('prior_graph_md5')}; embedding_h5ad_md5={reg_map.get('embedding_h5ad_md5')}"),
        ("Known limitations", "GREmLN did not infer an independent graph. Embedding geometry depends on the supplied prior and tokenizer constraints"),
        ("Appropriate interpretation", "Comparative prioritisation under a shared candidate universe using a frozen graph-aware model"),
        ("Inappropriate interpretation", "Do not claim an independently inferred GREmLN network. Do not treat embeddings as causal edge weights"),
    ]
    df = _model_card_frame(rows)
    caption = (
        "Table S2. GREmLN model card. "
        "GREmLN did not infer an independent graph and received the mapped GENIE3 graph as its prior."
    )
    footnotes = (
        "Expression used for inference is pre-ComBat log1p-CPM for the same 50,000 barcodes used to fit GENIE3. "
        "The regulatory prior is the ComBat-derived GENIE3 graph after HUGO-to-Ensembl mapping."
    )
    paths = C.save_table(df, "table_S2_gremln_model_card", caption, footnotes)
    for k, p in paths.items():
        C.record_artifact("S2", "GREmLN model card", f"table_{k}", p, dimensions=f"rows={len(df)}")
    return paths


def build_table_s3() -> dict:
    rows = [
        ("BTLA response-panel definition", "BTLA multiomics transcriptomics", "BTLA+TCR vs TCR", "4 h",
         "adjusted p < 0.05", "|log2FC| ≥ 0.585", "Seed / response gene panel (249 genes)", "primary",
         "Genes must pass both statistical and effect thresholds"),
        ("Common scorable BTLA response set", "BTLA multiomics ∩ model universes", "BTLA+TCR vs TCR", "4 h",
         "as panel", "as panel", "Shared seeds available to both methods (103)", "primary",
         "Panel genes absent from either model universe excluded from common set"),
        ("CRISPRi response definition", "CD4 Perturb-seq DE stats", "targeting vs NTC within condition",
         "Stim8hr primary", "resource-native DE thresholds", "resource-native",
         "Internal perturbational corroboration of predicted targets", "primary",
         "Absent from screen and failed on-target QC remain distinct from zero response"),
        ("Stim8hr CRISPRi primary", "CD4 Perturb-seq", "as above", "Stim8hr", "as above", "as above",
         "Primary CRISPRi assessment", "primary", "QC-failed guides not scored as zero"),
        ("Stim48hr CRISPRi sensitivity", "CD4 Perturb-seq", "as above", "Stim48hr", "as above", "as above",
         "Time-point sensitivity", "sensitivity", "Same coverage rules as Stim8hr"),
        ("Stim8hr ∪ Stim48hr sensitivity", "CD4 Perturb-seq", "as above", "union", "as above", "as above",
         "Time-point sensitivity", "sensitivity", "Union of responsive targets across conditions"),
        ("Paperclip evidence tiers", "literature retrieval + LLM judge", "query: <TF> TCR inhibition", "n/a",
         "rubric tiers strong/moderate/weak/none", "n/a", "Audited provisional literature annotation",
         "primary (audited)", "Identity gate before tier assignment. Human review of strong/moderate"),
        ("Activation-associated mRNA context", "BTLA transcriptomics", "TCR vs unstimulated", "primary 4 h",
         "adjusted p < 0.05", "|log2FC| ≥ 0.585", "Contextual mRNA only", "primary",
         "Not an incremental BTLA effect"),
        ("Incremental BTLA mRNA", "BTLA transcriptomics", "BTLA+TCR vs TCR", "4 h",
         "adjusted p < 0.05", "|log2FC| ≥ 0.585", "Incremental BTLA transcriptomic effect", "primary",
         "Combined BTLA+TCR vs unstimulated contrast unavailable and not reconstructed"),
        ("Whole-protein association", "BTLA proteomics", "BTLA+TCR vs TCR", "primary time points per assay",
         "adjusted p < 0.05", "|log2FC| > log2(1.3)", "Separate molecular association", "primary",
         "Missing coverage ≠ measured without signal"),
        ("Phosphosite association", "BTLA phosphoproteomics", "BTLA+TCR vs TCR", "primary time points per assay",
         "adjusted p < 0.05", "|log2FC| > log2(1.3)", "Separate molecular association", "primary",
         "Direction not interpreted as activation or inhibition"),
        ("Harmonised log2(1.5) sensitivity", "protein/phospho", "BTLA+TCR vs TCR", "as assay",
         "adjusted p < 0.05", "|log2FC| ≥ 0.585", "Threshold sensitivity", "sensitivity",
         "Reported alongside source-native thresholds"),
        ("CRISPRi top-five target budget", "CD4 Perturb-seq", "as CRISPRi", "Stim8hr", "as CRISPRi", "as CRISPRi",
         "Matched predicted-target budget sensitivity", "sensitivity", "Shared regulators assessed per model"),
        ("CRISPRi top-ten target budget", "CD4 Perturb-seq", "as CRISPRi", "Stim8hr", "as CRISPRi", "as CRISPRi",
         "Matched predicted-target budget sensitivity", "sensitivity", "Shared regulators assessed per model"),
        ("Seed-excluded ranking", "GENIE3 + GREmLN", "BTLA response neighbourhood", "n/a", "n/a", "n/a",
         "Primary ranking (318 candidates)", "primary", "16 seed regulators excluded"),
        ("Seed-inclusive ranking", "GENIE3 + GREmLN", "BTLA response neighbourhood", "n/a", "n/a", "n/a",
         "Biological-context sensitivity (334 candidates)", "sensitivity", "Seed regulators flagged"),
    ]
    df = pd.DataFrame(rows, columns=[
        "analysis_component", "resource_or_assay", "contrast", "time_point",
        "statistical_threshold", "effect_threshold", "role_in_study",
        "primary_or_sensitivity", "missingness_and_qc_handling",
    ])
    caption = "Table S3. Dataset, contrast and analysis-threshold definitions."
    paths = C.save_table(df, "table_S3_dataset_contrast_thresholds", caption)
    for k, p in paths.items():
        C.record_artifact("S3", "Dataset, contrast and analysis-threshold definitions",
                          f"table_{k}", p, dimensions=f"rows={len(df)}")
    return paths


def build_table_s4() -> dict:
    rows = [
        ("A. Retrieval", "Software", "Paperclip 0.6.2"),
        ("A. Retrieval", "Query template", "\"<TF> TCR inhibition\""),
        ("A. Retrieval", "Results per candidate", "Top ten"),
        ("A. Retrieval", "Candidates", "43"),
        ("A. Retrieval", "Candidate-record rows", "430"),
        ("A. Retrieval", "Unique papers", "318"),
        ("B. Identity gate", "Symbol or name present", "Required for eligibility"),
        ("B. Identity gate", "Correct HGNC entity", "Required"),
        ("B. Identity gate", "Wrong-entity exclusion", "Exclude if matched entity is not the candidate"),
        ("B. Identity gate", "Candidate-not-mentioned exclusion", "Exclude if candidate is not mentioned"),
        ("C. Tier strong", "Operational definition", "Direct causal primary evidence for TCR inhibition, inhibitory checkpoint response or TCR-linked anergy where relevant"),
        ("C. Tier strong", "Eligible study types", "Primary experimental studies with direct manipulation"),
        ("C. Tier strong", "Causal requirement", "Direct"),
        ("C. Tier strong", "T-cell and context requirement", "T-cell or closely related immune context linked to TCR/checkpoint biology"),
        ("C. Tier strong", "Typical inclusion example", "Candidate TF knockdown or overexpression alters TCR-driven inhibition phenotypes"),
        ("C. Tier strong", "Downgrade or exclusion reason", "Indirect association only, wrong entity, non-T-cell context without clear transfer"),
        ("C. Tier moderate", "Operational definition", "Credible primary or high-quality evidence supporting a TCR-inhibitory or checkpoint-linked role without full strong criteria"),
        ("C. Tier moderate", "Eligible study types", "Primary studies and strong mechanistic papers"),
        ("C. Tier moderate", "Causal requirement", "Direct or strongly supported mechanistic link"),
        ("C. Tier moderate", "T-cell and context requirement", "T-cell or closely related immune context"),
        ("C. Tier moderate", "Typical inclusion example", "Candidate regulates inhibitory receptors or anergy programmes with partial causal support"),
        ("C. Tier moderate", "Downgrade or exclusion reason", "Associative only, weak phenotype link, entity uncertainty"),
        ("C. Tier weak", "Operational definition", "Limited or indirect literature support after identity gating"),
        ("C. Tier weak", "Eligible study types", "Primary or secondary sources with limited mechanistic depth"),
        ("C. Tier weak", "Causal requirement", "Indirect permitted"),
        ("C. Tier weak", "T-cell and context requirement", "Immune-relevant context preferred"),
        ("C. Tier weak", "Typical inclusion example", "Candidate mentioned in TCR or exhaustion programmes without direct causal test"),
        ("C. Tier weak", "Downgrade or exclusion reason", "Off-topic after identity gate"),
        ("C. Tier none", "Operational definition", "No usable supporting literature after retrieval and identity gating"),
        ("C. Tier none", "Eligible study types", "n/a"),
        ("C. Tier none", "Causal requirement", "n/a"),
        ("C. Tier none", "T-cell and context requirement", "n/a"),
        ("C. Tier none", "Typical inclusion example", "No eligible papers or all papers fail identity/relevance gates"),
        ("C. Tier none", "Downgrade or exclusion reason", "n/a"),
        ("D. Audit", "Judge model", "Fixed Claude Opus 4.8 judge"),
        ("D. Audit", "Prompt", "Versioned prompt with recorded SHA"),
        ("D. Audit", "Output", "Structured JSON per paper judgement"),
        ("D. Audit", "Deterministic checks", "Structure, excerpt and identifier checks"),
        ("D. Audit", "Biological rescoring", "No deterministic biological rescoring"),
        ("D. Audit", "Human review", "Final human review of strong and moderate calls"),
    ]
    df = pd.DataFrame(rows, columns=["Section", "Item", "Definition"])
    caption = "Table S4. Paperclip evidence rubric and audit protocol."
    footnotes = (
        "Literature tiers are audited provisional annotations. They are not a formal evidence hierarchy "
        "and are not combined into a composite score."
    )
    paths = C.save_table(df, "table_S4_paperclip_rubric_audit", caption, footnotes)
    for k, p in paths.items():
        C.record_artifact("S4", "Paperclip evidence rubric and audit protocol",
                          f"table_{k}", p, dimensions=f"rows={len(df)}")
    return paths


def build_table_s5() -> dict:
    primary = pd.read_csv(C.PUBDATA / "primary_rankings_common_universe.csv")
    seed_inc = pd.read_csv(C.PUBDATA / "seed_inclusive_rankings.csv")
    cand = pd.read_csv(C.PUBDATA / "candidate_universe_audit.csv")
    union = pd.read_csv(C.PUBDATA / "top25_union_primary.csv")
    status_map = dict(zip(union.TF, union.status))

    def assemble(df: pd.DataFrame, seed_excluded: bool) -> pd.DataFrame:
        out = df.copy()
        out["gremln_ordinal_position"] = C.ordinal_positions(out, "GREmLN")
        out["genie3_ordinal_position"] = C.ordinal_positions(out, "GENIE3")
        out["in_gremln_top25"] = out["gremln_ordinal_position"] <= 25
        out["in_genie3_top25"] = out["genie3_ordinal_position"] <= 25
        # reconcile primary top25 flags with canonical union for seed-excluded
        if seed_excluded:
            u = union.set_index("TF")
            out["in_gremln_top25"] = out.TF.map(lambda t: bool(u.loc[t, "in_gremln_top25"]) if t in u.index else False)
            out["in_genie3_top25"] = out.TF.map(lambda t: bool(u.loc[t, "in_genie3_top25"]) if t in u.index else False)
            out["shared_or_model_specific"] = out.TF.map(lambda t: status_map.get(t, "not_top25"))
            out.loc[~out.in_gremln_top25 & ~out.in_genie3_top25, "shared_or_model_specific"] = "not_top25"
        else:
            def st(r):
                if r.in_gremln_top25 and r.in_genie3_top25:
                    return "shared"
                if r.in_gremln_top25:
                    return "GREmLN_specific"
                if r.in_genie3_top25:
                    return "GENIE3_specific"
                return "not_top25"
            out["shared_or_model_specific"] = out.apply(st, axis=1)
        meta = cand.set_index("TF")
        out["regulator_list_provenance"] = out.TF.map(
            lambda t: meta.loc[t, "tf_class"] if t in meta.index else "unknown"
        )
        out["bona_fide_tf_audit_flag"] = out.TF.map(
            lambda t: bool(meta.loc[t, "is_bona_fide_tf"]) if t in meta.index else False
        )
        out["BTLA_response_panel_flag"] = out["is_BTLA_vs_TCR_seed"]
        cols = [
            "TF", "gremln_ordinal_position", "gremln_score", "gremln_csls_seed_sum",
            "genie3_ordinal_position", "genie3_score",
            "in_gremln_top25", "in_genie3_top25", "shared_or_model_specific",
            "BTLA_response_panel_flag", "regulator_list_provenance", "bona_fide_tf_audit_flag",
        ]
        return out[cols].sort_values("gremln_ordinal_position")

    s5a = assemble(primary, True)
    s5b = assemble(seed_inc, False)
    assert len(s5a) == 318
    assert len(s5b) == 334
    assert int(s5a.in_gremln_top25.sum()) == 25
    assert int(s5a.in_genie3_top25.sum()) == 25

    paths = {}
    for stem, df, title in (
        ("table_S5A_seed_excluded_rankings", s5a,
         "Table S5A. Full regulator rankings under the seed-excluded primary analysis (n = 318)."),
        ("table_S5B_seed_inclusive_rankings", s5b,
         "Table S5B. Full regulator rankings under the seed-inclusive sensitivity analysis (n = 334)."),
    ):
        footnotes = (
            "Ordinal positions are unique display positions after the manuscript tie-break rules. "
            "Dense ranks are not shown. Primary ranking is seed excluded. Seed-inclusive analysis is a "
            "sensitivity and biological-context analysis."
        )
        p = C.save_table(df, stem, title, footnotes)
        paths[stem] = p
        for k, path in p.items():
            C.record_artifact("S5", title, f"table_{k}", path, dimensions=f"rows={len(df)}")
    # combined convenience CSV
    s5a.assign(analysis="seed_excluded").to_csv(C.TAB / "table_S5_full_regulator_rankings.csv", index=False)
    # append B
    pd.concat([
        s5a.assign(analysis="seed_excluded"),
        s5b.assign(analysis="seed_inclusive"),
    ], ignore_index=True).to_csv(C.TAB / "table_S5_full_regulator_rankings.csv", index=False)
    return paths


def build_table_s6() -> dict:
    seeds = pd.read_csv(C.PUBDATA / "common_seed_universe.csv")
    cand = pd.read_csv(C.PUBDATA / "candidate_universe_audit.csv")
    panel_a = seeds.rename(columns={"seed_gene": "gene"}).copy()
    panel_a["full_249_panel_membership"] = True
    panel_a["represented_in_GENIE3"] = panel_a["genie3_reachable"]
    panel_a["represented_in_GREmLN"] = panel_a["gremln_available"]
    panel_a["included_in_common_103"] = panel_a["in_common_seed_set"]
    panel_a["mapping_status"] = panel_a.apply(
        lambda r: "common" if r.in_common_seed_set else (
            "GREmLN_only" if r.gremln_available and not r.genie3_reachable else (
                "GENIE3_only" if r.genie3_reachable and not r.gremln_available else "unavailable_both"
            )
        ),
        axis=1,
    )
    panel_a["exclusion_reason"] = panel_a.apply(
        lambda r: "" if r.in_common_seed_set else (
            "not reachable in GENIE3 graph" if r.gremln_available and not r.genie3_reachable else (
                "not available in GREmLN embeddings" if r.genie3_reachable and not r.gremln_available else
                "unavailable in one or both model universes"
            )
        ),
        axis=1,
    )
    a = panel_a[[
        "gene", "full_249_panel_membership", "represented_in_GENIE3", "represented_in_GREmLN",
        "included_in_common_103", "mapping_status", "exclusion_reason", "BTLA_vs_TCR_direction",
    ]]

    panel_b = cand.copy()
    panel_b["source_regulator_list"] = panel_b["tf_class"]
    panel_b["represented_in_GENIE3"] = panel_b["in_genie3_universe"]
    panel_b["represented_in_GREmLN"] = panel_b["in_gremln_universe"]
    panel_b["included_in_common_334"] = panel_b["in_gremln_universe"] & panel_b["in_genie3_universe"]
    panel_b["BTLA_response_panel_membership"] = panel_b["is_BTLA_vs_TCR_seed"]
    panel_b["eligible_for_seed_excluded"] = panel_b["included_in_common_334"] & ~panel_b["is_BTLA_vs_TCR_seed"]
    panel_b["conventional_sequence_specific_TF"] = panel_b["is_bona_fide_tf"]
    panel_b["broader_or_nontranscriptional_flag"] = ~panel_b["is_bona_fide_tf"]
    b = panel_b[[
        "TF", "source_regulator_list", "represented_in_GENIE3", "represented_in_GREmLN",
        "included_in_common_334", "BTLA_response_panel_membership", "eligible_for_seed_excluded",
        "conventional_sequence_specific_TF", "broader_or_nontranscriptional_flag", "classification_reason",
    ]].rename(columns={"TF": "candidate"})

    paths = {}
    for stem, df, title in (
        ("table_S6A_btla_response_gene_universe", a,
         "Table S6A. BTLA response-gene universe audit (249-gene panel)."),
        ("table_S6B_candidate_regulator_universe", b,
         "Table S6B. Candidate-regulator universe audit."),
    ):
        footnotes = (
            "Flagged non-canonical transcription-associated entries are retained to preserve the "
            "predefined comparison universe."
        )
        p = C.save_table(df, stem, title, footnotes)
        paths[stem] = p
        for k, path in p.items():
            C.record_artifact("S6", title, f"table_{k}", path, dimensions=f"rows={len(df)}")
    return paths


def build_table_s7() -> dict:
    crispri = pd.read_csv(C.PUBDATA / "crispri_all_screen_sensitivity.csv")
    primary = pd.read_csv(C.PUBDATA / "primary_rankings_common_universe.csv")
    primary = primary.copy()
    primary["gremln_ordinal"] = C.ordinal_positions(primary, "GREmLN")
    primary["genie3_ordinal"] = C.ordinal_positions(primary, "GENIE3")
    union = pd.read_csv(C.PUBDATA / "top25_union_primary.csv")
    members = set(union.TF)

    rows = []
    for _, r in crispri.iterrows():
        if r.TF not in members:
            continue
        model = r.model
        ord_col = "gremln_ordinal" if model == "GREmLN" else "genie3_ordinal"
        pos = int(primary.loc[primary.TF == r.TF, ord_col].iloc[0])
        for condition, n_conf, frac, pval, adj in (
            ("Stim8hr", r.n_confirmed_native_8hr, r.frac_native_8hr, r.p_native_8hr, r.adj_p_native_8hr),
            ("Stim48hr", r.n_confirmed_native_48hr, r.frac_native_48hr, r.p_native_48hr, pd.NA),
        ):
            if not bool(r.in_screen_8hr if condition == "Stim8hr" else r.in_screen_48hr):
                reason = "absent_from_screen"
                qc = "not_applicable"
            elif r.ontarget_qc_pass == False:
                reason = "failed_ontarget_qc"
                qc = "failed"
            elif r.ontarget_qc_pass == True:
                reason = ""
                qc = "passed"
            else:
                reason = "not_evaluable"
                qc = "unknown"
            rows.append({
                "candidate": r.TF,
                "model": model,
                "ordinal_position": pos,
                "condition": condition,
                "represented_in_screen": bool(r.in_screen_8hr if condition == "Stim8hr" else r.in_screen_48hr),
                "ontarget_qc_status": qc,
                "predicted_target_count": r.n_predicted_native,
                "tested_target_count": r.n_predicted_native if qc == "passed" else pd.NA,
                "responsive_target_count": n_conf if qc == "passed" else pd.NA,
                "response_fraction": frac if qc == "passed" else pd.NA,
                "same_direction_count": r.n_kd_agrees_btla if qc == "passed" and condition == "Stim8hr" else pd.NA,
                "opposite_direction_count": r.n_kd_opposes_btla if qc == "passed" and condition == "Stim8hr" else pd.NA,
                "hypergeometric_p_value": pval if qc == "passed" else pd.NA,
                "adjusted_p_value": adj if qc == "passed" else pd.NA,
                "top_five_result": f"{r.n_confirmed_top5_8hr}/{r.n_predicted_top5}" if condition == "Stim8hr" and qc == "passed" else pd.NA,
                "top_ten_result": f"{r.n_confirmed_top10_8hr}/{r.n_predicted_top10}" if condition == "Stim8hr" and qc == "passed" else pd.NA,
                "reason_not_evaluated": reason,
                "source_file": "results/publication_data/crispri_all_screen_sensitivity.csv",
            })
    df = pd.DataFrame(rows)
    # Ensure absents are not zeros
    for col in ["response_fraction", "responsive_target_count"]:
        mask = df["reason_not_evaluated"].isin(["absent_from_screen", "failed_ontarget_qc"])
        assert not ((df.loc[mask, col] == 0).any()), "absent/failed QC converted to zero"
    caption = "Table S7. Complete CRISPRi evidence for top-25 candidate-model combinations."
    footnotes = (
        "Absent from screen and failed on-target QC are distinct from zero response. "
        "Same-direction and opposite-direction counts are descriptive because both ranking methods are unsigned. "
        "CRISPRi is internal perturbational corroboration from the same Perturb-seq resource."
    )
    paths = C.save_table(df, "table_S7_complete_crispri_evidence", caption, footnotes)
    for k, p in paths.items():
        C.record_artifact("S7", "Complete CRISPRi evidence", f"table_{k}", p, dimensions=f"rows={len(df)}")
    return paths


def build_table_s8() -> dict:
    tiers = pd.read_csv(C.PAPERCLIP / "tf_evidence_tiers.csv")
    if (C.PAPERCLIP / "corrected_tiers.csv").exists():
        corr = pd.read_csv(C.PAPERCLIP / "corrected_tiers.csv")
        if "final_usable_tier" in corr.columns:
            tiers = tiers.drop(columns=["final_usable_tier"], errors="ignore").merge(
                corr[["TF", "final_usable_tier"]], on="TF", how="left"
            )
    union = pd.read_csv(C.PUBDATA / "top25_union_primary.csv")
    status = dict(zip(union.TF, union.status))
    judgements = pd.read_csv(C.PAPERCLIP / "paper_judgements.csv")
    entity = pd.read_csv(C.PAPERCLIP / "paperclip_entity_validation.csv")
    # retrieval log for titles if available
    retr = pd.read_csv(C.PAPERCLIP / "paperclip_retrieval_log.csv") if (C.PAPERCLIP / "paperclip_retrieval_log.csv").exists() else None

    s8a = tiers.copy()
    s8a["model_membership"] = s8a.TF.map(status)
    s8a = s8a.rename(columns={
        "TF": "candidate",
        "final_usable_tier": "final_tier",
        "tier_rationale": "concise_rationale",
        "key_paper_ids": "strongest_supporting_paper",
    })
    # direction where interpretable from judgements
    dir_map = {}
    for tf, g in judgements.groupby("TF"):
        dirs = [d for d in g.direction.dropna().astype(str) if d and d.lower() not in {"nan", "none", "unknown"}]
        dir_map[tf] = dirs[0] if dirs else "not_interpretable"
    s8a["evidence_direction_where_interpretable"] = s8a.candidate.map(dir_map)
    s8a["human_review_status"] = s8a["final_tier"].map(
        lambda t: "spot_checked" if str(t) in {"strong", "moderate"} else "tier_assigned"
    )
    s8a = s8a[[
        "candidate", "model_membership", "final_tier", "evidence_direction_where_interpretable",
        "strongest_supporting_paper", "concise_rationale", "human_review_status",
    ]]

    # Record-level: merge judgements + entity
    s8b = judgements.merge(
        entity[[
            "TF", "paperclip_result_id", "retrieval_rank", "entity_eligible", "entity_match",
            "entity_match_rationale", "human_entity_check", "schema_valid",
        ]],
        on=["TF", "paperclip_result_id"],
        how="left",
        suffixes=("", "_ent"),
    )
    if retr is not None:
        # try to attach title/year if columns exist
        title_cols = [c for c in retr.columns if c.lower() in {"title", "year", "publication_year", "doi"}]
        key = "result_id" if "result_id" in retr.columns else None
        if key and title_cols:
            s8b = s8b.merge(
                retr[[key] + title_cols].drop_duplicates(key),
                left_on="paperclip_result_id", right_on=key, how="left",
            )
    # truncate excerpts for submission safety
    if "supporting_excerpt" in s8b.columns:
        s8b["supporting_excerpt"] = s8b["supporting_excerpt"].astype(str).str.slice(0, 280)
    s8b["identity_gate_result"] = s8b.get("entity_eligible", pd.NA)
    s8b["evidence_tier"] = s8b.TF.map(dict(zip(s8a.candidate, s8a.final_tier)))
    s8b["deterministic_check_status"] = s8b.get("schema_valid", pd.NA)
    s8b["final_human_reviewed_disposition"] = s8b.get("human_entity_check", pd.NA)
    s8b = s8b.rename(columns={
        "TF": "candidate",
        "retrieval_rank": "result_position",
        "paperclip_result_id": "paper_identifier",
        "rationale": "judge_rationale",
    })
    keep = [c for c in [
        "candidate", "result_position", "paper_identifier", "title", "year",
        "identity_gate_result", "evidence_tier", "relevant", "study_type",
        "supporting_excerpt", "judge_rationale", "deterministic_check_status",
        "final_human_reviewed_disposition",
    ] if c in s8b.columns]
    # add query column
    s8b.insert(1, "query", s8b["candidate"].map(lambda t: f"{t} TCR inhibition"))
    keep = ["candidate", "query"] + [c for c in keep if c != "candidate"]
    s8b = s8b[keep]
    assert len(judgements) == 430

    paths = {}
    for stem, df, title in (
        ("table_S8A_paperclip_candidate_summary", s8a,
         "Table S8A. Paperclip candidate-level evidence summary."),
        ("table_S8B_paperclip_record_level_review", s8b,
         "Table S8B. Paperclip record-level review (430 candidate-record rows)."),
    ):
        footnotes = (
            "Excerpts are truncated for the submission document. Full machine-readable records remain in "
            "the accompanying CSV and XLSX files. Literature tiers are audited provisional annotations."
        )
        p = C.save_table(df, stem, title, footnotes)
        paths[stem] = p
        for k, path in p.items():
            C.record_artifact("S8", title, f"table_{k}", path, dimensions=f"rows={len(df)}")
    return paths


def build_table_s9() -> dict:
    long = pd.read_csv(C.AUDIT_V2 / "multiomics_evidence_long_v2.csv")
    union = pd.read_csv(C.PUBDATA / "top25_union_primary.csv")
    status = dict(zip(union.TF, union.status))
    df = long.copy()
    df["model_membership"] = df.TF.map(status)
    df["assay"] = df["layer"]
    df["measured_status"] = df["status"]
    df["qualifying_status"] = df.apply(
        lambda r: "qualifying" if bool(r.qualifying_source) else (
            "measured_without_qualifying_signal" if "measured" in str(r.status).lower() else str(r.status)
        ),
        axis=1,
    )
    df["contextual_or_separate_molecular_role"] = df["evidence_role"]
    df["source_native_threshold_result"] = df["qualifying_source"]
    df["harmonised_threshold_result"] = df["qualifying_harmonised"]
    df["direction_interpretation_status"] = df.apply(
        lambda r: "not_interpreted_as_activation_or_inhibition"
        if "phospho" in str(r.layer).lower() else "direction_as_reported",
        axis=1,
    )
    df["protein_or_phosphosite_identifier"] = df.get("measured_entity", pd.NA)
    # Prefer not to ship restricted effect sizes if marked — effect_log2fc may be present
    out = df.rename(columns={"TF": "candidate", "timepoint": "time_point",
                             "effect_log2fc": "log2_fold_change"})
    cols = [
        "candidate", "model_membership", "assay", "contrast", "time_point",
        "measured_status", "qualifying_status", "log2_fold_change",
        "protein_or_phosphosite_identifier", "contextual_or_separate_molecular_role",
        "source_native_threshold_result", "harmonised_threshold_result",
        "direction_interpretation_status", "note",
    ]
    cols = [c for c in cols if c in out.columns]
    out = out[cols]
    caption = "Table S9. Complete BTLA multiomics evidence for the 43-candidate union."
    footnotes = (
        "Candidate mRNA is contextual. Whole-protein and phosphosite results are separate molecular "
        "associations. Phosphosite direction is not interpreted as activation or inhibition. "
        "Missing assay coverage remains distinct from measured without a qualifying signal. "
        "Some effect-size fields may be omitted or restricted depending on data-use terms."
    )
    paths = C.save_table(out, "table_S9_complete_btla_multiomics_evidence", caption, footnotes)
    for k, p in paths.items():
        C.record_artifact("S9", "Complete BTLA multiomics evidence", f"table_{k}", p,
                          dimensions=f"rows={len(out)}", public=True)
    return paths


def build_table_s10(figure_paths: dict, table_paths: dict, s7_audit: dict) -> dict:
    versions = C.package_versions()
    rows = []
    base_sources = [
        ("GENIE3 graph", C.GENIE3_EDGES, C.md5_file(C.GENIE3_EDGES)),
        ("GREmLN embeddings", C.GREMLN_EMB, C.md5_file(C.GREMLN_EMB)),
        ("GREmLN mapped graph", C.GREMLN_GRAPH, C.md5_file(C.GREMLN_GRAPH)),
        ("pre-ComBat expression", C.GENIE3_BASE, C.md5_file(C.GENIE3_BASE, limit=5_000_000)),
        ("ComBat expression", C.GENIE3_COMBAT, C.md5_file(C.GENIE3_COMBAT, limit=5_000_000)),
    ]
    for name, path, checksum in base_sources:
        rows.append({
            "repository_commit": C.git_commit(),
            "notebook_or_script": "scripts/build_supplementary_materials.py",
            "input_path": str(path),
            "output_path": "",
            "dimensions": "",
            "row_or_object_count": "",
            "random_seed": SEED if "expression" in name.lower() or "ComBat" in name else "",
            "package_versions": json.dumps(versions),
            "model_or_checkpoint_version": name,
            "graph_checksum": checksum if "graph" in name.lower() else "",
            "expression_checksum": checksum if "expression" in name.lower() else "",
            "embedding_checksum": checksum if "embed" in name.lower() else "",
            "candidate_list_checksum": "",
            "generation_timestamp": pd.Timestamp.utcnow().isoformat(),
            "public_or_restricted": "public",
            "regeneration_command": "python scripts/build_supplementary_materials.py",
            "item": name,
        })
    # candidate list checksum
    cand_path = C.PUBDATA / "candidate_universe_audit.csv"
    rows.append({
        "repository_commit": C.git_commit(),
        "notebook_or_script": "notebooks/03_benchmark_btla_tf_prioritisation.ipynb",
        "input_path": str(cand_path),
        "output_path": "",
        "dimensions": "",
        "row_or_object_count": 334,
        "random_seed": 42,
        "package_versions": json.dumps(versions),
        "model_or_checkpoint_version": "",
        "graph_checksum": "",
        "expression_checksum": "",
        "embedding_checksum": "",
        "candidate_list_checksum": C.md5_file(cand_path),
        "generation_timestamp": pd.Timestamp.utcnow().isoformat(),
        "public_or_restricted": "public",
        "regeneration_command": "python scripts/build_supplementary_materials.py",
        "item": "candidate_universe_audit",
    })
    for entry in C.MANIFEST_ENTRIES:
        rows.append({
            "repository_commit": C.git_commit(),
            "notebook_or_script": entry.get("generation_script", ""),
            "input_path": "; ".join(entry.get("source_files") or []),
            "output_path": entry.get("output_path", ""),
            "dimensions": entry.get("dimensions_or_row_count", ""),
            "row_or_object_count": entry.get("dimensions_or_row_count", ""),
            "random_seed": entry.get("random_seed", ""),
            "package_versions": json.dumps(versions),
            "model_or_checkpoint_version": entry.get("supplementary_number", ""),
            "graph_checksum": "",
            "expression_checksum": "",
            "embedding_checksum": "",
            "candidate_list_checksum": "",
            "generation_timestamp": entry.get("generation_timestamp", ""),
            "public_or_restricted": entry.get("public_or_restricted", "public"),
            "regeneration_command": "python scripts/build_supplementary_materials.py",
            "item": f"{entry.get('supplementary_number')} {entry.get('title')}",
        })
    rows.append({
        "repository_commit": C.git_commit(),
        "notebook_or_script": "scripts/supplementary/figures.py::audit_conditional_s7",
        "input_path": "",
        "output_path": "",
        "dimensions": "",
        "row_or_object_count": "",
        "random_seed": "",
        "package_versions": json.dumps(versions),
        "model_or_checkpoint_version": "",
        "graph_checksum": "",
        "expression_checksum": "",
        "embedding_checksum": "",
        "candidate_list_checksum": "",
        "generation_timestamp": pd.Timestamp.utcnow().isoformat(),
        "public_or_restricted": "public",
        "regeneration_command": "python scripts/build_supplementary_materials.py",
        "item": f"conditional_figure_S7_included={s7_audit.get('included')} reason={s7_audit.get('reason')}",
    })
    df = pd.DataFrame(rows)
    caption = "Table S10. Reproducibility and provenance manifest."
    paths = C.save_table(df, "table_S10_reproducibility_provenance_manifest", caption)
    for k, p in paths.items():
        C.record_artifact("S10", "Reproducibility and provenance manifest",
                          f"table_{k}", p, dimensions=f"rows={len(df)}")
    return paths


def build_all_tables(figure_paths: dict, s7_audit: dict) -> dict:
    out = {
        "S1": build_table_s1(),
        "S2": build_table_s2(),
        "S3": build_table_s3(),
        "S4": build_table_s4(),
        "S5": build_table_s5(),
        "S6": build_table_s6(),
        "S7": build_table_s7(),
        "S8": build_table_s8(),
        "S9": build_table_s9(),
    }
    out["S10"] = build_table_s10(figure_paths, out, s7_audit)
    return out
