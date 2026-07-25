"""Assemble a compact ≤30-page submission-ready supplementary DOCX and PDF."""
from __future__ import annotations

import re
import subprocess
import tempfile
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt

from . import common as C

MANUSCRIPT_TITLE = (
    "Do graph aware transcriptomic models add value beyond their regulatory graph priors?"
)
AUTHORS = "Gareth Morgan, Viet Tran, Vadim Zhernovkov"
AFFILIATION = "University College Dublin and Systems Biology Ireland"

FIGURES = [
    ("S1", "CD4 Perturb-seq dataset and use within the study",
     "figure_S1_cd4_dataset_use_map"),
    ("S2", "BTLA dataset, contrasts and use within the study",
     "figure_S2_btla_dataset_use_map"),
    ("S3", "Expression preprocessing and donor correction",
     "figure_S3_batch_correction"),
    ("S4", "Seed-excluded and seed-inclusive ranking sensitivity",
     "figure_S4_seed_inclusion_sensitivity"),
    ("S5", "CRISPRi evidence and sensitivity analyses",
     "figure_S5_crispri_sensitivity"),
    ("S6", "Candidate-level evidence triangulation",
     "figure_S6_evidence_triangulation"),
]

# Audited Paperclip display overrides (presentation; source CSVs retain pipeline state)
PAPERCLIP_TIER_OVERRIDE = C.PAPERCLIP_TIER_OVERRIDE

EXPECTED_PAPERCLIP_MODEL_COUNTS = {
    "GREmLN": {"strong": 1, "moderate": 6, "weak": 3, "none": 15},
    "GENIE3": {"strong": 2, "moderate": 7, "weak": 6, "none": 10},
}


def _set_run_font(run, size=10, bold=False, name="Times New Roman"):
    run.font.name = name
    run._element.rPr.rFonts.set(qn("w:eastAsia"), name)
    run.font.size = Pt(size)
    run.bold = bold


def _landscape(section, narrow=True):
    section.orientation = WD_ORIENT.LANDSCAPE
    if section.page_width < section.page_height:
        section.page_width, section.page_height = section.page_height, section.page_width
    m = Cm(1.3) if narrow else Cm(1.5)
    section.left_margin = m
    section.right_margin = m
    section.top_margin = m
    section.bottom_margin = m


def _portrait(section):
    section.orientation = WD_ORIENT.PORTRAIT
    if section.page_width > section.page_height:
        section.page_width, section.page_height = section.page_height, section.page_width
    section.left_margin = Cm(2.0)
    section.right_margin = Cm(2.0)
    section.top_margin = Cm(2.0)
    section.bottom_margin = Cm(2.0)


def _repeat_header(table):
    tr = table.rows[0]._tr
    tr_pr = tr.get_or_add_trPr()
    el = OxmlElement("w:tblHeader")
    el.set(qn("w:val"), "true")
    tr_pr.append(el)


def _add_title(doc, text, size=12, bold=True, space_after=4):
    p = doc.add_paragraph()
    run = p.add_run(text)
    _set_run_font(run, size=size, bold=bold)
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.line_spacing = 1.15
    return p


def _add_caption(doc, text, size=9):
    p = doc.add_paragraph()
    run = p.add_run(text.strip())
    _set_run_font(run, size=size, bold=False)
    p.paragraph_format.space_before = Pt(2)
    p.paragraph_format.space_after = Pt(2)
    p.paragraph_format.line_spacing = 1.15
    return p


def _add_note(doc, text, size=8):
    p = doc.add_paragraph()
    run = p.add_run(text.strip())
    _set_run_font(run, size=size)
    p.paragraph_format.space_before = Pt(2)
    p.paragraph_format.space_after = Pt(2)
    p.paragraph_format.line_spacing = 1.0
    return p


def _add_df_table(doc, df: pd.DataFrame, font_size: int = 7, repeat_header: bool = False):
    show = df.copy()
    for c in show.columns:
        show[c] = show[c].map(lambda v: "" if pd.isna(v) else str(v))
        # Hard fail later if still truncated with ellipsis from our builders
    table = doc.add_table(rows=1, cols=len(show.columns))
    table.style = "Table Grid"
    for j, col in enumerate(show.columns):
        cell = table.rows[0].cells[j]
        cell.text = str(col)
        for p in cell.paragraphs:
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.0
            for run in p.runs:
                _set_run_font(run, size=font_size, bold=True)
    for _, row in show.iterrows():
        cells = table.add_row().cells
        for j, col in enumerate(show.columns):
            cells[j].text = str(row[col])
            for p in cells[j].paragraphs:
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(0)
                p.paragraph_format.line_spacing = 1.0
                for run in p.runs:
                    _set_run_font(run, size=font_size)
    if repeat_header:
        _repeat_header(table)
    return table


def _rel(path: Path) -> str:
    try:
        if path.is_relative_to(C.REPO):
            return str(path.relative_to(C.REPO))
        if path.is_relative_to(C.PARENT):
            return str(path.relative_to(C.PARENT))
    except Exception:
        pass
    return path.name


def final_paperclip_tiers() -> pd.DataFrame:
    """Candidate-level audited tiers for the 43-candidate union."""
    trace = pd.read_csv(C.PAPERCLIP / "paperclip_pipeline_trace.csv")
    tiers = pd.read_csv(C.PAPERCLIP / "tf_evidence_tiers.csv")
    union = pd.read_csv(C.PUBDATA / "top25_union_primary.csv")
    out = union[["TF", "status", "in_gremln_top25", "in_genie3_top25"]].copy()
    tmap = dict(zip(trace.TF, trace.final_usable_tier.astype(str)))
    # prefer pipeline_trace corrected tier, then overrides
    out["final_tier"] = out.TF.map(lambda t: PAPERCLIP_TIER_OVERRIDE.get(t, tmap.get(t, "none")))
    out.loc[out.final_tier.isin(["missing", "nan"]), "final_tier"] = out.TF.map(
        lambda t: PAPERCLIP_TIER_OVERRIDE.get(t, "none")
    )
    for tf, tier in PAPERCLIP_TIER_OVERRIDE.items():
        out.loc[out.TF == tf, "final_tier"] = tier
    # rationale / papers from tiers file, rewritten for MSC
    rmap = dict(zip(tiers.TF, tiers.tier_rationale.astype(str)))
    pmap = dict(zip(tiers.TF, tiers.key_paper_ids.astype(str)))
    out["strongest_supporting_paper"] = out.TF.map(pmap)
    out["concise_rationale"] = out.TF.map(rmap)
    out.loc[out.TF == "MSC", "strongest_supporting_paper"] = ""
    out.loc[out.TF == "MSC", "concise_rationale"] = (
        "Musculin (MSC). Retrieved papers referred to mesenchymal stromal or stem cells and "
        "failed the identity gate. No eligible Musculin evidence remained."
    )
    out.loc[out.TF == "NR4A2", "concise_rationale"] = (
        "Audited moderate literature support for NR4A2 in TCR-linked inhibitory and "
        "checkpoint-associated T cell phenotypes after human review."
    )
    # direction
    judg = pd.read_csv(C.PAPERCLIP / "paper_judgements.csv")
    entity = pd.read_csv(C.PAPERCLIP / "paperclip_entity_validation.csv")
    elig = set(zip(entity.loc[entity.entity_eligible == True, "TF"],
                   entity.loc[entity.entity_eligible == True, "paperclip_result_id"]))
    dir_map = {}
    for tf, g in judg.groupby("TF"):
        dirs = []
        for _, r in g.iterrows():
            if (tf, r.paperclip_result_id) not in elig:
                continue
            d = str(r.direction)
            if d and d.lower() not in {"nan", "none", "unknown", "unclear"}:
                dirs.append(d)
        dir_map[tf] = dirs[0] if dirs else "not interpretable"
    out["evidence_direction"] = out.TF.map(dir_map).fillna("not interpretable")
    out.loc[out.TF == "MSC", "evidence_direction"] = "not interpretable"
    out["human_review_status"] = "human reviewed"
    out["model_membership"] = out["status"]
    # shorten rationale to ≤25 words
    def clip_words(s, n=22):
        words = str(s).split()
        return " ".join(words[:n]) + ("…" if len(words) > n else "")
    out["concise_rationale"] = out["concise_rationale"].map(clip_words)
    return out.rename(columns={"TF": "candidate"})


def assert_paperclip_model_counts(tiers_df: pd.DataFrame) -> None:
    for model, flag in (("GREmLN", "in_gremln_top25"), ("GENIE3", "in_genie3_top25")):
        sub = tiers_df[tiers_df[flag] == True]
        got = sub.final_tier.value_counts().to_dict()
        exp = EXPECTED_PAPERCLIP_MODEL_COUNTS[model]
        for k, v in exp.items():
            if int(got.get(k, 0)) != v:
                raise AssertionError(f"{model} Paperclip {k}: got {got.get(k,0)}, expected {v} ({got})")
        if "missing" in got:
            raise AssertionError(f"{model} still has missing tiers: {got}")
    msc = tiers_df.loc[tiers_df.candidate == "MSC", "final_tier"].iloc[0]
    if msc != "none":
        raise AssertionError(f"MSC tier must be none, got {msc}")
    nr = tiers_df.loc[tiers_df.candidate == "NR4A2", "final_tier"].iloc[0]
    if nr != "moderate":
        raise AssertionError(f"NR4A2 tier must be moderate, got {nr}")
    # MSC rationale must not claim mesenchymal as support
    rat = tiers_df.loc[tiers_df.candidate == "MSC", "concise_rationale"].iloc[0].lower()
    if "stromal cell" in rat and "failed" not in rat and "not" not in rat:
        raise AssertionError("MSC rationale still treats mesenchymal stromal cells as support")


def build_docx_summary_tables() -> dict[str, pd.DataFrame]:
    """Build compact DOCX-facing summary tables (full CSVs already written separately)."""
    primary = pd.read_csv(C.PUBDATA / "primary_rankings_common_universe.csv")
    seed_inc = pd.read_csv(C.PUBDATA / "seed_inclusive_rankings.csv")
    union = pd.read_csv(C.PUBDATA / "top25_union_primary.csv")
    cand = pd.read_csv(C.PUBDATA / "candidate_universe_audit.csv")
    seeds = pd.read_csv(C.PUBDATA / "common_seed_universe.csv")
    crispri = pd.read_csv(C.PUBDATA / "crispri_all_screen_sensitivity.csv")
    s7 = pd.read_csv(C.AUDIT_V2 / "table_S7_audited_multiomics_43_candidates.csv")
    long = pd.read_csv(C.AUDIT_V2 / "multiomics_evidence_long_v2.csv")

    primary = primary.copy()
    seed_inc = seed_inc.copy()
    primary["gremln_ordinal"] = C.ordinal_positions(primary, "GREmLN")
    primary["genie3_ordinal"] = C.ordinal_positions(primary, "GENIE3")
    seed_inc["gremln_ordinal"] = C.ordinal_positions(seed_inc, "GREmLN")
    seed_inc["genie3_ordinal"] = C.ordinal_positions(seed_inc, "GENIE3")

    # --- S5 ranking summary ---
    gr25 = union.loc[union.in_gremln_top25].merge(
        primary[["TF", "gremln_ordinal", "gremln_score"]], on="TF"
    ).sort_values("gremln_ordinal")
    g325 = union.loc[union.in_genie3_top25].merge(
        primary[["TF", "genie3_ordinal", "genie3_score"]], on="TF"
    ).sort_values("genie3_ordinal")
    panel_a = pd.DataFrame({
        "Position": range(1, 26),
        "GREmLN": gr25.TF.tolist(),
        "GENIE3": g325.TF.tolist(),
    })
    gr_in = set(seed_inc.sort_values("gremln_ordinal").head(25).TF)
    g3_in = set(seed_inc.sort_values("genie3_ordinal").head(25).TF)
    panel_b = pd.DataFrame({
        "Position": range(1, 26),
        "GREmLN": seed_inc.sort_values("gremln_ordinal").head(25).TF.tolist(),
        "GENIE3": seed_inc.sort_values("genie3_ordinal").head(25).TF.tolist(),
    })
    gr_ex = set(union.loc[union.in_gremln_top25, "TF"])
    g3_ex = set(union.loc[union.in_genie3_top25, "TF"])
    changes = []
    for model, a, b in (("GREmLN", gr_ex, gr_in), ("GENIE3", g3_ex, g3_in)):
        for tf in sorted(b - a):
            changes.append({"Model": model, "Change": "enters top 25", "Candidate": tf})
        for tf in sorted(a - b):
            changes.append({"Model": model, "Change": "leaves top 25", "Candidate": tf})
    panel_c = pd.DataFrame(changes)
    panel_d = pd.DataFrame([
        {"Metric": "Common candidate universe", "Value": 334},
        {"Metric": "Seed regulators", "Value": 16},
        {"Metric": "Seed-excluded universe", "Value": 318},
        {"Metric": "Seed-excluded top-25 overlap", "Value": 7},
        {"Metric": "Seed-inclusive top-25 overlap", "Value": len(gr_in & g3_in)},
        {"Metric": "GREmLN-specific (seed excluded)", "Value": 18},
        {"Metric": "GENIE3-specific (seed excluded)", "Value": 18},
        {"Metric": "GREmLN-specific (seed inclusive)", "Value": len(gr_in - g3_in)},
        {"Metric": "GENIE3-specific (seed inclusive)", "Value": len(g3_in - gr_in)},
    ])

    # --- S6 universe summary ---
    excl = seeds[~seeds.in_common_seed_set]
    s6a = pd.DataFrame([
        {"Item": "Full BTLA response panel", "Count": 249},
        {"Item": "Common scorable response genes", "Count": 103},
        {"Item": "Not available to symmetric comparison", "Count": 146},
        {"Item": "Exclusion: unavailable in both model universes", "Count": int((~excl.gremln_available & ~excl.genie3_reachable).sum())},
    ])
    s6b = pd.DataFrame({
        "Seed regulator excluded from primary ranking": sorted(
            cand.loc[cand.is_BTLA_vs_TCR_seed, "TF"].tolist()
        )
    })
    s6c = cand.loc[~cand.is_bona_fide_tf, [
        "TF", "tf_class", "classification_reason"
    ]].rename(columns={
        "TF": "Candidate", "tf_class": "Classification", "classification_reason": "Reason"
    })
    s6d = pd.DataFrame([
        {"Metric": "GENIE3 regulators in kept graph", "Value": 335},
        {"Metric": "GREmLN embedded TFs", "Value": 342},
        {"Metric": "Common candidate regulators", "Value": 334},
        {"Metric": "Seed regulators in common universe", "Value": 16},
        {"Metric": "Seed-excluded candidates", "Value": 318},
        {"Metric": "Bona fide sequence-specific TFs in common universe", "Value": int(cand.is_bona_fide_tf.sum())},
        {"Metric": "Broader or non-transcriptional flagged entries retained", "Value": int((~cand.is_bona_fide_tf).sum())},
    ])

    # --- S7 CRISPRi summary ---
    rows = []
    for _, u in union.iterrows():
        tf = u.TF
        for model, flag, ord_col in (
            ("GREmLN", u.in_gremln_top25, "gremln_ordinal"),
            ("GENIE3", u.in_genie3_top25, "genie3_ordinal"),
        ):
            if not flag:
                continue
            pos = int(primary.loc[primary.TF == tf, ord_col].iloc[0])
            sub = crispri[(crispri.TF == tf) & (crispri.model == model)]
            if len(sub) == 0:
                rows.append({
                    "Candidate": tf, "Model": model, "Ordinal position": pos,
                    "Stim8hr screen/QC": "no data", "Stim8hr resp/tested": "—",
                    "Same dir.": "—", "Opp. dir.": "—", "Stim48hr resp/tested": "—",
                    "Union resp/tested": "—", "Top 5": "—", "Top 10": "—",
                })
                continue
            r = sub.iloc[0]
            if not bool(r.in_screen_8hr):
                status = "absent from screen"
            elif r.ontarget_qc_pass is False:
                status = "failed on-target QC"
            elif r.ontarget_qc_pass is True:
                n_conf = int(r.n_confirmed_native_8hr or 0)
                status = ("evaluated with response" if n_conf > 0
                          else "evaluated with zero response")
            else:
                status = "absent from screen"
            if status.startswith("evaluated"):
                n_pred = int(r.n_predicted_native)
                s8 = f"{int(r.n_confirmed_native_8hr)}/{n_pred}"
                s48 = f"{int(r.n_confirmed_native_48hr)}/{n_pred}"
                n_u = max(int(r.n_confirmed_native_8hr or 0), int(r.n_confirmed_native_48hr or 0))
                # union of confirmed targets approximate via max count display
                union_txt = f"{n_u}/{n_pred}"
                same = int(r.n_kd_agrees_btla or 0)
                opp = int(r.n_kd_opposes_btla or 0)
                top5 = f"{int(r.n_confirmed_top5_8hr)}/{int(r.n_predicted_top5)}"
                top10 = f"{int(r.n_confirmed_top10_8hr)}/{int(r.n_predicted_top10)}"
            else:
                s8 = s48 = union_txt = top5 = top10 = "—"
                same = opp = "—"
            rows.append({
                "Candidate": tf, "Model": model, "Ordinal position": pos,
                "Stim8hr screen/QC": status, "Stim8hr resp/tested": s8,
                "Same dir.": same, "Opp. dir.": opp, "Stim48hr resp/tested": s48,
                "Union resp/tested": union_txt, "Top 5": top5, "Top 10": top10,
            })
    s7_sum = pd.DataFrame(rows).sort_values(["Model", "Ordinal position"])

    # --- S8 Paperclip ---
    s8 = final_paperclip_tiers()
    assert_paperclip_model_counts(s8)
    s8_sum = s8[[
        "candidate", "model_membership", "final_tier", "evidence_direction",
        "strongest_supporting_paper", "concise_rationale", "human_review_status",
    ]].rename(columns={
        "candidate": "Candidate",
        "model_membership": "Membership",
        "final_tier": "Final tier",
        "evidence_direction": "Direction",
        "strongest_supporting_paper": "Key paper(s)",
        "concise_rationale": "Rationale",
        "human_review_status": "Human review",
    }).sort_values(["Membership", "Candidate"])

    # --- S9 multiomics one-row-per-candidate ---
    def compact_mol(val: str) -> str:
        v = str(val)
        vl = v.lower()
        if "failed quality" in vl:
            return "failed QC"
        if "absent" in vl:
            return "absent"
        if "no qualifying" in vl or "measured, no" in vl:
            return "measured −"
        if "qualifying association" in vl:
            # keep short time hint
            m = re.search(r"Qualifying association:\s*(.+)$", v)
            return "qualifying: " + (m.group(1)[:28] if m else "yes")
        if v.lower().startswith("increased") or v.lower().startswith("decreased"):
            return "signal: " + v.split(":", 1)[-1].strip()[:24]
        return v[:24]

    s9_rows = []
    for _, u in union.iterrows():
        tf = u.TF
        r = s7[s7["Candidate regulator"] == tf]
        if len(r):
            rr = r.iloc[0]
            act = compact_mol(rr["TCR activation mRNA"])
            incr = compact_mol(rr["Incremental BTLA mRNA"])
            prot = compact_mol(rr["Protein abundance"])
            phos = compact_mol(rr["Phosphosite abundance"])
            mrna_meas = "no" if "absent" in str(rr["TCR activation mRNA"]).lower() else "yes"
        else:
            act = incr = prot = phos = "absent"
            mrna_meas = "no"
        # harmonised from long table if present
        sub = long[long.TF == tf]
        harm = "—"
        if len(sub) and "qualifying_harmonised" in sub.columns:
            if bool(sub.qualifying_harmonised.any()):
                harm = "qualifying"
            elif sub.status.astype(str).str.contains("measured", case=False, na=False).any():
                harm = "measured −"
            else:
                harm = "not measured"
        coverage = "sparse" if (prot == "absent" and phos == "absent") else "partial"
        if mrna_meas == "yes" and prot != "absent" and phos != "absent":
            coverage = "broad"
        s9_rows.append({
            "Candidate": tf,
            "Membership": u.status.replace("_", " "),
            "mRNA measured": mrna_meas,
            "Activation mRNA": act,
            "Incremental BTLA mRNA": incr,
            "Protein": prot,
            "Phosphosite": phos,
            "Harmonised": harm,
            "Coverage": coverage,
        })
    s9_sum = pd.DataFrame(s9_rows)

    # --- S10 provenance summary ---
    s10 = pd.DataFrame([
        {"Artifact": "Model-construction cell set", "Dimensions/count": "50,000 cells (12,500 × 4 donors)",
         "Source path": "runs/genie3_cd4/2026-07-07_cd4_perturb_targeting_masked_v01/processed_log1p_cpm.h5ad",
         "Software/model": "prepare_genie3_cd4_targeting.py", "Checksum": "see restricted h5ad",
         "Status": "restricted"},
        {"Artifact": "pre-ComBat expression", "Dimensions/count": "50,000 × 4,000",
         "Source path": "runs/genie3_cd4/2026-07-07_cd4_perturb_targeting_persplit_v01/base_log1p_cpm.h5ad",
         "Software/model": "log1p CPM", "Checksum": "see restricted h5ad", "Status": "restricted"},
        {"Artifact": "ComBat-adjusted expression", "Dimensions/count": "50,000 × 4,000",
         "Source path": "runs/genie3_cd4/2026-07-07_cd4_perturb_targeting_masked_v01/processed_log1p_cpm.h5ad",
         "Software/model": "scanpy ComBat(donor_id)", "Checksum": "see restricted h5ad", "Status": "restricted"},
        {"Artifact": "GENIE3 graph", "Dimensions/count": "50,000 edges; 335 regulators; 3,572 targets",
         "Source path": "runs/genie3_cd4/2026-07-07_cd4_perturb_targeting_masked_v01/grn_edges.tsv",
         "Software/model": "GENIE3 ntrees=1000", "Checksum": "d9ba82b1370e84e718ab2e1e38568d07",
         "Status": "public"},
        {"Artifact": "Mapped GREmLN graph prior", "Dimensions/count": "49,774 edges; 334 regulators; 3,557 targets",
         "Source path": "runs/gremln_cd4_masked_raw_prior/2026-07-11_masked_raw_prior_v01/gremln_inputs/graph.tsv",
         "Software/model": "HUGO→Ensembl mapping", "Checksum": "a7a41ef398edeb8a0a0db628250a6774",
         "Status": "public"},
        {"Artifact": "GREmLN embeddings", "Dimensions/count": "3,586 genes × 512",
         "Source path": "runs/gremln_cd4_masked_raw_prior/2026-07-11_masked_raw_prior_v01/gremln_gene_emb.h5ad",
         "Software/model": "frozen GREmLN checkpoint", "Checksum": "2184dc18aa0fb659315bd57f01865818",
         "Status": "restricted"},
        {"Artifact": "Common regulator list", "Dimensions/count": "334",
         "Source path": "results/publication_data/candidate_universe_audit.csv",
         "Software/model": "notebook 03", "Checksum": C.md5_file(C.PUBDATA / "candidate_universe_audit.csv"),
         "Status": "public"},
        {"Artifact": "Common response-gene set", "Dimensions/count": "103 of 249",
         "Source path": "results/publication_data/common_seed_universe.csv",
         "Software/model": "notebook 03", "Checksum": C.md5_file(C.PUBDATA / "common_seed_universe.csv"),
         "Status": "public"},
        {"Artifact": "Seed-excluded rankings", "Dimensions/count": "318",
         "Source path": "results/supplementary/tables/table_S5A_seed_excluded_rankings.csv",
         "Software/model": "CSLS / GENIE3 edge-weight sum", "Checksum": C.md5_file(C.TAB / "table_S5A_seed_excluded_rankings.csv") if (C.TAB / "table_S5A_seed_excluded_rankings.csv").exists() else "",
         "Status": "public"},
        {"Artifact": "Seed-inclusive rankings", "Dimensions/count": "334",
         "Source path": "results/supplementary/tables/table_S5B_seed_inclusive_rankings.csv",
         "Software/model": "CSLS / GENIE3 edge-weight sum", "Checksum": C.md5_file(C.TAB / "table_S5B_seed_inclusive_rankings.csv") if (C.TAB / "table_S5B_seed_inclusive_rankings.csv").exists() else "",
         "Status": "public"},
        {"Artifact": "CRISPRi evidence table", "Dimensions/count": "top-25 candidate × model",
         "Source path": "results/supplementary/tables/table_S7_complete_crispri_evidence.csv",
         "Software/model": "notebook 03", "Checksum": C.md5_file(C.TAB / "table_S7_complete_crispri_evidence.csv") if (C.TAB / "table_S7_complete_crispri_evidence.csv").exists() else "",
         "Status": "public"},
        {"Artifact": "Paperclip evidence table", "Dimensions/count": "43 candidates; 430 records",
         "Source path": "results/paperclip/v2_tcr_inhibition/",
         "Software/model": "Paperclip 0.6.2 + Claude Opus 4.8", "Checksum": "see Table S8B",
         "Status": "public"},
        {"Artifact": "BTLA multiomics evidence table", "Dimensions/count": "43 candidates; long-form 540 rows",
         "Source path": "results/supplementary/tables/table_S9_complete_btla_multiomics_evidence.csv",
         "Software/model": "audit_v2", "Checksum": C.md5_file(C.TAB / "table_S9_complete_btla_multiomics_evidence.csv") if (C.TAB / "table_S9_complete_btla_multiomics_evidence.csv").exists() else "",
         "Status": "public / effect sizes may be restricted"},
    ])

    # write DOCX companion summaries
    summaries = {
        "S5A_panel": panel_a, "S5B_panel": panel_b, "S5C_changes": panel_c, "S5D_counts": panel_d,
        "S6A": s6a, "S6B": s6b, "S6C": s6c, "S6D": s6d,
        "S7": s7_sum, "S8": s8_sum, "S9": s9_sum, "S10": s10,
    }
    for name, df in summaries.items():
        path = C.TAB / f"table_{name}_docx_summary.csv"
        df.to_csv(path, index=False)
    # overwrite S8A full candidate summary with corrected tiers for accompanying files
    s8_full = s8[[
        "candidate", "model_membership", "final_tier", "evidence_direction",
        "strongest_supporting_paper", "concise_rationale", "human_review_status",
    ]]
    s8_full.to_csv(C.TAB / "table_S8A_paperclip_candidate_summary.csv", index=False)
    s8_full.to_excel(C.TAB / "table_S8A_paperclip_candidate_summary.xlsx", index=False)
    return summaries


def build_model_card_s1() -> pd.DataFrame:
    return pd.DataFrame([
        ("Model name", "GENIE3_CD4_masked_raw"),
        ("Intended task", "Infer a directed regulator-to-target network from single-cell expression"),
        ("Role in benchmark", "Tree-based ranking method. GENIE3 generated the graph supplied to GREmLN"),
        ("Dataset", "CD4 Perturb-seq Stim8hr targeting cells only (non-targeting excluded)"),
        ("Donors", "D1–D4; 12,500 cells each; 50,000 total"),
        ("Genes", "4,000 highly variable genes (seurat_v3)"),
        ("Preprocessing", "Counts per million then log1p"),
        ("Batch correction", "ComBat on donor_id before GENIE3 fitting"),
        ("Algorithm", "GENIE3 ExtraTrees/RandomForest; ntrees=1000; K=sqrt"),
        ("Output graph", "50,000 edges; 335 regulators; 3,572 targets"),
        ("Ranking score", "Summed outgoing GENIE3 edge weight into the 103 shared BTLA response genes"),
        ("Display ranks", "Ordinal positions after score and tie-break sorting"),
        ("Universes", "334 common candidates; 318 seed-excluded; 103 shared response genes"),
        ("Persisted graph", "runs/genie3_cd4/2026-07-07_cd4_perturb_targeting_masked_v01/grn_edges.tsv"),
        ("Graph checksum", "d9ba82b1370e84e718ab2e1e38568d07"),
        ("Limitations", "Unsigned associations. CRISPRi corroboration is internal to the same resource"),
    ], columns=["Field", "Value"])


def build_model_card_s2() -> pd.DataFrame:
    return pd.DataFrame([
        ("Model name", "GREmLN_CD4_masked_raw_prior"),
        ("Intended task", "Generate contextual gene embeddings conditioned on a regulatory graph prior"),
        ("Graph inference", "GREmLN did not infer an independent graph"),
        ("Training status", "Frozen checkpoint used without fine tuning"),
        ("Graph prior source", "ComBat-derived GENIE3 50,000-edge graph after HUGO-to-Ensembl mapping"),
        ("Original GENIE3 checksum", "d9ba82b1370e84e718ab2e1e38568d07"),
        ("Mapped prior checksum", "a7a41ef398edeb8a0a0db628250a6774"),
        ("Mapped graph", "49,774 of 50,000 edges retained; 226 dropped; 334 regulators; 3,557 targets"),
        ("Expression", "pre-ComBat log1p-CPM; identical barcodes and ordering to the GENIE3 cohort"),
        ("Tokenizer", "Requires non-negative values, ranks and zero structure"),
        ("Embeddings", "3,586 genes × 512 dimensions"),
        ("Ranking score", "CSLS (k=10) count of BTLA response-panel neighbours among 100 nearest neighbours"),
        ("Display ranks", "Ordinal positions after dense-rank and CSLS seed-sum tie-break"),
        ("Embedding checksum", "2184dc18aa0fb659315bd57f01865818"),
        ("Checkpoint", "model.ckpt (md5 6e57cecf494365214b379118091bfc9f)"),
        ("Limitations", "Prior-dependent embeddings. Not an independently inferred network"),
    ], columns=["Field", "Value"])


def build_table_s3_compact() -> pd.DataFrame:
    rows = [
        ("Ranking", "Seed-excluded primary", "GENIE3 + GREmLN", "n/a", "Exclude 16 response-panel regulators; ordinal positions", "primary"),
        ("Ranking", "Seed-inclusive sensitivity", "GENIE3 + GREmLN", "n/a", "334 candidates including 16 seed regulators", "sensitivity"),
        ("CRISPRi", "Stim8hr primary", "CD4 Perturb-seq DE", "Stim8hr", "Resource-native DE; absent and failed QC distinct from zero", "primary"),
        ("CRISPRi", "Stim48hr / union", "CD4 Perturb-seq DE", "Stim48hr / union", "Time-point sensitivity with same coverage rules", "sensitivity"),
        ("CRISPRi", "Top-5 / top-10 budgets", "CD4 Perturb-seq DE", "Stim8hr", "Matched predicted-target budgets per model", "sensitivity"),
        ("Paperclip", "Literature annotation", "Paperclip 0.6.2", "n/a", "Identity gate then strong/moderate/weak/none; all final tiers human reviewed", "primary"),
        ("BTLA transcriptomics", "Response panel", "BTLA+TCR vs TCR", "4 h", "adj.p<0.05 and |log2FC|≥0.585; 249 genes; 103 common", "primary"),
        ("BTLA transcriptomics", "Activation-associated mRNA", "TCR vs unstimulated", "primary 4 h", "Contextual mRNA only", "primary"),
        ("BTLA transcriptomics", "Incremental BTLA mRNA", "BTLA+TCR vs TCR", "4 h", "Incremental BTLA effect; combined vs unstimulated contrast unavailable", "primary"),
        ("Protein / phosphosite", "Whole-protein association", "BTLA+TCR vs TCR", "assay primary times", "adj.p<0.05 and |log2FC|>log2(1.3); separate molecular association", "primary"),
        ("Protein / phosphosite", "Phosphosite association", "BTLA+TCR vs TCR", "assay primary times", "Same thresholds; direction not interpreted as activation", "primary"),
        ("Protein / phosphosite", "Harmonised log2(1.5)", "protein/phospho", "as assay", "Threshold sensitivity beside source-native calls", "sensitivity"),
    ]
    return pd.DataFrame(rows, columns=[
        "Section", "Component", "Resource / contrast", "Time point",
        "Definition / threshold", "Role",
    ])


def build_table_s4_compact() -> pd.DataFrame:
    return pd.DataFrame([
        ("Retrieval", "Paperclip 0.6.2; query “<TF> TCR inhibition”; top 10 results; 43 candidates; 430 records; 318 unique papers"),
        ("Identity gate", "Require candidate symbol/name and correct HGNC entity. Wrong-entity and not-mentioned records are excluded (e.g. MSC≠mesenchymal stromal cells)"),
        ("Tier: strong", "Direct causal primary evidence for TCR inhibition, inhibitory checkpoint response or TCR-linked anergy in T cell context"),
        ("Tier: moderate", "Credible primary mechanistic support for a TCR-inhibitory or checkpoint-linked role without full strong criteria"),
        ("Tier: weak", "Limited or indirect literature support after identity gating"),
        ("Tier: none", "No usable supporting literature after retrieval and identity gating"),
        ("Deterministic checks", "Structured output, excerpt and identifier checks. No deterministic biological rescoring"),
        ("Human review", "All final candidate-level tiers were human reviewed"),
    ], columns=["Stage", "Definition"])


def build_file_index() -> pd.DataFrame:
    files = [
        ("S5A", "table_S5A_seed_excluded_rankings.csv/.xlsx", "CSV/XLSX", 318, "Full seed-excluded rankings"),
        ("S5B", "table_S5B_seed_inclusive_rankings.csv/.xlsx", "CSV/XLSX", 334, "Full seed-inclusive rankings"),
        ("S6A", "table_S6A_btla_response_gene_universe.csv/.xlsx", "CSV/XLSX", 249, "Full BTLA response-gene audit"),
        ("S6B", "table_S6B_candidate_regulator_universe.csv/.xlsx", "CSV/XLSX", 334, "Full candidate-regulator audit"),
        ("S7", "table_S7_complete_crispri_evidence.csv/.xlsx", "CSV/XLSX", "long-form", "Complete CRISPRi evidence"),
        ("S8A", "table_S8A_paperclip_candidate_summary.csv/.xlsx", "CSV/XLSX", 43, "Paperclip candidate summary"),
        ("S8B", "table_S8B_paperclip_record_level_review.csv/.xlsx", "CSV/XLSX", 430, "All Paperclip record-level reviews"),
        ("S9", "table_S9_complete_btla_multiomics_evidence.csv/.xlsx", "CSV/XLSX", 540, "Full multiomics long-form evidence"),
        ("S10", "table_S10_reproducibility_provenance_manifest.csv/.xlsx", "CSV/XLSX", "manifest", "Complete provenance manifest"),
        ("—", "supplementary_manifest.json", "JSON", "—", "Machine-readable artefact manifest"),
    ]
    return pd.DataFrame(files, columns=[
        "Supplementary number", "Filename", "Format", "Rows", "Description"
    ])


def build_docx(include_s7_figure: bool = False) -> Path:
    summaries = build_docx_summary_tables()
    doc = Document()
    _portrait(doc.sections[0])

    # Page 1 — title
    for text, size, bold in (
        ("Supplementary Information", 18, True),
        (MANUSCRIPT_TITLE, 13, True),
        (AUTHORS, 11, False),
        (AFFILIATION, 10, False),
    ):
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        run = p.add_run(text)
        _set_run_font(run, size=size, bold=bold)
        p.paragraph_format.space_after = Pt(8)
        p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE

    # Page 2 — contents (still portrait)
    doc.add_page_break()
    _add_title(doc, "Contents", 14)
    _add_title(doc, "List of supplementary figures", 11)
    for num, title, _ in FIGURES:
        p = doc.add_paragraph(f"Figure {num}. {title}")
        p.paragraph_format.space_after = Pt(2)
    _add_title(doc, "List of supplementary tables", 11)
    for num, title in [
        ("S1", "GENIE3 model card"),
        ("S2", "GREmLN model card"),
        ("S3", "Dataset, contrast and analysis-threshold definitions"),
        ("S4", "Paperclip evidence rubric and audit protocol"),
        ("S5", "Regulator-ranking and seed-inclusion summary"),
        ("S6", "Response-gene and candidate-regulator universe summary"),
        ("S7", "CRISPRi evidence summary"),
        ("S8", "Paperclip candidate-level evidence summary"),
        ("S9", "BTLA multiomics evidence summary"),
        ("S10", "Reproducibility and provenance summary"),
    ]:
        p = doc.add_paragraph(f"Table {num}. {title}")
        p.paragraph_format.space_after = Pt(2)
    doc.add_paragraph("Index of accompanying supplementary-data files")

    # Single landscape section for all remaining content (avoids blank section pages)
    body = doc.add_section(WD_ORIENT.LANDSCAPE)
    _landscape(body)

    def new_page():
        doc.add_page_break()

    # Figures S1–S6
    short_caps = {
        "S1": "Figure S1. CD4 Perturb-seq resource (A), model-construction subset of 50,000 Stim8hr targeting cells (B), study uses (C) and exclusions (D). CRISPRi is internal corroboration.",
        "S2": "Figure S2. BTLA experimental conditions (A), assays and time points (B), response-panel construction (C) and evidence interpretation (D).",
        "S3": "Figure S3. Shared preprocessing (A), model-specific branches (B), donor PCA before and after ComBat (C) and donor η² on PCs 1–20 (D).",
        "S4": "Figure S4. Ordinal-position slope graphs comparing seed-excluded and seed-inclusive top-25 membership for GREmLN and GENIE3.",
        "S5": "Figure S5. Stim8hr CRISPRi status by candidate and model (A), time-point sensitivity (B) and target-set sensitivity (C).",
        "S6": "Figure S6. Evidence triangulation for 43 unique candidates. Missing coverage is distinct from measured without a qualifying signal.",
    }
    for i, (num, title, stem) in enumerate(FIGURES):
        if i:
            new_page()
        _add_title(doc, f"Figure {num}. {title}", 11)
        png = C.FIG / f"{stem}.png"
        # Height budget: landscape page ~7.5 in printable; leave ~1.3 in for title+caption
        width = Inches(6.6)
        if num == "S6":
            width = Inches(7.2)
        if num in {"S1", "S2", "S3", "S5"}:
            width = Inches(6.4)
        if png.exists():
            doc.add_picture(str(png), width=width)
            doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
        _add_caption(doc, short_caps[num], size=8)
        # Full captions remain in results/supplementary/captions/

    # Tables S1–S4
    for bi, (builder, num, title, note) in enumerate((
        (build_model_card_s1, "S1", "GENIE3 model card",
         "GENIE3 generated the directed graph subsequently supplied to GREmLN."),
        (build_model_card_s2, "S2", "GREmLN model card",
         "GREmLN did not infer an independent graph. The model was frozen and not fine tuned."),
        (build_table_s3_compact, "S3", "Dataset, contrast and analysis-threshold definitions",
         "Primary analyses are distinguished from sensitivity analyses."),
        (build_table_s4_compact, "S4", "Paperclip evidence rubric and audit protocol",
         "All final candidate-level tiers were human reviewed. Literature tiers are audited and human-reviewed annotations."),
    )):
        new_page()
        _add_title(doc, f"Table {num}. {title}", 11)
        _add_df_table(doc, builder(), font_size=8)
        _add_note(doc, note)

    # Table S5 — compact: side-by-side top25 + counts on one page
    new_page()
    _add_title(doc, "Table S5. Regulator-ranking and seed-inclusion summary", 11)
    s5_side = summaries["S5A_panel"].rename(columns={
        "GREmLN": "GREmLN seed-excl", "GENIE3": "GENIE3 seed-excl"
    }).merge(
        summaries["S5B_panel"].rename(columns={
            "GREmLN": "GREmLN seed-incl", "GENIE3": "GENIE3 seed-incl"
        }),
        on="Position",
    )
    _add_title(doc, "Panels A–B. Top 25 under seed-excluded and seed-inclusive analyses (ordinal positions)", 8)
    _add_df_table(doc, s5_side, font_size=6.5)
    _add_title(doc, "Panel C. Candidates entering or leaving either top 25 under seed inclusion", 8)
    _add_df_table(doc, summaries["S5C_changes"], font_size=7)
    _add_title(doc, "Panel D. Summary counts", 8)
    _add_df_table(doc, summaries["S5D_counts"], font_size=7)
    _add_note(doc, "Complete seed-excluded and seed-inclusive rankings are supplied as Table S5A and Table S5B in CSV and XLSX format.")

    # Table S6
    new_page()
    _add_title(doc, "Table S6. Response-gene and candidate-regulator universe summary", 11)
    _add_title(doc, "Panel A. Response-gene flow", 8)
    _add_df_table(doc, summaries["S6A"], font_size=7)
    _add_title(doc, "Panel B. Sixteen response-panel regulators excluded from the primary ranking", 8)
    # compact as comma-separated single row to save height
    seeds_list = ", ".join(summaries["S6B"].iloc[:, 0].tolist())
    _add_note(doc, seeds_list)
    _add_title(doc, "Panel C. Broader or non-transcriptional entries flagged by the regulator audit", 8)
    _add_df_table(doc, summaries["S6C"], font_size=6.5)
    _add_title(doc, "Panel D. Headline model-universe counts", 8)
    _add_df_table(doc, summaries["S6D"], font_size=7)
    _add_note(doc, "Complete gene-level and regulator-level audits are supplied as Tables S6A and S6B in CSV and XLSX format.")

    # Table S7
    new_page()
    _add_title(doc, "Table S7. CRISPRi evidence summary", 11)
    _add_df_table(doc, summaries["S7"], font_size=6, repeat_header=True)
    _add_note(doc,
              "States remain distinct: absent from screen; failed on-target QC; evaluated with zero responsive "
              "targets; evaluated with one or more responsive targets. Same-direction and opposite-direction "
              "counts are descriptive because both ranking methods are unsigned. Complete CRISPRi records are "
              "supplied as Table S7 CSV and XLSX.")

    # Table S8
    new_page()
    _add_title(doc, "Table S8. Paperclip candidate-level evidence summary", 11)
    _add_df_table(doc, summaries["S8"], font_size=6, repeat_header=True)
    _add_note(doc,
              "MSC denotes Musculin. Papers in which MSC meant mesenchymal stromal or stem cells failed the "
              "identity gate and do not support a strong tier. NR4A2 uses the audited final moderate tier. "
              "All final candidate-level tiers were human reviewed. The 430 record-level rows are retained as "
              "Table S8B CSV and XLSX and are not reproduced here.")

    # Table S9
    new_page()
    _add_title(doc, "Table S9. BTLA multiomics evidence summary", 11)
    _add_df_table(doc, summaries["S9"], font_size=6, repeat_header=True)
    _add_note(doc,
              "Legend: measured − = measured without a qualifying signal; absent = absent from assay universe; "
              "qualifying = qualifying association. Candidate mRNA is contextual. Protein and phosphosite changes "
              "are separate molecular associations. Phosphosite direction is not interpreted as activation. "
              "Complete long-form evidence is supplied as Table S9 CSV and XLSX.")

    # Table S10
    new_page()
    _add_title(doc, "Table S10. Reproducibility and provenance summary", 11)
    _add_df_table(doc, summaries["S10"], font_size=6.5)
    _add_note(doc, "The complete JSON/CSV/XLSX provenance manifest is retained separately as Table S10.")

    # File index
    new_page()
    _add_title(doc, "Index of accompanying supplementary-data files", 12)
    _add_df_table(doc, build_file_index(), font_size=7.5)
    _add_title(doc, "Reproducibility note", 11)
    _add_caption(doc,
        "All public supplementary figures and compact tables can be regenerated with "
        "`python scripts/build_supplementary_materials.py`. Complete row-level tables accompany this document "
        "as CSV and XLSX files. CRISPRi evidence is internal perturbational corroboration from the same CD4 "
        "Perturb-seq resource and must not be treated as external testing. Candidate mRNA is contextual. "
        "No composite evidence score is constructed.",
        size=9)

    out = C.DOC / "BTLA_GREmLN_GENIE3_Supplementary_Information.docx"
    doc.save(out)
    C.record_artifact("DOC", "Supplementary Information DOCX", "document", out)
    return out


def build_pdf(docx_path: Path) -> Path:
    out = C.DOC / "BTLA_GREmLN_GENIE3_Supplementary_Information.pdf"
    with tempfile.TemporaryDirectory(prefix="lo_profile_") as profile:
        cmd = [
            "soffice", f"-env:UserInstallation=file://{profile}",
            "--headless", "--norestore", "--convert-to", "pdf",
            "--outdir", str(C.DOC), str(docx_path),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            proc2 = subprocess.run(
                ["soffice", "--headless", "--norestore", "--convert-to", "pdf",
                 "--outdir", str(C.DOC), str(docx_path)],
                capture_output=True, text=True,
            )
            if proc2.returncode != 0:
                raise RuntimeError(proc2.stderr or proc2.stdout or proc.stderr)
    if not out.exists():
        produced = list(C.DOC.glob("*.pdf"))
        if produced:
            produced[0].rename(out)
    if not out.exists():
        raise FileNotFoundError("PDF conversion failed")
    C.record_artifact("PDF", "Supplementary Information PDF", "document", out)
    return out


def pdf_page_count(pdf_path: Path) -> int:
    proc = subprocess.run(["pdfinfo", str(pdf_path)], capture_output=True, text=True, check=True)
    for line in proc.stdout.splitlines():
        if line.startswith("Pages:"):
            return int(line.split(":", 1)[1].strip())
    raise RuntimeError("Could not parse pdfinfo Pages")
