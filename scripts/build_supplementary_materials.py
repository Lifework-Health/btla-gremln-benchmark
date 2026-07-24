#!/usr/bin/env python3
"""Build the complete supplementary materials package for the BTLA GREmLN versus GENIE3 manuscript.

Usage (from repository root):
    python scripts/build_supplementary_materials.py

Regenerates figures S1–S6, tables S1–S10, captions, the submission DOCX/PDF,
manifests and automated consistency checks.
"""
from __future__ import annotations

import sys
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from supplementary import common as C
from supplementary.figures import build_all_figures
from supplementary.tables import build_all_tables
from supplementary.document import build_docx, build_pdf, FIGURES, TABLES


def _assert_outputs_exist(include_s7: bool) -> list[str]:
    msgs = []
    for num, title, stem in FIGURES:
        for ext in ("svg", "pdf", "png"):
            p = C.FIG / f"{stem}.{ext}"
            if not p.exists():
                raise AssertionError(f"Missing figure artefact: {p}")
            msgs.append(f"PASS: exists {p.name}")
        cap = C.CAP / f"{stem}_caption.txt"
        if not cap.exists():
            raise AssertionError(f"Missing caption: {cap}")
        msgs.append(f"PASS: caption {cap.name}")

    required_tables = [
        "table_S1_genie3_model_card",
        "table_S2_gremln_model_card",
        "table_S3_dataset_contrast_thresholds",
        "table_S4_paperclip_rubric_audit",
        "table_S5A_seed_excluded_rankings",
        "table_S5B_seed_inclusive_rankings",
        "table_S6A_btla_response_gene_universe",
        "table_S6B_candidate_regulator_universe",
        "table_S7_complete_crispri_evidence",
        "table_S8A_paperclip_candidate_summary",
        "table_S8B_paperclip_record_level_review",
        "table_S9_complete_btla_multiomics_evidence",
        "table_S10_reproducibility_provenance_manifest",
    ]
    for stem in required_tables:
        for ext in ("csv", "xlsx"):
            p = C.TAB / f"{stem}.{ext}"
            if not p.exists():
                raise AssertionError(f"Missing table artefact: {p}")
            msgs.append(f"PASS: exists {p.name}")
        cap = C.CAP / f"{stem}_caption.txt"
        if not cap.exists():
            raise AssertionError(f"Missing caption: {cap}")
        msgs.append(f"PASS: caption {cap.name}")

    docx = C.DOC / "BTLA_GREmLN_GENIE3_Supplementary_Information.docx"
    pdf = C.DOC / "BTLA_GREmLN_GENIE3_Supplementary_Information.pdf"
    for p in (docx, pdf):
        if not p.exists():
            raise AssertionError(f"Missing document: {p}")
        msgs.append(f"PASS: exists {p.name}")

    # DOCX heading presence
    from docx import Document
    d = Document(str(docx))
    text = "\n".join(p.text for p in d.paragraphs)
    for num, title, _ in FIGURES:
        key = f"Figure {num}"
        if key not in text:
            raise AssertionError(f"DOCX missing heading {key}")
        msgs.append(f"PASS: DOCX contains {key}")
    for num in ("S1", "S2", "S3", "S4", "S5A", "S7", "S8A", "S9", "S10"):
        key = f"Table {num}"
        if key not in text:
            raise AssertionError(f"DOCX missing heading {key}")
        msgs.append(f"PASS: DOCX contains {key}")
    # embedded images
    n_blips = sum(1 for rel in d.part.rels.values() if "image" in rel.reltype)
    if n_blips < 6:
        raise AssertionError(f"DOCX expected ≥6 embedded figures, found {n_blips}")
    msgs.append(f"PASS: DOCX embedded images={n_blips}")
    # native tables
    if len(d.tables) < 10:
        raise AssertionError(f"DOCX expected ≥10 native tables, found {len(d.tables)}")
    msgs.append(f"PASS: DOCX native tables={len(d.tables)}")

    if include_s7:
        msgs.append("INFO: conditional Figure S7 included")
    else:
        msgs.append("INFO: conditional Figure S7 omitted")
    return msgs


def write_build_report(
    assertion_msgs: list[str],
    s7_audit: dict,
    figure_paths: dict,
    table_paths: dict,
    errors: list[str] | None = None,
) -> Path:
    lines = [
        "# Supplementary materials build report",
        "",
        f"- Repository: `{C.REPO}`",
        f"- Commit: `{C.git_commit()}`",
        f"- Command: `python scripts/build_supplementary_materials.py`",
        f"- Conditional Figure S7 included: **{s7_audit.get('included')}**",
        f"- Conditional Figure S7 reason: {s7_audit.get('reason')}",
        "",
        "## Assertions",
        "",
    ]
    lines += [f"- {m}" for m in assertion_msgs]
    lines += ["", "## Figures created", ""]
    for k, v in figure_paths.items():
        if k == "S7_audit":
            continue
        lines.append(f"- Figure {k}: {', '.join(str(p.name) for p in v.values() if hasattr(p, 'name'))}")
    lines += ["", "## Tables created", ""]
    for k, v in table_paths.items():
        if isinstance(v, dict) and any(isinstance(x, dict) for x in v.values()):
            for stem, paths in v.items():
                lines.append(f"- {stem}")
        else:
            lines.append(f"- Table {k}")
    lines += [
        "",
        "## Restricted-source dependencies",
        "",
        "- Parent-repo expression matrices and embeddings are read-only inputs.",
        "- Multiomics effect sizes may be restricted depending on data-use terms. "
        "Public status flags are recorded in the manifest.",
        "",
        "## Unresolved issues",
        "",
    ]
    if errors:
        lines += [f"- {e}" for e in errors]
    else:
        lines.append("- None.")
    lines += [
        "",
        "## Output directories",
        "",
        f"- Figures: `{C.FIG.relative_to(C.REPO)}`",
        f"- Tables: `{C.TAB.relative_to(C.REPO)}`",
        f"- Captions: `{C.CAP.relative_to(C.REPO)}`",
        f"- Documents: `{C.DOC.relative_to(C.REPO)}`",
        f"- Manifests: `{C.MAN.relative_to(C.REPO)}`",
        "",
    ]
    path = C.MAN / "supplementary_build_report.md"
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def main() -> int:
    C.ensure_dirs()
    C.MANIFEST_ENTRIES.clear()
    errors: list[str] = []
    assertion_msgs: list[str] = []

    print("=== Canonical count assertions ===", flush=True)
    assertion_msgs += C.assert_canonical_counts()

    print("=== Building figures S1–S6 ===", flush=True)
    figure_paths = build_all_figures()
    s7_audit = figure_paths["S7_audit"]
    print(f"Conditional S7: included={s7_audit.get('included')} ({s7_audit.get('reason')})", flush=True)

    print("=== Building tables S1–S10 ===", flush=True)
    table_paths = build_all_tables(figure_paths, s7_audit)

    print("=== Assembling DOCX ===", flush=True)
    docx_path = build_docx(include_s7=bool(s7_audit.get("included")))

    print("=== Converting PDF via LibreOffice ===", flush=True)
    try:
        pdf_path = build_pdf(docx_path)
        print(f"PDF: {pdf_path}", flush=True)
    except Exception as e:
        errors.append(f"PDF conversion failed: {e}")
        traceback.print_exc()
        raise

    print("=== Output existence and DOCX structure assertions ===", flush=True)
    assertion_msgs += _assert_outputs_exist(include_s7=bool(s7_audit.get("included")))

    print("=== Language checks ===", flush=True)
    lang_paths = list(C.CAP.glob("*.txt")) + list(C.TAB.glob("*.md"))
    assertion_msgs += C.assert_no_forbidden_language(lang_paths)

    # CRISPRi absent/failed not converted to zero
    import pandas as pd
    s7 = pd.read_csv(C.TAB / "table_S7_complete_crispri_evidence.csv")
    bad = s7["reason_not_evaluated"].isin(["absent_from_screen", "failed_ontarget_qc"])
    if bad.any():
        vals = s7.loc[bad, "response_fraction"]
        if (vals.fillna(-1) == 0).any():
            raise AssertionError("Absent or failed-QC CRISPRi rows have response_fraction=0")
    assertion_msgs.append("PASS: CRISPRi absent/failed QC not converted to zero")

    manifest = C.write_manifest()
    report = write_build_report(assertion_msgs, s7_audit, figure_paths, table_paths, errors)
    print(f"Manifest: {manifest}", flush=True)
    print(f"Report: {report}", flush=True)
    print("=== DONE ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
