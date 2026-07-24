#!/usr/bin/env python3
"""Build the complete supplementary materials package for the BTLA GREmLN versus GENIE3 manuscript.

Usage (from repository root):
    python scripts/build_supplementary_materials.py

The DOCX is a compact publication-facing document (target 20–24 pages, hard maximum 30).
Complete row-level tables remain in accompanying CSV/XLSX files.
"""
from __future__ import annotations

import re
import sys
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from supplementary import common as C
from supplementary.figures import build_all_figures
from supplementary.tables import build_all_tables
from supplementary.document import (
    FIGURES, build_docx, build_pdf, pdf_page_count,
)


MAX_PAGES = 30
TARGET_PAGES_LO = 20
TARGET_PAGES_HI = 24


def _assert_outputs_exist() -> list[str]:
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
    docx = C.DOC / "BTLA_GREmLN_GENIE3_Supplementary_Information.docx"
    pdf = C.DOC / "BTLA_GREmLN_GENIE3_Supplementary_Information.pdf"
    for p in (docx, pdf):
        if not p.exists():
            raise AssertionError(f"Missing document: {p}")
        msgs.append(f"PASS: exists {p.name}")

    from docx import Document
    d = Document(str(docx))
    text = "\n".join(p.text for p in d.paragraphs)
    for num, title, _ in FIGURES:
        if f"Figure {num}" not in text:
            raise AssertionError(f"DOCX missing heading Figure {num}")
    for num in ("S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8", "S9", "S10"):
        if f"Table {num}" not in text:
            raise AssertionError(f"DOCX missing heading Table {num}")
    n_blips = sum(1 for rel in d.part.rels.values() if "image" in rel.reltype)
    if n_blips < 6:
        raise AssertionError(f"DOCX expected ≥6 embedded figures, found {n_blips}")
    msgs.append(f"PASS: DOCX embedded images={n_blips}")
    if len(d.tables) < 10:
        raise AssertionError(f"DOCX expected ≥10 native tables, found {len(d.tables)}")
    msgs.append(f"PASS: DOCX native tables={len(d.tables)}")

    # No truncated ellipsis in short model-card tables
    for p in d.paragraphs[:5]:
        pass
    for table in d.tables[:4]:
        for row in table.rows:
            for cell in row.cells:
                if "…" in cell.text and len(cell.text) < 8:
                    raise AssertionError(f"Suspicious truncated cell: {cell.text!r}")
    msgs.append("PASS: model-card cells inspected for truncation")
    return msgs


def _assert_language(paths: list[Path]) -> list[str]:
    msgs = []
    forbidden = [
        (re.compile(r"\bprovisional\b", re.I), False),
        (re.compile(r"\borthogonal validation\b", re.I), False),
        (re.compile(r"\bheld[-\s]out validation\b", re.I), True),
        (re.compile(r"\bindependent validation\b", re.I), True),
        (re.compile(r"neighbourhood enrichment", re.I), False),
    ]
    for path in paths:
        if not path.exists() or path.suffix.lower() in {".png", ".pdf", ".xlsx", ".h5ad", ".svg"}:
            continue
        try:
            text = path.read_text(encoding="utf-8", errors="ignore")
        except Exception:
            continue
        # Skip full long-form machine files for some checks except provisional
        for pat, allow_negation in forbidden:
            for m in pat.finditer(text):
                if allow_negation:
                    prefix = text[max(0, m.start() - 24):m.start()].lower()
                    if re.search(r"\b(not|neither|never|no)\b[\w\s,]{0,20}$", prefix):
                        continue
                # allow "held-out testing" negation phrases already handled
                raise AssertionError(f"Forbidden phrase '{m.group(0)}' in {path}")
        msgs.append(f"PASS: language check {path.name}")
    return msgs


def write_build_report(
    assertion_msgs: list[str],
    s7_audit: dict,
    page_count: int,
    errors: list[str] | None = None,
) -> Path:
    lines = [
        "# Supplementary materials build report",
        "",
        f"- Repository: `{C.REPO}`",
        f"- Commit: `{C.git_commit()}`",
        f"- Command: `python scripts/build_supplementary_materials.py`",
        f"- Final PDF page count: **{page_count}** (hard maximum {MAX_PAGES}; target {TARGET_PAGES_LO}–{TARGET_PAGES_HI})",
        f"- Conditional Figure S7 included: **{s7_audit.get('included')}**",
        f"- Conditional Figure S7 reason: {s7_audit.get('reason')}",
        "",
        "## Assertions",
        "",
    ]
    lines += [f"- {m}" for m in assertion_msgs]
    lines += [
        "",
        "## Document design",
        "",
        "- DOCX is publication-facing with compact summary tables.",
        "- Complete row-level data remain in accompanying CSV/XLSX files.",
        "",
        "## Restricted-source dependencies",
        "",
        "- Parent-repo expression matrices and embeddings are read-only inputs.",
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

    print("=== Building full machine-readable tables S1–S10 ===", flush=True)
    table_paths = build_all_tables(figure_paths, s7_audit)

    print("=== Assembling compact DOCX ===", flush=True)
    docx_path = build_docx(include_s7_figure=bool(s7_audit.get("included")))

    print("=== Converting PDF via LibreOffice ===", flush=True)
    pdf_path = build_pdf(docx_path)
    page_count = pdf_page_count(pdf_path)
    print(f"PDF: {pdf_path}  pages={page_count}", flush=True)
    assertion_msgs.append(f"PASS: PDF page count={page_count}")
    if page_count > MAX_PAGES:
        raise AssertionError(f"PDF page count {page_count} exceeds hard maximum {MAX_PAGES}")
    if page_count < TARGET_PAGES_LO or page_count > TARGET_PAGES_HI:
        assertion_msgs.append(
            f"WARN: page count {page_count} outside target {TARGET_PAGES_LO}–{TARGET_PAGES_HI}"
        )

    # Near-blank page check
    import tempfile
    from PIL import Image
    import numpy as np
    with tempfile.TemporaryDirectory() as td:
        subprocess = __import__("subprocess")
        subprocess.run(
            ["pdftoppm", "-png", "-r", "72", str(pdf_path), f"{td}/page"],
            check=True,
        )
        blank = []
        for p in sorted(Path(td).glob("page-*.png")):
            arr = np.asarray(Image.open(p).convert("L"))
            ink = float((arr < 250).mean())
            if ink < 0.008:
                blank.append(p.name)
        if blank:
            raise AssertionError(f"Near-blank PDF pages detected: {blank}")
        assertion_msgs.append("PASS: no near-blank PDF pages")

    print("=== Output existence and DOCX structure assertions ===", flush=True)
    assertion_msgs += _assert_outputs_exist()

    print("=== Language checks ===", flush=True)
    lang_paths = (
        list(C.CAP.glob("*.txt"))
        + list(C.TAB.glob("table_S1*.md"))
        + list(C.TAB.glob("table_S2*.md"))
        + list(C.TAB.glob("table_S3*.md"))
        + list(C.TAB.glob("table_S4*.md"))
        + list(C.TAB.glob("table_S8A*.md"))
        + [C.MAN / "supplementary_build_report.md"]
    )
    # Also scan DOCX plain text
    from docx import Document
    docx_text_path = C.MAN / "_docx_plaintext_scan.txt"
    d = Document(str(docx_path))
    docx_text_path.write_text("\n".join(p.text for p in d.paragraphs), encoding="utf-8")
    assertion_msgs += _assert_language(lang_paths + [docx_text_path])

    # CRISPRi absent/failed not converted to zero
    import pandas as pd
    s7 = pd.read_csv(C.TAB / "table_S7_complete_crispri_evidence.csv")
    bad = s7["reason_not_evaluated"].isin(["absent_from_screen", "failed_ontarget_qc"])
    if bad.any():
        vals = s7.loc[bad, "response_fraction"]
        if (vals.fillna(-1) == 0).any():
            raise AssertionError("Absent or failed-QC CRISPRi rows have response_fraction=0")
    assertion_msgs.append("PASS: CRISPRi absent/failed QC not converted to zero")

    # Paperclip MSC / NR4A2
    s8a = pd.read_csv(C.TAB / "table_S8A_paperclip_candidate_summary.csv")
    if s8a.loc[s8a.candidate == "MSC", "final_tier"].iloc[0] != "none":
        raise AssertionError("MSC final tier must be none")
    if s8a.loc[s8a.candidate == "NR4A2", "final_tier"].iloc[0] != "moderate":
        raise AssertionError("NR4A2 final tier must be moderate")
    assertion_msgs.append("PASS: MSC=none and NR4A2=moderate")

    manifest = C.write_manifest()
    report = write_build_report(assertion_msgs, s7_audit, page_count, errors)
    print(f"Manifest: {manifest}", flush=True)
    print(f"Report: {report}", flush=True)
    print(f"=== DONE ({page_count} pages) ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
