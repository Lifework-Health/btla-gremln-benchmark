"""Assemble the submission-ready supplementary DOCX and PDF."""
from __future__ import annotations

import subprocess
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor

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

TABLES = [
    ("S1", "GENIE3 model card", "table_S1_genie3_model_card"),
    ("S2", "GREmLN model card", "table_S2_gremln_model_card"),
    ("S3", "Dataset, contrast and analysis-threshold definitions",
     "table_S3_dataset_contrast_thresholds"),
    ("S4", "Paperclip evidence rubric and audit protocol",
     "table_S4_paperclip_rubric_audit"),
    ("S5A", "Full regulator rankings (seed excluded)",
     "table_S5A_seed_excluded_rankings"),
    ("S5B", "Full regulator rankings (seed inclusive)",
     "table_S5B_seed_inclusive_rankings"),
    ("S6A", "BTLA response-gene universe audit",
     "table_S6A_btla_response_gene_universe"),
    ("S6B", "Candidate-regulator universe audit",
     "table_S6B_candidate_regulator_universe"),
    ("S7", "Complete CRISPRi evidence",
     "table_S7_complete_crispri_evidence"),
    ("S8A", "Paperclip candidate-level summary",
     "table_S8A_paperclip_candidate_summary"),
    ("S8B", "Paperclip record-level review",
     "table_S8B_paperclip_record_level_review"),
    ("S9", "Complete BTLA multiomics evidence",
     "table_S9_complete_btla_multiomics_evidence"),
    ("S10", "Reproducibility and provenance manifest",
     "table_S10_reproducibility_provenance_manifest"),
]

WIDE_TABLES = {"S5A", "S5B", "S7", "S8B", "S9", "S10", "S3", "S6A", "S6B"}


def _set_run_font(run, size=11, bold=False, name="Times New Roman"):
    run.font.name = name
    run._element.rPr.rFonts.set(qn("w:eastAsia"), name)
    run.font.size = Pt(size)
    run.bold = bold


def _add_heading(doc: Document, text: str, level: int = 1):
    p = doc.add_heading(text, level=level)
    return p


def _set_landscape(section):
    section.orientation = WD_ORIENT.LANDSCAPE
    new_w, new_h = section.page_height, section.page_width
    section.page_width = new_w
    section.page_height = new_h
    section.left_margin = Cm(1.5)
    section.right_margin = Cm(1.5)
    section.top_margin = Cm(1.5)
    section.bottom_margin = Cm(1.5)


def _set_portrait(section):
    section.orientation = WD_ORIENT.PORTRAIT
    # ensure portrait dimensions
    if section.page_width > section.page_height:
        section.page_width, section.page_height = section.page_height, section.page_width
    section.left_margin = Cm(2.0)
    section.right_margin = Cm(2.0)
    section.top_margin = Cm(2.0)
    section.bottom_margin = Cm(2.0)


def _repeat_table_header(table):
    tbl = table._tbl
    tr = table.rows[0]._tr
    tr_pr = tr.get_or_add_trPr()
    tbl_header = OxmlElement("w:tblHeader")
    tbl_header.set(qn("w:val"), "true")
    tr_pr.append(tbl_header)


def _add_dataframe_table(doc: Document, df: pd.DataFrame, font_size: int = 8):
    # Limit extremely wide string columns for Word readability
    show = df.copy()
    for c in show.columns:
        show[c] = show[c].astype(str).str.slice(0, 120)
    table = doc.add_table(rows=1, cols=len(show.columns))
    table.style = "Table Grid"
    hdr = table.rows[0].cells
    for j, col in enumerate(show.columns):
        hdr[j].text = str(col)
        for p in hdr[j].paragraphs:
            for run in p.runs:
                _set_run_font(run, size=font_size, bold=True)
    for _, row in show.iterrows():
        cells = table.add_row().cells
        for j, col in enumerate(show.columns):
            cells[j].text = "" if row[col] in {"nan", "None", "<NA>"} else str(row[col])
            for p in cells[j].paragraphs:
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(0)
                p.paragraph_format.line_spacing = 1.0
                for run in p.runs:
                    _set_run_font(run, size=font_size)
    _repeat_table_header(table)
    return table


def build_docx(include_s7: bool = False) -> Path:
    doc = Document()
    section = doc.sections[0]
    _set_portrait(section)

    # Title page
    for text, size, bold in (
        ("Supplementary Information", 18, True),
        (MANUSCRIPT_TITLE, 14, True),
        (AUTHORS, 12, False),
        (AFFILIATION, 11, False),
    ):
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        run = p.add_run(text)
        _set_run_font(run, size=size, bold=bold)
        p.paragraph_format.space_after = Pt(8)
        p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE

    doc.add_page_break()
    _add_heading(doc, "Contents", 1)
    doc.add_paragraph("List of supplementary figures")
    for num, title, _ in FIGURES:
        doc.add_paragraph(f"Figure {num}. {title}", style="List Number")
    if include_s7:
        doc.add_paragraph("Figure S7. Graph-pruning sensitivity (conditional)", style="List Number")
    doc.add_paragraph("List of supplementary tables")
    for num, title, _ in TABLES:
        doc.add_paragraph(f"Table {num}. {title}", style="List Number")

    # Figures
    doc.add_page_break()
    _add_heading(doc, "Supplementary Figures", 1)
    for num, title, stem in FIGURES:
        doc.add_page_break()
        h = doc.add_paragraph()
        run = h.add_run(f"Figure {num}. {title}")
        _set_run_font(run, size=12, bold=True)
        h.paragraph_format.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE

        png = C.FIG / f"{stem}.png"
        if png.exists():
            # landscape-friendly width
            doc.add_picture(str(png), width=Inches(9.5))
            doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER

        cap_path = C.CAP / f"{stem}_caption.txt"
        if cap_path.exists():
            p = doc.add_paragraph(cap_path.read_text(encoding="utf-8").strip())
            p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE
            for run in p.runs:
                _set_run_font(run, size=10)

    # Tables
    doc.add_page_break()
    _add_heading(doc, "Supplementary Tables", 1)
    for num, title, stem in TABLES:
        # new section for wide tables
        if num in WIDE_TABLES:
            new_sec = doc.add_section(WD_ORIENT.LANDSCAPE)
            _set_landscape(new_sec)
        else:
            new_sec = doc.add_section()
            _set_portrait(new_sec)

        h = doc.add_paragraph()
        run = h.add_run(f"Table {num}. {title}")
        _set_run_font(run, size=12, bold=True)
        h.paragraph_format.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE

        cap_path = C.CAP / f"{stem}_caption.txt"
        if cap_path.exists():
            p = doc.add_paragraph(cap_path.read_text(encoding="utf-8").strip())
            p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE
            for run in p.runs:
                _set_run_font(run, size=10)

        csv_path = C.TAB / f"{stem}.csv"
        df = pd.read_csv(csv_path, dtype=str, keep_default_na=False)
        font_size = 7 if num in {"S5A", "S5B", "S7", "S8B", "S9", "S10"} else 8
        _add_dataframe_table(doc, df, font_size=font_size)

        note = doc.add_paragraph(
            f"Table {num} continued across pages where required. Machine-readable CSV and XLSX "
            f"files accompany this document."
        )
        for run in note.runs:
            _set_run_font(run, size=8)

    # Reproducibility note
    sec = doc.add_section()
    _set_portrait(sec)
    _add_heading(doc, "Reproducibility note", 1)
    note = (
        "All public supplementary figures and tables can be regenerated from the repository root with "
        "`python scripts/build_supplementary_materials.py`. Canonical counts and checksums are asserted "
        "during the build. CRISPRi evidence is internal perturbational corroboration from the same CD4 "
        "Perturb-seq resource used for model construction and must not be treated as external testing. Candidate "
        "mRNA is contextual. Whole-protein and phosphosite associations are separate molecular layers. "
        "No composite evidence score is constructed."
    )
    p = doc.add_paragraph(note)
    p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE
    for run in p.runs:
        _set_run_font(run, size=11)

    out = C.DOC / "BTLA_GREmLN_GENIE3_Supplementary_Information.docx"
    doc.save(out)
    C.record_artifact("DOC", "Supplementary Information DOCX", "document", out)
    return out


def build_pdf(docx_path: Path) -> Path:
    out = C.DOC / "BTLA_GREmLN_GENIE3_Supplementary_Information.pdf"
    import tempfile
    with tempfile.TemporaryDirectory(prefix="lo_profile_") as profile:
        cmd = [
            "soffice", f"-env:UserInstallation=file://{profile}",
            "--headless", "--norestore", "--convert-to", "pdf",
            "--outdir", str(C.DOC), str(docx_path),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            # retry without custom profile (some hosts reject file:// profiles)
            cmd2 = [
                "soffice", "--headless", "--norestore", "--convert-to", "pdf",
                "--outdir", str(C.DOC), str(docx_path),
            ]
            proc2 = subprocess.run(cmd2, capture_output=True, text=True)
            if proc2.returncode != 0:
                raise RuntimeError(
                    f"LibreOffice PDF conversion failed ({proc2.returncode}): "
                    f"{proc2.stderr or proc2.stdout or proc.stderr}"
                )
    if not out.exists():
        produced = list(C.DOC.glob("*.pdf"))
        if produced:
            produced[0].rename(out)
    if not out.exists():
        raise FileNotFoundError("PDF conversion failed")
    C.record_artifact("PDF", "Supplementary Information PDF", "document", out)
    return out
