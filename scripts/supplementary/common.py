"""Shared paths, constants, IO helpers and canonical assertions."""
from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
# Optional sibling development archive for authorised local regeneration only.
PARENT = Path(os.environ.get("BTLA_BENCH_PARENT", str(REPO.parent))).expanduser()
RUNS = Path(os.environ.get("BTLA_BENCH_RUNS", str(PARENT / "runs"))).expanduser()
SUPP = REPO / "results" / "supplementary"
FIG = SUPP / "figures"
TAB = SUPP / "tables"
CAP = SUPP / "captions"
DOC = SUPP / "documents"
MAN = SUPP / "manifests"

PUBDATA = REPO / "results" / "publication_data"
PAPERCLIP = REPO / "results" / "paperclip" / "v2_tcr_inhibition"
AUDIT_V2 = REPO / "results" / "multiomics" / "audit_v2"
MODEL_REG = REPO / "results" / "model_registry"

GENIE3_EDGES = RUNS / "genie3_cd4/2026-07-07_cd4_perturb_targeting_masked_v01/grn_edges.tsv"
GENIE3_COMBAT = RUNS / "genie3_cd4/2026-07-07_cd4_perturb_targeting_masked_v01/processed_log1p_cpm.h5ad"
GENIE3_BASE = RUNS / "genie3_cd4/2026-07-07_cd4_perturb_targeting_persplit_v01/base_log1p_cpm.h5ad"
GREMLN_RUN = RUNS / "gremln_cd4_masked_raw_prior/2026-07-11_masked_raw_prior_v01"
GREMLN_EXPR = GREMLN_RUN / "gremln_inputs" / "expr.h5ad"
GREMLN_GRAPH = GREMLN_RUN / "gremln_inputs" / "graph.tsv"
GREMLN_EMB = GREMLN_RUN / "gremln_gene_emb.h5ad"
GREMLN_DROPPED = GREMLN_RUN / "gremln_inputs" / "dropped_edges.csv"

EXPECTED = {
    "n_cells": 50_000,
    "cells_per_donor": 12_500,
    "genie3_edges": 50_000,
    "mapped_edges": 49_774,
    "dropped_edges": 226,
    "genie3_regulators": 335,
    "genie3_targets": 3_572,
    "mapped_regulators": 334,
    "mapped_targets": 3_557,
    "embedding_dim": 512,
    "embedded_genes": 3_586,
    "btla_panel": 249,
    "common_seeds": 103,
    "common_candidates": 334,
    "seed_regulators": 16,
    "seed_excluded": 318,
    "top25_overlap": 7,
    "unique_union": 43,
    "paperclip_rows": 430,
    "paperclip_papers": 318,
}

SHARED_TOP25 = ["CREM", "STAT1", "ZBTB32", "JUNB", "PRDM1", "IRF8", "PLAGL2"]

# Audited Paperclip display overrides (presentation)
PAPERCLIP_TIER_OVERRIDE = {
    "MSC": "none",       # Musculin; mesenchymal stromal-cell papers fail identity gate
    "NR4A2": "moderate", # audited final display tier (not missing)
}

FORBIDDEN_PHRASES = [
    "independent validation",
    "orthogonal validation",
    "held-out validation",
    "held out validation",
    "independent evidence stream",
    "model equivalence",
    "equivalent performance",
]

MANIFEST_ENTRIES: list[dict[str, Any]] = []


def ensure_dirs() -> None:
    for d in (SUPP, FIG, TAB, CAP, DOC, MAN):
        d.mkdir(parents=True, exist_ok=True)


def md5_file(path: Path, limit: int | None = None) -> str:
    h = hashlib.md5()
    size = path.stat().st_size
    if limit is not None and size > limit:
        return f"skipped_large_{size}"
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_caption(stem: str, text: str) -> Path:
    path = CAP / f"{stem}_caption.txt"
    path.write_text(text.strip() + "\n", encoding="utf-8")
    return path


def dataframe_to_markdown(df: pd.DataFrame) -> str:
    cols = [str(c) for c in df.columns]
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join(["---"] * len(cols)) + " |"]
    for _, row in df.iterrows():
        vals = []
        for c in df.columns:
            v = row[c]
            s = "" if pd.isna(v) else str(v).replace("|", "\\|").replace("\n", " ")
            vals.append(s)
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)


def save_table(df: pd.DataFrame, stem: str, caption: str, footnotes: str = "") -> dict[str, Path]:
    """Write CSV, XLSX, Markdown and caption for a supplementary table."""
    csv_p = TAB / f"{stem}.csv"
    xlsx_p = TAB / f"{stem}.xlsx"
    md_p = TAB / f"{stem}.md"
    df.to_csv(csv_p, index=False)
    df.to_excel(xlsx_p, index=False)
    title = caption.split("\n", 1)[0]
    body = caption
    md_lines = [f"# {title}", "", body, ""]
    if footnotes:
        md_lines += ["## Notes", "", footnotes, ""]
    # For very large tables, include a preview in markdown and point to CSV
    preview = df.head(50) if len(df) > 80 else df
    md_lines += [dataframe_to_markdown(preview), ""]
    if len(df) > 80:
        md_lines += [f"*Preview of {len(preview)} / {len(df)} rows. Full table: `{csv_p.name}`.*", ""]
    md_p.write_text("\n".join(md_lines), encoding="utf-8")
    cap_p = write_caption(stem, caption if not footnotes else f"{caption}\n\nNotes.\n{footnotes}")
    return {"csv": csv_p, "xlsx": xlsx_p, "md": md_p, "caption": cap_p}


def save_figure(fig, stem: str, caption: str, dpi: int = 600) -> dict[str, Path]:
    """Save SVG, PDF and PNG for a matplotlib figure."""
    import matplotlib.pyplot as plt

    out = {}
    for ext in ("svg", "pdf", "png"):
        path = FIG / f"{stem}.{ext}"
        kw = {"bbox_inches": "tight", "facecolor": "white"}
        if ext == "png":
            kw["dpi"] = dpi
        fig.savefig(path, format=ext, **kw)
        out[ext] = path
    plt.close(fig)
    out["caption"] = write_caption(stem, caption)
    return out


def record_artifact(
    number: str,
    title: str,
    artifact_type: str,
    path: Path,
    source_files: list[Path] | None = None,
    dimensions: str | None = None,
    seed: int | None = None,
    public: bool = True,
    script: str = "scripts/build_supplementary_materials.py",
) -> None:
    entry = {
        "supplementary_number": number,
        "title": title,
        "artifact_type": artifact_type,
        "output_path": str(path.relative_to(REPO)) if path.is_relative_to(REPO) else str(path),
        "output_checksum": md5_file(path) if path.exists() and path.stat().st_size < 200_000_000 else None,
        "source_files": [str(p) for p in (source_files or [])],
        "source_checksums": {
            str(p): md5_file(p, limit=50_000_000) if p.exists() else None
            for p in (source_files or [])
        },
        "generation_script": script,
        "generation_timestamp": datetime.now(timezone.utc).isoformat(),
        "dimensions_or_row_count": dimensions,
        "random_seed": seed,
        "public_or_restricted": "public" if public else "restricted",
    }
    MANIFEST_ENTRIES.append(entry)


def ordinal_positions(df: pd.DataFrame, model: str) -> pd.Series:
    """Assign unique ordinal positions (1..n) using manuscript tie-break rules."""
    work = df.copy()
    if model == "GREmLN":
        work = work.sort_values(
            ["gremln_dense_rank", "gremln_csls_seed_sum", "TF"],
            ascending=[True, False, True],
        )
    elif model == "GENIE3":
        work = work.sort_values(
            ["genie3_dense_rank", "genie3_score", "TF"],
            ascending=[True, False, True],
        )
    else:
        raise ValueError(model)
    pos = pd.Series(range(1, len(work) + 1), index=work.index, dtype=int)
    return pos.reindex(df.index)


def strip_seed_mark(name: str) -> str:
    return re.sub(r"[ˢ*†‡]+$", "", str(name)).strip()


def git_commit() -> str:
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=REPO, text=True
        ).strip()
    except Exception:
        return "unknown"


def package_versions() -> dict[str, str]:
    out = {}
    for pkg in ("pandas", "numpy", "matplotlib", "anndata", "openpyxl", "docx"):
        try:
            if pkg == "docx":
                import docx as m
                out["python-docx"] = getattr(m, "__version__", "unknown")
            else:
                m = __import__(pkg)
                out[pkg] = getattr(m, "__version__", "unknown")
        except Exception:
            out[pkg] = "missing"
    return out


def assert_canonical_counts() -> list[str]:
    """Return list of assertion messages; raise if any fail."""
    msgs: list[str] = []

    def check(name: str, got: int, exp: int) -> None:
        ok = got == exp
        msgs.append(f"{'PASS' if ok else 'FAIL'}: {name}={got} (expected {exp})")
        if not ok:
            raise AssertionError(msgs[-1])

    primary = pd.read_csv(PUBDATA / "primary_rankings_common_universe.csv")
    seed_inc = pd.read_csv(PUBDATA / "seed_inclusive_rankings.csv")
    union = pd.read_csv(PUBDATA / "top25_union_primary.csv")
    seeds = pd.read_csv(PUBDATA / "common_seed_universe.csv")
    cand = pd.read_csv(PUBDATA / "candidate_universe_audit.csv")
    judgements = pd.read_csv(PAPERCLIP / "paper_judgements.csv")
    edges = pd.read_csv(GENIE3_EDGES, sep="\t")
    g_graph = pd.read_csv(GREMLN_GRAPH, sep="\t")
    dropped = pd.read_csv(GREMLN_DROPPED)

    check("seed_excluded_universe", len(primary), EXPECTED["seed_excluded"])
    check("common_candidates", len(seed_inc), EXPECTED["common_candidates"])
    check("unique_candidate_union", len(union), EXPECTED["unique_union"])
    check("top25_overlap", int((union.status == "shared").sum()), EXPECTED["top25_overlap"])
    check("seed_regulators", int(cand["is_BTLA_vs_TCR_seed"].sum()), EXPECTED["seed_regulators"])
    check("btla_panel", len(seeds), EXPECTED["btla_panel"])
    check("common_seeds", int(seeds["in_common_seed_set"].sum()), EXPECTED["common_seeds"])
    check("paperclip_rows", len(judgements), EXPECTED["paperclip_rows"])
    check("paperclip_papers", judgements["paperclip_result_id"].nunique(), EXPECTED["paperclip_papers"])
    check("genie3_edges", len(edges), EXPECTED["genie3_edges"])
    check("mapped_edges", len(g_graph), EXPECTED["mapped_edges"])
    check("dropped_edges", len(dropped), EXPECTED["dropped_edges"])
    check("genie3_regulators", edges["regulator"].nunique(), EXPECTED["genie3_regulators"])
    check("genie3_targets", edges["target"].nunique(), EXPECTED["genie3_targets"])
    check("mapped_regulators", g_graph["regulator.values"].nunique(), EXPECTED["mapped_regulators"])
    check("mapped_targets", g_graph["target.values"].nunique(), EXPECTED["mapped_targets"])

    # embeddings
    import anndata as ad

    emb = ad.read_h5ad(GREMLN_EMB, backed="r")
    check("embedded_genes", emb.n_obs, EXPECTED["embedded_genes"])
    dim = emb.n_vars if emb.n_vars == EXPECTED["embedding_dim"] else emb.X.shape[1]
    check("embedding_dim", int(dim), EXPECTED["embedding_dim"])
    emb.file.close()

    combat = ad.read_h5ad(GENIE3_COMBAT, backed="r")
    check("targeting_model_construction_cells", combat.n_obs, EXPECTED["n_cells"])
    per_donor = combat.obs["donor_id"].astype(str).value_counts()
    for d, n in per_donor.items():
        check(f"cells_per_donor_{d}", int(n), EXPECTED["cells_per_donor"])
    combat.file.close()

    shared = sorted(union.loc[union.status == "shared", "TF"].tolist())
    if shared != sorted(SHARED_TOP25):
        raise AssertionError(f"shared top-25 mismatch: {shared}")
    msgs.append("PASS: shared top-25 identity")
    return msgs


def assert_no_forbidden_language(paths: list[Path]) -> list[str]:
    """Fail on forbidden affirmative claims. Explicit negations are allowed."""
    msgs = []
    claim_res = [
        (re.compile(r"\bindependent validation\b", re.I), True),
        (re.compile(r"\borthogonal validation\b", re.I), True),
        (re.compile(r"\bheld[-\s]out validation\b", re.I), True),
        (re.compile(r"\bindependent evidence stream\b", re.I), False),
        (re.compile(r"\bmodel equivalence\b|\bequivalent performance\b", re.I), False),
    ]
    for path in paths:
        if not path.exists() or path.suffix.lower() in {".png", ".pdf", ".xlsx", ".h5ad"}:
            continue
        try:
            text = path.read_text(encoding="utf-8", errors="ignore")
        except Exception:
            continue
        for pat, allow_negation in claim_res:
            for m in pat.finditer(text):
                if allow_negation:
                    prefix = text[max(0, m.start() - 24):m.start()].lower()
                    if re.search(r"\b(not|neither|never|no)\b[\w\s,]{0,20}$", prefix):
                        continue
                raise AssertionError(f"Forbidden phrase '{m.group(0)}' in {path}")
        msgs.append(f"PASS: language check {path.name}")
    return msgs


def write_manifest() -> Path:
    path = MAN / "supplementary_manifest.json"
    path.write_text(json.dumps(MANIFEST_ENTRIES, indent=2), encoding="utf-8")
    return path
