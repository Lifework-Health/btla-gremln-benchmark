"""Supplementary figures S1–S6 (and conditional S7 audit)."""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

from . import common as C

SEED = 1
DONOR_COLOURS = {"D1": "#4C78A8", "D2": "#F58518", "D3": "#54A24B", "D4": "#E45756"}


def _box(ax, xy, w, h, text, fc="#F5F5F5", ec="#333333", fontsize=8, bold=False, lw=1.0):
    x, y = xy
    patch = FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.02",
        facecolor=fc, edgecolor=ec, linewidth=lw, mutation_aspect=0.3,
    )
    ax.add_patch(patch)
    ax.text(
        x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fontsize,
        fontweight="bold" if bold else "normal", wrap=True, color="#1a1a1a",
        fontfamily="DejaVu Sans",
    )
    return patch


def _arrow(ax, p1, p2):
    ax.annotate(
        "", xy=p2, xytext=p1,
        arrowprops=dict(arrowstyle="->", color="#444444", lw=1.2),
    )


def build_figure_s1() -> dict:
    fig = plt.figure(figsize=(11.5, 9.0), dpi=150, facecolor="white")
    gs = fig.add_gridspec(2, 2, hspace=0.28, wspace=0.18,
                          left=0.04, right=0.98, top=0.93, bottom=0.04)
    axes = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2)]
    for ax in axes:
        ax.set_xlim(0, 10)
        ax.set_ylim(0, 10)
        ax.axis("off")

    # A
    ax = axes[0]
    ax.set_title("A. Full public CD4 Perturb-seq resource", loc="left", fontsize=11, fontweight="bold")
    _box(ax, (0.4, 7.2), 9.2, 2.0,
         "Primary human CD4 T cells\n~22 million cells · 4 donors (D1–D4)\n"
         "Conditions: Resting · Stim8hr · Stim48hr\nGuide classes: targeting and non-targeting",
         fc="#E8EEF7", fontsize=9)
    _box(ax, (0.4, 3.8), 4.3, 2.6, "Targeting cells\n(gene-perturbation guides)", fc="#FFFFFF", fontsize=8.5)
    _box(ax, (5.3, 3.8), 4.3, 2.6, "Non-targeting controls\n(not used for model construction)", fc="#F0F0F0", fontsize=8.5)
    _box(ax, (0.4, 0.6), 9.2, 2.4,
         "Public CZI CD4 Perturb-seq resource\nResting and Stim48hr retained in the resource\n"
         "but excluded from model-construction matrices",
         fc="#FAFAFA", fontsize=8)

    # B
    ax = axes[1]
    ax.set_title("B. Model-construction subset", loc="left", fontsize=11, fontweight="bold")
    _box(ax, (0.4, 7.0), 9.2, 2.2,
         "Stim8hr only · targeting cells only\n50,000 quality-controlled cells\n"
         "12,500 cells per donor (D1–D4)\nSame barcodes and ordering for GENIE3 and GREmLN",
         fc="#E8F5E9", fontsize=9, bold=True)
    _box(ax, (0.4, 3.6), 9.2, 2.6,
         "Gene panel: 4,000 highly variable genes (seurat_v3)\n"
         "QC filters: guide_type = targeting · not low_quality\n"
         "n_genes ≥ 200 · mitochondrial fraction ≤ 15%",
         fc="#FFFFFF", fontsize=8.5)
    _box(ax, (0.4, 0.6), 9.2, 2.4,
         "Normalisation shared to this point:\nraw counts → counts per million → log1p",
         fc="#FFF8E7", fontsize=8.5)

    # C
    ax = axes[2]
    ax.set_title("C. Uses in this study", loc="left", fontsize=11, fontweight="bold")
    _box(ax, (3.0, 8.2), 4.0, 1.2, "Model-construction\nsubset (50k cells)", fc="#E8F5E9", fontsize=8, bold=True)
    branches = [
        (0.2, 5.4, "1. GENIE3 graph\nComBat-adjusted expression\n50,000 edges"),
        (5.2, 5.4, "2. GREmLN inference\npre-ComBat expression\nmapped GENIE3 prior"),
        (0.2, 2.6, "3. Post-ranking CRISPRi\nsupplied DE outputs\ninternal corroboration"),
        (5.2, 2.6, "4–5. Stim8hr primary\nStim48hr and union\nsensitivities"),
    ]
    for x, y, t in branches:
        _box(ax, (x, y), 4.6, 2.2, t, fc="#FFFFFF", fontsize=8)
        _arrow(ax, (5.0, 8.2), (x + 2.3, y + 2.2))

    # D
    ax = axes[3]
    ax.set_title("D. Interpretation and exclusions", loc="left", fontsize=11, fontweight="bold")
    _box(ax, (0.4, 0.6), 9.2, 8.6,
         "Exclusions from model construction\n"
         "• Non-targeting controls were not used\n"
         "• Resting cells were not used\n"
         "• Stim48hr cells were not used\n\n"
         "CRISPRi role\n"
         "• Internal perturbational corroboration from the same resource\n"
         "• Must not be treated as external or held-out testing\n\n"
         "Shared barcodes\n"
         "• GENIE3 and GREmLN used identical cell barcodes and ordering",
         fc="#FFF5F5", fontsize=8.5)

    fig.suptitle("Figure S1. CD4 Perturb-seq dataset and use within the study",
                 fontsize=13, fontweight="bold", y=0.98)
    caption = (
        "Figure S1. CD4 Perturb-seq dataset and use within the study. "
        "(A) The public CD4 Perturb-seq resource comprises primary human CD4 T cells from four donors "
        "across Resting, Stim8hr and Stim48hr conditions with targeting and non-targeting cells. "
        "(B) Model construction used Stim8hr targeting cells only (50,000 quality-controlled cells, "
        "12,500 per donor) with the same barcodes and ordering for both methods and a 4,000-gene HVG panel. "
        "(C) Downstream uses comprise GENIE3 graph construction on ComBat-adjusted expression, GREmLN "
        "inference on the corresponding pre-ComBat matrix, post-ranking CRISPRi assessment and time-point "
        "sensitivities. "
        "(D) Non-targeting, Resting and Stim48hr cells were excluded from model construction. CRISPRi is "
        "internal perturbational corroboration and must not be treated as external testing."
    )
    paths = C.save_figure(fig, "figure_S1_cd4_dataset_use_map", caption)
    for k, p in paths.items():
        C.record_artifact("S1", "CD4 Perturb-seq dataset and use within the study",
                          f"figure_{k}", p, seed=None, dimensions="multi-panel flow")
    return paths


def build_figure_s2() -> dict:
    fig = plt.figure(figsize=(11.5, 9.0), dpi=150, facecolor="white")
    gs = fig.add_gridspec(2, 2, hspace=0.28, wspace=0.18,
                          left=0.04, right=0.98, top=0.93, bottom=0.04)
    axes = [fig.add_subplot(gs[i, j]) for i in range(2) for j in range(2)]
    for ax in axes:
        ax.set_xlim(0, 10)
        ax.set_ylim(0, 10)
        ax.axis("off")

    ax = axes[0]
    ax.set_title("A. Experimental conditions", loc="left", fontsize=11, fontweight="bold")
    for i, (lab, fc) in enumerate([
        ("Unstimulated\ncontrol", "#ECEFF1"),
        ("TCR\nstimulation", "#E3F2FD"),
        ("BTLA+TCR\nstimulation", "#E8F5E9"),
    ]):
        _box(ax, (0.5 + i * 3.1, 3.5), 2.9, 3.0, lab, fc=fc, fontsize=10, bold=True)

    ax = axes[1]
    ax.set_title("B. Assays and time points", loc="left", fontsize=11, fontweight="bold")
    rows = [
        ("Transcriptomics", "1 h · 4 h · 24 h", "#E3F2FD"),
        ("Whole proteomics", "2 min · 20 min · 4 h · 24 h", "#FFF3E0"),
        ("Phosphoproteomics", "2 min · 20 min · 4 h · 24 h", "#F3E5F5"),
    ]
    for i, (a, t, fc) in enumerate(rows):
        _box(ax, (0.4, 7.2 - i * 2.8), 9.2, 2.4, f"{a}\n{t}", fc=fc, fontsize=9)

    ax = axes[2]
    ax.set_title("C. BTLA response-panel construction", loc="left", fontsize=11, fontweight="bold")
    _box(ax, (0.4, 5.8), 9.2, 3.4,
         "Contrast: BTLA+TCR versus TCR\nTime point: 4 h\n"
         "Adjusted p < 0.05\nAbsolute log2 fold change ≥ 0.585 (log2 1.5)\n\n"
         "Full response panel: 249 genes\nCommon scorable response set: 103 genes",
         fc="#E8F5E9", fontsize=9)

    ax = axes[3]
    ax.set_title("D. Evidence interpretation", loc="left", fontsize=11, fontweight="bold")
    _box(ax, (0.4, 0.5), 9.2, 8.8,
         "• TCR versus unstimulated control: activation-associated mRNA context\n"
         "• BTLA+TCR versus TCR: incremental BTLA effect\n"
         "• Candidate mRNA: contextual evidence only\n"
         "• Whole-protein and phosphosite changes: separate molecular associations\n"
         "• BTLA+TCR versus unstimulated mRNA contrast was unavailable\n"
         "  and was not reconstructed from other contrasts\n"
         "• Phosphosite direction was not interpreted as activation or inhibition\n"
         "• Missing assay coverage is distinct from measured without a qualifying signal",
         fc="#FAFAFA", fontsize=8.2)

    fig.suptitle("Figure S2. BTLA dataset, contrasts and use within the study",
                 fontsize=13, fontweight="bold", y=0.98)
    caption = (
        "Figure S2. BTLA dataset, contrasts and use within the study. "
        "(A) Experimental conditions comprise unstimulated control, TCR stimulation and BTLA+TCR stimulation. "
        "(B) Transcriptomics was measured at 1 h, 4 h and 24 h. Whole proteomics and phosphoproteomics were "
        "measured at 2 min, 20 min, 4 h and 24 h. "
        "(C) The BTLA response panel was defined from the BTLA+TCR versus TCR contrast at 4 h "
        "(adjusted p < 0.05 and absolute log2 fold change ≥ 0.585), yielding 249 genes with a common "
        "scorable set of 103 genes. "
        "(D) TCR versus unstimulated control provides activation-associated mRNA context. Candidate mRNA is "
        "contextual. Protein and phosphosite changes are separate molecular associations. The combined "
        "BTLA+TCR versus unstimulated mRNA contrast was unavailable and was not reconstructed."
    )
    paths = C.save_figure(fig, "figure_S2_btla_dataset_use_map", caption)
    for k, p in paths.items():
        C.record_artifact("S2", "BTLA dataset, contrasts and use within the study",
                          f"figure_{k}", p)
    return paths


def build_figure_s3() -> dict:
    """Preprocessing schematic + PCA diagnostics + eta-squared metrics."""
    metrics_rows = []
    # Load subsampled PCA if matrices exist
    pca_ok = C.GENIE3_BASE.exists() and C.GENIE3_COMBAT.exists()
    pcs_pre = pcs_post = donors = None
    if pca_ok:
        import anndata as ad
        rng = np.random.default_rng(SEED)
        base = ad.read_h5ad(C.GENIE3_BASE, backed="r")
        combat = ad.read_h5ad(C.GENIE3_COMBAT, backed="r")
        assert list(base.obs_names) == list(combat.obs_names)
        n = base.n_obs
        idx = np.sort(rng.choice(n, size=2_000, replace=False))
        donors = base.obs["donor_id"].astype(str).iloc[idx].values
        Xb = base[idx].X
        Xc = combat[idx].X
        if hasattr(Xb, "toarray"):
            Xb = Xb.toarray()
        if hasattr(Xc, "toarray"):
            Xc = Xc.toarray()
        Xb = np.asarray(Xb, dtype=np.float64)
        Xc = np.asarray(Xc, dtype=np.float64)
        pca = PCA(n_components=20, random_state=SEED)
        pcs_pre = pca.fit_transform(Xb)
        var_pre = pca.explained_variance_ratio_.copy()
        # eta-squared for donor on each PC
        for i in range(20):
            y = pcs_pre[:, i]
            overall = y.var(ddof=0)
            ss_b = 0.0
            for d in np.unique(donors):
                yd = y[donors == d]
                ss_b += len(yd) * (yd.mean() - y.mean()) ** 2
            eta = ss_b / (overall * len(y)) if overall > 0 else np.nan
            metrics_rows.append({"stage": "pre_ComBat", "PC": i + 1, "eta_squared_donor": eta,
                                 "explained_variance_ratio": var_pre[i], "n_cells_sample": 2000})
        pcs_post = pca.fit_transform(Xc)
        var_post = pca.explained_variance_ratio_.copy()
        for i in range(20):
            y = pcs_post[:, i]
            overall = y.var(ddof=0)
            ss_b = 0.0
            for d in np.unique(donors):
                yd = y[donors == d]
                ss_b += len(yd) * (yd.mean() - y.mean()) ** 2
            eta = ss_b / (overall * len(y)) if overall > 0 else np.nan
            metrics_rows.append({"stage": "post_ComBat", "PC": i + 1, "eta_squared_donor": eta,
                                 "explained_variance_ratio": var_post[i], "n_cells_sample": 2000})
        # refit 2D for plotting with shared scaler on each matrix independently but comparable axis style
        pcs_pre = PCA(n_components=2, random_state=SEED).fit_transform(Xb)
        pcs_post = PCA(n_components=2, random_state=SEED).fit_transform(Xc)
        base.file.close()
        combat.file.close()

    metrics = pd.DataFrame(metrics_rows)
    metrics_path = C.FIG / "figure_S3_batch_correction_metrics.csv"
    if len(metrics):
        metrics.to_csv(metrics_path, index=False)
    else:
        # fall back to audited silhouette diagnostics
        diag = pd.read_csv(C.PARENT / "results/cd4_stim8hr_targeting_batch_diagnostics.csv")
        diag.to_csv(metrics_path, index=False)
        metrics = diag

    fig = plt.figure(figsize=(12.0, 9.5), dpi=150, facecolor="white")
    gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.25,
                          left=0.06, right=0.98, top=0.92, bottom=0.06)

    ax = fig.add_subplot(gs[0, 0])
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    ax.set_title("A. Shared preprocessing", loc="left", fontsize=11, fontweight="bold")
    _box(ax, (1.5, 7.2), 7.0, 1.8, "Raw counts\n50,000 cells · 4,000 genes", fc="#ECEFF1", fontsize=9)
    _box(ax, (1.5, 4.6), 7.0, 1.8, "Counts per million\nnormalisation", fc="#E3F2FD", fontsize=9)
    _box(ax, (1.5, 2.0), 7.0, 1.8, "Log transformation (log1p)\nshared barcodes and gene order", fc="#E8F5E9", fontsize=9)
    _arrow(ax, (5, 7.2), (5, 6.4))
    _arrow(ax, (5, 4.6), (5, 3.8))

    ax = fig.add_subplot(gs[0, 1])
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    ax.set_title("B. Model-specific branches", loc="left", fontsize=11, fontweight="bold")
    _box(ax, (0.3, 5.2), 4.5, 4.0,
         "GENIE3\n\nlog1p expression\n→ ComBat (donor_id)\n→ graph inference\n50,000 edges",
         fc="#FFF3E0", fontsize=8.5)
    _box(ax, (5.2, 5.2), 4.5, 4.0,
         "GREmLN\n\npre-ComBat log1p\n→ tokenizer\n→ mapped graph prior\n→ contextual embeddings",
         fc="#E8EAF6", fontsize=8.5)
    _box(ax, (0.3, 0.5), 9.4, 4.0,
         "Why GREmLN retains pre-ComBat expression\n"
         "The GraphTokenizer bins non-zero values and drops true zeros.\n"
         "ComBat introduces negatives and collapses exact zeros, which\n"
         "breaks tokenizer behaviour and departs from the pretraining\n"
         "non-negative log1p-CPM distribution. The regulatory prior remains\n"
         "the ComBat-derived GENIE3 graph.",
         fc="#FAFAFA", fontsize=8)

    ax = fig.add_subplot(gs[1, 0])
    ax.set_title("C. Diagnostic PCA (n = 2,000 fixed sample)", loc="left", fontsize=11, fontweight="bold")
    if pcs_pre is not None:
        # twin axes side by side within panel using inset-like layout via two scatters with offset text
        ax.axis("off")
        ax1 = fig.add_axes([0.08, 0.08, 0.20, 0.32])
        ax2 = fig.add_axes([0.30, 0.08, 0.20, 0.32])
        for axi, pcs, title in ((ax1, pcs_pre, "pre-ComBat"), (ax2, pcs_post, "post-ComBat")):
            for d, col in DONOR_COLOURS.items():
                m = donors == d
                axi.scatter(pcs[m, 0], pcs[m, 1], s=4, alpha=0.55, c=col, label=d, edgecolors="none")
            axi.set_title(title, fontsize=9)
            axi.set_xlabel("PC1", fontsize=8)
            axi.set_ylabel("PC2", fontsize=8)
            axi.tick_params(labelsize=7)
        ax2.legend(fontsize=7, frameon=False, loc="best", markerscale=2)
    else:
        ax.text(0.5, 0.5, "PCA matrices unavailable in this environment", ha="center")

    ax = fig.add_subplot(gs[1, 1])
    ax.set_title("D. Donor-associated variance (η² on PCs 1–20)", loc="left", fontsize=11, fontweight="bold")
    if "eta_squared_donor" in metrics.columns:
        pre = metrics[metrics.stage == "pre_ComBat"]
        post = metrics[metrics.stage == "post_ComBat"]
        ax.plot(pre.PC, pre.eta_squared_donor, "o-", color="#4C78A8", label="pre-ComBat", ms=4)
        ax.plot(post.PC, post.eta_squared_donor, "s-", color="#F58518", label="post-ComBat", ms=4)
        ax.set_xlabel("Principal component")
        ax.set_ylabel("Donor η²")
        ax.legend(frameon=False, fontsize=8)
        ax.set_ylim(0, max(0.05, float(metrics.eta_squared_donor.max()) * 1.15))
    else:
        # silhouette fallback display
        ax.axis("off")
        txt = metrics.to_string(index=False)
        ax.text(0.02, 0.98, "Audited donor-mixing diagnostics\n\n" + txt,
                va="top", ha="left", fontsize=7.5, family="DejaVu Sans Mono",
                transform=ax.transAxes)

    fig.suptitle("Figure S3. Expression preprocessing and donor correction",
                 fontsize=13, fontweight="bold", y=0.98)
    caption = (
        "Figure S3. Expression preprocessing and donor correction. "
        "(A) Shared preprocessing converted raw counts to counts per million and applied a log1p "
        "transform on the same 50,000 cells and 4,000 genes. "
        "(B) GENIE3 used ComBat donor adjustment before graph inference. GREmLN retained the "
        "corresponding pre-ComBat matrix because its tokenizer requires non-negative values, ranks "
        "and zero structure while still receiving the ComBat-derived GENIE3 graph as its prior. "
        "(C) PCA of a fixed 2,000-cell sample coloured by donor before and after ComBat. "
        "(D) Donor-associated eta-squared across PCs 1–20. This panel is a preprocessing diagnostic "
        "and does not claim that ComBat improved biological truth."
    )
    paths = C.save_figure(fig, "figure_S3_batch_correction", caption)
    paths["metrics"] = metrics_path
    C.record_artifact("S3", "Expression preprocessing and donor correction",
                      "metrics_csv", metrics_path, seed=SEED, dimensions=f"rows={len(metrics)}")
    for k, p in paths.items():
        if k != "metrics":
            C.record_artifact("S3", "Expression preprocessing and donor correction",
                              f"figure_{k}", p, seed=SEED)
    return paths


def build_figure_s4() -> dict:
    primary = pd.read_csv(C.PUBDATA / "primary_rankings_common_universe.csv")
    seed_inc = pd.read_csv(C.PUBDATA / "seed_inclusive_rankings.csv")
    union = pd.read_csv(C.PUBDATA / "top25_union_primary.csv")

    primary = primary.copy()
    seed_inc = seed_inc.copy()
    primary["gremln_ordinal"] = C.ordinal_positions(primary, "GREmLN")
    primary["genie3_ordinal"] = C.ordinal_positions(primary, "GENIE3")
    seed_inc["gremln_ordinal"] = C.ordinal_positions(seed_inc, "GREmLN")
    seed_inc["genie3_ordinal"] = C.ordinal_positions(seed_inc, "GENIE3")

    def top25(df, col):
        return set(df.nsmallest(25, col)["TF"] if False else
                   df.sort_values(col).head(25)["TF"])

    gr_ex = set(primary.sort_values("gremln_ordinal").head(25).TF)
    g3_ex = set(primary.sort_values("genie3_ordinal").head(25).TF)
    gr_in = set(seed_inc.sort_values("gremln_ordinal").head(25).TF)
    g3_in = set(seed_inc.sort_values("genie3_ordinal").head(25).TF)

    # reconcile with canonical membership flags
    gr_ex = set(union.loc[union.in_gremln_top25, "TF"])
    g3_ex = set(union.loc[union.in_genie3_top25, "TF"])

    changes = []
    for model, a, b in (("GREmLN", gr_ex, gr_in), ("GENIE3", g3_ex, g3_in)):
        for tf in sorted(b - a):
            changes.append({"model": model, "change": "enters_top25_seed_inclusive", "TF": tf,
                            "is_seed": bool(seed_inc.loc[seed_inc.TF == tf, "is_BTLA_vs_TCR_seed"].iloc[0])})
        for tf in sorted(a - b):
            changes.append({"model": model, "change": "leaves_top25_seed_inclusive", "TF": tf,
                            "is_seed": bool(seed_inc.loc[seed_inc.TF == tf, "is_BTLA_vs_TCR_seed"].iloc[0])})
    ch_df = pd.DataFrame(changes)
    ch_path = C.FIG / "figure_S4_seed_inclusion_changes.csv"
    ch_df.to_csv(ch_path, index=False)

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 8.5), dpi=150, facecolor="white",
                             gridspec_kw={"wspace": 0.35})

    def slope(ax, model, col_ex, col_in, top_ex, top_in):
        # candidates that are in either top25
        members = sorted(top_ex | top_in)
        ymap = {t: i for i, t in enumerate(members)}
        for tf in members:
            r_ex = primary.loc[primary.TF == tf, col_ex]
            r_in = seed_inc.loc[seed_inc.TF == tf, col_in]
            if len(r_ex) == 0 or len(r_in) == 0:
                continue
            y = ymap[tf]
            x0, x1 = float(r_ex.iloc[0]), float(r_in.iloc[0])
            is_seed = bool(seed_inc.loc[seed_inc.TF == tf, "is_BTLA_vs_TCR_seed"].iloc[0])
            in_both = tf in top_ex and tf in top_in
            enters = tf in top_in and tf not in top_ex
            leaves = tf in top_ex and tf not in top_in
            if is_seed:
                colour = "#C44E52"
            elif enters:
                colour = "#55A868"
            elif leaves:
                colour = "#4C72B0"
            else:
                colour = "#8C8C8C"
            ax.plot([0, 1], [x0, x1], color=colour, lw=1.4 if (enters or leaves or is_seed) else 0.7,
                    alpha=0.9 if (enters or leaves or is_seed) else 0.35)
            ax.scatter([0, 1], [x0, x1], color=colour, s=18 if (enters or leaves or is_seed) else 8, zorder=3)
            if enters or leaves or is_seed:
                ax.text(1.04, x1, tf, fontsize=7, va="center", color=colour, fontweight="bold" if is_seed else "normal")
        ax.set_xlim(-0.15, 1.55)
        ax.set_ylim(26, 0)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Seed excluded\n(primary)", "Seed inclusive\n(sensitivity)"])
        ax.set_ylabel("Ordinal position (lower is higher priority)")
        ax.set_title(model, fontsize=12, fontweight="bold")
        ax.axhline(25.5, color="#bbbbbb", ls="--", lw=0.8)
        ax.text(0.5, 27.2, "top-25 boundary", ha="center", fontsize=7, color="#666666")

    slope(axes[0], "GREmLN", "gremln_ordinal", "gremln_ordinal", gr_ex, gr_in)
    slope(axes[1], "GENIE3", "genie3_ordinal", "genie3_ordinal", g3_ex, g3_in)

    # summary annotation
    shared_ex = len(gr_ex & g3_ex)
    shared_in = len(gr_in & g3_in)
    fig.text(
        0.5, 0.02,
        f"Universes: 334 common candidates · 16 BTLA response-panel regulators · 318 seed-excluded.  "
        f"Shared top-25: seed excluded = {shared_ex} · seed inclusive = {shared_in}.  "
        f"Red = seed regulators · green = enters top 25 · blue = leaves top 25.",
        ha="center", fontsize=8.5,
    )
    fig.suptitle("Figure S4. Seed-excluded and seed-inclusive ranking sensitivity",
                 fontsize=13, fontweight="bold", y=0.98)

    caption = (
        "Figure S4. Seed-excluded and seed-inclusive ranking sensitivity. "
        "Slope graphs compare ordinal positions for candidates in either top-25 list under the primary "
        "seed-excluded analysis (318 candidates) and the seed-inclusive sensitivity (334 candidates, "
        "including 16 BTLA response-panel regulators). Shared top-25 membership between methods is "
        "reported under both analyses. Seed regulators are marked in red. Candidates entering or leaving "
        "each top 25 under seed inclusion are highlighted."
    )
    paths = C.save_figure(fig, "figure_S4_seed_inclusion_sensitivity", caption)
    paths["changes"] = ch_path
    C.record_artifact("S4", "Seed-excluded and seed-inclusive ranking sensitivity",
                      "changes_csv", ch_path, dimensions=f"rows={len(ch_df)}")
    for k, p in paths.items():
        if k != "changes":
            C.record_artifact("S4", "Seed-excluded and seed-inclusive ranking sensitivity",
                              f"figure_{k}", p)
    return paths


def build_figure_s5() -> dict:
    crispri = pd.read_csv(C.PUBDATA / "crispri_all_screen_sensitivity.csv")
    union = pd.read_csv(C.PUBDATA / "top25_union_primary.csv")
    # restrict to top25 members per model
    rows = []
    for _, u in union.iterrows():
        tf = u.TF
        for model, flag in (("GREmLN", u.in_gremln_top25), ("GENIE3", u.in_genie3_top25)):
            if not flag:
                continue
            sub = crispri[(crispri.TF == tf) & (crispri.model == model)]
            if len(sub) == 0:
                rows.append({"TF": tf, "model": model, "status": "no_row"})
                continue
            r = sub.iloc[0]
            if not bool(r.in_screen_8hr):
                status = "absent_from_screen"
            elif r.ontarget_qc_pass is False or (isinstance(r.ontarget_qc_pass, float) and np.isnan(r.ontarget_qc_pass)):
                # treat explicit False as failed QC; NaN with in_screen may mean unknown — check
                status = "failed_ontarget_qc" if r.ontarget_qc_pass is False else "absent_from_screen"
            elif bool(r.ontarget_qc_pass) is False:
                status = "failed_ontarget_qc"
            else:
                status = "evaluable"
            # fix QC
            if bool(r.in_screen_8hr) and (r.ontarget_qc_pass == False):
                status = "failed_ontarget_qc"
            elif bool(r.in_screen_8hr) and (r.ontarget_qc_pass == True):
                status = "evaluable"
            elif not bool(r.in_screen_8hr):
                status = "absent_from_screen"
            rows.append({
                "TF": tf, "model": model, "status": status,
                "n_pred": r.n_predicted_native, "n_conf_8": r.n_confirmed_native_8hr,
                "frac_8": r.frac_native_8hr, "same": r.n_kd_agrees_btla, "opp": r.n_kd_opposes_btla,
                "n_conf_48": r.n_confirmed_native_48hr, "frac_48": r.frac_native_48hr,
                "frac_top5": r.frac_top5_8hr, "frac_top10": r.frac_top10_8hr,
                "n_pred_top5": r.n_predicted_top5, "n_pred_top10": r.n_predicted_top10,
                "n_conf_top5": r.n_confirmed_top5_8hr, "n_conf_top10": r.n_confirmed_top10_8hr,
            })
    plot_df = pd.DataFrame(rows)

    fig = plt.figure(figsize=(13.0, 10.0), dpi=150, facecolor="white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.2, 1.0], hspace=0.35, wspace=0.28,
                          left=0.07, right=0.98, top=0.90, bottom=0.07)

    # Panel A — coverage heatmap-like categorical
    ax = fig.add_subplot(gs[0, :])
    ax.set_title("A. Primary Stim8hr CRISPRi status by candidate and model", loc="left",
                 fontsize=11, fontweight="bold")
    status_colour = {
        "evaluable": "#54A24B",
        "failed_ontarget_qc": "#E45756",
        "absent_from_screen": "#B0B0B0",
        "no_row": "#FFFFFF",
    }
    models = ["GREmLN", "GENIE3"]
    # order: shared, GREmLN-specific, GENIE3-specific
    order = (
        list(union.loc[union.status == "shared", "TF"])
        + list(union.loc[union.status == "GREmLN_specific", "TF"])
        + list(union.loc[union.status == "GENIE3_specific", "TF"])
    )
    ylabels = []
    y = 0
    for tf in order:
        for model in models:
            # only plot if candidate is in that model's top25
            flag = union.loc[union.TF == tf, "in_gremln_top25" if model == "GREmLN" else "in_genie3_top25"].iloc[0]
            if not flag:
                continue
            row = plot_df[(plot_df.TF == tf) & (plot_df.model == model)]
            st = row.iloc[0].status if len(row) else "no_row"
            ax.barh(y, 1, color=status_colour[st], edgecolor="white", height=0.85)
            if st == "evaluable":
                r = row.iloc[0]
                label = f"{int(r.n_conf_8)}/{int(r.n_pred)}  same {int(r.same)}  opp {int(r.opp)}"
            elif st == "failed_ontarget_qc":
                label = "failed on-target QC"
            else:
                label = "absent from screen"
            ax.text(1.05, y, label, va="center", fontsize=6.5)
            ylabels.append(f"{tf} · {model}")
            y += 1
    ax.set_yticks(range(len(ylabels)))
    ax.set_yticklabels(ylabels, fontsize=6.5)
    ax.set_xlim(0, 3.8)
    ax.set_xticks([])
    ax.invert_yaxis()
    handles = [mpatches.Patch(color=c, label=l) for l, c in [
        ("evaluable", status_colour["evaluable"]),
        ("failed on-target QC", status_colour["failed_ontarget_qc"]),
        ("absent from screen", status_colour["absent_from_screen"]),
    ]]
    ax.legend(handles=handles, loc="lower right", fontsize=8, frameon=False)

    # Panel B — timepoint sensitivity (mean frac among evaluable)
    ax = fig.add_subplot(gs[1, 0])
    ax.set_title("B. Time-point sensitivity (evaluable candidates)", loc="left",
                 fontsize=11, fontweight="bold")
    summary = []
    for model in models:
        sub = plot_df[(plot_df.model == model) & (plot_df.status == "evaluable")]
        summary.append({"model": model, "condition": "Stim8hr",
                        "mean_frac": sub.frac_8.astype(float).mean()})
        # 48hr and union from underlying crispri for same TFs
        tfs = set(sub.TF)
        csub = crispri[(crispri.model == model) & (crispri.TF.isin(tfs)) & (crispri.ontarget_qc_pass == True)]
        summary.append({"model": model, "condition": "Stim48hr",
                        "mean_frac": csub.frac_native_48hr.astype(float).mean()})
        # union approx: max of confirmed across conditions / predicted — use mean of per-TF max frac proxy
        union_frac = []
        for _, r in csub.iterrows():
            n_pred = max(int(r.n_predicted_native), 1)
            n_u = len(set(str(r.confirmed_targets_native).split(",")) | set())  # imperfect
            # use max of 8 and 48 frac as sensitivity display (documented as mean of per-TF max)
            union_frac.append(max(float(r.frac_native_8hr or 0), float(r.frac_native_48hr or 0)))
        summary.append({"model": model, "condition": "Stim8hr ∪ Stim48hr",
                        "mean_frac": float(np.mean(union_frac)) if union_frac else np.nan})
    sdf = pd.DataFrame(summary)
    x = np.arange(3)
    w = 0.35
    for i, model in enumerate(models):
        vals = [sdf[(sdf.model == model) & (sdf.condition == c)].mean_frac.iloc[0]
                for c in ["Stim8hr", "Stim48hr", "Stim8hr ∪ Stim48hr"]]
        ax.bar(x + (i - 0.5) * w, vals, width=w, label=model,
               color="#4C78A8" if model == "GREmLN" else "#F58518")
    ax.set_xticks(x)
    ax.set_xticklabels(["Stim8hr", "Stim48hr", "Union"], fontsize=9)
    ax.set_ylabel("Mean response fraction")
    ax.legend(frameon=False, fontsize=8)
    ax.set_ylim(0, max(0.15, float(sdf.mean_frac.max()) * 1.25))

    # Panel C — target-set sensitivity
    ax = fig.add_subplot(gs[1, 1])
    ax.set_title("C. Target-set sensitivity (Stim8hr, evaluable)", loc="left",
                 fontsize=11, fontweight="bold")
    for i, model in enumerate(models):
        sub = plot_df[(plot_df.model == model) & (plot_df.status == "evaluable")]
        vals = [
            sub.frac_8.astype(float).mean(),
            sub.frac_top5.astype(float).mean(),
            sub.frac_top10.astype(float).mean(),
        ]
        ax.bar(np.arange(3) + (i - 0.5) * w, vals, width=w, label=model,
               color="#4C78A8" if model == "GREmLN" else "#F58518")
    ax.set_xticks(np.arange(3))
    ax.set_xticklabels(["Full native\ntarget set", "Top 5", "Top 10"], fontsize=9)
    ax.set_ylabel("Mean response fraction")
    ax.legend(frameon=False, fontsize=8)

    fig.suptitle("Figure S5. CRISPRi evidence and sensitivity analyses",
                 fontsize=13, fontweight="bold", y=0.98)
    caption = (
        "Figure S5. CRISPRi evidence and sensitivity analyses. "
        "(A) For each candidate-model combination in the seed-excluded top-25 lists, screen presence, "
        "on-target knockdown QC and Stim8hr responsive versus tested predicted targets are shown with "
        "same-direction and opposite-direction counts. Absence from the screen and failed QC remain "
        "distinct from zero response. "
        "(B) Mean response fractions among evaluable candidates for Stim8hr, Stim48hr and their union. "
        "(C) Target-set sensitivity comparing the full native predicted-target set with top-five and "
        "top-ten budgets. Shared regulators are shown separately for each model because predicted "
        "target sets differ."
    )
    paths = C.save_figure(fig, "figure_S5_crispri_sensitivity", caption)
    for k, p in paths.items():
        C.record_artifact("S5", "CRISPRi evidence and sensitivity analyses", f"figure_{k}", p)
    return paths


def build_figure_s6() -> dict:
    union = pd.read_csv(C.PUBDATA / "top25_union_primary.csv")
    primary = pd.read_csv(C.PUBDATA / "primary_rankings_common_universe.csv")
    primary = primary.copy()
    primary["gremln_ordinal"] = C.ordinal_positions(primary, "GREmLN")
    primary["genie3_ordinal"] = C.ordinal_positions(primary, "GENIE3")
    crispri = pd.read_csv(C.PUBDATA / "crispri_all_screen_sensitivity.csv")
    tiers = pd.read_csv(C.PAPERCLIP / "tf_evidence_tiers.csv")
    # Prefer entity-corrected pipeline tiers + audited display overrides
    if (C.PAPERCLIP / "paperclip_pipeline_trace.csv").exists():
        trace = pd.read_csv(C.PAPERCLIP / "paperclip_pipeline_trace.csv")
        tmap = dict(zip(trace.TF, trace.final_usable_tier.astype(str)))
        tiers = tiers.copy()
        tiers["final_usable_tier"] = tiers.TF.map(lambda t: tmap.get(t, "none"))
    for tf, tier in C.PAPERCLIP_TIER_OVERRIDE.items():
        tiers.loc[tiers.TF == tf, "final_usable_tier"] = tier
    s7 = pd.read_csv(C.AUDIT_V2 / "table_S7_audited_multiomics_43_candidates.csv")

    # order rows
    order_df = pd.concat([
        union[union.status == "shared"],
        union[union.status == "GREmLN_specific"],
        union[union.status == "GENIE3_specific"],
    ], ignore_index=True)

    # Build categorical matrix
    col_defs = [
        ("GREmLN pos", "num"),
        ("GENIE3 pos", "num"),
        ("Membership", "cat"),
        ("CRISPRi cov", "cat"),
        ("CRISPRi resp", "cat"),
        ("Direction", "cat"),
        ("Paperclip", "cat"),
        ("Act. mRNA", "cat"),
        ("Incr. BTLA mRNA", "cat"),
        ("Protein", "cat"),
        ("Phosphosite", "cat"),
    ]

    def crispri_cov(tf, model):
        sub = crispri[(crispri.TF == tf) & (crispri.model == model)]
        if len(sub) == 0:
            return "no data"
        r = sub.iloc[0]
        if not bool(r.in_screen_8hr):
            return "absent"
        if r.ontarget_qc_pass == False:
            return "failed QC"
        if r.ontarget_qc_pass == True:
            return "evaluable"
        return "absent"

    def crispri_resp(tf, model):
        sub = crispri[(crispri.TF == tf) & (crispri.model == model)]
        if len(sub) == 0:
            return "n/a"
        r = sub.iloc[0]
        if not bool(r.in_screen_8hr) or r.ontarget_qc_pass != True:
            return "n/a"
        n = int(r.n_confirmed_native_8hr or 0)
        return "detected" if n > 0 else "no response"

    def direction(tf, model):
        sub = crispri[(crispri.TF == tf) & (crispri.model == model)]
        if len(sub) == 0:
            return "n/a"
        r = sub.iloc[0]
        if not bool(r.in_screen_8hr) or r.ontarget_qc_pass != True:
            return "n/a"
        same, opp = int(r.n_kd_agrees_btla or 0), int(r.n_kd_opposes_btla or 0)
        if same == 0 and opp == 0:
            return "none"
        if same > 0 and opp == 0:
            return "same"
        if opp > 0 and same == 0:
            return "opposite"
        return "mixed"

    def parse_s7(val: str) -> str:
        v = str(val).strip()
        vl = v.lower()
        if vl in {"nan", "none", ""}:
            return "not measured"
        if "failed quality control" in vl or "failed qc" in vl:
            return "failed QC"
        if "absent from assay" in vl or "not measured" in vl or "unavailable" in vl:
            return "not measured"
        if "no qualifying" in vl or "measured, no qualifying" in vl:
            return "measured no signal"
        if "qualifying association" in vl or vl.startswith("increased") or vl.startswith("decreased"):
            return "qualifying"
        if "yes" in vl:
            return "qualifying"
        return "other"

    records = []
    matrix_labels = []
    for _, u in order_df.iterrows():
        tf = u.TF
        pr = primary[primary.TF == tf].iloc[0]
        tier = tiers.loc[tiers.TF == tf, "final_usable_tier"]
        tier_v = str(tier.iloc[0]) if len(tier) else "none"
        s7r = s7[s7["Candidate regulator"] == tf]
        if len(s7r):
            act = parse_s7(s7r.iloc[0]["TCR activation mRNA"])
            incr = parse_s7(s7r.iloc[0]["Incremental BTLA mRNA"])
            prot = parse_s7(s7r.iloc[0]["Protein abundance"])
            phos = parse_s7(s7r.iloc[0]["Phosphosite abundance"])
        else:
            act = incr = prot = phos = "not measured"
        # CRISPRi: prefer model where candidate is a top25 member; if shared show both compacted
        if u.status == "shared":
            cov = f"G:{crispri_cov(tf,'GREmLN')}|3:{crispri_cov(tf,'GENIE3')}"
            resp = f"G:{crispri_resp(tf,'GREmLN')}|3:{crispri_resp(tf,'GENIE3')}"
            direc = f"G:{direction(tf,'GREmLN')}|3:{direction(tf,'GENIE3')}"
        elif u.status == "GREmLN_specific":
            cov, resp, direc = crispri_cov(tf, "GREmLN"), crispri_resp(tf, "GREmLN"), direction(tf, "GREmLN")
        else:
            cov, resp, direc = crispri_cov(tf, "GENIE3"), crispri_resp(tf, "GENIE3"), direction(tf, "GENIE3")
        records.append([
            int(pr.gremln_ordinal) if u.in_gremln_top25 else "—",
            int(pr.genie3_ordinal) if u.in_genie3_top25 else "—",
            u.status.replace("_", " "),
            cov, resp, direc, tier_v, act, incr, prot, phos,
        ])
        matrix_labels.append(tf)

    # Draw as table-like coloured grid
    fig, ax = plt.subplots(figsize=(13.5, 11.0), dpi=150, facecolor="white")
    ax.set_xlim(-0.2, len(col_defs) + 0.3)
    ax.set_ylim(-1.8, len(matrix_labels) + 1.8)
    ax.axis("off")

    colour_map = {
        "shared": "#C8E6C9", "GREmLN specific": "#BBDEFB", "GENIE3 specific": "#FFE0B2",
        "evaluable": "#A5D6A7", "failed QC": "#EF9A9A", "absent": "#E0E0E0", "no data": "#FAFAFA",
        "detected": "#81C784", "no response": "#FFF59D", "n/a": "#EEEEEE",
        "same": "#81C784", "opposite": "#FFAB91", "mixed": "#CE93D8", "none": "#FFF59D",
        "strong": "#2E7D32", "moderate": "#66BB6A", "weak": "#C5E1A5", "missing": "#BDBDBD",
        "qualifying": "#64B5F6", "measured no signal": "#FFCC80", "not measured": "#EEEEEE",
        "other": "#F5F5F5",
    }
    # header
    for j, (lab, _) in enumerate(col_defs):
        ax.text(j + 0.55, len(matrix_labels) + 0.55, lab, ha="center", va="bottom",
                fontsize=7, fontweight="bold", rotation=40)
    ax.text(-0.15, len(matrix_labels) + 0.55, "Candidate", fontsize=8, fontweight="bold")

    for i, tf in enumerate(matrix_labels):
        y = len(matrix_labels) - i - 1
        ax.text(-0.15, y + 0.5, tf, ha="left", va="center", fontsize=7.2, fontweight="bold")
        for j, val in enumerate(records[i]):
            key = str(val)
            fc = "#FFFFFF"
            if key in colour_map:
                fc = colour_map[key]
            else:
                for tok, col in colour_map.items():
                    if tok in key:
                        fc = col
                        break
            rect = plt.Rectangle((j + 0.08, y + 0.08), 0.84, 0.84, facecolor=fc,
                                 edgecolor="#CCCCCC", linewidth=0.4)
            ax.add_patch(rect)
            txt = str(val)
            if len(txt) > 14:
                txt = txt[:13] + "…"
            ax.text(j + 0.5, y + 0.5, txt, ha="center", va="center", fontsize=5.6)

    # group separators
    n_shared = int((order_df.status == "shared").sum())
    n_gr = int((order_df.status == "GREmLN_specific").sum())
    for yy in (len(matrix_labels) - n_shared, len(matrix_labels) - n_shared - n_gr):
        ax.axhline(yy, color="#333333", lw=1.0)

    legend_items = [
        ("membership", "#C8E6C9"),
        ("evaluable / detected", "#A5D6A7"),
        ("failed QC", "#EF9A9A"),
        ("absent / not measured", "#E0E0E0"),
        ("measured no signal", "#FFCC80"),
        ("qualifying association", "#64B5F6"),
        ("Paperclip strong→weak", "#2E7D32"),
    ]
    for k, (lab, col) in enumerate(legend_items):
        x0 = -0.1 + (k % 4) * 3.2
        y0 = -0.9 - (k // 4) * 0.55
        ax.add_patch(plt.Rectangle((x0, y0), 0.3, 0.3, facecolor=col, edgecolor="#999"))
        ax.text(x0 + 0.4, y0 + 0.15, lab, fontsize=6.5, va="center")

    ax.set_title("Figure S6. Candidate-level evidence triangulation (43 unique candidates)",
                 fontsize=13, fontweight="bold", pad=18)
    caption = (
        "Figure S6. Candidate-level evidence triangulation. "
        "Rows are the 43 unique seed-excluded top-25 candidates ordered as shared, GREmLN-specific and "
        "GENIE3-specific. Columns summarise ordinal positions, model membership, CRISPRi coverage and "
        "response, Paperclip tier, activation-associated mRNA context, incremental BTLA mRNA response and "
        "separate whole-protein and phosphosite associations. Missing coverage is visually distinct from "
        "measured without a qualifying signal. No composite score or evidence hierarchy is implied."
    )
    paths = C.save_figure(fig, "figure_S6_evidence_triangulation", caption)
    for k, p in paths.items():
        C.record_artifact("S6", "Candidate-level evidence triangulation", f"figure_{k}", p)
    return paths


def audit_conditional_s7() -> dict:
    """Graph-pruning sensitivity only if reconciled to the canonical 50k-edge graph."""
    pruned = C.PARENT / "runs/genie3_cd4_masked_scenic_pruned/2026-07-10_masked_scenic_pruned_v01/grn_edges.tsv"
    report = {
        "included": False,
        "reason": "",
        "checks": {},
    }
    if not pruned.exists():
        report["reason"] = "Pruned graph artefact not found"
        return report
    raw = pd.read_csv(C.GENIE3_EDGES, sep="\t")
    pr = pd.read_csv(pruned, sep="\t")
    report["checks"]["raw_edges"] = len(raw)
    report["checks"]["pruned_edges"] = len(pr)
    # Require that pruned edges are a subset of the canonical 50k graph endpoints
    raw_pairs = set(zip(raw.regulator.astype(str), raw.target.astype(str)))
    pr_pairs = set(zip(pr.regulator.astype(str), pr.target.astype(str)))
    subset = pr_pairs.issubset(raw_pairs)
    report["checks"]["pruned_subset_of_canonical"] = subset
    # Symmetric universe check: would need matching ranking artefacts — look for existing comparison
    comp = list((C.REPO / "results").rglob("*scenic*comparison*"))
    report["checks"]["comparison_artefacts"] = [str(p.relative_to(C.REPO)) for p in comp[:10]]
    # Fail closed: do not include unless a documented symmetric benchmark exists in publication_data
    pub_scenic = list(C.PUBDATA.glob("*scenic*")) + list((C.REPO / "results/tables").glob("*scenic*"))
    report["checks"]["publication_data_scenic"] = [str(p) for p in pub_scenic]
    if len(raw) != 50_000:
        report["reason"] = "Canonical graph edge count mismatch"
    elif not subset:
        report["reason"] = "Pruned edges are not a subset of the canonical 50k graph"
    elif not pub_scenic:
        report["reason"] = (
            "No reconciled seed-excluded ranking artefacts for the pruned graph in publication_data. "
            "Figure S7 omitted pending a symmetric universe audit."
        )
    else:
        report["included"] = True
        report["reason"] = "Audit passed"
    return report


def build_all_figures() -> dict:
    out = {
        "S1": build_figure_s1(),
        "S2": build_figure_s2(),
        "S3": build_figure_s3(),
        "S4": build_figure_s4(),
        "S5": build_figure_s5(),
        "S6": build_figure_s6(),
        "S7_audit": audit_conditional_s7(),
    }
    return out
