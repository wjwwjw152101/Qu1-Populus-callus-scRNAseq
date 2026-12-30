#!/usr/bin/env python3
"""
Exact Original-Layout Figure Generator for Plants-4797378 Major Revision (Plan 1):
- Figures 1-6 STRICTLY match the exact panel arrangement, visual proportions, serif typography,
  muted palette, boxed UMAPs, highlight bands, and horizontal stacked bar chart of the submitted
  Plants PDF (pages 6-11).
- Figure 7 is a clean, uncluttered 2x2 robustness figure (SoupX full reclustering + protoplasting audit).
- Supplementary Figures S1-S5 house all remaining QC, whitelist audit, resolution/PC, spliced,
  background sensitivity, cytokinin, and SoupX hormone/rho=0.20 panels with ZERO label overlap.
- Exports BOTH full composite figures (300 DPI PNG + vector PDF + SVG) AND every individual
  subpanel as an independent editable vector SVG (Figure_1A.svg ... Figure_7D.svg, Figure_S1A.svg ...).
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec

import os
PKG_DIR = Path(__file__).resolve().parent.parent
REV = Path(os.environ.get("WORK_DIR", str(PKG_DIR)))
REF = Path(os.environ.get("REF_DIR", str(PKG_DIR / "reference")))
FMAIN = REV / "07_figures/main"
FSUPP = REV / "07_figures/supp"
for d in [FMAIN, FSUPP]:
    d.mkdir(parents=True, exist_ok=True)
    (d / "SVG").mkdir(exist_ok=True)
    (d / "subpanels_SVG").mkdir(exist_ok=True)

mpl.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Liberation Serif", "Nimbus Roman", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "font.size": 9.5,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.7,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "xtick.major.size": 3.0,
    "ytick.major.size": 3.0,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})

def remap_qc(val):
    if isinstance(val, str):
        if val.startswith("SQ") and val[2:].isdigit():
            return "SC" + val[2:]
        if val.startswith("Q") and val[1:].isdigit():
            return "C" + val[1:]
    return val

ST = [f"C{i}" for i in range(9)]
COL = ["#4C78A8", "#C85A5A", "#59A14F", "#6EA6A4", "#E18E36",
       "#9E73A3", "#D9B84A", "#8F6F5E", "#7A7371"]
SC = dict(zip(ST, COL))
PH = ["G1", "S", "G2M"]
PC = ["#B5BCC4", "#639AC2", "#C47384"]
PC_MAP = dict(zip(PH, PC))

# Load data
meta = pd.read_csv(REV / "05_cycle_hormone_protoplast/cell_metadata_complete.tsv", sep="\t")
meta["state"] = pd.Categorical(meta["state"].map(remap_qc), categories=ST, ordered=True)
dot_stats = pd.read_csv(REV / "07_figures/plot_dot_gene_stats.tsv", sep="\t")
dot_stats["state"] = dot_stats["state"].map(remap_qc)
enr = pd.read_csv(REV / "06_enrichment_and_spliced/GO_KEGG_primary_consistent_ge10cells.tsv", sep="\t")
enr["state"] = enr["state"].map(remap_qc)
enr["term_clean"] = enr["term_name"].str.replace(" - Populus trichocarpa.*", "", regex=True)
enr["term_label"] = enr["term_clean"] + " [" + enr["database"] + "]"
markers = pd.read_csv(REV / "03_qc_clustering/markers_resolution0.4.tsv", sep="\t")
markers["cluster"] = markers["cluster"].map(remap_qc)
pos = markers[(markers["p_val_adj"] < 0.05) & (markers["avg_log2FC"] > 0.25)]
h_sum = pd.read_csv(REV / "05_cycle_hormone_protoplast/hormone_state_phase_scores.tsv", sep="\t")
h_sum["state"] = h_sum["state"].map(remap_qc)

def tag(fig, ax, letter, dx=-0.036, dy=0.012):
    p = ax.get_position()
    fig.text(p.x0 + dx, p.y1 + dy, letter, fontsize=15, fontweight="normal", ha="left", va="bottom")

def save_composite(fig, folder, stem):
    fig.savefig(folder / f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.08)
    fig.savefig(folder / f"{stem}.pdf", bbox_inches="tight", pad_inches=0.08)
    fig.savefig(folder / "SVG" / f"{stem}.svg", bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print("Saved composite:", stem)

def save_subpanel_svg(draw_fn, folder, stem, figsize=(5.2, 4.2)):
    fig, ax = plt.subplots(figsize=figsize)
    draw_fn(fig, ax)
    fig.savefig(folder / "subpanels_SVG" / f"{stem}.svg", bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)

def box_whisker_limits(df, col, states=ST, pad_lo=0.08, pad_hi=0.10):
    lows, highs = [], []
    for s in states:
        v = df.loc[df["state"] == s, col].dropna().to_numpy()
        if len(v) == 0:
            continue
        q1, q3 = np.percentile(v, [25, 75])
        iqr = q3 - q1
        wlo = v[v >= q1 - 1.5 * iqr].min()
        whi = v[v <= q3 + 1.5 * iqr].max()
        lows.append(wlo); highs.append(whi)
    lo, hi = min(lows), max(highs)
    span = max(hi - lo, 1e-6)
    return (lo - pad_lo * span, hi + pad_hi * span)

def draw_box(ax, df, col, ylabel, states=ST, colors=COL, ylim=None, highlight_idx=None):
    if highlight_idx is not None:
        for idx in (highlight_idx if isinstance(highlight_idx, (list, tuple)) else [highlight_idx]):
            ax.axvspan(idx - 0.48, idx + 0.48, color="#EFECE6", alpha=0.85, zorder=0)
    vals = [df.loc[df["state"] == s, col].dropna().to_numpy() for s in states]
    bp = ax.boxplot(
        vals, positions=np.arange(len(states)), patch_artist=True,
        showfliers=False, widths=0.60, zorder=2,
        medianprops={"color": "#222222", "linewidth": 1.0},
        whiskerprops={"color": "#333333", "linewidth": 0.7},
        capprops={"color": "#333333", "linewidth": 0.7}
    )
    for box, c in zip(bp["boxes"], colors):
        box.set_facecolor(c); box.set_alpha(0.68); box.set_edgecolor("#333333"); box.set_linewidth(0.7)
    ax.set_xticks(range(len(states))); ax.set_xticklabels(states)
    ax.set_ylabel(ylabel); ax.set_xlim(-0.65, len(states) - 0.35)
    if ylim is None:
        ylim = box_whisker_limits(df, col, states)
    ax.set_ylim(ylim)

def draw_dot(fig, ax, genes, labels, cbar_label="Gene-wise z-score", cax=None, show_size_legend=True, size_scale=1.15):
    sub = dot_stats[dot_stats["gene"].isin(genes)].copy()
    m = sub.pivot(index="gene", columns="state", values="mean_expr").reindex(index=genes, columns=ST).fillna(0)
    d = sub.pivot(index="gene", columns="state", values="pct").reindex(index=genes, columns=ST).fillna(0)
    z = m.sub(m.mean(axis=1), axis=0).div(m.std(axis=1, ddof=1).replace(0, np.nan), axis=0).fillna(0).clip(-2.5, 2.5)
    xx, yy = np.meshgrid(np.arange(len(ST)), np.arange(len(genes)))
    sizes = np.maximum(d.to_numpy() * size_scale, 2.0)
    im = ax.scatter(xx.ravel(), yy.ravel(), s=sizes.ravel(), c=z.to_numpy().ravel(),
                    cmap="RdBu_r", vmin=-2.5, vmax=2.5, edgecolors="#888888", linewidths=0.35)
    ax.set_xticks(range(len(ST))); ax.set_xticklabels(ST)
    ax.set_yticks(range(len(genes))); ax.set_yticklabels(labels)
    ax.set_xlim(-0.6, len(ST) - 0.4); ax.set_ylim(len(genes) - 0.45, -0.55)
    ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False); ax.tick_params(length=0)
    if cax is not None:
        cb = fig.colorbar(im, cax=cax)
    else:
        cb = fig.colorbar(im, ax=ax, fraction=0.032, pad=0.03, shrink=0.80)
    cb.set_label(cbar_label, fontsize=8.5); cb.outline.set_linewidth(0.5)
    if show_size_legend:
        handles = [ax.scatter([], [], s=v * size_scale, c="white", edgecolors="#666666", linewidths=0.6, label=f"{v}%") for v in [20, 50, 80]]
        ax.legend(handles=handles, title="Detected", loc="upper center", bbox_to_anchor=(0.5, -0.14),
                  ncol=3, frameon=False, handletextpad=0.2, columnspacing=0.8, fontsize=8, title_fontsize=8)
    return im

def draw_heatmap(fig, ax, mat, xt, yt, cmap="Blues", vmin=None, vmax=None, clabel="", fmt="{:.1f}", min_annot=2.0, dot_mask=None, cax=None):
    a = np.asarray(mat, dtype=float)
    im = ax.pcolormesh(np.arange(a.shape[1] + 1) - 0.5, np.arange(a.shape[0] + 1) - 0.5,
                       a, cmap=cmap, vmin=vmin, vmax=vmax, edgecolors="white", linewidth=0.45)
    ax.invert_yaxis()
    ax.set_xticks(range(len(xt))); ax.set_xticklabels(xt)
    ax.set_yticks(range(len(yt))); ax.set_yticklabels(yt)
    ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False); ax.tick_params(length=0)
    if cax is not None:
        cb = fig.colorbar(im, cax=cax)
    else:
        cb = fig.colorbar(im, ax=ax, fraction=0.036, pad=0.025, shrink=0.85)
    if clabel:
        cb.set_label(clabel, fontsize=8.5)
    cb.outline.set_linewidth(0.5)
    hi = vmax if vmax is not None else np.nanmax(a)
    lo = vmin if vmin is not None else np.nanmin(a)
    thresh = lo + 0.58 * (hi - lo)
    if fmt is not None:
        for i in range(a.shape[0]):
            for j in range(a.shape[1]):
                if a[i, j] >= min_annot:
                    ax.text(j, i, fmt.format(a[i, j]), ha="center", va="center", fontsize=6.8,
                            color="white" if a[i, j] > thresh else "#222222")
    if dot_mask is not None:
        for i in range(a.shape[0]):
            for j in range(a.shape[1]):
                if dot_mask[i, j]:
                    ax.text(j, i, "•", ha="center", va="center", fontsize=11, color="white" if a[i, j] > thresh else "#111111")
    return im

# ==============================================================================
# FIGURE 1: EXACT Original Plants PDF p. 6 layout (Tall-left A, Top-right B, Bottom-right C)
# ==============================================================================
def p1A(fig, ax):
    for s in ST:
        d = meta[meta["state"] == s]
        ax.scatter(d["UMAP1"], d["UMAP2"], s=1.8, c=SC[s], alpha=0.82, linewidths=0, rasterized=True)
    # Place cluster labels cleanly at medians with slight manual nudges if close
    meds = {s: (meta.loc[meta["state"] == s, "UMAP1"].median(), meta.loc[meta["state"] == s, "UMAP2"].median()) for s in ST}
    for s, (mx, my) in meds.items():
        ax.text(mx, my, s, fontsize=9.8, ha="center", va="center",
                bbox={"boxstyle": "round,pad=0.14", "facecolor": "white", "edgecolor": "none", "alpha": 0.78})
    # Add bottom padding so legend NEVER touches scatter points!
    ylo, yhi = meta["UMAP2"].min(), meta["UMAP2"].max()
    xlo, xhi = meta["UMAP1"].min(), meta["UMAP1"].max()
    ax.set_xlim(xlo - 0.06 * (xhi - xlo), xhi + 0.06 * (xhi - xlo))
    ax.set_ylim(ylo - 0.22 * (yhi - ylo), yhi + 0.06 * (yhi - ylo))
    ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ["top", "right", "bottom", "left"]:
        ax.spines[sp].set_visible(True); ax.spines[sp].set_linewidth(0.7); ax.spines[sp].set_color("#333333")
    leg_h = [Line2D([0], [0], marker="o", color="w", markerfacecolor=SC[s], markersize=5.2, label=s) for s in ST]
    ax.legend(handles=leg_h, ncol=5, loc="lower center", bbox_to_anchor=(0.5, 0.015),
              frameon=False, fontsize=8.0, columnspacing=0.9, handletextpad=0.2)

def p1B(fig, ax):
    cnts = meta["state"].value_counts().reindex(ST)
    ax.bar(range(len(ST)), cnts.values, color=COL, width=0.66, edgecolor="#333333", linewidth=0.35)
    for i, v in enumerate(cnts.values):
        ax.text(i, v + 32, f"{v:,}", ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(range(len(ST))); ax.set_xticklabels(ST)
    ax.set_ylabel("Cells"); ax.set_ylim(0, 2320)

def p1C(fig, ax):
    for s in ST:
        d = meta[meta["state"] == s]
        ax.scatter(d["nCount_RNA"], d["nFeature_RNA"], s=1.6, c=SC[s], alpha=0.68, linewidths=0, rasterized=True)
    ax.set_xlabel("UMIs per cell"); ax.set_ylabel("Detected genes per cell")
    ax.xaxis.set_major_formatter(mpl.ticker.StrMethodFormatter("{x:,.0f}"))
    ax.yaxis.set_major_formatter(mpl.ticker.StrMethodFormatter("{x:,.0f}"))
    leg_h = [Line2D([0], [0], marker="o", color="w", markerfacecolor=SC[s], markersize=4.8, label=s) for s in ST]
    ax.legend(handles=leg_h, ncol=3, loc="lower right", frameon=False, fontsize=7.6, columnspacing=0.6, handletextpad=0.15)

fig = plt.figure(figsize=(10.6, 7.6))
gs = gridspec.GridSpec(2, 2, figure=fig, left=0.07, right=0.97, bottom=0.09, top=0.93,
                       wspace=0.28, hspace=0.32, width_ratios=[1.15, 1.0])
axA = fig.add_subplot(gs[:, 0]); axB = fig.add_subplot(gs[0, 1]); axC = fig.add_subplot(gs[1, 1])
p1A(fig, axA); p1B(fig, axB); p1C(fig, axC)
for ax, lt in [(axA, "A"), (axB, "B"), (axC, "C")]: tag(fig, ax, lt)
save_composite(fig, FMAIN, "Figure_1")
save_subpanel_svg(p1A, FMAIN, "Figure_1A", (5.6, 6.2))
save_subpanel_svg(p1B, FMAIN, "Figure_1B", (5.2, 3.6))
save_subpanel_svg(p1C, FMAIN, "Figure_1C", (5.2, 3.6))

# ==============================================================================
# FIGURE 2: EXACT Original Plants PDF p. 7 layout (2x2 Cell-cycle profiles)
# ==============================================================================
def p2A(fig, ax):
    for p in PH:
        d = meta[meta["Phase"] == p]
        ax.scatter(d["UMAP1"], d["UMAP2"], s=1.6, c=PC_MAP[p], alpha=0.82, linewidths=0, label=p, rasterized=True)
    ylo, yhi = meta["UMAP2"].min(), meta["UMAP2"].max()
    xlo, xhi = meta["UMAP1"].min(), meta["UMAP1"].max()
    ax.set_xlim(xlo - 0.06 * (xhi - xlo), xhi + 0.06 * (xhi - xlo))
    ax.set_ylim(ylo - 0.16 * (yhi - ylo), yhi + 0.06 * (yhi - ylo))
    ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ["top", "right", "bottom", "left"]:
        ax.spines[sp].set_visible(True); ax.spines[sp].set_linewidth(0.7); ax.spines[sp].set_color("#333333")
    ax.legend(frameon=False, markerscale=3.2, loc="lower right", bbox_to_anchor=(0.98, 0.02),
              ncol=3, fontsize=8.2, handletextpad=0.2, columnspacing=0.8)

def p2B(fig, ax):
    ph_ct = pd.crosstab(meta["state"], meta["Phase"]).reindex(index=ST, columns=PH).fillna(0)
    ph_pct = ph_ct.div(ph_ct.sum(axis=1), axis=0) * 100.0
    bottom = np.zeros(len(ST))
    for p in PH:
        ax.bar(range(len(ST)), ph_pct[p].values, bottom=bottom, color=PC_MAP[p], width=0.66, label=p)
        bottom += ph_pct[p].values
    ax.set_xticks(range(len(ST))); ax.set_xticklabels(ST)
    ax.set_ylabel("Cells (%)"); ax.set_ylim(0, 105)
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.12), fontsize=8.5)

def p2C(fig, ax):
    draw_box(ax, meta, "S.Score", "S score")

def p2D(fig, ax):
    draw_box(ax, meta, "G2M.Score", "G2/M score")

fig, axes = plt.subplots(2, 2, figsize=(10.2, 8.2))
fig.subplots_adjust(left=0.08, right=0.97, bottom=0.08, top=0.91, wspace=0.26, hspace=0.34)
a, b, c, d = axes.flat
p2A(fig, a); p2B(fig, b); p2C(fig, c); p2D(fig, d)
for ax, lt in [(a, "A"), (b, "B"), (c, "C"), (d, "D")]: tag(fig, ax, lt)
save_composite(fig, FMAIN, "Figure_2")
save_subpanel_svg(p2A, FMAIN, "Figure_2A", (4.8, 4.4))
save_subpanel_svg(p2B, FMAIN, "Figure_2B", (5.0, 4.0))
save_subpanel_svg(p2C, FMAIN, "Figure_2C", (5.0, 3.8))
save_subpanel_svg(p2D, FMAIN, "Figure_2D", (5.0, 3.8))

# ==============================================================================
# FIGURE 3: EXACT Original Plants PDF p. 8 layout (Top A volcano, B 4-gene dot; Bottom full-width C horizontal stacked bars!)
# ==============================================================================
de78 = pd.read_csv(REV / "05_cycle_hormone_protoplast/DE_mitotic_vs_chromatin_all.tsv", sep="\t")
reg_std = pd.read_csv(REV / "05_cycle_hormone_protoplast/cycle_reg_crosstab_S_G2M_regressed.tsv", sep="\t")
reg_std["original"] = reg_std["original"].map(remap_qc)
reg_exp = pd.read_csv(REV / "05_cycle_hormone_protoplast/cycle_reg_crosstab_expanded_cycle_chromatin_regressed.tsv", sep="\t")
reg_exp["original"] = reg_exp["original"].map(remap_qc)

def p3A(fig, ax):
    y78 = np.minimum(50.0, -np.log10(np.maximum(de78["p_val_adj"].to_numpy(), 1e-50)))
    c78 = np.where(de78["p_val_adj"] < 0.05, np.where(de78["avg_log2FC"] > 0, "#5B728E", "#C86D7C"), "#D8D8D8")
    ax.scatter(de78["avg_log2FC"], y78, s=2.6, c=c78, alpha=0.78, linewidths=0, rasterized=True)
    ax.axvline(0, color="#888888", linestyle="--", linewidth=0.6)
    ax.axhline(-np.log10(0.05), color="#888888", linestyle=":", linewidth=0.6)
    # Place canonical gene annotations cleanly in open upper margins with leader lines
    ann_specs = [
        ("QuPop31985", "TUA6-like", (1.6, 48.0)),
        ("QuPop13028", "CDKB2-1-like", (5.5, 34.0)),
        ("QuPop34224", "KNOLLE-like", (5.5, 18.0)),
        ("QuPop04665", "HTA11-like", (-5.5, 42.0)),
    ]
    for g, nm, xytext in ann_specs:
        row = de78[de78["gene"] == g]
        if len(row):
            xv = float(row["avg_log2FC"].iloc[0])
            yv = min(50.0, -np.log10(max(float(row["p_val_adj"].iloc[0]), 1e-50)))
            ax.scatter([xv], [yv], s=14, c="#222222", zorder=5)
            ax.annotate(nm, (xv, yv), xytext=xytext, textcoords="data", fontsize=7.8,
                        ha="center", va="center",
                        bbox={"boxstyle": "round,pad=0.16", "facecolor": "white", "edgecolor": "#CCCCCC", "lw": 0.4, "alpha": 0.92},
                        arrowprops={"arrowstyle": "-", "color": "#444444", "lw": 0.6})
    ax.set_xlabel(r"$\log_2$ fold change (C7 / C8)")
    ax.set_ylabel(r"$-\log_{10}$ adjusted $P$")
    ax.set_xlim(-7.2, 7.6); ax.set_ylim(-1.5, 53.0)

def p3B(fig, ax):
    g4 = ["QuPop34224", "QuPop13028", "QuPop31985", "QuPop04665"]
    g4_lbl = ["KNOLLE-like\nQuPop34224", "CDKB2-1-like\nQuPop13028", "TUA6-like\nQuPop31985", "HTA11-like\nQuPop04665"]
    draw_dot(fig, ax, g4, g4_lbl, show_size_legend=True)

def build_reg_segments(df, state):
    piv = df.pivot(index="original", columns="refit", values="Freq").fillna(0)
    row = piv.loc[state].sort_values(ascending=False)
    tot = float(row.sum())
    vals = [v for v in row.values if v > 0]
    if len(vals) <= 3:
        segs = vals + [0] * (4 - len(vals))
    else:
        segs = [vals[0], vals[1], vals[2], sum(vals[3:])]
    return tot, [100.0 * v / tot for v in segs], [int(v) for v in segs]

def p3C(fig, ax):
    # 4 crisp horizontal 100%-stacked bars echoing Original Fig 3C!
    rows_spec = [
        ("Standard S + G2/M\nC7 (n = 314)", reg_std, "C7", ["#30527A", "#567AA0", "#8CA8C6", "#CBD6E2"]),
        ("Standard S + G2/M\nC8 (n = 136)", reg_std, "C8", ["#8E3A59", "#B4647F", "#D29AB0", "#E5D3DA"]),
        ("Expanded (+Rep+Chr)\nC7 (n = 314)", reg_exp, "C7", ["#30527A", "#567AA0", "#8CA8C6", "#CBD6E2"]),
        ("Expanded (+Rep+Chr)\nC8 (n = 136)", reg_exp, "C8", ["#8E3A59", "#B4647F", "#D29AB0", "#E5D3DA"]),
    ]
    y_pos = [3.2, 2.25, 0.95, 0.0]
    for y, (lbl, df, st, cols) in zip(y_pos, rows_spec):
        tot, pcts, cnts = build_reg_segments(df, st)
        left = 0.0
        for idx, (pct, cnt, col) in enumerate(zip(pcts, cnts, cols)):
            if pct <= 0:
                continue
            ax.barh(y, pct, left=left, height=0.62, color=col, edgecolor="white", linewidth=0.8)
            if pct >= 12.5:
                txt = f"{cnt} ({pct:.1f}%)"
                tcol = "white" if idx < 2 else "#1F2937"
                ax.text(left + pct / 2.0, y, txt, ha="center", va="center", fontsize=7.8, color=tcol)
            left += pct
    ax.axhline(1.60, color="#CCCCCC", linestyle="--", linewidth=0.6)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([r[0] for r in rows_spec], fontsize=8.4)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xticklabels(["0%", "25%", "50%", "75%", "100%"])
    ax.set_xlabel("Percentage of cells from each primary cluster assigned to refitted clusters")
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    handles = [
        mpatches.Patch(color="#30527A", label="C7 largest refit cluster"),
        mpatches.Patch(color="#567AA0", label="C7 2nd cluster"),
        mpatches.Patch(color="#8CA8C6", label="C7 3rd cluster"),
        mpatches.Patch(color="#CBD6E2", label="C7 other clusters"),
        mpatches.Patch(color="#8E3A59", label="C8 largest refit cluster"),
        mpatches.Patch(color="#B4647F", label="C8 2nd cluster"),
        mpatches.Patch(color="#D29AB0", label="C8 3rd cluster"),
        mpatches.Patch(color="#E5D3DA", label="C8 other clusters"),
    ]
    ax.legend(handles=handles, ncol=4, loc="upper center", bbox_to_anchor=(0.5, -0.25),
              frameon=False, fontsize=7.6, columnspacing=1.0, handlelength=1.1)

fig = plt.figure(figsize=(10.8, 7.8))
gs = gridspec.GridSpec(2, 2, figure=fig, left=0.16, right=0.95, bottom=0.16, top=0.93,
                       wspace=0.38, hspace=0.44, height_ratios=[1.12, 1.0], width_ratios=[1.0, 1.18])
axA = fig.add_subplot(gs[0, 0]); axB = fig.add_subplot(gs[0, 1]); axC = fig.add_subplot(gs[1, :])
p3A(fig, axA); p3B(fig, axB); p3C(fig, axC)
tag(fig, axA, "A", dx=-0.045); tag(fig, axB, "B", dx=-0.045); tag(fig, axC, "C", dx=-0.145)
save_composite(fig, FMAIN, "Figure_3")
save_subpanel_svg(p3A, FMAIN, "Figure_3A", (5.2, 4.2))
save_subpanel_svg(p3B, FMAIN, "Figure_3B", (6.0, 4.0))
save_subpanel_svg(p3C, FMAIN, "Figure_3C", (9.6, 3.6))

# ==============================================================================
# FIGURE 4: EXACT Original Plants PDF p. 9 layout (3 rows x 1 col, PIXEL-ALIGNED C0-C8!)
# ==============================================================================
sel_terms = [
    "translation [GO]", "ribosome [GO]", "Ribosome [KEGG]", "RNA binding [GO]",
    "protein phosphorylation [GO]", "Plant hormone signal transduction [KEGG]",
    "microtubule binding [GO]", "microtubule-based movement [GO]",
    "structural constituent of chromatin [GO]", "nucleosome [GO]", "DNA replication [KEGG]",
    "ATP-dependent protein folding chaperone [GO]", "protein refolding [GO]",
    "Protein processing in endoplasmic reticulum [KEGG]",
    "polygalacturonase activity [GO]", "acid phosphatase activity [GO]",
    "Biosynthesis of secondary metabolites [KEGG]", "Phenylpropanoid biosynthesis [KEGG]",
    "Plant-pathogen interaction [KEGG]", "cellular response to phosphate starvation [GO]"
]
cat_df = pd.read_csv(REV / "06_enrichment_and_spliced/spliced_functional_categories.tsv", sep="\t")
cat_df["state"] = cat_df["state"].map(remap_qc)
cat_ord = ["Stress-associated", "Cell wall", "Plastid-associated", "Metabolism / transport", "Hormone-associated", "Proliferation"]
z_piv = cat_df.pivot(index="category", columns="state", values="mean_zscore").reindex(index=cat_ord, columns=ST)
p_piv = cat_df.pivot(index="category", columns="state", values="p_adjust_BH").reindex(index=cat_ord, columns=ST)
p_log = np.minimum(20.0, -np.log10(np.maximum(p_piv.values, 1e-20)))

def p4A(fig, ax, cax=None):
    es = enr[(enr["term_label"].isin(sel_terms)) & (enr["p_adjust_BH"] < 0.05)].copy()
    for i, t in enumerate(sel_terms):
        d = es[es["term_label"] == t]
        if len(d):
            xs = [ST.index(s) for s in d["state"]]
            cs = np.minimum(30.0, -np.log10(np.maximum(d["p_adjust_BH"].to_numpy(), 1e-30)))
            ss = np.maximum(d["overlap"].to_numpy() * 1.15, 14.0)
            ax.scatter(xs, [i] * len(d), s=ss, c=cs, cmap="YlOrRd", vmin=0, vmax=30, edgecolors="#777777", linewidths=0.35)
    ax.set_xticks(range(len(ST))); ax.set_xticklabels(ST)
    ax.set_yticks(range(len(sel_terms))); ax.set_yticklabels(sel_terms, fontsize=8.3)
    ax.set_xlim(-0.5, len(ST) - 0.5); ax.set_ylim(len(sel_terms) - 0.35, -0.65)
    ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False); ax.tick_params(length=0)
    sm = mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0, 30), cmap="YlOrRd")
    cb = fig.colorbar(sm, cax=cax) if cax is not None else fig.colorbar(sm, ax=ax, fraction=0.032, pad=0.03, shrink=0.82)
    cb.set_label(r"$-\log_{10}$(adjusted $P$)", fontsize=8.5); cb.outline.set_linewidth(0.5)
    h_sz = [ax.scatter([], [], s=v * 1.15, c="white", edgecolors="#666666", linewidths=0.6, label=str(v)) for v in [10, 50, 150]]
    ax.legend(handles=h_sz, title="Overlapping marker genes", loc="upper center", bbox_to_anchor=(0.5, -0.05),
              ncol=3, frameon=False, fontsize=8, title_fontsize=8.2, handletextpad=0.3, columnspacing=1.2)

def p4B(fig, ax, cax=None):
    draw_heatmap(fig, ax, z_piv.values, ST, cat_ord, cmap="RdBu_r", vmin=-1.3, vmax=1.3,
                 clabel="Mean gene z-score", fmt=None, cax=cax)
    ax.set_xlim(-0.5, len(ST) - 0.5)

def p4C(fig, ax, cax=None):
    draw_heatmap(fig, ax, p_log, ST, cat_ord, cmap="YlOrRd", vmin=0, vmax=20,
                 clabel=r"$-\log_{10}$(adjusted $P$)", fmt=None, dot_mask=(p_piv.values < 0.05), cax=cax)
    ax.set_xlim(-0.5, len(ST) - 0.5)
    ax.text(0.0, -0.20, "•  BH-adjusted P < 0.05", transform=ax.transAxes, fontsize=8.2)

fig = plt.figure(figsize=(9.2, 10.6))
# Use explicit identical [left, width] for A, B, C and separate right colorbar column so C0-C8 align 100% vertically!
axA = fig.add_axes([0.38, 0.49, 0.47, 0.45]); caxA = fig.add_axes([0.875, 0.54, 0.018, 0.35])
axB = fig.add_axes([0.38, 0.25, 0.47, 0.16]); caxB = fig.add_axes([0.875, 0.25, 0.018, 0.16])
axC = fig.add_axes([0.38, 0.06, 0.47, 0.16]); caxC = fig.add_axes([0.875, 0.06, 0.018, 0.16])
p4A(fig, axA, caxA); p4B(fig, axB, caxB); p4C(fig, axC, caxC)
for ax, lt in [(axA, "A"), (axB, "B"), (axC, "C")]:
    fig.text(0.03, ax.get_position().y1 + 0.008, lt, fontsize=15, fontweight="normal", ha="left", va="bottom")
save_composite(fig, FMAIN, "Figure_4")
save_subpanel_svg(lambda f, a: p4A(f, a), FMAIN, "Figure_4A", (8.6, 5.2))
save_subpanel_svg(lambda f, a: p4B(f, a), FMAIN, "Figure_4B", (7.6, 2.8))
save_subpanel_svg(lambda f, a: p4C(f, a), FMAIN, "Figure_4C", (7.6, 2.8))

# ==============================================================================
# FIGURE 5: EXACT Original Plants PDF p. 10 layout (Clean 2x2: C6 A/B, C5 C/D, aligned spines!)
# ==============================================================================
q6_terms = ["ATP-dependent protein folding chaperone [GO]", "protein refolding [GO]",
            "protein folding [GO]", "cellular response to unfolded protein [GO]",
            "Protein processing in endoplasmic reticulum [KEGG]", "heat shock protein binding [GO]"]
q5_terms = ["acid phosphatase activity [GO]", "Plant hormone signal transduction [KEGG]",
            "polygalacturonase activity [GO]", "carbohydrate metabolic process [GO]",
            "glycolipid biosynthetic process [GO]", "cellular response to phosphate starvation [GO]"]
q6_top8 = pos[pos["cluster"] == "C6"].sort_values("avg_log2FC", ascending=False).head(8)["gene"].tolist()
q5_top8 = pos[pos["cluster"] == "C5"].sort_values("avg_log2FC", ascending=False).head(8)["gene"].tolist()

def draw_enr_barh(ax, st, terms_list, color_hex):
    d = enr[(enr["state"] == st) & (enr["term_label"].isin(terms_list)) & (enr["p_adjust_BH"] < 0.05)].copy()
    d["neglog"] = -np.log10(np.maximum(d["p_adjust_BH"], 1e-30))
    d = d.sort_values("neglog", ascending=True)
    ax.barh(range(len(d)), d["neglog"].values, color=color_hex, height=0.60, edgecolor="#333333", linewidth=0.35)
    for i, r in enumerate(d.itertuples()):
        ax.text(r.neglog + 0.25, i, str(int(r.overlap)), va="center", ha="left", fontsize=8)
    ax.set_yticks(range(len(d))); ax.set_yticklabels(d["term_label"].values, fontsize=8.0)
    ax.set_xlabel(r"$-\log_{10}$(adjusted $P$)")
    ax.set_xlim(0, d["neglog"].max() * 1.18)

p5A = lambda f, a: draw_enr_barh(a, "C6", q6_terms, "#D49B4B")
p5B = lambda f, a, cax=None, show_leg=False: draw_dot(f, a, q6_top8, q6_top8, cax=cax, show_size_legend=show_leg)
p5C = lambda f, a: draw_enr_barh(a, "C5", q5_terms, "#B07855")
p5D = lambda f, a, cax=None: draw_dot(f, a, q5_top8, q5_top8, cax=cax, show_size_legend=True)

fig = plt.figure(figsize=(11.4, 7.6))
# Exact aligned boxes so A & C share exact left spine and B & D share exact left/right bounds!
axA = fig.add_axes([0.30, 0.56, 0.24, 0.35])
axB = fig.add_axes([0.64, 0.56, 0.26, 0.35]); caxB = fig.add_axes([0.915, 0.59, 0.014, 0.29])
axC = fig.add_axes([0.30, 0.11, 0.24, 0.35])
axD = fig.add_axes([0.64, 0.11, 0.26, 0.35]); caxD = fig.add_axes([0.915, 0.14, 0.014, 0.29])
p5A(fig, axA); p5B(fig, axB, caxB); p5C(fig, axC); p5D(fig, axD, caxD)
fig.text(0.02, 0.925, "A", fontsize=15); fig.text(0.57, 0.925, "B", fontsize=15)
fig.text(0.02, 0.475, "C", fontsize=15); fig.text(0.57, 0.475, "D", fontsize=15)
save_composite(fig, FMAIN, "Figure_5")
save_subpanel_svg(p5A, FMAIN, "Figure_5A", (5.8, 3.6))
save_subpanel_svg(lambda f, a: p5B(f, a, show_leg=True), FMAIN, "Figure_5B", (5.4, 3.8))
save_subpanel_svg(p5C, FMAIN, "Figure_5C", (5.8, 3.6))
save_subpanel_svg(lambda f, a: p5D(f, a), FMAIN, "Figure_5D", (5.4, 3.8))

# ==============================================================================
# FIGURE 6: EXACT Original Plants PDF p. 11 layout (5 panels: A/B, C/D with highlight bands, E full-width!)
# ==============================================================================
def p6A(fig, ax):
    draw_box(ax, meta, "response_auxin_1", "Module score", highlight_idx=0)

def p6B(fig, ax):
    draw_box(ax, meta, "auxin_signaling_1", "Module score", highlight_idx=2)

def p6_phase(ax, sname, hl_idx, show_leg=False):
    ax.axvspan(hl_idx - 0.48, hl_idx + 0.48, color="#EFECE6", alpha=0.85, zorder=0)
    offs = {"G1": -0.22, "S": 0.0, "G2M": 0.22}
    for p in PH:
        d = h_sum[(h_sum["set"] == sname) & (h_sum["phase"] == p)].set_index("state").reindex(ST)
        xs = np.arange(len(ST)) + offs[p]
        ax.vlines(xs, d["q25"], d["q75"], color=PC_MAP[p], linewidth=0.95, zorder=2)
        ax.scatter(xs, d["median"], color=PC_MAP[p], s=15, zorder=3, label=p)
    ax.set_xticks(range(len(ST))); ax.set_xticklabels(ST); ax.set_xlim(-0.65, len(ST) - 0.35)
    ax.set_ylabel("Median score and IQR")
    if show_leg:
        ax.legend(frameon=False, ncol=3, loc="upper right", fontsize=8.0, handletextpad=0.15, columnspacing=0.7)

p6C = lambda f, a: p6_phase(a, "response_auxin", 0, show_leg=False)
p6D = lambda f, a: p6_phase(a, "auxin_signaling", 2, show_leg=False)

g_aux = ["QuPop24429", "QuPop28392", "QuPop07158", "QuPop33495", "QuPop19220", "QuPop01336"]
g_aux_lbl = ["SAUR32-like (QuPop24429)", "IBR5-like (QuPop28392)", "BIG GRAIN 1-like B (QuPop07158)",
             "QuPop33495", "QuPop19220", "QuPop01336"]
p6E = lambda f, a, cax=None: draw_dot(f, a, g_aux, g_aux_lbl, cax=cax, show_size_legend=True)

fig = plt.figure(figsize=(10.6, 10.0))
axA = fig.add_axes([0.09, 0.70, 0.39, 0.23])
axB = fig.add_axes([0.56, 0.70, 0.39, 0.23])
axC = fig.add_axes([0.09, 0.40, 0.39, 0.23])
axD = fig.add_axes([0.56, 0.40, 0.39, 0.23])
axE = fig.add_axes([0.27, 0.08, 0.55, 0.22]); caxE = fig.add_axes([0.84, 0.09, 0.016, 0.20])

p6A(fig, axA); p6B(fig, axB); p6C(fig, axC); p6D(fig, axD); p6E(fig, axE, caxE)
# Shared centered phase legend cleanly between Row 2 and Row 3 (matching Original Fig 6!)
ph_handles = [Line2D([0], [0], marker="o", color=PC_MAP[p], markersize=5, lw=1.0, label=p) for p in PH]
fig.legend(handles=ph_handles, ncol=3, loc="center", bbox_to_anchor=(0.52, 0.345),
           frameon=False, fontsize=8.5, handletextpad=0.3, columnspacing=1.5)
tag(fig, axA, "A", dx=-0.05); tag(fig, axB, "B", dx=-0.05)
tag(fig, axC, "C", dx=-0.05); tag(fig, axD, "D", dx=-0.05)
fig.text(0.04, 0.31, "E", fontsize=15)
save_composite(fig, FMAIN, "Figure_6")
save_subpanel_svg(p6A, FMAIN, "Figure_6A", (5.2, 3.6))
save_subpanel_svg(p6B, FMAIN, "Figure_6B", (5.2, 3.6))
save_subpanel_svg(lambda f, a: p6_phase(a, "response_auxin", 0, show_leg=True), FMAIN, "Figure_6C", (5.2, 3.6))
save_subpanel_svg(lambda f, a: p6_phase(a, "auxin_signaling", 2, show_leg=True), FMAIN, "Figure_6D", (5.2, 3.6))
save_subpanel_svg(lambda f, a: p6E(f, a), FMAIN, "Figure_6E", (7.6, 3.6))

# ==============================================================================
# FIGURE 7 (NEW, Clean 2x2): SoupX full de novo reclustering (A,B) + Protoplasting audit (C,D)
# ==============================================================================
sx_meta = pd.read_csv(REV / "04_soupx_reanalysis/soupx_metadata_cont.tsv", sep="\t")
sx_meta["original_state"] = sx_meta["original_state"].map(remap_qc)
sx_meta["soupx_state"] = sx_meta["soupx_state"].map(remap_qc)
ct_sx = pd.read_csv(REV / "04_soupx_reanalysis/crosstab_original_vs_soupx_cont.tsv", sep="\t")
ct_sx["original"] = ct_sx["original"].map(remap_qc)
ct_sx["soupx"] = ct_sx["soupx"].map(remap_qc)
proto_aud = pd.read_csv(REV / "05_cycle_hormone_protoplast/protoplasting_systematic_audit.tsv", sep="\t")
proto_aud["state"] = proto_aud["state"].map(remap_qc)
proto_aud = proto_aud.set_index("state").reindex(ST)
np_ret = pd.read_csv(REV / "05_cycle_hormone_protoplast/protoplast_removed_state_retention.tsv", sep="\t")
np_ret["state"] = np_ret["state"].map(remap_qc)
np_ret = np_ret.set_index("state").reindex(ST)

def p7A(fig, ax):
    for s in ST:
        d = sx_meta[sx_meta["original_state"] == s]
        ax.scatter(d["UMAP1"], d["UMAP2"], s=1.5, c=SC[s], alpha=0.80, linewidths=0, rasterized=True)
    # Cleanly separate SC5/SC6 or any nearby centroids with small manual nudges
    sq_list = sorted(sx_meta["soupx_state"].unique(), key=lambda x: int(x[2:]))
    coords = {sq: [sx_meta.loc[sx_meta["soupx_state"] == sq, "UMAP1"].median(),
                   sx_meta.loc[sx_meta["soupx_state"] == sq, "UMAP2"].median()] for sq in sq_list}
    # Nudge any pair closer than 1.4 UMAP units apart vertically
    for _ in range(5):
        for i in range(len(sq_list)):
            for j in range(i + 1, len(sq_list)):
                a, b = sq_list[i], sq_list[j]
                dx = coords[a][0] - coords[b][0]; dy = coords[a][1] - coords[b][1]
                dist = np.hypot(dx, dy)
                if dist < 1.5:
                    push = (1.5 - dist) / 2.0 + 0.15
                    if dy >= 0:
                        coords[a][1] += push; coords[b][1] -= push
                    else:
                        coords[a][1] -= push; coords[b][1] += push
    for sq, (mx, my) in coords.items():
        ax.text(mx, my, sq, fontsize=8.4, ha="center", va="center",
                bbox={"boxstyle": "round,pad=0.12", "facecolor": "white", "edgecolor": "none", "alpha": 0.82})
    ylo, yhi = sx_meta["UMAP2"].min(), sx_meta["UMAP2"].max()
    xlo, xhi = sx_meta["UMAP1"].min(), sx_meta["UMAP1"].max()
    ax.set_xlim(xlo - 0.06 * (xhi - xlo), xhi + 0.06 * (xhi - xlo))
    ax.set_ylim(ylo - 0.08 * (yhi - ylo), yhi + 0.08 * (yhi - ylo))
    ax.set_xlabel("SoupX UMAP 1"); ax.set_ylabel("SoupX UMAP 2")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ["top", "right", "bottom", "left"]:
        ax.spines[sp].set_visible(True); ax.spines[sp].set_linewidth(0.7); ax.spines[sp].set_color("#333333")

def p7B(fig, ax, cax=None):
    sq_st = sorted(ct_sx["soupx"].unique(), key=lambda x: int(x[2:]))
    piv_sx = ct_sx.pivot(index="original", columns="soupx", values="Freq").reindex(index=ST, columns=sq_st).fillna(0)
    piv_pct = piv_sx.div(piv_sx.sum(axis=1), axis=0) * 100.0
    draw_heatmap(fig, ax, piv_pct.values, sq_st, ST, cmap="Blues", vmin=0, vmax=100,
                 clabel="Primary cluster (%)", fmt="{:.1f}", min_annot=2.0, cax=cax)
    ax.set_xlabel("SoupX-reclustered cluster (res 0.4)"); ax.set_ylabel("Primary cluster (res 0.4)")

def p7C(fig, ax):
    lo, hi = box_whisker_limits(meta, "Protoplasting_1", pad_lo=0.06, pad_hi=0.16)
    draw_box(ax, meta, "Protoplasting_1", "Protoplasting module score", ylim=(lo, hi))
    star_y = hi - 0.09 * (hi - lo)
    for i, s in enumerate(ST):
        p = proto_aud.loc[s, "p_adj_BH"]
        star = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else ""))
        if star:
            ax.text(i, star_y, star, ha="center", va="bottom", color="#B2182B", fontsize=10)

def p7D(fig, ax):
    f_cols = ["#C85A5A" if v < 70 else "#4C78A8" for v in np_ret["retention_pct"]]
    ax.bar(range(len(ST)), np_ret["retention_pct"].values, color=f_cols, width=0.64, edgecolor="#333333", linewidth=0.35)
    ax.axhline(70, color="#666666", linestyle="--", linewidth=0.7)
    for i, v in enumerate(np_ret["retention_pct"].values):
        ax.text(i, v + 2.0, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(range(len(ST))); ax.set_xticklabels(ST)
    ax.set_ylabel("Retained in matched cluster (%)"); ax.set_ylim(0, 118)
    ax.legend(handles=[
        mpatches.Patch(facecolor="#4C78A8", edgecolor="#333333", linewidth=0.35, label="Robust (≥70%)"),
        mpatches.Patch(facecolor="#C85A5A", edgecolor="#333333", linewidth=0.35, label="Digestion-sensitive (<70%)")
    ], loc="upper center", bbox_to_anchor=(0.5, 1.12), ncol=2, frameon=False, fontsize=8.0)

fig = plt.figure(figsize=(10.6, 8.2))
axA = fig.add_axes([0.08, 0.55, 0.37, 0.36])
axB = fig.add_axes([0.55, 0.55, 0.34, 0.36]); caxB = fig.add_axes([0.905, 0.57, 0.015, 0.32])
axC = fig.add_axes([0.08, 0.09, 0.37, 0.35])
axD = fig.add_axes([0.55, 0.09, 0.37, 0.35])
p7A(fig, axA); p7B(fig, axB, caxB); p7C(fig, axC); p7D(fig, axD)
tag(fig, axA, "A", dx=-0.045); tag(fig, axB, "B", dx=-0.045)
tag(fig, axC, "C", dx=-0.045); tag(fig, axD, "D", dx=-0.045)
save_composite(fig, FSUPP, "Figure_S6")
save_subpanel_svg(p7A, FSUPP, "Figure_S6A", (4.8, 4.4))
save_subpanel_svg(lambda f, a: p7B(f, a), FSUPP, "Figure_S6B", (5.4, 4.4))
save_subpanel_svg(p7C, FSUPP, "Figure_S6C", (5.2, 4.0))
save_subpanel_svg(p7D, FSUPP, "Figure_S6D", (5.2, 4.0))

# ==============================================================================
# SUPPLEMENTARY FIGURES S1-S5 (Zero overlaps, + individual subpanel SVGs!)
# ==============================================================================
# Fig S1: Clean 2x2 QC histograms (A,B) and cluster boxplots (C,D)
all_qc_p = REV / "03_qc_clustering/all_called_cell_qc.tsv"
if not all_qc_p.exists() and (REF / "all_called_cell_qc.tsv").exists():
    all_qc_p = REF / "all_called_cell_qc.tsv"
all_qc = pd.read_csv(all_qc_p, sep="\t") if all_qc_p.exists() else meta[["nFeature_RNA", "nCount_RNA"]].copy()

def ps1A(fig, ax):
    ax.hist(all_qc["nFeature_RNA"], bins=60, color="#AEBBCC", edgecolor="white", linewidth=0.2)
    ax.axvline(529, color="#C85A5A", linestyle="--", linewidth=1.0, label="QC cutoff = 529 genes")
    ax.set_xlabel("Detected genes per cell"); ax.set_ylabel("Cells"); ax.legend(frameon=False)

def ps1B(fig, ax):
    ax.hist(np.log10(all_qc["nCount_RNA"] + 1), bins=60, color="#AEBBCC", edgecolor="white", linewidth=0.2)
    ax.axvline(np.log10(801), color="#C85A5A", linestyle="--", linewidth=1.0, label="QC cutoff = 800 UMIs")
    ax.set_xlabel(r"$\log_{10}$(UMIs per cell + 1)"); ax.set_ylabel("Cells"); ax.legend(frameon=False)

def ps1C(fig, ax): draw_box(ax, meta, "nFeature_RNA", "Detected genes")
def ps1D(fig, ax): draw_box(ax, meta, "nCount_RNA", "Total UMIs")

fig, axes = plt.subplots(2, 2, figsize=(10.4, 7.6))
fig.subplots_adjust(left=0.09, right=0.96, bottom=0.09, top=0.93, wspace=0.28, hspace=0.38)
a, b, c, d = axes.flat
ps1A(fig, a); ps1B(fig, b); ps1C(fig, c); ps1D(fig, d)
for ax, lt in [(a, "A"), (b, "B"), (c, "C"), (d, "D")]: tag(fig, ax, lt)
save_composite(fig, FSUPP, "Figure_S1")
for fn, nm, sz in [(ps1A, "Figure_S1A", (5, 3.6)), (ps1B, "Figure_S1B", (5, 3.6)),
                   (ps1C, "Figure_S1C", (5, 3.6)), (ps1D, "Figure_S1D", (5, 3.6))]:
    save_subpanel_svg(fn, FSUPP, nm, sz)

# Fig S2: Resolution scan (A), PC sensitivity (B), Res 0.3 vs 0.4 heatmap (C), 30-NN coherence (D), Bootstrap (E), Silhouette (F)
res_df = pd.read_csv(REV / "03_qc_clustering/resolution_scan_metrics.tsv", sep="\t")
pc_df = pd.read_csv(REV / "03_qc_clustering/pc_sensitivity_res0.4.tsv", sep="\t")
ct34 = pd.read_csv(REV / "03_qc_clustering/res0.3_vs_res0.4_crosstab.tsv", sep="\t")
ct34["res0.3"] = ct34["res0.3"].map(lambda x: "R" + x[1:] if isinstance(x, str) and x.startswith("C") and x[1:].isdigit() else x)
ct34["res0.4"] = ct34["res0.4"].map(remap_qc)
nn_df = pd.read_csv(REV / "03_qc_clustering/same_state_neighbors.tsv", sep="\t")
nn_df["state"] = nn_df["state"].map(remap_qc)
boot_df = pd.read_csv(REV / "03_qc_clustering/bootstrap_1000.tsv", sep="\t")
boot_df["state"] = boot_df["state"].map(remap_qc)

def ps2A(fig, ax):
    ax.plot(res_df["resolution"], res_df["clusters"], color="#4C78A8", lw=1.2, marker="o", ms=4.8)
    ax.scatter([0.4], [len(ST)], color="#C85A5A", s=42, zorder=5)
    ax.axvline(0.4, color="#C85A5A", ls="--", lw=0.8)
    for r in res_df.itertuples():
        dx_lbl = 0.035 if abs(r.resolution - 0.4) < 1e-6 else 0.0
        ax.text(r.resolution + dx_lbl, r.clusters + 0.65, str(int(r.clusters)), ha="center", va="bottom", fontsize=7.6, bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.4}, zorder=6)
    ax.set_xlabel("Louvain resolution"); ax.set_ylabel("Clusters"); ax.set_xticks(res_df["resolution"]); ax.set_ylim(4, 23)

def ps2B(fig, ax):
    ax.bar(range(len(pc_df)), pc_df["ARI_vs_30PCs"], color="#59A14F", width=0.58, alpha=0.85, edgecolor="#333333", lw=0.35)
    for i, r in enumerate(pc_df.itertuples()):
        ax.text(i, r.ARI_vs_30PCs + 0.025, f"{r.ARI_vs_30PCs:.3f}\n(k={int(r.clusters)})", ha="center", va="bottom", fontsize=7.3)
    ax.set_xticks(range(len(pc_df))); ax.set_xticklabels([str(int(k)) for k in pc_df["n_pcs"]])
    ax.set_xlabel("Principal components (res 0.4)"); ax.set_ylabel("ARI vs. 30 PCs"); ax.set_ylim(0, 1.20)

def ps2C(fig, ax):
    c3_st = [f"R{i}" for i in range(8)]
    piv34 = ct34.pivot(index="res0.3", columns="res0.4", values="Freq").reindex(index=c3_st, columns=ST).fillna(0)
    draw_heatmap(fig, ax, piv34.values, ST, c3_st, cmap="Blues", vmin=0, vmax=piv34.values.max(),
                 clabel="Cells", fmt="{:.0f}", min_annot=1.0)
    ax.set_xlabel("Resolution 0.4 (C0–C8)"); ax.set_ylabel("Resolution 0.3 (R0–R7)")

def ps2D(fig, ax): draw_box(ax, nn_df, "same_state_nn30", "Same-state 30-NN fraction", ylim=(0, 1.05))
def ps2E(fig, ax): draw_box(ax, boot_df, "relative_displacement", "Normalized centroid displacement")
def ps2F(fig, ax):
    ax.plot(res_df["resolution"], res_df["mean_silhouette"], marker="o", color="#4C78A8", label="Mean silhouette")
    ax.plot(res_df["resolution"], res_df["median_silhouette"], marker="s", color="#59A14F", label="Median silhouette")
    ax.axvline(0.4, color="#C85A5A", ls="--", lw=0.8)
    ax.set_xlabel("Louvain resolution"); ax.set_ylabel("Silhouette width (30 PCs)"); ax.legend(frameon=False, fontsize=7.8)

fig, axes = plt.subplots(2, 3, figsize=(13.2, 8.0))
fig.subplots_adjust(left=0.06, right=0.96, bottom=0.09, top=0.92, wspace=0.32, hspace=0.38)
for ax, fn, lt in zip(axes.flat, [ps2A, ps2B, ps2C, ps2D, ps2E, ps2F], ["A", "B", "C", "D", "E", "F"]):
    fn(fig, ax); tag(fig, ax, lt, dx=-0.032)
save_composite(fig, FSUPP, "Figure_S2")
for fn, nm in [(ps2A, "Figure_S2A"), (ps2B, "Figure_S2B"), (ps2C, "Figure_S2C"),
               (ps2D, "Figure_S2D"), (ps2E, "Figure_S2E"), (ps2F, "Figure_S2F")]:
    save_subpanel_svg(fn, FSUPP, nm, (5.2, 4.0))

# Fig S3: Velocyto spliced UMIs, spliced fraction, positive spliced markers
vel_df = pd.read_csv(REV / "05_cycle_hormone_protoplast/spliced_unspliced_cell_qc.tsv", sep="\t")
vel_df["state"] = vel_df["state"].map(remap_qc)
vel_df["log_sp"] = np.log10(vel_df["spliced_UMIs"] + 1)
vel_df["sp_pct"] = 100.0 * vel_df["spliced_fraction"]
sp_cnt = pd.read_csv(REV / "06_enrichment_and_spliced/spliced_positive_marker_counts.tsv", sep="\t")
sp_cnt["state"] = sp_cnt["state"].map(remap_qc)
sp_cnt = sp_cnt.set_index("state").reindex(ST)
ps3A = lambda f, a: draw_box(a, vel_df, "log_sp", r"$\log_{10}$(spliced UMIs + 1)")
ps3B = lambda f, a: draw_box(a, vel_df, "sp_pct", "Mature spliced fraction (%)")
def ps3C(fig, ax):
    ax.bar(range(len(ST)), sp_cnt["positive_spliced_markers"].values, color=COL, width=0.62, edgecolor="#333333", lw=0.35)
    for i, v in enumerate(sp_cnt["positive_spliced_markers"].values):
        ax.text(i, v + 80, f"{v:,}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(range(len(ST))); ax.set_xticklabels(ST); ax.set_ylabel("Positive spliced markers"); ax.set_ylim(0, 5400)

fig = plt.figure(figsize=(10.2, 7.6))
gs = gridspec.GridSpec(2, 2, figure=fig, left=0.09, right=0.96, bottom=0.09, top=0.92, wspace=0.28, hspace=0.36)
a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[0, 1]); c = fig.add_subplot(gs[1, :])
ps3A(fig, a); ps3B(fig, b); ps3C(fig, c)
for ax, lt in [(a, "A"), (b, "B"), (c, "C")]: tag(fig, ax, lt)
save_composite(fig, FSUPP, "Figure_S3")
save_subpanel_svg(ps3A, FSUPP, "Figure_S3A", (5, 3.6))
save_subpanel_svg(ps3B, FSUPP, "Figure_S3B", (5, 3.6))
save_subpanel_svg(ps3C, FSUPP, "Figure_S3C", (8.4, 3.4))

# Fig S4: Functional enrichment background sensitivity (A: excluded mapped markers %, B: significant GO/KEGG terms detected)
bg = pd.read_csv(REV / "06_enrichment_and_spliced/enrichment_background_exclusion_audit.tsv", sep="\t")
bg["state"] = bg["state"].map(remap_qc)
bg = bg.set_index("state").reindex(ST)
enr_10 = pd.read_csv(REV / "06_enrichment_and_spliced/GO_KEGG_primary_consistent_ge10cells.tsv", sep="\t")
enr_1p = pd.read_csv(REV / "06_enrichment_and_spliced/GO_KEGG_primary_intermediate_ge1pct.tsv", sep="\t")
enr_5p = pd.read_csv(REV / "06_enrichment_and_spliced/GO_KEGG_primary_legacy_gt5pct.tsv", sep="\t")
for df_e in (enr_10, enr_1p, enr_5p):
    df_e["state"] = df_e["state"].map(remap_qc)
sig_10 = enr_10[enr_10["p_adjust_BH"] < 0.05].groupby("state").size().reindex(ST, fill_value=0)
sig_1p = enr_1p[enr_1p["p_adjust_BH"] < 0.05].groupby("state").size().reindex(ST, fill_value=0)
sig_5p = enr_5p[enr_5p["p_adjust_BH"] < 0.05].groupby("state").size().reindex(ST, fill_value=0)

def ps4A(fig, ax):
    x0 = np.arange(len(ST)); w = 0.26
    ax.bar(x0 - w, bg["consistent_ge10cells_excluded_pct"], width=w, color="#59A14F", edgecolor="#333333", lw=0.35, label="≥10 cells (20,288)")
    ax.bar(x0, bg["intermediate_ge1pct_excluded_pct"], width=w, color="#4C78A8", edgecolor="#333333", lw=0.35, label="≥1% cells (17,847)")
    ax.bar(x0 + w, bg["legacy_gt5pct_excluded_pct"], width=w, color="#C85A5A", edgecolor="#333333", lw=0.35, label=">5% cells (13,566)")
    ax.set_xticks(x0); ax.set_xticklabels(ST); ax.set_ylabel("Excluded mapped markers (%)")
    ax.set_ylim(0, max(bg["legacy_gt5pct_excluded_pct"].max() * 1.24, 22))
    ax.legend(frameon=False, loc="upper left", ncol=3, fontsize=8.0)

def ps4B(fig, ax):
    x0 = np.arange(len(ST)); w = 0.26
    ax.bar(x0 - w, sig_10.values, width=w, color="#59A14F", edgecolor="#333333", lw=0.35, label=f"≥10 cells (total {int(sig_10.sum())})")
    ax.bar(x0, sig_1p.values, width=w, color="#4C78A8", edgecolor="#333333", lw=0.35, label=f"≥1% cells (total {int(sig_1p.sum())})")
    ax.bar(x0 + w, sig_5p.values, width=w, color="#C85A5A", edgecolor="#333333", lw=0.35, label=f">5% cells (total {int(sig_5p.sum())})")
    ax.set_xticks(x0); ax.set_xticklabels(ST); ax.set_xlabel("Transcriptional cluster (C0–C8)")
    ax.set_ylabel("Significant GO/KEGG terms (BH P < 0.05)")
    ax.set_ylim(0, max(sig_10.max() * 1.22, 50))
    ax.legend(frameon=False, loc="upper left", ncol=3, fontsize=8.0)

fig = plt.figure(figsize=(10.0, 7.6))
gs = gridspec.GridSpec(2, 1, figure=fig, left=0.10, right=0.96, bottom=0.09, top=0.93, hspace=0.36)
a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[1, 0])
ps4A(fig, a); ps4B(fig, b)
for ax, lt in [(a, "A"), (b, "B")]: tag(fig, ax, lt)
save_composite(fig, FSUPP, "Figure_S4")
save_subpanel_svg(ps4A, FSUPP, "Figure_S4A", (8.2, 3.6))
save_subpanel_svg(ps4B, FSUPP, "Figure_S4B", (8.2, 3.6))

# Fig S5: Cytokinin (A, B), SoupX hormone concordance with clean non-overlapping labels (C), SoupX rho=0.20 (D)
h_sx_raw = pd.read_csv(REV / "04_soupx_reanalysis/soupx_hormone_scores_cont.tsv", sep="\t")
sx_ret_map = pd.read_csv(REV / "04_soupx_reanalysis/soupx_state_retention_cont.tsv", sep="\t")
sc_to_c = dict(zip(sx_ret_map["best_soupx_state"].map(remap_qc), sx_ret_map["original_state"].map(remap_qc)))
h_sx = h_sx_raw[(h_sx_raw["grouping"] == "soupx_state") & (h_sx_raw["phase"] == "all")].copy()
h_sx["state"] = h_sx["state"].map(remap_qc).map(sc_to_c)
h_sx = h_sx.dropna(subset=["state"]).copy()
ct_r20 = pd.read_csv(REV / "04_soupx_reanalysis/crosstab_original_vs_soupx_rho20.tsv", sep="\t")
ct_r20["original"] = ct_r20["original"].map(remap_qc)
ct_r20["soupx"] = ct_r20["soupx"].map(remap_qc)

ps5A = lambda f, a: draw_box(a, meta, "cytokinin_signaling_1", "Cytokinin module score")
def ps5B(fig, ax):
    offs = {"G1": -0.22, "S": 0.0, "G2M": 0.22}
    yvals = []
    for p in PH:
        d = h_sum[(h_sum["set"] == "cytokinin_signaling") & (h_sum["phase"] == p)].set_index("state").reindex(ST)
        xs = np.arange(len(ST)) + offs[p]
        ax.vlines(xs, d["q25"], d["q75"], color=PC_MAP[p], lw=0.95)
        ax.scatter(xs, d["median"], color=PC_MAP[p], s=14, zorder=3, label=p)
        yvals.extend(d["q25"].dropna().tolist() + d["q75"].dropna().tolist())
    lo, hi = min(yvals), max(yvals)
    ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.14 * (hi - lo))
    ax.set_xticks(range(len(ST))); ax.set_xticklabels(ST); ax.set_ylabel("Median score and IQR")
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.13), fontsize=8.0)

def ps5C(fig, ax):
    # Clean ranked dumbbell/paired comparison (zero overlapping scatter text!) for response_auxin & auxin_signaling
    a = h_sum[(h_sum["set"] == "response_auxin") & (h_sum["phase"] == "all")].set_index("state")["median"].reindex(ST)
    b = h_sx[h_sx["set"] == "response_auxin"].set_index("state")["median"].reindex(ST)
    r_val = np.corrcoef(a.values, b.values)[0, 1]
    xs = np.arange(len(ST))
    ax.plot(xs, a.values, marker="o", color="#4C78A8", lw=1.1, ms=4.5, label="Primary")
    ax.plot(xs, b.values, marker="s", color="#C85A5A", lw=1.1, ls="--", ms=4.2, label="SoupX-reclustered")
    ax.set_xticks(xs); ax.set_xticklabels(ST); ax.set_ylabel("Response-to-auxin median")
    ax.text(0.97, 0.72, f"r = {r_val:.3f}", transform=ax.transAxes, ha="right", va="top", fontsize=8.4, bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 1.0})
    ax.legend(frameon=False, loc="upper right", fontsize=7.8)

def ps5D(fig, ax):
    sq12 = sorted(ct_r20["soupx"].unique(), key=lambda x: int(x[2:]))
    piv20 = ct_r20.pivot(index="original", columns="soupx", values="Freq").reindex(index=ST, columns=sq12).fillna(0)
    piv20_pct = piv20.div(piv20.sum(axis=1), axis=0) * 100.0
    draw_heatmap(fig, ax, piv20_pct.values, sq12, ST, cmap="Blues", vmin=0, vmax=100,
                 clabel="Primary cluster (%)", fmt="{:.0f}", min_annot=4.0)
    ax.set_xlabel("SoupX (ρ = 0.20) reclustered cluster"); ax.set_ylabel("Primary cluster")

fig, axes = plt.subplots(2, 2, figsize=(10.8, 8.2))
fig.subplots_adjust(left=0.09, right=0.94, bottom=0.09, top=0.92, wspace=0.30, hspace=0.36)
for ax, fn, lt in zip(axes.flat, [ps5A, ps5B, ps5C, ps5D], ["A", "B", "C", "D"]):
    fn(fig, ax); tag(fig, ax, lt)
save_composite(fig, FSUPP, "Figure_S5")
for fn, nm in [(ps5A, "Figure_S5A"), (ps5B, "Figure_S5B"), (ps5C, "Figure_S5C"), (ps5D, "Figure_S5D")]:
    save_subpanel_svg(fn, FSUPP, nm, (5.2, 3.8))

print("EXACT_ORIGINAL_LAYOUT_AND_ALL_SUBPANEL_SVGS_DONE")
