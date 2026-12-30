#!/usr/bin/env python3
from pathlib import Path
import json
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter
import docx
from docx.shared import Inches, Pt

import os
PKG_DIR = Path(__file__).resolve().parent.parent
REV = Path(os.environ.get("WORK_DIR", str(PKG_DIR)))
REF = Path(os.environ.get("REF_DIR", str(PKG_DIR / "reference")))
OTAB = REV / "08_tables"
OTAB.mkdir(parents=True, exist_ok=True)

def remap_qc(val):
    if isinstance(val, str):
        if val.startswith("SQ") and val[2:].isdigit():
            return "SC" + val[2:]
        if val.startswith("Q") and val[1:].isdigit():
            return "C" + val[1:]
    return val

def remap_cols(df, cols):
    df = df.copy()
    for c in cols:
        if c in df.columns:
            df[c] = df[c].map(remap_qc)
    return df

wb = openpyxl.Workbook()
wb.remove(wb.active)

hdr_fill = PatternFill("solid", fgColor="1F4E78")
hdr_font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
title_font = Font(name="Calibri", size=11, bold=True, color="1F4E78")
body_font = Font(name="Calibri", size=10)

def add_sheet(name, title, df):
    ws = wb.create_sheet(title=name)
    ws.cell(1, 1, title).font = title_font
    cols = list(df.columns)
    for j, c in enumerate(cols, 1):
        cell = ws.cell(2, j, str(c))
        cell.font = hdr_font
        cell.fill = hdr_fill
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for i, row in enumerate(df.itertuples(index=False), 3):
        for j, val in enumerate(row, 1):
            if pd.isna(val):
                val = ""
            cell = ws.cell(i, j, val)
            cell.font = body_font
    ws.freeze_panes = "A3"
    ws.auto_filter.ref = f"A2:{get_column_letter(len(cols))}{len(df)+2}"
    for j, c in enumerate(cols, 1):
        max_len = max([len(str(c))] + [len(str(v)) for v in df.iloc[:100, j-1].tolist()])
        ws.column_dimensions[get_column_letter(j)].width = min(max(max_len + 3, 12), 45)

# Table S1: Sequencing, v3 whitelist, organelle audit, QC
qc_p = REV / "03_qc_clustering/qc_doublet_summary.json"
qc = json.loads((qc_p if qc_p.exists() else REF / "qc_doublet_summary.json").read_text())
org = json.loads((REV / "02_organelle_audit/organelle_read_summary.json").read_text())
star_sum = dict(line.strip().split(",", 1) for line in (REV / "01_starsolo_v3/Solo.out/Gene/Summary.csv").read_text().splitlines() if "," in line)
t1 = pd.DataFrame([
    ("Total read pairs", int(star_sum["Number of Reads"])),
    ("Uniquely mapped read pairs (Qu-1 nuclear assembly)", org["uniquely_mapped_reads"]),
    ("Uniquely mapped reads (%)", round(100 * org["uniquely_mapped_reads"] / org["total_input_reads"], 2)),
    ("Valid cell barcodes (official 10x v3 whitelist, %)", round(100 * float(star_sum["Reads With Valid Barcodes"]), 2)),
    ("Q30 barcode and UMI bases (%)", round(100 * float(star_sum["Q30 Bases in CB+UMI"]), 2)),
    ("Q30 RNA bases (%)", round(100 * float(star_sum["Q30 Bases in RNA read"]), 2)),
    ("Sequencing saturation (%)", round(100 * float(star_sum["Sequencing Saturation"]), 2)),
    ("STAR-unmapped reads aligned to P. simonii chloroplast (NC_037418.1)", org["unmapped_mapped_to_cp"]),
    ("Chloroplast-aligned reads (% of all input reads)", org["cp_pct_of_all_reads"]),
    ("STAR-unmapped reads aligned to P. tremula mitochondrion (NC_028096.1)", org["unmapped_mapped_to_mt"]),
    ("Mitochondrial-aligned reads (% of all input reads)", org["mt_pct_of_all_reads"]),
    ("Called cell-containing droplets (EmptyDrops_CR)", qc["called_cells"]),
    ("Minimum detected genes per cell threshold", qc["gene_threshold"]),
    ("Minimum UMIs per cell threshold", qc["UMI_threshold"]),
    ("Cells excluded by gene/UMI QC", qc["cells_excluded_by_primary_qc"]),
    ("Cells passing gene and UMI QC", qc["cells_after_primary_qc"]),
    ("Predicted doublets excluded (DoubletDetection)", qc["predicted_doublets"]),
    ("Cells with unresolved doublet status excluded", qc["unresolved_doublet_status"]),
    ("Residual whitelist-colliding non-spliced artifact droplets excluded (spliced/exonic UMI < 0.20)", qc.get("residual_whitelist_artifact_droplets_excluded", 0)),
    ("Minimum spliced/exonic UMI ratio among retained cells", round(qc["min_spliced_to_gene_umi_retained"], 4) if qc.get("min_spliced_to_gene_umi_retained") is not None else "NA"),
    ("Minimum UMI/gene ratio among retained cells", round(qc["min_umi_per_gene_retained"], 4)),
    ("Cells retained for primary analysis", qc["retained_cells"]),
    ("Median detected genes per retained cell", qc["median_genes_retained"]),
    ("Median UMIs per retained cell", qc["median_UMIs_retained"]),
    ("Reference genome size (bp)", 397894762),
    ("Annotated Qu-1 genes", 37331),
    ("Independent sequenced samples", 1),
    ("SoupX default autoEstCont rho (tfidfMin=1.0; <10 markers/estimates, unstable warning)", 0.488),
    ("SoupX stricter-marker rho (tfidfMin ≥ 1.2)", "NA (insufficient mutually exclusive markers)"),
], columns=["Metric", "Value"])
add_sheet("Table S1", "Table S1. Sequencing, 10x v3 quantification, organellar read assessment, and quality control", t1)

# Table S2: Cluster composition, quality, stability, and cell-cycle phase counts
s3 = remap_cols(pd.read_csv(REV / "03_qc_clustering/state_summary_core.tsv", sep="\t"), ["state"])
ph = remap_cols(pd.read_csv(REV / "05_cycle_hormone_protoplast/state_phase_counts.tsv", sep="\t"), ["state"])
ph_piv = ph.pivot(index="state", columns="phase", values="Freq").reset_index()
mk = remap_cols(pd.read_csv(REV / "03_qc_clustering/markers_resolution0.4.tsv", sep="\t"), ["cluster"])
pos = mk[(mk["p_val_adj"] < 0.05) & (mk["avg_log2FC"] > 0.25)].copy()
mk_cnt = pos.groupby("cluster").size().reset_index(name="positive_markers")
desc_map = {
    "C0": "Auxin-response & kinase signaling associated",
    "C1": "Ribosome & translation associated",
    "C2": "Auxin-activated signaling & transcription associated",
    "C3": "Low-UMI / TCA & ribosome-biogenesis associated",
    "C4": "Secondary metabolism & phenylpropanoid associated",
    "C5": "Cell-wall polygalacturonase & phosphatase associated",
    "C6": "Heat-shock chaperone & ER proteostasis associated",
    "C7": "Mitotic / microtubule & G2/M associated",
    "C8": "Chromatin / nucleosome & DNA-replication associated",
}
s3["descriptive_association"] = s3["state"].map(desc_map)
s3 = s3.merge(ph_piv, on="state", how="left").merge(mk_cnt, left_on="state", right_on="cluster", how="left").drop(columns=["cluster"])
add_sheet("Table S2", "Table S2. Transcriptional cluster composition, QC, stability, and inferred cell-cycle phases (C0-C8)", s3)

# Table S3: Resolution scan, PC sensitivity, unresolved inclusion
r4 = pd.read_csv(REV / "03_qc_clustering/resolution_scan_metrics.tsv", sep="\t")
r4.insert(0, "analysis", "Resolution_scan_30PCs")
p4 = pd.read_csv(REV / "03_qc_clustering/pc_sensitivity_res0.4.tsv", sep="\t")
p4.insert(0, "analysis", "PC_sensitivity_res0.4")
u4_p = REV / "03_qc_clustering/unresolved_inclusion_summary.tsv"
if not u4_p.exists():
    u4_p = REF / "unresolved_inclusion_summary.tsv"
t4_parts = [r4, p4]
if u4_p.exists():
    u4 = pd.read_csv(u4_p, sep="\t")
    u4.insert(0, "analysis", "Unresolved_doublet_inclusion")
    t4_parts.append(u4)
t4 = pd.concat(t4_parts, ignore_index=True)
add_sheet("Table S3", "Table S3. Clustering stability across Louvain resolutions, PC counts, and unresolved-doublet inclusion", t4)

# Table S4: Positive markers (C0-C8)
rbh = pd.read_csv(REF / "strict_one_to_one_RBH.tsv", sep="\t")
rbh_map = dict(zip(rbh["query"], rbh["subject"]))
pos["ptri_1to1_homolog"] = pos["gene"].map(rbh_map)
add_sheet("Table S4", "Table S4. Positive marker genes across C0-C8 (Bonferroni P < 0.05, log2FC > 0.25, min.pct ≥ 0.10)", pos)

# Table S5: C7 (Mitotic) vs C8 (Chromatin/Replication) DE (Primary, NoTail, SoupX)
d_all = pd.read_csv(REV / "05_cycle_hormone_protoplast/DE_mitotic_vs_chromatin_all.tsv", sep="\t")
d_nt  = pd.read_csv(REV / "05_cycle_hormone_protoplast/DE_mitotic_vs_chromatin_notail.tsv", sep="\t")
d_sx  = pd.read_csv(REV / "05_cycle_hormone_protoplast/DE_mitotic_vs_chromatin_soupx_reclustered.tsv", sep="\t")
sig_genes = sorted(set(d_all.loc[d_all["p_val_adj"]<0.05, "gene"]) | set(d_nt.loc[d_nt["p_val_adj"]<0.05, "gene"]) | set(d_sx.loc[d_sx["p_val_adj"]<0.05, "gene"]))
t6 = d_all[d_all["gene"].isin(sig_genes)][["gene","avg_log2FC","pct.1","pct.2","p_val","p_val_adj"]].rename(columns=lambda c: c if c=="gene" else f"primary_{c}")
t6 = t6.merge(d_nt[d_nt["gene"].isin(sig_genes)][["gene","avg_log2FC","p_val_adj"]].rename(columns={"avg_log2FC":"notail_log2FC","p_val_adj":"notail_padj"}), on="gene", how="outer")
t6 = t6.merge(d_sx[d_sx["gene"].isin(sig_genes)][["gene","avg_log2FC","p_val_adj"]].rename(columns={"avg_log2FC":"soupx_recl_log2FC","p_val_adj":"soupx_recl_padj"}), on="gene", how="outer")
t6["ptri_1to1_homolog"] = t6["gene"].map(rbh_map)
t6 = t6.sort_values("primary_p_val_adj")
add_sheet("Table S5", "Table S5. Differential expression between C7 (Mitotic) and C8 (Chromatin/Replication) across primary, upper-tail-excluded, and SoupX-reclustered datasets", t6)

# Table S6: Cell-cycle regression sensitivity & expanded cycle/chromatin scores
reg_s = remap_cols(pd.read_csv(REV / "05_cycle_hormone_protoplast/cycle_regression_summary.tsv", sep="\t"), ["mitotic_state", "chromatin_state"])
exp_s = remap_cols(pd.read_csv(REV / "05_cycle_hormone_protoplast/expanded_cycle_chromatin_scores_by_state.tsv", sep="\t"), ["state"])
t7 = pd.concat([reg_s.assign(section="Regression_branches"), exp_s.assign(section="Expanded_module_scores")], ignore_index=True)
add_sheet("Table S6", "Table S6. Cell-cycle regression sensitivity (4 branches) and expanded proliferation/chromatin module scores", t7)

# Table S7: Enrichment background audit & primary consistent GO/KEGG (BH < 0.05)
bg_a = remap_cols(pd.read_csv(REV / "06_enrichment_and_spliced/enrichment_background_exclusion_audit.tsv", sep="\t"), ["state"])
bg_a = bg_a.rename(columns=lambda c: c.replace("legacy_gt5pct", "strict_gt5pct"))
add_sheet("Table S7a_BG_Audit", "Table S7a. Functional enrichment background sensitivity comparison (≥10 cells vs. ≥1% vs. >5% global detection)", bg_a)
enr_p = remap_cols(pd.read_csv(REV / "06_enrichment_and_spliced/GO_KEGG_primary_consistent_ge10cells.tsv", sep="\t"), ["state"])
enr_p_sig = enr_p[enr_p["p_adjust_BH"] < 0.05].sort_values(["state", "p_adjust_BH"])
add_sheet("Table S7b_GO_KEGG", "Table S7b. Significant GO and KEGG enrichment across C0-C8 (consistent ≥10-cell universe, 20,288 mapped GeneIDs, BH P < 0.05)", enr_p_sig)

# Table S8: SoupX diagnostics, reclustering retention, and SoupX GO/KEGG
sx_sum = pd.read_csv(REV / "04_soupx_reanalysis/soupx_reanalysis_summary.tsv", sep="\t")
sx_tf  = pd.read_csv(REV / "04_soupx_reanalysis/soupx_tfidf_sensitivity.tsv", sep="\t")
sx_ret = remap_cols(pd.read_csv(REV / "04_soupx_reanalysis/soupx_state_retention_cont.tsv", sep="\t"), ["original_state", "best_soupx_state"])
sx_mk_all = remap_cols(pd.read_csv(REV / "04_soupx_reanalysis/soupx_markers_res0.4_cont.tsv", sep="\t"), ["cluster"])
rep_pairs = [("SC0", "QuPop24429"), ("SC5", "QuPop16843"), ("SC5", "QuPop16842"), ("SC6", "QuPop07216"), ("SC6", "QuPop01811"), ("SC7", "QuPop34224"), ("SC8", "QuPop04665")]
sx_rep = pd.concat([sx_mk_all[(sx_mk_all["cluster"] == cl) & (sx_mk_all["gene"] == g)] for cl, g in rep_pairs], ignore_index=True)
sx_rep = sx_rep[["cluster", "gene", "pct.1", "pct.2", "avg_log2FC", "p_val_adj"]].rename(columns={"cluster": "best_soupx_state", "pct.1": "pct_in_cluster", "pct.2": "pct_outside_cluster"})
t9a = pd.concat([sx_sum.assign(section="Reclustering_summary"), sx_tf.assign(section="tfidfMin_sweep"), sx_ret.assign(section="Cluster_retention_cont"), sx_rep.assign(section="Representative_markers_SoupX_cont")], ignore_index=True)
add_sheet("Table S8a_SoupX_Diag", "Table S8a. SoupX ambient RNA diagnostics, tfidfMin sensitivity, reclustering retention, and representative marker detection frequencies (continuous rho = 0.488)", t9a)
enr_sx = remap_cols(pd.read_csv(REV / "06_enrichment_and_spliced/GO_KEGG_soupx_reclustered_consistent_ge10cells.tsv", sep="\t"), ["state"])
enr_sx_sig = enr_sx[enr_sx["p_adjust_BH"] < 0.05].sort_values(["state", "p_adjust_BH"])
add_sheet("Table S8b_SoupX_Enr", "Table S8b. Significant GO and KEGG enrichment on SoupX-reclustered clusters (SC0-SC9, BH P < 0.05)", enr_sx_sig)

# Table S9: Systematic protoplasting audit & protoplast-removed retention
pr_a = remap_cols(pd.read_csv(REV / "05_cycle_hormone_protoplast/protoplasting_systematic_audit.tsv", sep="\t"), ["state"])
pr_r = remap_cols(pd.read_csv(REV / "05_cycle_hormone_protoplast/protoplast_removed_state_retention.tsv", sep="\t"), ["state"])
t10 = pr_a.merge(pr_r[["state", "best_np_cluster", "shared", "retention_pct"]], on="state", how="left")
add_sheet("Table S9", "Table S9. Protoplasting-response enrichment and protoplast-gene-excluded reclustering retention across C0-C8", t10)

# Table S10: Depth-matched C3 marker validation
t11 = remap_cols(pd.read_csv(REV / "05_cycle_hormone_protoplast/depth_matched_lowUMI_state_markers.tsv", sep="\t"), ["state", "cluster"])
add_sheet("Table S10", "Table S10. Depth-matched validation of top 20 C3 markers (692 UMI- and gene-matched cell pairs)", t11)

# Table S11: Velocyto spliced/unspliced medians & 6 functional categories
v_med = remap_cols(pd.read_csv(REV / "05_cycle_hormone_protoplast/spliced_unspliced_state_medians.tsv", sep="\t"), ["state"])
v_mk  = remap_cols(pd.read_csv(REV / "06_enrichment_and_spliced/spliced_positive_marker_counts.tsv", sep="\t"), ["state"])
v_cat = remap_cols(pd.read_csv(REV / "06_enrichment_and_spliced/spliced_functional_categories.tsv", sep="\t"), ["state"])
t12 = pd.concat([v_med.merge(v_mk, on="state").assign(section="Velocyto_cluster_medians"), v_cat.assign(section="Six_functional_categories")], ignore_index=True)
add_sheet("Table S11", "Table S11. Velocyto spliced/unspliced read metrics and six annotation-derived functional categories", t12)

# Table S12: Hormone gene sets & detection
h_mem = pd.read_csv(REF / "homology_transferred_hormone_members.tsv", sep="\t")
h_det = pd.read_csv(REV / "05_cycle_hormone_protoplast/hormone_gene_detection.tsv", sep="\t")
t13 = h_mem.merge(h_det, left_on=["set", "Qu1_gene"], right_on=["set", "gene"], how="left").drop(columns=["gene"])
add_sheet("Table S12", "Table S12. One-to-one homology-transferred hormone-associated gene sets and detection frequencies", t13)

# Table S13: Hormone score summaries (primary, SoupX, correlations)
h_sc  = remap_cols(pd.read_csv(REV / "05_cycle_hormone_protoplast/hormone_state_phase_scores.tsv", sep="\t"), ["state"]).assign(branch="Primary")
h_sx  = pd.read_csv(REV / "04_soupx_reanalysis/soupx_hormone_scores_cont.tsv", sep="\t")
h_sx  = remap_cols(h_sx[h_sx["grouping"] == "soupx_state"].drop(columns=["grouping"]), ["state"]).assign(branch="SoupX_reclustered")
h_cor = pd.read_csv(REV / "05_cycle_hormone_protoplast/hormone_correlations.tsv", sep="\t").assign(branch="Covariate_correlations")
t14 = pd.concat([h_sc, h_sx, h_cor], ignore_index=True)
add_sheet("Table S13", "Table S13. Hormone-associated module scores across clusters and phases (primary C0-C8 and SoupX-reclustered SC0-SC9) and covariate correlations", t14)

# Table S14: C5 vs C4 and C5 vs C6 pairwise DE (res 0.3 -> 0.4 emergence of C5)
p54 = REV / "03_qc_clustering/pairwise_DE_C5_vs_C4.tsv"
p56 = REV / "03_qc_clustering/pairwise_DE_C5_vs_C6.tsv"
p65 = REV / "03_qc_clustering/pairwise_DE_C6_vs_C5.tsv"
de54 = pd.read_csv(p54 if p54.exists() else REV / "03_qc_clustering/pairwise_DE_Q5_vs_Q4.tsv", sep="\t")
if p56.exists():
    de56 = pd.read_csv(p56, sep="\t")
elif p65.exists():
    de56 = pd.read_csv(p65, sep="\t")
    de56["avg_log2FC"] = -de56["avg_log2FC"]
    if "pct.1" in de56.columns and "pct.2" in de56.columns:
        de56["pct.1"], de56["pct.2"] = de56["pct.2"].copy(), de56["pct.1"].copy()
    if "ident1" in de56.columns and "ident2" in de56.columns:
        de56["ident1"], de56["ident2"] = de56["ident2"].copy(), de56["ident1"].copy()
else:
    de56 = pd.read_csv(REV / "03_qc_clustering/pairwise_DE_Q5_vs_Q6.tsv", sep="\t")
de15 = pd.concat([de54.assign(comparison="C5_vs_C4"), de56.assign(comparison="C5_vs_C6")], ignore_index=True)
de15 = remap_cols(de15, [c for c in de15.columns if c not in ("gene", "ptri_1to1_homolog")])
de15 = de15[(de15["p_val_adj"] < 0.05) & (de15["avg_log2FC"].abs() > 0.25)].copy()
de15["ptri_1to1_homolog"] = de15["gene"].map(rbh_map)
de15 = de15.sort_values(["comparison", "p_val_adj"])
add_sheet("Table S14", "Table S14. Pairwise differential expression between C5 and C4 and between C5 and C6 at Louvain resolution 0.4", de15)

xlsx_out = OTAB / "Supplementary_Tables_S1-S14_Revised.xlsx"
wb.save(xlsx_out)
print("Saved Excel:", xlsx_out)

# Build Supplementary_Figures_S1-S6_Revised.docx
doc = docx.Document()
style = doc.styles["Normal"]
style.font.name = "Times New Roman"
style.font.size = Pt(10.5)

h = doc.add_heading("Supplementary Figures", level=1)
supp_specs = [
    ("Figure_S1.png",
     "Figure S1. Quality control profiles of Qu-1 single-cell RNA-seq data. "
     "(A,B) Distributions of detected genes and log10(UMIs + 1) across 8,751 called cell-containing droplets prior to primary filtering; dashed red lines mark minimum thresholds of 529 detected genes and 800 UMIs per cell. "
     "(C,D) Distributions of detected genes and total UMIs across the 9 retained transcriptional clusters (C0–C8; n = 7,242 cells)."),
    ("Figure_S2.png",
     "Figure S2. Clustering stability across Louvain resolutions, principal components, neighborhood coherence, and bootstrap resampling. "
     "(A) Number of Louvain clusters across resolutions 0.2 to 1.2 (30 PCs); dashed red line indicates resolution 0.4 (9 clusters). "
     "(B) Adjusted Rand index (ARI) and cluster counts across 15–50 principal components at resolution 0.4 relative to the 30-PC partition. "
     "(C) Cell-by-cell correspondence between resolution 0.3 (R0–R7) and resolution 0.4 (C0–C8; ARI = 0.937). "
     "(D) Fraction of each cell's 30 nearest neighbors assigned to the same transcriptional cluster across C0–C8. "
     "(E) Relative 10%-trimmed centroid displacement across 1,000 within-cluster 80% bootstrap replicates. "
     "(F) Mean and median silhouette widths in 30-PC space across resolutions 0.2–1.2."),
    ("Figure_S3.png",
     "Figure S3. Velocyto spliced-count distributions and positive spliced markers across C0–C8. "
     "(A) Distribution of log10(spliced UMIs + 1) per cell across all 9 clusters. "
     "(B) Mature spliced read fraction (% of spliced + unspliced + ambiguous UMIs) across C0–C8 (medians 91.6%–93.8%). "
     "(C) Number of positive spliced-count markers per cluster (Wilcoxon one-versus-rest, BH-adjusted P < 0.05, log2FC > 0.25, detection ≥ 10%)."),
    ("Figure_S4.png",
     "Figure S4. Functional enrichment background sensitivity across three global expression thresholds. "
     "(A) Percentage of one-to-one homology-mapped positive markers excluded under three global background universes: ≥10 cells (20,288 genes, 0% excluded; primary), ≥1% of cells (17,847 genes), and >5% of cells (13,566 genes). "
     "(B) Number of significant GO and KEGG terms (BH-adjusted P < 0.05) detected per cluster across C0–C8 under the same three background universes (totals: 930, 831, and 668 terms, respectively)."),
    ("Figure_S5.png",
     "Figure S5. Cytokinin-activated signaling scores, SoupX hormone concordance, and conservative SoupX (rho = 0.20) reclustering. "
     "(A) Distribution of cytokinin-activated signaling module scores (55 mapped genes) across C0–C8. "
     "(B) Phase-stratified medians and interquartile ranges of cytokinin-activated signaling scores. "
     "(C) Cluster-level median response-to-auxin scores comparing each primary cluster (C0–C8) against its best-matching cluster after continuous SoupX reclustering (SC0–SC8; Pearson r = 0.984). "
     "(D) Correspondence between primary clusters (C0–C8) and clusters obtained from de novo reclustering after conservative SoupX ambient RNA subtraction at rho = 0.20 (11 clusters SC0–SC10, ARI = 0.827)."),
    ("Figure_S6.png",
     "Figure S6. Robustness of Qu-1 transcriptional clusters to full SoupX ambient RNA reanalysis and protoplast-isolation gene exclusion. "
     "(A) UMAP embedding computed de novo from SoupX-adjusted counts (rho = 0.488), colored by primary clusters (C0–C8) and labeled by SoupX-reclustered clusters (SC0–SC9; ARI = 0.972). "
     "(B) Percentage of cells from each primary cluster assigned to each SoupX-reclustered cluster (92.3%–100.0% diagonal retention). "
     "(C) Protoplasting-responsive module score (1,161 Qu-1 homologs of Denyer et al. [8]) across C0–C8; asterisks mark BH-adjusted hypergeometric enrichment among cluster markers (** P < 0.01, *** P < 0.001). "
     "(D) Cluster retention after removing all 1,161 protoplasting-responsive genes prior to HVG selection and reclustering (ARI = 0.827), showing robustness of eight clusters (≥87.5%) and partial sensitivity of C5 (47.7%)."),
]

for idx, (fname, caption) in enumerate(supp_specs):
    img_path = REV / "07_figures/supp" / fname
    if idx > 0:
        doc.add_page_break()
    doc.add_picture(str(img_path), width=Inches(6.3))
    p = doc.add_paragraph(caption)
    p.paragraph_format.space_before = Pt(6)

docx_out = OTAB / "Supplementary_Figures_S1-S6_Revised.docx"
doc.save(docx_out)
print("Saved Supp Fig Docx:", docx_out)
