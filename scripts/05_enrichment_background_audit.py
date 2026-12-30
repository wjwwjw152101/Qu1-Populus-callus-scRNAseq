#!/usr/bin/env python3
"""
Step 05: Functional enrichment background sensitivity audit (>=10 cells vs. >=1% vs. >5%
global detection), GO/KEGG enrichment on primary, SoupX-reclustered, and pairwise DE sets,
and Velocyto spliced-count positive markers and 6 functional categories.

Environment variables:
  WORK_DIR : Base working directory (default: parent of scripts/)
  REF_DIR  : Directory with bundled reference tables (default: $WORK_DIR/reference)
"""
from pathlib import Path
import os
import json
import glob

os.environ.update(OMP_NUM_THREADS="4", OPENBLAS_NUM_THREADS="4", MKL_NUM_THREADS="4")
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse, io
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

SCRIPT_DIR = Path(__file__).resolve().parent
WORK_DIR = Path(os.environ.get("WORK_DIR", SCRIPT_DIR.parent))
REF_DIR = Path(os.environ.get("REF_DIR", WORK_DIR / "reference"))
O = WORK_DIR / "06_enrichment_and_spliced"
O.mkdir(parents=True, exist_ok=True)

# 1. Load strict 1:1 RBH mapping & GO/KEGG annotation tables
rbh = pd.read_csv(REF_DIR / "strict_one_to_one_RBH.tsv", sep="\t")
mapping = dict(zip(rbh["query"], rbh["subject"].str.replace("^LOC", "", regex=True)))

go_df = pd.read_csv(REF_DIR / "populus_gene2go.tsv", sep="\t", header=None, dtype=str)
go_df = go_df[(go_df[0] == "3694") & ~go_df[4].fillna("").str.contains("NOT")]
go_names = dict(zip(go_df[2], go_df[5]))

kegg_df = pd.read_csv(REF_DIR / "KEGG_TERM2GENE_pop.tsv", sep="\t", dtype=str)
kegg_name_file = REF_DIR / "KEGG_TERM2NAME_pop.tsv"
kegg_names = dict(zip(*pd.read_csv(kegg_name_file, sep="\t", dtype=str).iloc[:, :2].values.T)) if kegg_name_file.exists() else {}

annotations = {
    "GO": {t: set(d[1]) for t, d in go_df.groupby(2)},
    "KEGG": {t: set(d.iloc[:, 1]) for t, d in kegg_df.groupby(kegg_df.columns[0])},
}

# 2. Load retained singlet raw counts (either Step 01 h5ad or released 10x matrix)
h5ad_path = WORK_DIR / "03_qc_clustering/post_doublet_raw_counts.h5ad"
if h5ad_path.exists():
    adata = sc.read_h5ad(h5ad_path)
else:
    adata = sc.read_10x_mtx(WORK_DIR / "matrices/primary_7242_raw", var_names="gene_ids")

n_cells = adata.n_obs
det_cells = np.asarray((adata.X > 0).sum(axis=0)).ravel()
det_frac = det_cells / n_cells

backgrounds = {
    "consistent_ge10cells": {mapping[g] for g, c in zip(adata.var_names, det_cells) if c >= 10 and g in mapping},
    "intermediate_ge1pct": {mapping[g] for g, f in zip(adata.var_names, det_frac) if f >= 0.01 and g in mapping},
    "legacy_gt5pct": {mapping[g] for g, f in zip(adata.var_names, det_frac) if f > 0.05 and g in mapping},
}
bg_sizes = {k: len(v) for k, v in backgrounds.items()}
print("Background sizes:", bg_sizes)


def run_enrichment(markers_df, bg_set, label_col="cluster"):
    rows = []
    for cl, m in markers_df.groupby(label_col):
        mapped_all = {mapping[g] for g in m["gene"] if g in mapping}
        targets = mapped_all & bg_set
        if len(targets) < 3:
            continue
        for db, terms in annotations.items():
            sub = []
            for term, genes in terms.items():
                g_bg = genes & bg_set
                ov = g_bg & targets
                if len(g_bg) < 3 or len(ov) < 2:
                    continue
                pval = float(hypergeom.sf(len(ov) - 1, len(bg_set), len(g_bg), len(targets)))
                tname = go_names.get(term, term) if db == "GO" else kegg_names.get(term, term)
                sub.append(dict(
                    state=cl, database=db, term_id=term, term_name=tname,
                    background_genes=len(bg_set), term_genes=len(g_bg),
                    marker_genes_in_bg=len(targets), overlap=len(ov),
                    GeneIDs=";".join(sorted(ov)), pvalue=pval,
                ))
            if sub:
                padj = multipletests([r["pvalue"] for r in sub], method="fdr_bh")[1]
                for r, pa in zip(sub, padj):
                    r["p_adjust_BH"] = float(pa)
                    rows.append(r)
    return pd.DataFrame(rows)


markers = pd.read_csv(WORK_DIR / "03_qc_clustering/markers_resolution0.4.tsv", sep="\t")
pos = markers[(markers["p_val_adj"] < 0.05) & (markers["avg_log2FC"] > 0.25)].copy()

# Audit mapped positive marker exclusion across the three background universes
audit_rows = []
for st, m in pos.groupby("cluster"):
    mapped_all = {mapping[g] for g in m["gene"] if g in mapping}
    row = {"state": st, "positive_markers": len(m), "mapped_1to1": len(mapped_all)}
    for bname, bset in backgrounds.items():
        in_bg = len(mapped_all & bset)
        row[f"{bname}_retained"] = in_bg
        row[f"{bname}_excluded"] = len(mapped_all) - in_bg
        row[f"{bname}_excluded_pct"] = round(100.0 * (len(mapped_all) - in_bg) / max(len(mapped_all), 1), 2)
    audit_rows.append(row)
audit_df = pd.DataFrame(audit_rows)
audit_df.to_csv(O / "enrichment_background_exclusion_audit.tsv", sep="\t", index=False)

for bname, bset in backgrounds.items():
    df_enr = run_enrichment(pos, bset, label_col="cluster")
    df_enr.to_csv(O / f"GO_KEGG_primary_{bname}.tsv", sep="\t", index=False)
    sig = df_enr[df_enr["p_adjust_BH"] < 0.05]
    print(f"[{bname}] total tested: {len(df_enr)}, BH<0.05: {len(sig)}")

sx_mk_path = WORK_DIR / "04_soupx_reanalysis/soupx_markers_res0.4_cont.tsv"
if sx_mk_path.exists():
    sx_mk = pd.read_csv(sx_mk_path, sep="\t")
    sx_pos = sx_mk[(sx_mk["p_val_adj"] < 0.05) & (sx_mk["avg_log2FC"] > 0.25)].copy()
    df_sx_enr = run_enrichment(sx_pos, backgrounds["consistent_ge10cells"], label_col="cluster")
    df_sx_enr.to_csv(O / "GO_KEGG_soupx_reclustered_consistent_ge10cells.tsv", sep="\t", index=False)

for pfile in sorted(glob.glob(str(WORK_DIR / "03_qc_clustering/pairwise_DE_*_vs_*.tsv"))):
    df_de = pd.read_csv(pfile, sep="\t")
    id1, id2 = df_de["ident1"].iloc[0], df_de["ident2"].iloc[0]
    up1 = df_de[(df_de["p_val_adj"] < 0.05) & (df_de["avg_log2FC"] > 0.25)].copy()
    up1["cluster"] = f"Up_in_{id1}_vs_{id2}"
    up2 = df_de[(df_de["p_val_adj"] < 0.05) & (df_de["avg_log2FC"] < -0.25)].copy()
    up2["cluster"] = f"Up_in_{id2}_vs_{id1}"
    comb = pd.concat([up1, up2], ignore_index=True)
    if len(comb) > 0:
        de_enr = run_enrichment(comb, backgrounds["consistent_ge10cells"], label_col="cluster")
        outname = Path(pfile).stem.replace("pairwise_DE_", "GO_KEGG_pairwise_") + ".tsv"
        de_enr.to_csv(O / outname, sep="\t", index=False)

# 3. Spliced-count Wilcoxon markers & 6 functional categories (if Velocyto output exists)
V = WORK_DIR / "01_starsolo_v3/Solo.out/Velocyto/filtered"
if V.exists():
    meta = pd.read_csv(WORK_DIR / "05_cycle_hormone_protoplast/cell_metadata_complete.tsv", sep="\t")
    states_ord = sorted(meta["state"].unique(), key=lambda s: int(s[1:]))
    v_bc = pd.Index((V / "barcodes.tsv").read_text().splitlines())
    v_genes = pd.read_csv(V / "features.tsv", sep="\t", header=None)[0].astype(str)
    sp_mat = sparse.csr_matrix(io.mmread(V / "spliced.mtx").T)[v_bc.get_indexer(meta["barcode"]), :]
    assert (v_bc.get_indexer(meta["barcode"]) >= 0).all()

    obs_sp = pd.DataFrame(
        {"state": pd.Categorical(meta["state"].to_numpy(), categories=states_ord, ordered=True)},
        index=meta["barcode"].to_numpy(),
    )
    a_sp = sc.AnnData(X=sp_mat, obs=obs_sp, var=pd.DataFrame(index=v_genes))
    sc.pp.normalize_total(a_sp, target_sum=1e4)
    sc.pp.log1p(a_sp)
    sc.tl.rank_genes_groups(
        a_sp, groupby="state", groups=states_ord, reference="rest",
        method="wilcoxon", pts=True, corr_method="benjamini-hochberg",
        use_raw=False, tie_correct=False,
    )

    sp_rows = []
    res_sp = a_sp.uns["rank_genes_groups"]
    for st in states_ord:
        d = sc.get.rank_genes_groups_df(a_sp, group=st)
        d = d.rename(columns={
            "names": "gene", "logfoldchanges": "avg_log2FC", "pvals": "p_val",
            "pvals_adj": "p_BH", "pct_nz_group": "pct.1", "pct_nz_reference": "pct.2",
        })
        d["state"] = st
        if "pct.1" not in d:
            d["pct.1"] = res_sp["pts"].loc[d["gene"], st].to_numpy()
        if "pct.2" not in d:
            d["pct.2"] = res_sp["pts_rest"].loc[d["gene"], st].to_numpy()
        sp_rows.append(d)
    sp_all = pd.concat(sp_rows, ignore_index=True)
    sp_all.to_csv(O / "spliced_markers_full.tsv", sep="\t", index=False)

    sp_pos = sp_all[(sp_all["p_BH"] < 0.05) & (sp_all["avg_log2FC"] > 0.25) & (sp_all["pct.1"] >= 0.10)].copy()
    sp_counts = sp_pos.groupby("state").size().reindex(states_ord, fill_value=0).reset_index(name="positive_spliced_markers")
    sp_counts.to_csv(O / "spliced_positive_marker_counts.tsv", sep="\t", index=False)

    prog = pd.read_csv(REF_DIR / "program_members_all.tsv", sep="\t")
    prog_map = prog.groupby("program")["gene"].apply(lambda s: sorted(set(s) & set(v_genes))).to_dict()
    X_sp = a_sp.X
    state_means = {}
    for st in states_ord:
        idx = np.where(a_sp.obs["state"].to_numpy() == st)[0]
        state_means[st] = np.asarray(X_sp[idx, :].mean(axis=0)).ravel()
    mean_df = pd.DataFrame(state_means, index=v_genes)

    row_mean = mean_df.mean(axis=1)
    row_std = mean_df.std(axis=1, ddof=1).replace(0, np.nan)
    z_df = mean_df.sub(row_mean, axis=0).div(row_std, axis=0).clip(-3, 3)

    cat_rows = []
    for cat, glist in prog_map.items():
        gset = set(glist)
        for st in states_ord:
            score = float(z_df.loc[glist, st].mean(skipna=True))
            mk_st = set(sp_pos.loc[sp_pos["state"] == st, "gene"])
            ov = len(mk_st & gset)
            pval = float(hypergeom.sf(ov - 1, len(v_genes), len(gset), len(mk_st))) if ov > 0 else 1.0
            cat_rows.append(dict(
                category=cat, state=st, mean_zscore=round(score, 4),
                category_genes=len(gset), state_spliced_markers=len(mk_st),
                overlap=ov, pvalue=pval,
            ))
    cat_df = pd.DataFrame(cat_rows)
    cat_df["p_adjust_BH"] = multipletests(cat_df["pvalue"], method="fdr_bh")[1]
    cat_df.to_csv(O / "spliced_functional_categories.tsv", sep="\t", index=False)

(O / "background_summary.json").write_text(json.dumps({"background_sizes": bg_sizes, "n_cells": int(n_cells)}, indent=2) + "\n")
(O / "DONE").write_text("STEP5_ENRICHMENT_AND_SPLICED_DONE\n")
print("STEP5_ENRICHMENT_AND_SPLICED_DONE")
