#!/usr/bin/env python3
"""
Step 01: Primary cell-level QC, DoubletDetection filtering, and optional audit of
barcodes against the official 10x Chromium 3' v3 whitelist (3M-february-2018.txt).

Environment variables:
  WORK_DIR            : Base working directory (default: parent of scripts/)
  WHITELIST_V3        : Optional path to 3M-february-2018.txt (default: $WORK_DIR/00_inputs/3M-february-2018.txt)
  PREV_SUBMISSION_DIR : Optional path to preliminary submission metadata for barcode audit
  N_JOBS              : Parallel workers for DoubletDetection (default: 16)
"""
from pathlib import Path
import os
import json
import importlib.metadata as md

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
import numpy as np
import pandas as pd
import scanpy as sc
import doubletdetection
from scipy import io, sparse

SCRIPT_DIR = Path(__file__).resolve().parent
WORK_DIR = Path(os.environ.get("WORK_DIR", SCRIPT_DIR.parent))
WL_PATH = Path(os.environ.get("WHITELIST_V3", WORK_DIR / "00_inputs/3M-february-2018.txt"))
PREV_DIR_ENV = os.environ.get("PREV_SUBMISSION_DIR", "")
PREV_DIR = Path(PREV_DIR_ENV) if PREV_DIR_ENV else None
N_JOBS = int(os.environ.get("N_JOBS", "16"))

O = WORK_DIR / "03_qc_clustering"
O.mkdir(parents=True, exist_ok=True)

wl = set(line.strip() for line in WL_PATH.open()) if WL_PATH.exists() else None

# 1. Optional barcode audit of preliminary submission barcodes against official 10x v3 whitelist
old_meta = None
if PREV_DIR is not None and (PREV_DIR / "07_cycle_hormone/cell_cycle_hormone_metadata.tsv").exists() and wl is not None:
    old_meta = pd.read_csv(PREV_DIR / "07_cycle_hormone/cell_cycle_hormone_metadata.tsv", sep="\t")
    old_meta["in_v3_whitelist"] = old_meta["barcode"].isin(wl)
    old_meta["umi_per_gene"] = old_meta["nCount_RNA"] / old_meta["nFeature_RNA"]
    audit = old_meta.groupby("provisional_cluster").agg(
        old_cells=("barcode", "count"),
        in_v3_whitelist=("in_v3_whitelist", "sum"),
        pct_in_v3_whitelist=("in_v3_whitelist", lambda s: round(100.0 * s.mean(), 2)),
        median_umi=("nCount_RNA", "median"),
        median_genes=("nFeature_RNA", "median"),
        median_umi_per_gene=("umi_per_gene", "median"),
    ).reset_index()
    audit.to_csv(O / "previous_submission_whitelist_audit.tsv", sep="\t", index=False)

# 2. Load STARsolo v3 Gene/filtered count matrix
P = WORK_DIR / "01_starsolo_v3/Solo.out/Gene/filtered"
genes = pd.read_csv(P / "features.tsv", sep="\t", header=None)
barcodes = pd.read_csv(P / "barcodes.tsv", sep="\t", header=None)[0].astype(str)
X = sparse.csr_matrix(io.mmread(P / "matrix.mtx").T)
a = sc.AnnData(
    X=X,
    obs=pd.DataFrame(index=barcodes.tolist()),
    var=pd.DataFrame({"gene_name": genes[1].values}, index=genes[0].astype(str).tolist()),
)
assert a.var_names.is_unique and a.obs_names.is_unique
a.obs["nCount_RNA"] = np.asarray(a.X.sum(axis=1)).ravel()
a.obs["nFeature_RNA"] = np.asarray((a.X > 0).sum(axis=1)).ravel()
a.obs["umi_per_gene"] = a.obs["nCount_RNA"] / np.maximum(a.obs["nFeature_RNA"], 1)
if wl is not None:
    a.obs["in_v3_whitelist"] = a.obs_names.isin(wl)

tg = max(500, int(np.floor(np.quantile(a.obs.nFeature_RNA, 0.01))))
tu = max(800, int(np.floor(np.quantile(a.obs.nCount_RNA, 0.01))))
a.obs["pass_primary_qc"] = (a.obs.nFeature_RNA >= tg) & (a.obs.nCount_RNA >= tu)
a.obs.to_csv(O / "all_called_cell_qc.tsv", sep="\t")

report = {
    "called_cells": int(a.n_obs),
    "genes": int(a.n_vars),
    "all_called_in_v3_whitelist": int(a.obs["in_v3_whitelist"].sum()) if wl is not None else None,
    "gene_threshold": int(tg),
    "UMI_threshold": int(tu),
    "cells_excluded_by_primary_qc": int((~a.obs["pass_primary_qc"]).sum()),
    "software": {x: md.version(x) for x in ["scanpy", "doubletdetection", "numpy", "scipy"]},
    "doublet_parameters": {
        "n_iters": 5, "random_state": 42, "n_jobs": N_JOBS, "p_thresh": 1e-7, "voter_thresh": 0.9
    },
}

a = a[a.obs.pass_primary_qc].copy()
report["cells_after_primary_qc"] = int(a.n_obs)
a.write_h5ad(O / "post_qc_before_doublets.h5ad", compression="gzip")

clf = doubletdetection.BoostClassifier(n_iters=5, random_state=42, n_jobs=N_JOBS, verbose=False)
labels = clf.fit(a.X).predict(p_thresh=1e-7, voter_thresh=0.9)
finite = np.isfinite(labels)
n_unresolved = int((~finite).sum())
pred_doublet = np.zeros(len(labels), dtype=bool)
pred_doublet[finite] = labels[finite].astype(bool)

a.obs["doublet_raw_label"] = labels
a.obs["doublet_unresolved"] = ~finite
a.obs["predicted_doublet"] = pred_doublet
a.obs["doublet_score"] = clf.doublet_score()
a.obs.to_csv(O / "doublet_calls.tsv", sep="\t")

report["predicted_doublets"] = int(pred_doublet.sum())
report["unresolved_doublet_status"] = n_unresolved

# Export retained singlets AND retained+unresolved counts (for Step 02 sensitivity check)
def write_mtx_dir(adata_sub, target_dir):
    target_dir.mkdir(parents=True, exist_ok=True)
    io.mmwrite(str(target_dir / "matrix.mtx"), adata_sub.X.T)
    pd.Series(adata_sub.var_names).to_csv(target_dir / "genes.tsv", sep="\t", index=False, header=False)
    pd.Series(adata_sub.obs_names).to_csv(target_dir / "barcodes.tsv", sep="\t", index=False, header=False)

if n_unresolved > 0:
    au = a[a.obs["doublet_unresolved"]].copy()
    au.write_h5ad(O / "unresolved_doublet_cells_raw_counts.h5ad", compression="gzip")
    a_with_unres = a[~a.obs["predicted_doublet"]].copy()
    write_mtx_dir(a_with_unres, O / "filtered_counts_with_unresolved")

# Filter out residual whitelist-colliding non-spliced artifact droplets (spliced / exonic UMI < 0.20)
a_singlets = a[(~a.obs["predicted_doublet"]) & (~a.obs["doublet_unresolved"])].copy()
vel_dir = WORK_DIR / "01_starsolo_v3/Solo.out/Velocyto/filtered"
if vel_dir.exists():
    v_bc = pd.Index((vel_dir / "barcodes.tsv").read_text().splitlines())
    sp_tot = np.asarray(sparse.csr_matrix(io.mmread(vel_dir / "spliced.mtx").T).sum(axis=1)).ravel()
    sp_map = dict(zip(v_bc, sp_tot))
    a_singlets.obs["spliced_umi"] = [float(sp_map.get(b, 0.0)) for b in a_singlets.obs_names]
    a_singlets.obs["spliced_to_gene_umi"] = a_singlets.obs["spliced_umi"] / np.maximum(a_singlets.obs["nCount_RNA"], 1)
    is_artifact = a_singlets.obs["spliced_to_gene_umi"] < 0.20
    art_df = a_singlets.obs[is_artifact].copy()
    art_df.insert(0, "barcode", art_df.index)
    art_df.to_csv(O / "excluded_55_whitelist_artifact_droplets.tsv", sep="\t", index=False)
    report["residual_whitelist_artifact_droplets_excluded"] = int(is_artifact.sum())
    a_clean = a_singlets[~is_artifact].copy()
    report["min_spliced_to_gene_umi_retained"] = float(np.min(a_clean.obs["spliced_to_gene_umi"]))
    # Also exclude artifact droplets from the unresolved-inclusion sensitivity matrix
    if n_unresolved > 0:
        a_with_unres = a[~a.obs["predicted_doublet"]].copy()
        a_with_unres = a_with_unres[~a_with_unres.obs_names.isin(set(art_df["barcode"]))].copy()
        write_mtx_dir(a_with_unres, O / "filtered_counts_with_unresolved")
else:
    report["residual_whitelist_artifact_droplets_excluded"] = 0
    report["min_spliced_to_gene_umi_retained"] = None
    a_clean = a_singlets

report["retained_cells"] = int(a_clean.n_obs)
report["median_genes_retained"] = float(np.median(a_clean.obs["nFeature_RNA"]))
report["median_UMIs_retained"] = float(np.median(a_clean.obs["nCount_RNA"]))
report["min_umi_per_gene_retained"] = float(np.min(a_clean.obs["umi_per_gene"]))
report["cells_umi_per_gene_lt_1_05"] = int((a_clean.obs["umi_per_gene"] < 1.05).sum())

a_clean.write_h5ad(O / "post_doublet_raw_counts.h5ad", compression="gzip")
write_mtx_dir(a_clean, O / "filtered_counts")
a_clean.obs.to_csv(O / "retained_cell_qc.tsv", sep="\t")

if old_meta is not None:
    old_map = dict(zip(old_meta["barcode"], old_meta["provisional_cluster"]))
    a_clean.obs["previous_state"] = [old_map.get(b, "new_in_v3") for b in a_clean.obs_names]
    ov = a_clean.obs["previous_state"].value_counts().reset_index()
    ov.columns = ["previous_state", "retained_in_v3"]
    ov.to_csv(O / "v3_vs_previous_barcode_overlap.tsv", sep="\t", index=False)

(O / "qc_doublet_summary.json").write_text(json.dumps(report, indent=2) + "\n")
print("QC_DOUBLETS_DONE", json.dumps(report, indent=2))
