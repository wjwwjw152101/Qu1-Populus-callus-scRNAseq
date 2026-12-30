#!/usr/bin/env bash
# End-to-end portable runner for Steps 01-07 (after Step 00 STARsolo quantification).
# Override WORK_DIR, REF_DIR, PYTHON_BIN, or RSCRIPT_BIN via environment variables as needed.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export WORK_DIR="${WORK_DIR:-$(cd "$SCRIPT_DIR/.." && pwd)}"
export REF_DIR="${REF_DIR:-$WORK_DIR/reference}"
PYTHON_BIN="${PYTHON_BIN:-python3}"
RSCRIPT_BIN="${RSCRIPT_BIN:-Rscript}"

mkdir -p "$WORK_DIR/logs"

echo "=== [1/7] QC & DoubletDetection ==="
if [[ "${RUN_STEP01:-0}" == "1" ]]; then
  "$PYTHON_BIN" "$SCRIPT_DIR/01_qc_doublets_and_artifact_comparison.py" 2>&1 | tee "$WORK_DIR/logs/01_qc_doublets.log"
else
  echo "Skipping Step 01 (using exact released 7,242-cell singlet matrix in matrices/primary_7242_raw for deterministic reproduction; DoubletDetection's default PhenoGraph step is unseeded across re-runs. Set RUN_STEP01=1 to re-run DoubletDetection and spliced-ratio artifact filtering from STARsolo output)."
fi

echo "=== [2/7] Clustering, Stability, Silhouette, PC-Sensitivity & Markers ==="
"$RSCRIPT_BIN" "$SCRIPT_DIR/02_clustering_stability_and_markers.R" 2>&1 | tee "$WORK_DIR/logs/02_clustering_stability.log"

echo "=== [3/7] SoupX Diagnostics & Full De Novo Reanalysis ==="
if [[ -d "$WORK_DIR/01_starsolo_v3/Solo.out/Gene/raw" ]]; then
  "$RSCRIPT_BIN" "$SCRIPT_DIR/03_soupx_ambient_full_reanalysis.R" 2>&1 | tee "$WORK_DIR/logs/03_soupx_reanalysis.log"
else
  echo "Skipping Step 03 (requires raw STARsolo droplet matrix in 01_starsolo_v3/Solo.out/Gene/raw)."
fi

echo "=== [4/7] Cell-Cycle, Expanded Regression, Hormone, Protoplasting, Depth-Match & Velocyto ==="
"$RSCRIPT_BIN" "$SCRIPT_DIR/04_cycle_hormone_protoplast_deep.R" 2>&1 | tee "$WORK_DIR/logs/04_cycle_hormone_protoplast.log"

echo "=== [5/7] Consistent GO/KEGG Background Audit & Spliced Categories ==="
"$PYTHON_BIN" "$SCRIPT_DIR/05_enrichment_background_audit.py" 2>&1 | tee "$WORK_DIR/logs/05_enrichment_spliced.log"

echo "=== [6/7] Publication Figures (Figures 1-6 & S1-S6 + Subpanel SVGs) ==="
if [[ -f "$WORK_DIR/04_soupx_reanalysis/soupx_metadata_cont.tsv" && -f "$WORK_DIR/06_enrichment_and_spliced/spliced_functional_categories.tsv" ]]; then
  "$PYTHON_BIN" "$SCRIPT_DIR/06_generate_all_figures.py" 2>&1 | tee "$WORK_DIR/logs/06_generate_figures.log"
else
  echo "Skipping Step 06 (full figure suite requires Step 03 SoupX and Velocyto spliced-count outputs)."
fi

echo "=== [7/7] Supplementary Tables S1-S15 & Supplementary Figures Document ==="
if [[ ( -f "$WORK_DIR/03_qc_clustering/qc_doublet_summary.json" || -f "$REF_DIR/qc_doublet_summary.json" ) && -f "$WORK_DIR/02_organelle_audit/organelle_read_summary.json" && -f "$WORK_DIR/04_soupx_reanalysis/soupx_tfidf_sensitivity.tsv" ]]; then
  "$PYTHON_BIN" "$SCRIPT_DIR/07_build_supp_tables_and_figs.py" 2>&1 | tee "$WORK_DIR/logs/07_build_supp_tables.log"
else
  echo "Skipping Step 07 (full supplementary workbook requires STARsolo summary, organellar audit, and Step 03 SoupX outputs)."
fi

echo "PIPELINE_COMPLETE"
