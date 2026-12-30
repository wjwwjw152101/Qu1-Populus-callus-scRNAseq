# Qu-1 Doubled-Haploid *Populus* Callus Single-Cell RNA-seq — Public Data & Reproducible Code

> **Large Expression Matrices Download:** Due to GitHub's 100 MB file-size limit, the complete archive containing matrices/ (filtered primary raw UMI counts and SoupX-adjusted counts for all 7,242 cells, 341 MB) is attached as **Qu1_scRNAseq_v3_Public_Data_and_Code.tar.gz** under **Releases → 1.0.0** in this repository.

Companion data and analysis repository for:
**Single-Cell Transcriptomic Profiling Reveals Proliferative and Pathway-Associated Heterogeneity in Maintained Doubled-Haploid *Populus* Callus** (*Plants*, Manuscript ID `plants-4797378`).

## Overview
- **Raw sequencing reads**: NCBI SRA BioProject `PRJNA1570404` (10x Genomics Chromium Single Cell 3' v3, 16-bp barcode + 12-bp UMI, Illumina NovaSeq 6000 PE150).
- **Reference genome**: Native chromosome-scale Qu-1 assembly and annotation, CNCB BioProject `PRJCA038715` (37,331 genes).
- **Retained dataset**: **7,242** high-quality singlet cells across **9 transcriptional clusters (`C0–C8`, Cluster 0–Cluster 8)** at Louvain resolution 0.4, obtained after official 10x v3 whitelist quantification (`3M-february-2018.txt`), primary QC (`>=529` genes, `>=800` UMIs), `DoubletDetection` singlet filtering, and bimodal Velocyto spliced-ratio artifact filtering (`spliced / exonic UMI >= 0.20`, removing 55 residual whitelist-colliding non-spliced artifact droplets separated by an empty `[0.20, 0.50)` gap; all retained cells have `spliced / exonic UMI >= 0.511` and `UMI/gene >= 1.153`).

## Directory Structure
- `matrices/primary_7242_raw/` — Standard 3-column 10x v3 Matrix Market files (`barcodes.tsv.gz`, `features.tsv.gz`, `matrix.mtx.gz`) for all 7,242 retained singlet cells (37,331 genes).
- `matrices/soupx_7242_adjusted/` — Standard 3-column 10x v3 Matrix Market files for SoupX ambient-RNA-adjusted counts (`rho = 0.488`, continuous subtraction).
- `metadata/` — `qu1_v3_7242_cell_metadata_annotations.tsv.gz` (UMAP coordinates, QC/spliced metrics, clustering resolutions 0.2–1.2, cluster labels `C0–C8` with biological descriptions, cell-cycle scores/phases, expanded replication/chromatin scores, hormone scores, protoplasting scores, and SoupX-reclustered labels `SC0–SC9`), `markers_resolution0.4.tsv`, `GO_KEGG_primary_consistent_ge10cells.tsv`, and `excluded_55_whitelist_artifact_droplets.tsv`.
- `reference/` — Bundled one-to-one reciprocal-best-hit homology tables, GO/KEGG mappings, plant cell-cycle panels, hormone gene sets, protoplasting-responsive homologs.
- `scripts/` — End-to-end numbered Bash, R (v4.5.3 / Seurat v5.5.1 / SoupX v1.6.2), and Python (Scanpy v1.11.5 / DoubletDetection v4.3.0.post1) pipeline (`00`–`07` and `run_pipeline.sh`).

## Quick Verification
Both `matrices/primary_7242_raw` and `matrices/soupx_7242_adjusted` load directly with `Seurat::Read10X()` (R) and `scanpy.read_10x_mtx()` (Python).

```bash
bash scripts/run_pipeline.sh
```

## Reproducibility Note on DoubletDetection
`DoubletDetection` v4.3.0.post1 uses PhenoGraph clustering by default, which does not expose a fixed random seed across re-runs. Accordingly, `bash scripts/run_pipeline.sh` defaults to `RUN_STEP01=0`, starting deterministically from the released 7,242-cell matrix (`matrices/primary_7242_raw/`) to reproduce all downstream tables, clusters (`C0–C8`), SoupX analyses, and figures identically. Set `RUN_STEP01=1` to re-run QC, `DoubletDetection`, and spliced-ratio artifact filtering de novo from STARsolo `Gene/filtered` outputs.
