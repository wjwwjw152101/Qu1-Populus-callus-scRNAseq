#!/usr/bin/env Rscript
# Step 02: Seurat v5 normalization, PCA, Louvain clustering (res 0.2-1.2), UMAP,
# clustering stability (silhouette, PC sensitivity, 30-NN coherence, 1000-bootstrap,
# unresolved-doublet inclusion sensitivity), one-vs-rest markers, and pairwise DE.
#
# Environment variables:
#   WORK_DIR            : Base working directory (default: parent of scripts/)
#   PREV_SUBMISSION_DIR : Optional path to preliminary submission metadata for barcode overlap
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(RANN)
  library(cluster)
  library(aricode)
})
set.seed(42)

args <- commandArgs(trailingOnly = FALSE)
script_flag <- sub("^--file=", "", args[grep("^--file=", args)])
SCRIPT_DIR <- if (length(script_flag) > 0) dirname(normalizePath(script_flag[1])) else getwd()
WORK_DIR <- Sys.getenv("WORK_DIR", unset = normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = FALSE))
PREV_DIR <- Sys.getenv("PREV_SUBMISSION_DIR", unset = "")

O <- file.path(WORK_DIR, "03_qc_clustering")
dir.create(O, recursive = TRUE, showWarnings = FALSE)
M <- file.path(O, "filtered_counts")

wt <- function(x, name) write.table(x, file.path(O, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# Support starting directly from the released 10x matrix if Step 01 outputs are absent
if (file.exists(file.path(M, "matrix.mtx"))) {
  x <- readMM(file.path(M, "matrix.mtx"))
  rownames(x) <- readLines(file.path(M, "genes.tsv"))
  colnames(x) <- readLines(file.path(M, "barcodes.tsv"))
} else {
  rel_mat <- file.path(WORK_DIR, "matrices/primary_7242_raw")
  stopifnot(dir.exists(rel_mat))
  x <- Read10X(data.dir = rel_mat, gene.column = 1)
}
obj <- CreateSeuratObject(counts = as(x, "CsparseMatrix"), project = "Qu1_native_v3_revision")

obj <- NormalizeData(obj, scale.factor = 10000, verbose = FALSE)
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 50, seed.use = 42, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:30, verbose = FALSE)

resolutions <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.2)
obj <- FindClusters(obj, resolution = resolutions, algorithm = 1, random.seed = 0, verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:30, umap.method = "uwot", metric = "cosine", seed.use = 42, verbose = FALSE)

# 1. Resolution scan: cluster count, silhouette width in 30-PC space, pairwise ARI to res 0.4
pca30 <- Embeddings(obj, "pca")[, 1:30, drop = FALSE]
dmat <- dist(pca30)
ref_lab <- as.character(obj$RNA_snn_res.0.4)

res_rows <- lapply(resolutions, function(r) {
  col <- paste0("RNA_snn_res.", r)
  cl <- as.character(obj[[col]][, 1])
  cl_int <- as.integer(factor(cl))
  sil <- silhouette(cl_int, dmat)
  data.frame(
    resolution = r,
    clusters = length(unique(cl)),
    mean_silhouette = mean(sil[, 3]),
    median_silhouette = median(sil[, 3]),
    ARI_vs_res0.4 = aricode::ARI(as.integer(factor(cl)), as.integer(factor(ref_lab)))
  )
})
res_df <- do.call(rbind, res_rows)
wt(res_df, "resolution_scan_metrics.tsv")
cat("=== Resolution scan ===\n"); print(res_df)

ct_03_04 <- as.data.frame(table(res0.3 = paste0("R", obj$RNA_snn_res.0.3), res0.4 = paste0("C", obj$RNA_snn_res.0.4)))
wt(ct_03_04, "res0.3_vs_res0.4_crosstab.tsv")

# Set primary resolution = 0.4
Idents(obj) <- "RNA_snn_res.0.4"
obj$seurat_clusters <- obj$RNA_snn_res.0.4
obj$state <- paste0("C", as.character(Idents(obj)))
states <- paste0("C", sort(unique(as.integer(as.character(Idents(obj))))))
obj$state <- factor(obj$state, levels = states)
Idents(obj) <- obj$state

# 2. PC-count sensitivity (15, 20, 25, 30, 40, 50 PCs at res 0.4)
pc_vals <- c(15, 20, 25, 30, 40, 50)
pc_rows <- lapply(pc_vals, function(k) {
  y <- FindNeighbors(obj, dims = 1:k, verbose = FALSE)
  y <- FindClusters(y, resolution = 0.4, algorithm = 1, random.seed = 0, verbose = FALSE)
  cl <- as.character(Idents(y))
  data.frame(
    n_pcs = k,
    clusters = length(unique(cl)),
    ARI_vs_30PCs = aricode::ARI(as.integer(factor(cl)), as.integer(factor(as.character(obj$state))))
  )
})
pc_df <- do.call(rbind, pc_rows)
wt(pc_df, "pc_sensitivity_res0.4.tsv")
cat("=== PC sensitivity ===\n"); print(pc_df)

# 3. Unresolved-doublet inclusion sensitivity (if Step 01 exported filtered_counts_with_unresolved)
M_unres <- file.path(O, "filtered_counts_with_unresolved")
if (file.exists(file.path(M_unres, "matrix.mtx"))) {
  xu <- readMM(file.path(M_unres, "matrix.mtx"))
  rownames(xu) <- readLines(file.path(M_unres, "genes.tsv"))
  colnames(xu) <- readLines(file.path(M_unres, "barcodes.tsv"))
  yu <- CreateSeuratObject(counts = as(xu, "CsparseMatrix"), project = "Qu1_with_unresolved")
  yu <- NormalizeData(yu, scale.factor = 10000, verbose = FALSE)
  yu <- FindVariableFeatures(yu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  yu <- ScaleData(yu, features = VariableFeatures(yu), verbose = FALSE)
  yu <- RunPCA(yu, features = VariableFeatures(yu), npcs = 50, seed.use = 42, verbose = FALSE)
  yu <- FindNeighbors(yu, dims = 1:30, verbose = FALSE)
  yu <- FindClusters(yu, resolution = 0.4, algorithm = 1, random.seed = 0, verbose = FALSE)
  shared_u <- intersect(colnames(obj), colnames(yu))
  ari_u <- aricode::ARI(
    as.integer(factor(as.character(obj$state[shared_u]))),
    as.integer(factor(as.character(Idents(yu)[shared_u])))
  )
  unres_df <- data.frame(
    original_cells = ncol(obj),
    included_unresolved = ncol(yu) - ncol(obj),
    total_cells = ncol(yu),
    n_clusters = length(unique(as.character(Idents(yu)))),
    ARI_shared_cells = round(ari_u, 4)
  )
  wt(unres_df, "unresolved_inclusion_summary.tsv")
  cat("=== Unresolved doublet inclusion ===\n"); print(unres_df)
}

# 4. 30-NN local coherence & 1,000-replicate 80% bootstrap centroid stability
nn <- nn2(pca30, k = 31)$nn.idx[, -1, drop = FALSE]
lab <- as.character(obj$state)
same_frac <- vapply(seq_len(ncol(obj)), function(i) mean(lab[nn[i, ]] == lab[i]), numeric(1))
obj$same_state_nn30 <- same_frac
wt(data.frame(barcode = colnames(obj), state = lab, same_state_nn30 = same_frac), "same_state_neighbors.tsv")

cent <- t(vapply(states, function(s) apply(pca30[lab == s, , drop = FALSE], 2, mean, trim = 0.1), numeric(30)))
cdist <- as.matrix(dist(cent)); diag(cdist) <- Inf
nearest <- apply(cdist, 1, min)
boot <- parallel::mclapply(seq_along(states), function(i) {
  set.seed(42000 + i)
  cells <- which(lab == states[i])
  n <- ceiling(0.8 * length(cells))
  do.call(rbind, lapply(seq_len(1000), function(k) {
    chosen <- sample(cells, n, replace = TRUE)
    c1 <- apply(pca30[chosen, , drop = FALSE], 2, mean, trim = 0.1)
    data.frame(state = states[i], bootstrap = k, relative_displacement = sqrt(sum((c1 - cent[i, ])^2)) / nearest[i])
  }))
}, mc.cores = min(16, length(states)))
boot_df <- do.call(rbind, boot)
wt(boot_df, "bootstrap_1000.tsv")

# 5. Optional comparison of shared barcodes against preliminary submission
old_meta_file <- file.path(PREV_DIR, "07_cycle_hormone/cell_cycle_hormone_metadata.tsv")
if (nzchar(PREV_DIR) && file.exists(old_meta_file)) {
  old_meta <- read.delim(old_meta_file, stringsAsFactors = FALSE)
  shared <- intersect(old_meta$barcode, colnames(obj))
  old_sub <- old_meta$provisional_cluster[match(shared, old_meta$barcode)]
  new_sub <- lab[match(shared, colnames(obj))]
  ct_old_new <- as.data.frame(table(old_state = old_sub, new_state = new_sub))
  wt(ct_old_new, "old_vs_new_v3_crosstab.tsv")
  cat("Shared barcodes old vs new:", length(shared), "ARI:",
      aricode::ARI(as.integer(factor(old_sub)), as.integer(factor(new_sub))), "\n")
}

# 6. State QC & stability summary
sil_04 <- silhouette(as.integer(obj$state), dmat)[, 3]
obj$silhouette_res0.4 <- sil_04
state_summary <- do.call(rbind, lapply(states, function(s) {
  idx <- which(lab == s)
  bsub <- boot_df$relative_displacement[boot_df$state == s]
  data.frame(
    state = s,
    cells = length(idx),
    proportion_pct = round(100 * length(idx) / ncol(obj), 2),
    mean_nn30 = round(mean(same_frac[idx]), 4),
    median_nn30 = round(median(same_frac[idx]), 4),
    mean_silhouette = round(mean(sil_04[idx]), 4),
    boot_median = round(median(bsub), 4),
    boot_q25 = round(quantile(bsub, 0.25), 4),
    boot_q75 = round(quantile(bsub, 0.75), 4),
    median_UMIs = median(obj$nCount_RNA[idx]),
    median_genes = median(obj$nFeature_RNA[idx]),
    median_umi_per_gene = round(median(obj$nCount_RNA[idx] / obj$nFeature_RNA[idx]), 4)
  )
}))
wt(state_summary, "state_summary_core.tsv")
print(state_summary)

# 7. Positive marker identification (one-vs-rest Wilcoxon)
markers <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25, verbose = FALSE)
wt(markers, "markers_resolution0.4.tsv")

landmarks <- c(
  KNOLLE = "QuPop34224", CDKB2_1 = "QuPop13028", TUA6 = "QuPop31985",
  HTA11 = "QuPop04665",
  sHSP1 = "QuPop07216", sHSP2 = "QuPop01811",
  PG1 = "QuPop16843", PG2 = "QuPop16842",
  SAUR32 = "QuPop24429", BG1 = "QuPop07158", IBR5 = "QuPop28392"
)
dat <- LayerData(obj, assay = "RNA", layer = "data")
lm_mat <- sapply(states, function(s) {
  ii <- which(lab == s)
  sapply(landmarks, function(g) if (g %in% rownames(dat)) round(mean(dat[g, ii]), 3) else NA)
})
write.table(data.frame(marker = rownames(lm_mat), gene = landmarks, lm_mat),
            file.path(O, "landmark_gene_means.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

um <- Embeddings(obj, "umap")
meta_out <- data.frame(barcode = colnames(obj), UMAP1 = um[, 1], UMAP2 = um[, 2], obj[[]], check.names = FALSE)
wt(meta_out, "cell_metadata.tsv")
saveRDS(obj, file.path(O, "seurat_v3_primary.rds"))

# 8. Pairwise DE for any res-0.3 cluster splitting across >=2 clusters at res-0.4
tab0304 <- table(res0.3 = obj$RNA_snn_res.0.3, res0.4 = as.character(obj$state))
for (r3 in rownames(tab0304)) {
  rowv <- tab0304[r3, ]
  col_totals <- colSums(tab0304)
  members <- names(rowv)[rowv / col_totals >= 0.35 & rowv >= 30]
  if (length(members) >= 2) {
    combs <- combn(members, 2, simplify = FALSE)
    for (pair in combs) {
      # Order consistently so emerging cluster (higher index) is ident.1
      p_ord <- pair[order(as.integer(sub("^[A-Za-z]+", "", pair)), decreasing = TRUE)]
      de <- FindMarkers(obj, ident.1 = p_ord[1], ident.2 = p_ord[2], min.pct = 0, logfc.threshold = 0, verbose = FALSE)
      de$gene <- rownames(de)
      de$ident1 <- p_ord[1]; de$ident2 <- p_ord[2]
      wt(de, sprintf("pairwise_DE_%s_vs_%s.tsv", p_ord[1], p_ord[2]))
    }
  }
}

capture.output(sessionInfo(), file = file.path(O, "sessionInfo.txt"))
writeLines("STEP2_CLUSTERING_STABILITY_DONE", file.path(O, "DONE"))
cat("STEP2_CLUSTERING_STABILITY_DONE\n")
