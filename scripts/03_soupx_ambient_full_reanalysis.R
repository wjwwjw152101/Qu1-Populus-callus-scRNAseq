#!/usr/bin/env Rscript
# Step 03: SoupX ambient RNA diagnostics (tfidfMin sensitivity sweep) and full
# de novo downstream reanalysis (normalization, HVG, PCA, clustering, UMAP,
# cell-cycle scoring, hormone scoring, and marker identification) across three
# ambient-RNA correction branches: continuous default, integer default, and rho = 0.20.
#
# Environment variables:
#   WORK_DIR : Base working directory (default: parent of scripts/)
#   REF_DIR  : Directory with bundled reference gene sets (default: $WORK_DIR/reference)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(SoupX)
  library(aricode)
})
set.seed(42)

args <- commandArgs(trailingOnly = FALSE)
script_flag <- sub("^--file=", "", args[grep("^--file=", args)])
SCRIPT_DIR <- if (length(script_flag) > 0) dirname(normalizePath(script_flag[1])) else getwd()
WORK_DIR <- Sys.getenv("WORK_DIR", unset = normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = FALSE))
REF_DIR <- Sys.getenv("REF_DIR", unset = file.path(WORK_DIR, "reference"))

O <- file.path(WORK_DIR, "04_soupx_reanalysis")
dir.create(O, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, name) write.table(x, file.path(O, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

obj <- readRDS(file.path(WORK_DIR, "03_qc_clustering/seurat_v3_primary.rds"))
x <- LayerData(obj, assay = "RNA", layer = "counts")
lab <- as.character(obj$state); names(lab) <- colnames(obj)

rawdir <- file.path(WORK_DIR, "01_starsolo_v3/Solo.out/Gene/raw")
stopifnot(dir.exists(rawdir))
raw <- as(readMM(file.path(rawdir, "matrix.mtx")), "CsparseMatrix")
rownames(raw) <- read.delim(file.path(rawdir, "features.tsv"), header = FALSE, stringsAsFactors = FALSE)[, 1]
colnames(raw) <- readLines(file.path(rawdir, "barcodes.tsv"))
stopifnot(identical(rownames(raw), rownames(x)))

# 1. Standard SoupX autoEstCont + tfidfMin sensitivity diagnostics
sc_ch <- SoupChannel(tod = raw, toc = x)
sc_ch <- setClusters(sc_ch, lab)

sp <- sc_ch$soupProfile
sp$gene <- rownames(sp)
sp <- sp[order(sp$est, decreasing = TRUE), ]
wt(head(sp, 200), "soup_profile_top200.tsv")

sc_def <- autoEstCont(sc_ch, doPlot = FALSE, forceAccept = TRUE, verbose = TRUE)
rho_def <- unique(sc_def$metaData$rho)[1]
cat("SoupX default autoEstCont rho:", rho_def, "\n")

tfidf_grid <- c(0.5, 0.8, 1.0, 1.2, 1.5, 2.0)
diag_rows <- lapply(tfidf_grid, function(tf) {
  tryCatch({
    tmp <- autoEstCont(sc_ch, tfidfMin = tf, doPlot = FALSE, forceAccept = TRUE, verbose = FALSE)
    data.frame(tfidfMin = tf, rho = unique(tmp$metaData$rho)[1], status = "OK")
  }, error = function(e) {
    data.frame(tfidfMin = tf, rho = NA_real_, status = conditionMessage(e))
  })
})
diag_df <- do.call(rbind, diag_rows)
wt(diag_df, "soupx_tfidf_sensitivity.tsv")
print(diag_df)

adj_cont <- adjustCounts(sc_def, method = "subtraction", roundToInt = FALSE)
adj_int  <- adjustCounts(sc_def, method = "subtraction", roundToInt = TRUE)
saveRDS(sc_def, file.path(O, "soupx_channel_v3.rds"))
saveRDS(adj_cont, file.path(O, "soupx_adjusted_counts_cont.rds"))
saveRDS(adj_int, file.path(O, "soupx_adjusted_counts_int.rds"))

cell_diag <- data.frame(
  barcode = colnames(obj),
  original_state = lab,
  original_UMIs = Matrix::colSums(x),
  adjusted_UMIs_cont = Matrix::colSums(adj_cont),
  adjusted_UMIs_int = Matrix::colSums(adj_int),
  rho = sc_def$metaData$rho
)
cell_diag$removed_fraction <- 1 - cell_diag$adjusted_UMIs_cont / cell_diag$original_UMIs
wt(cell_diag, "ambient_cell_diagnostics.tsv")

# 2. Full de novo downstream reanalysis on SoupX-corrected count matrices
s_genes_all <- readLines(file.path(REF_DIR, "S_Qu1_genes.txt"))
g2m_genes_all <- readLines(file.path(REF_DIR, "G2M_Qu1_genes.txt"))
members <- read.delim(file.path(REF_DIR, "homology_transferred_hormone_members.tsv"), stringsAsFactors = FALSE)

run_full_soupx <- function(mat, tag, rho_val) {
  cat("=== Running full downstream pipeline on SoupX:", tag, "===\n")
  y <- CreateSeuratObject(counts = as(mat, "CsparseMatrix"), project = paste0("Qu1_SoupX_", tag))
  y <- NormalizeData(y, scale.factor = 10000, verbose = FALSE)
  y <- FindVariableFeatures(y, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  y <- ScaleData(y, features = VariableFeatures(y), verbose = FALSE)
  y <- RunPCA(y, features = VariableFeatures(y), npcs = 50, seed.use = 42, verbose = FALSE)
  y <- FindNeighbors(y, dims = 1:30, verbose = FALSE)
  y <- FindClusters(y, resolution = c(0.3, 0.4, 0.5), algorithm = 1, random.seed = 0, verbose = FALSE)
  y <- RunUMAP(y, dims = 1:30, umap.method = "uwot", metric = "cosine", seed.use = 42, verbose = FALSE)
  Idents(y) <- "RNA_snn_res.0.4"
  y$soupx_state <- paste0("SC", as.character(Idents(y)))
  Idents(y) <- y$soupx_state
  y$original_state <- lab[colnames(y)]

  ari_04 <- aricode::ARI(as.integer(factor(y$original_state)), as.integer(factor(y$soupx_state)))
  ct <- table(original = y$original_state, soupx = y$soupx_state)
  cat(sprintf("[%s] Clusters at res 0.4: %d | ARI vs original: %.4f\n", tag, length(unique(y$soupx_state)), ari_04))
  wt(as.data.frame(ct), paste0("crosstab_original_vs_soupx_", tag, ".tsv"))

  s_genes <- intersect(s_genes_all, rownames(y))
  g2m_genes <- intersect(g2m_genes_all, rownames(y))
  y <- CellCycleScoring(y, s.features = s_genes, g2m.features = g2m_genes, ctrl = 100,
                        set.ident = FALSE, assay = "RNA", pool = rownames(y), nbin = 24, seed = 42, search = FALSE)

  for (s in unique(members$set)) {
    g <- intersect(unique(members$Qu1_gene[members$set == s]), rownames(y))
    y <- AddModuleScore(y, features = list(g), pool = rownames(y), nbin = 24, ctrl = 100,
                        seed = 42, search = FALSE, name = paste0(s, "_"))
  }

  mk <- FindAllMarkers(y, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25, verbose = FALSE)
  wt(mk, paste0("soupx_markers_res0.4_", tag, ".tsv"))

  um <- Embeddings(y, "umap")
  wt(data.frame(barcode = colnames(y), UMAP1 = um[, 1], UMAP2 = um[, 2], y[[]], check.names = FALSE),
     paste0("soupx_metadata_", tag, ".tsv"))
  saveRDS(y, file.path(O, paste0("seurat_soupx_", tag, ".rds")))

  h_rows <- list()
  for (s in unique(members$set)) {
    col <- paste0(s, "_1")
    for (grp_name in c("original_state", "soupx_state")) {
      grp <- y[[grp_name]][, 1]
      for (ph in c("all", "G1", "S", "G2M")) {
        idx <- if (ph == "all") seq_len(ncol(y)) else which(as.character(y$Phase) == ph)
        for (st in sort(unique(grp[idx]))) {
          v <- y[[col]][idx[grp[idx] == st], 1]
          h_rows[[length(h_rows) + 1]] <- data.frame(
            branch = tag, grouping = grp_name, set = s, phase = ph, state = st, n = length(v),
            median = median(v), q25 = quantile(v, 0.25), q75 = quantile(v, 0.75)
          )
        }
      }
    }
  }
  wt(do.call(rbind, h_rows), paste0("soupx_hormone_scores_", tag, ".tsv"))

  map_rows <- lapply(rownames(ct), function(os) {
    best_sq <- colnames(ct)[which.max(ct[os, ])]
    data.frame(original_state = os, total_cells = sum(ct[os, ]), best_soupx_state = best_sq,
               shared_cells = max(ct[os, ]), retention_pct = round(100 * max(ct[os, ]) / sum(ct[os, ]), 2))
  })
  wt(do.call(rbind, map_rows), paste0("soupx_state_retention_", tag, ".tsv"))
  data.frame(branch = tag, rho = rho_val, n_clusters = length(unique(y$soupx_state)), ARI_vs_original = ari_04)
}

sc_r20 <- setContaminationFraction(sc_ch, 0.20, forceAccept = TRUE)
adj_r20 <- adjustCounts(sc_r20, method = "subtraction", roundToInt = FALSE)
s1 <- run_full_soupx(adj_cont, "cont", rho_def)
s2 <- run_full_soupx(adj_int, "int", rho_def)
s3 <- run_full_soupx(adj_r20, "rho20", 0.20)
wt(rbind(s1, s2, s3), "soupx_reanalysis_summary.tsv")

capture.output(sessionInfo(), file = file.path(O, "sessionInfo.txt"))
writeLines("STEP3_SOUPX_DONE", file.path(O, "DONE"))
cat("STEP3_SOUPX_DONE\n")
