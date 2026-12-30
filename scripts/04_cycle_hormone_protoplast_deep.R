#!/usr/bin/env Rscript
# Step 04: Cell-cycle scoring, expanded plant DNA-replication/chromatin module scoring,
# 4-branch cell-cycle regression sensitivity, Mitotic vs. Chromatin DE (primary,
# upper-tail-excluded, and SoupX-corrected), hormone module scoring + leave-one-out
# sensitivity, systematic protoplasting-response audit + gene-exclusion reclustering,
# depth-matched C3 validation, Velocyto spliced/unspliced QC, and dot-plot summary export.
#
# Environment variables:
#   WORK_DIR : Base working directory (default: parent of scripts/)
#   REF_DIR  : Directory with bundled reference gene sets (default: $WORK_DIR/reference)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(aricode)
})
set.seed(42)

args <- commandArgs(trailingOnly = FALSE)
script_flag <- sub("^--file=", "", args[grep("^--file=", args)])
SCRIPT_DIR <- if (length(script_flag) > 0) dirname(normalizePath(script_flag[1])) else getwd()
WORK_DIR <- Sys.getenv("WORK_DIR", unset = normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = FALSE))
REF_DIR <- Sys.getenv("REF_DIR", unset = file.path(WORK_DIR, "reference"))

O <- file.path(WORK_DIR, "05_cycle_hormone_protoplast")
dir.create(O, recursive = TRUE, showWarnings = FALSE)
wt <- function(x, name) write.table(x, file.path(O, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

obj <- readRDS(file.path(WORK_DIR, "03_qc_clustering/seurat_v3_primary.rds"))
x <- LayerData(obj, assay = "RNA", layer = "counts")
dat <- LayerData(obj, assay = "RNA", layer = "data")
lab <- as.character(obj$state); names(lab) <- colnames(obj)
states <- levels(obj$state)
markers <- read.delim(file.path(WORK_DIR, "03_qc_clustering/markers_resolution0.4.tsv"), stringsAsFactors = FALSE)
pos <- markers[markers$p_val_adj < 0.05 & markers$avg_log2FC > 0.25, ]

# 1. Cell-cycle scoring (20 S and 34 G2/M homologs transferred from Arabidopsis)
s_genes <- intersect(readLines(file.path(REF_DIR, "S_Qu1_genes.txt")), rownames(x))
g2m_genes <- intersect(readLines(file.path(REF_DIR, "G2M_Qu1_genes.txt")), rownames(x))
obj <- CellCycleScoring(obj, s.features = s_genes, g2m.features = g2m_genes, ctrl = 100,
                        set.ident = FALSE, assay = "RNA", pool = rownames(x), nbin = 24, seed = 42, search = FALSE)
obj$CC.Difference <- obj$S.Score - obj$G2M.Score
wt(as.data.frame(table(state = obj$state, phase = obj$Phase)), "state_phase_counts.tsv")

# 2. Expanded plant DNA-replication / chromatin / mitotic GO gene sets (1:1 RBH + NCBI gene2go)
rbh <- read.delim(file.path(REF_DIR, "strict_one_to_one_RBH.tsv"), stringsAsFactors = FALSE)
rbh$geneid <- sub("^LOC", "", rbh$subject)
go <- read.delim(file.path(REF_DIR, "populus_gene2go.tsv"), header = FALSE, stringsAsFactors = FALSE, colClasses = "character")
go <- go[go$V1 == "3694" & !grepl("NOT", go$V5), ]

get_go_qu1 <- function(go_ids) {
  gids <- unique(go$V2[go$V3 %in% go_ids])
  intersect(unique(rbh$query[rbh$geneid %in% gids]), rownames(x))
}
exp_sets <- list(
  GO_DNA_replication = get_go_qu1(c("GO:0006260", "GO:0006270", "GO:0006261")),
  GO_nucleosome_chromatin = get_go_qu1(c("GO:0000786", "GO:0006334", "GO:0031497")),
  GO_mitotic_microtubule = get_go_qu1(c("GO:0007018", "GO:0008017", "GO:0000278", "GO:0007067", "GO:0000910")),
  GO_DNA_repair = get_go_qu1(c("GO:0006281"))
)
for (nm in names(exp_sets)) {
  if (length(exp_sets[[nm]]) >= 5) {
    obj <- AddModuleScore(obj, features = list(exp_sets[[nm]]), pool = rownames(x), nbin = 24,
                          ctrl = 100, seed = 42, search = FALSE, name = paste0(nm, "_"))
  }
}

exp_cols <- paste0(names(exp_sets)[lengths(exp_sets) >= 5], "_1")
exp_sum <- do.call(rbind, lapply(states, function(s) {
  ii <- which(lab == s)
  row <- data.frame(state = s, n = length(ii), S_Score_med = median(obj$S.Score[ii]), G2M_Score_med = median(obj$G2M.Score[ii]))
  for (cc in exp_cols) row[[cc]] <- median(obj[[cc]][ii, 1])
  row
}))
wt(exp_sum, "expanded_cycle_chromatin_scores_by_state.tsv")

mitotic_state <- exp_sum$state[which.max(exp_sum$G2M_Score_med)]
hta11_means <- sapply(states, function(s) mean(dat["QuPop04665", lab == s]))
chromatin_state <- names(which.max(hta11_means))
cat(sprintf("Mitotic state: %s | Chromatin/Replication state: %s\n", mitotic_state, chromatin_state))

# 3. Four parallel cell-cycle regression branches (identical 2,000 HVGs)
hvgs <- VariableFeatures(obj)
run_reg_branch <- function(vars, tag) {
  y <- obj
  if (is.null(vars)) {
    y <- ScaleData(y, features = hvgs, verbose = FALSE)
  } else {
    y <- ScaleData(y, features = hvgs, vars.to.regress = vars, verbose = FALSE)
  }
  y <- RunPCA(y, features = hvgs, npcs = 50, seed.use = 42, verbose = FALSE)
  y <- FindNeighbors(y, dims = 1:30, verbose = FALSE)
  y <- FindClusters(y, resolution = 0.4, algorithm = 1, random.seed = 0, verbose = FALSE)
  cl <- paste0("R", as.character(Idents(y)))
  ari <- aricode::ARI(as.integer(factor(lab)), as.integer(factor(cl)))
  ct <- table(original = lab, refit = cl)
  mit_max <- max(ct[mitotic_state, ]) / sum(ct[mitotic_state, ])
  chr_max <- max(ct[chromatin_state, ]) / sum(ct[chromatin_state, ])
  wt(as.data.frame(ct), paste0("cycle_reg_crosstab_", tag, ".tsv"))
  list(
    labels = cl,
    summary = data.frame(
      branch = tag, vars = if (is.null(vars)) "none" else paste(vars, collapse = "+"),
      n_clusters = length(unique(cl)), ARI = round(ari, 4),
      mitotic_state = mitotic_state, mitotic_top_cluster_frac = round(mit_max, 4),
      chromatin_state = chromatin_state, chromatin_top_cluster_frac = round(chr_max, 4)
    )
  )
}

b_ctrl <- run_reg_branch(NULL, "control")
b_std  <- run_reg_branch(c("S.Score", "G2M.Score"), "S_G2M_regressed")
b_diff <- run_reg_branch(c("CC.Difference"), "CC_Difference_regressed")
b_exp  <- run_reg_branch(c("S.Score", "G2M.Score", "GO_DNA_replication_1", "GO_nucleosome_chromatin_1"), "expanded_cycle_chromatin_regressed")
reg_summary <- rbind(b_ctrl$summary, b_std$summary, b_diff$summary, b_exp$summary)
wt(reg_summary, "cycle_regression_summary.tsv")

# 4. Mitotic vs Chromatin/Replication DE (primary, upper-tail excluded, and SoupX-corrected)
cutu <- as.numeric(quantile(obj$nCount_RNA, 0.99))
cutg <- as.numeric(quantile(obj$nFeature_RNA, 0.99))
obj_notail <- subset(obj, cells = colnames(obj)[obj$nCount_RNA <= cutu & obj$nFeature_RNA <= cutg])

de_mc_all <- FindMarkers(obj, ident.1 = mitotic_state, ident.2 = chromatin_state, min.pct = 0, logfc.threshold = 0, verbose = FALSE)
de_mc_all$gene <- rownames(de_mc_all)
wt(de_mc_all, "DE_mitotic_vs_chromatin_all.tsv")

de_mc_notail <- FindMarkers(obj_notail, ident.1 = mitotic_state, ident.2 = chromatin_state, min.pct = 0, logfc.threshold = 0, verbose = FALSE)
de_mc_notail$gene <- rownames(de_mc_notail)
wt(de_mc_notail, "DE_mitotic_vs_chromatin_notail.tsv")

soupx_rds <- file.path(WORK_DIR, "04_soupx_reanalysis/seurat_soupx_cont.rds")
if (file.exists(soupx_rds)) {
  soupx_obj <- readRDS(soupx_rds)
  Idents(soupx_obj) <- soupx_obj$original_state
  de_mc_soupx_orig <- FindMarkers(soupx_obj, ident.1 = mitotic_state, ident.2 = chromatin_state, min.pct = 0, logfc.threshold = 0, verbose = FALSE)
  de_mc_soupx_orig$gene <- rownames(de_mc_soupx_orig)
  wt(de_mc_soupx_orig, "DE_mitotic_vs_chromatin_soupx_origlabels.tsv")

  ct_sx <- table(orig = soupx_obj$original_state, sx = soupx_obj$soupx_state)
  sx_mit <- colnames(ct_sx)[which.max(ct_sx[mitotic_state, ])]
  sx_chr <- colnames(ct_sx)[which.max(ct_sx[chromatin_state, ])]
  Idents(soupx_obj) <- soupx_obj$soupx_state
  if (sx_mit != sx_chr) {
    de_mc_soupx_recl <- FindMarkers(soupx_obj, ident.1 = sx_mit, ident.2 = sx_chr, min.pct = 0, logfc.threshold = 0, verbose = FALSE)
    de_mc_soupx_recl$gene <- rownames(de_mc_soupx_recl)
    wt(de_mc_soupx_recl, "DE_mitotic_vs_chromatin_soupx_reclustered.tsv")
  }
}

# 5. Hormone module scoring (overall, phase-stratified, fixed-control leave-one-out, correlations)
members <- read.delim(file.path(REF_DIR, "homology_transferred_hormone_members.tsv"), stringsAsFactors = FALSE)
h_summary <- list(); h_cors <- list(); h_loo <- list(); h_det <- list()
for (s in unique(members$set)) {
  g <- intersect(unique(members$Qu1_gene[members$set == s]), rownames(x))
  det <- Matrix::rowMeans(x[g, , drop = FALSE] > 0)
  h_det[[s]] <- data.frame(set = s, gene = g, detection_fraction = as.numeric(det))
  obj <- AddModuleScore(obj, features = list(g), pool = rownames(x), nbin = 24, ctrl = 100,
                        seed = 42, search = FALSE, name = paste0(s, "_"))
  sc <- obj[[paste0(s, "_1")]][, 1]
  groups <- c(list(all = seq_len(ncol(obj))), split(seq_len(ncol(obj)), as.character(obj$Phase)))
  for (ph in names(groups)) {
    ii <- groups[[ph]]
    for (st in states) {
      v <- sc[ii[lab[ii] == st]]
      h_summary[[length(h_summary) + 1]] <- data.frame(
        set = s, phase = ph, state = st, n = length(v),
        median = if (length(v)) median(v) else NA,
        q25 = if (length(v)) quantile(v, 0.25) else NA,
        q75 = if (length(v)) quantile(v, 0.75) else NA
      )
    }
  }
  h_cors[[s]] <- data.frame(
    set = s, covariate = c("S.Score", "G2M.Score", "UMIs", "genes"),
    Pearson_r = as.numeric(cor(sc, cbind(obj$S.Score, obj$G2M.Score, obj$nCount_RNA, obj$nFeature_RNA)))
  )
  total <- Matrix::colSums(dat[g, , drop = FALSE]); n_g <- length(g); ctrl_vec <- total / n_g - sc
  for (gene in g) {
    sc_loo <- (total - as.numeric(dat[gene, ])) / (n_g - 1) - ctrl_vec
    for (ph in names(groups)) {
      ii <- groups[[ph]]
      meds <- tapply(sc_loo[ii], lab[ii], median)
      h_loo[[length(h_loo) + 1]] <- data.frame(
        set = s, omitted_gene = gene, phase = ph, state = names(meds),
        median = as.numeric(meds), rank = as.integer(rank(-meds, ties.method = "min"))
      )
    }
  }
}
wt(do.call(rbind, h_det), "hormone_gene_detection.tsv")
wt(do.call(rbind, h_summary), "hormone_state_phase_scores.tsv")
wt(do.call(rbind, h_cors), "hormone_correlations.tsv")
wt(do.call(rbind, h_loo), "hormone_leave_one_out_rankings.tsv")

# 6. Systematic protoplasting-response audit & gene-exclusion reclustering
pf <- read.delim(file.path(REF_DIR, "protoplasting_mapping.tsv"), stringsAsFactors = FALSE)
pg <- intersect(unique(pf$Qu1_gene[tolower(as.character(pf$retained)) == "true"]), rownames(x))
obj <- AddModuleScore(obj, features = list(pg), pool = rownames(x), nbin = 24, ctrl = 100,
                      seed = 42, search = FALSE, name = "Protoplasting_")

expressed_genes <- rownames(x)[Matrix::rowSums(x > 0) >= 10]
pg_exp <- intersect(pg, expressed_genes)
N_bg <- length(expressed_genes)
K_pg <- length(pg_exp)

proto_rows <- lapply(states, function(s) {
  ii <- which(lab == s)
  mk_s <- intersect(pos$gene[pos$cluster == s], expressed_genes)
  ov <- intersect(mk_s, pg_exp)
  pval <- phyper(length(ov) - 1, K_pg, N_bg - K_pg, length(mk_s), lower.tail = FALSE)
  data.frame(
    state = s, cells = length(ii),
    median_protoplast_score = round(median(obj$Protoplasting_1[ii]), 4),
    q25_protoplast_score = round(quantile(obj$Protoplasting_1[ii], 0.25), 4),
    q75_protoplast_score = round(quantile(obj$Protoplasting_1[ii], 0.75), 4),
    positive_markers = length(mk_s),
    protoplast_marker_overlap = length(ov),
    overlap_pct = round(100 * length(ov) / max(length(mk_s), 1), 2),
    fold_enrichment = round((length(ov) / max(length(mk_s), 1)) / (K_pg / N_bg), 3),
    hypergeom_p = pval
  )
})
proto_df <- do.call(rbind, proto_rows)
proto_df$p_adj_BH <- p.adjust(proto_df$hypergeom_p, method = "BH")
wt(proto_df, "protoplasting_systematic_audit.tsv")

keep_genes <- setdiff(rownames(x), pg)
y_np <- CreateSeuratObject(counts = x[keep_genes, , drop = FALSE], project = "Qu1_no_protoplast_genes")
y_np <- NormalizeData(y_np, scale.factor = 10000, verbose = FALSE)
y_np <- FindVariableFeatures(y_np, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
y_np <- ScaleData(y_np, features = VariableFeatures(y_np), verbose = FALSE)
y_np <- RunPCA(y_np, features = VariableFeatures(y_np), npcs = 50, seed.use = 42, verbose = FALSE)
y_np <- FindNeighbors(y_np, dims = 1:30, verbose = FALSE)
y_np <- FindClusters(y_np, resolution = 0.4, algorithm = 1, random.seed = 0, verbose = FALSE)
cl_np <- paste0("NP", as.character(Idents(y_np)))
ari_np <- aricode::ARI(as.integer(factor(lab)), as.integer(factor(cl_np)))
ct_np <- table(original = lab, no_protoplast = cl_np)
wt(as.data.frame(ct_np), "crosstab_original_vs_no_protoplast.tsv")
np_ret <- do.call(rbind, lapply(states, function(s) {
  best <- colnames(ct_np)[which.max(ct_np[s, ])]
  data.frame(state = s, cells = sum(ct_np[s, ]), best_np_cluster = best,
             shared = max(ct_np[s, ]), retention_pct = round(100 * max(ct_np[s, ]) / sum(ct_np[s, ]), 2))
}))
wt(np_ret, "protoplast_removed_state_retention.tsv")
wt(data.frame(protoplast_genes_removed = length(pg), remaining_genes = length(keep_genes),
              n_clusters_np = length(unique(cl_np)), ARI_vs_original = round(ari_np, 4)),
   "protoplast_removed_summary.tsv")

# 7. Depth-matched validation for lowest-UMI cluster (C3)
med_umis <- sapply(states, function(s) median(obj$nCount_RNA[lab == s]))
low_state <- names(which.min(med_umis))
lu <- scale(log1p(obj$nCount_RNA))[, 1]; lg <- scale(log1p(obj$nFeature_RNA))[, 1]
idx_low <- which(lab == low_state); idx_oth <- which(lab != low_state)
matched_low <- integer(0); matched_oth <- integer(0); avail <- rep(TRUE, length(idx_oth))
set.seed(42)
for (i in sample(idx_low)) {
  dists <- sqrt((lu[idx_oth] - lu[i])^2 + (lg[idx_oth] - lg[i])^2)
  dists[!avail] <- Inf
  j <- which.min(dists)
  if (dists[j] <= 0.2) {
    matched_low <- c(matched_low, i); matched_oth <- c(matched_oth, idx_oth[j]); avail[j] <- FALSE
  }
}
low_top20 <- head(pos$gene[pos$cluster == low_state][order(pos$avg_log2FC[pos$cluster == low_state], decreasing = TRUE)], 20)
dm_rows <- lapply(low_top20, function(g) {
  data.frame(
    gene = g, state = low_state, n_pairs = length(matched_low),
    mean_log_focal = mean(dat[g, matched_low]), mean_log_other = mean(dat[g, matched_oth]),
    det_focal = mean(x[g, matched_low] > 0), det_other = mean(x[g, matched_oth] > 0)
  )
})
wt(do.call(rbind, dm_rows), "depth_matched_lowUMI_state_markers.tsv")

# 8. Velocyto spliced/unspliced QC (if STARsolo Velocyto output is present)
V <- file.path(WORK_DIR, "01_starsolo_v3/Solo.out/Velocyto/filtered")
if (dir.exists(V)) {
  sp <- as(readMM(file.path(V, "spliced.mtx")), "CsparseMatrix")
  un <- as(readMM(file.path(V, "unspliced.mtx")), "CsparseMatrix")
  am <- as(readMM(file.path(V, "ambiguous.mtx")), "CsparseMatrix")
  rownames(sp) <- rownames(un) <- rownames(am) <- read.delim(file.path(V, "features.tsv"), header = FALSE, stringsAsFactors = FALSE)[, 1]
  colnames(sp) <- colnames(un) <- colnames(am) <- readLines(file.path(V, "barcodes.tsv"))
  sp <- sp[rownames(x), colnames(obj), drop = FALSE]
  un <- un[rownames(x), colnames(obj), drop = FALSE]
  am <- am[rownames(x), colnames(obj), drop = FALSE]

  vel_df <- data.frame(
    barcode = colnames(obj), state = lab,
    exon_UMIs = obj$nCount_RNA, exon_genes = obj$nFeature_RNA,
    spliced_UMIs = Matrix::colSums(sp), unspliced_UMIs = Matrix::colSums(un),
    ambiguous_UMIs = Matrix::colSums(am), spliced_genes = Matrix::colSums(sp > 0)
  )
  vel_df$spliced_fraction <- vel_df$spliced_UMIs / pmax(vel_df$spliced_UMIs + vel_df$unspliced_UMIs + vel_df$ambiguous_UMIs, 1)
  wt(vel_df, "spliced_unspliced_cell_qc.tsv")
  vel_sum <- aggregate(cbind(exon_UMIs, spliced_UMIs, unspliced_UMIs, ambiguous_UMIs, spliced_fraction) ~ state, data = vel_df, FUN = median)
  wt(vel_sum, "spliced_unspliced_state_medians.tsv")
}

# 9. Export dot-plot summary table used by Step 06 (Figures 3B, 5B, 5D, 6E)
q6_top8 <- head(pos$gene[pos$cluster == "C6"][order(pos$avg_log2FC[pos$cluster == "C6"], decreasing = TRUE)], 8)
q5_top8 <- head(pos$gene[pos$cluster == "C5"][order(pos$avg_log2FC[pos$cluster == "C5"], decreasing = TRUE)], 8)
dot_genes <- unique(c(
  "QuPop34224", "QuPop13028", "QuPop31985", "QuPop04665",
  q6_top8, q5_top8,
  "QuPop24429", "QuPop28392", "QuPop07158", "QuPop33495", "QuPop19220", "QuPop01336"
))
dot_genes <- intersect(dot_genes, rownames(dat))
dot_stats <- do.call(rbind, lapply(states, function(s) {
  ii <- which(lab == s)
  data.frame(
    state = s, gene = dot_genes,
    mean_expr = as.numeric(Matrix::rowMeans(dat[dot_genes, ii, drop = FALSE])),
    pct = 100 * as.numeric(Matrix::rowMeans(x[dot_genes, ii, drop = FALSE] > 0))
  )
}))
fig_dir <- file.path(WORK_DIR, "07_figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
write.table(dot_stats, file.path(fig_dir, "plot_dot_gene_stats.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Save complete primary Seurat object and cell metadata
um <- Embeddings(obj, "umap")
wt(data.frame(barcode = colnames(obj), UMAP1 = um[, 1], UMAP2 = um[, 2], obj[[]], check.names = FALSE), "cell_metadata_complete.tsv")
saveRDS(obj, file.path(O, "seurat_v3_complete.rds"))

capture.output(sessionInfo(), file = file.path(O, "sessionInfo.txt"))
writeLines("STEP4_CYCLE_HORMONE_PROTOPLAST_DONE", file.path(O, "DONE"))
cat("STEP4_CYCLE_HORMONE_PROTOPLAST_DONE\n")
