suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

get_project_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    script_path <- normalizePath(sub("^--file=", "", file_arg[1]))
    return(normalizePath(file.path(dirname(script_path), "..", "..")))
  }
  normalizePath(getwd())
}

setwd(get_project_root())

out_dir <- "./04_Results/Restart_Analysis/CellOracle_CurrentModel"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat("Loading current Adult strict Sertoli injury-trajectory object...\n")
obj <- readRDS("./04_Results/Restart_Analysis/Step13_Sertoli_InjuryTrajectory_Seurat.rds")
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])

meta_df <- obj@meta.data
meta_df$cell_id <- rownames(meta_df)

# Keep the three biologically populated Sertoli states only.
meta_df <- subset(meta_df, as.character(seurat_clusters) %in% c("2", "17", "18"))
obj <- subset(obj, cells = meta_df$cell_id)

counts_mat <- GetAssayData(obj, assay = "RNA", layer = "counts")

priority_genes <- c(
  "SORT1", "TNFRSF1A", "TLR4", "GRN",
  "AKT1", "PIK3R1", "PIK3CA", "EGFR", "SRC",
  "CYCS", "CS", "ACO2",
  "CDC42", "ACTB", "RHOA",
  "CLDN11", "TJP1", "GJA1"
)

hvg <- VariableFeatures(obj)
if (length(hvg) == 0) {
  cat("VariableFeatures missing; recalculating...\n")
  obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
  hvg <- VariableFeatures(obj)
}

keep_genes <- unique(c(hvg[seq_len(min(length(hvg), 3000))], priority_genes))
keep_genes <- intersect(keep_genes, rownames(counts_mat))
filtered_mat <- counts_mat[keep_genes, ]

umap_df <- as.data.frame(Embeddings(obj, reduction = "umap"))
umap_df$cell_id <- rownames(umap_df)
colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")

qt <- quantile(meta_df$Injury_Pseudotime, probs = c(0.25, 0.75), na.rm = TRUE)
meta_export <- meta_df[, c(
  "cell_id", "orig.ident", "Adult_Disease_Group", "seurat_clusters", "Atlas_CellType",
  "Internal_Maturity_Deviation", "Internal_Maturity_Deviation_Z",
  "Maturity_Deviation", "Maturity_Deviation_Z",
  "Total_Stress_Z", "Injury_Pseudotime", "Injury_Pseudotime_Scaled"
)]
meta_export$cluster_label <- paste0("Cluster_", meta_export$seurat_clusters)
meta_export$trajectory_state <- ifelse(
  meta_export$Injury_Pseudotime <= qt[[1]],
  "early_stable",
  ifelse(
    meta_export$Injury_Pseudotime <= qt[[2]],
    "transitional_stress",
    "late_exhaustion"
  )
)

write.csv(
  meta_export,
  file.path(out_dir, "Step17_CellOracle_Metadata.csv"),
  row.names = FALSE,
  quote = FALSE
)
write.csv(
  umap_df,
  file.path(out_dir, "Step17_CellOracle_UMAP.csv"),
  row.names = FALSE,
  quote = FALSE
)

Matrix::writeMM(filtered_mat, file.path(out_dir, "Step17_CellOracle_Counts.mtx"))
write.table(
  rownames(filtered_mat),
  file.path(out_dir, "Step17_CellOracle_Genes.txt"),
  quote = FALSE, row.names = FALSE, col.names = FALSE
)
write.table(
  colnames(filtered_mat),
  file.path(out_dir, "Step17_CellOracle_Barcodes.txt"),
  quote = FALSE, row.names = FALSE, col.names = FALSE
)

manifest_df <- data.frame(
  item = c(
    "n_cells", "n_genes", "clusters", "trajectory_states", "priority_gene_rescue"
  ),
  value = c(
    ncol(filtered_mat),
    nrow(filtered_mat),
    paste(sort(unique(as.character(meta_export$seurat_clusters))), collapse = ";"),
    paste(sort(unique(meta_export$trajectory_state)), collapse = ";"),
    paste(intersect(priority_genes, rownames(filtered_mat)), collapse = ";")
  )
)
write.csv(
  manifest_df,
  file.path(out_dir, "Step17_CellOracle_ExportManifest.csv"),
  row.names = FALSE,
  quote = TRUE
)

cat("Done.\n")
print(manifest_df)
