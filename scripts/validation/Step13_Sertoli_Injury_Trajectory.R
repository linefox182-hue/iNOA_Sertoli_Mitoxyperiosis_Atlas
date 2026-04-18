.libPaths(c("./R_libs", .libPaths()))

suppressPackageStartupMessages({
  library(Seurat)
  library(monocle3)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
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

input_path <- "./03_ProcessedData/GSE149512_AdultStrict_Sertoli_InternalReference.rds"
results_dir <- "./04_Results/Restart_Analysis"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

trajectory_genes <- c(
  "SORT1", "TNFRSF1A", "TLR4",
  "AKT1", "PIK3R1", "EGFR", "SRC",
  "CYCS", "CS", "ACO2",
  "CDC42", "ACTB", "RHOA"
)

cat("=== Step13: Sertoli injury trajectory analysis ===\n")
cat("Loading object:", input_path, "\n")
obj <- readRDS(input_path)

counts_mat <- GetAssayData(obj, assay = DefaultAssay(obj), layer = "counts")
cell_meta <- obj@meta.data %>%
  as.data.frame() %>%
  tibble::rownames_to_column("cell_id")
rownames(cell_meta) <- cell_meta$cell_id
gene_meta <- data.frame(
  gene_short_name = rownames(counts_mat),
  row.names = rownames(counts_mat),
  stringsAsFactors = FALSE
)

cds <- new_cell_data_set(
  expression_data = counts_mat,
  cell_metadata = cell_meta,
  gene_metadata = gene_meta
)

cat("1. Preprocessing and dimensionality reduction...\n")
cds <- preprocess_cds(cds, num_dim = 30, method = "PCA", norm_method = "log")
reducedDims(cds)$UMAP <- Embeddings(obj, "umap")
cds <- cluster_cells(cds, reduction_method = "UMAP", random_seed = 1234)
cds <- learn_graph(cds, use_partition = FALSE, learn_graph_control = list(prune_graph = TRUE))

normal_dev <- colData(cds)$Internal_Maturity_Deviation[colData(cds)$Adult_Disease_Group == "Adult_Normal"]
root_cutoff <- as.numeric(stats::quantile(normal_dev, probs = 0.2, na.rm = TRUE))
root_cells <- rownames(subset(
  as.data.frame(colData(cds)),
  Adult_Disease_Group == "Adult_Normal" & Internal_Maturity_Deviation <= root_cutoff
))

cat("2. Root-state definition...\n")
cat("Root cutoff (20th percentile of Adult_Normal Internal_Maturity_Deviation):", round(root_cutoff, 4), "\n")
cat("Root cells:", length(root_cells), "\n")

cds <- order_cells(cds, root_cells = root_cells)

pseudotime_vec <- pseudotime(cds)
obj$Injury_Pseudotime <- pseudotime_vec[colnames(obj)]
obj$Injury_Pseudotime_Scaled <- as.numeric(scale(obj$Injury_Pseudotime))

cat("3. Pseudotime summary...\n")
print(summary(obj$Injury_Pseudotime))

meta_df <- obj@meta.data %>%
  as.data.frame() %>%
  tibble::rownames_to_column("cell_id") %>%
  mutate(
    Adult_Disease_Group = factor(Adult_Disease_Group, levels = c("Adult_Normal", "Adult_iNOA")),
    Injury_State = case_when(
      Injury_Pseudotime <= quantile(Injury_Pseudotime, 1/3, na.rm = TRUE) ~ "Early",
      Injury_Pseudotime <= quantile(Injury_Pseudotime, 2/3, na.rm = TRUE) ~ "Intermediate",
      TRUE ~ "Late"
    )
  )

write.csv(meta_df, file.path(results_dir, "Step13_Sertoli_InjuryTrajectory_CellMetadata.csv"), row.names = FALSE)

state_summary <- meta_df %>%
  group_by(Injury_State, Adult_Disease_Group) %>%
  summarize(
    n_cells = n(),
    mean_pseudotime = mean(Injury_Pseudotime, na.rm = TRUE),
    mean_internal_maturity_deviation = mean(Internal_Maturity_Deviation, na.rm = TRUE),
    mean_total_stress_z = mean(Total_Stress_Z, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(state_summary, file.path(results_dir, "Step13_Sertoli_InjuryTrajectory_StateSummary.csv"), row.names = FALSE)

present_genes <- trajectory_genes[trajectory_genes %in% rownames(obj)]
expr_df <- FetchData(obj, vars = present_genes) %>%
  tibble::rownames_to_column("cell_id") %>%
  left_join(meta_df[, c("cell_id", "Injury_Pseudotime", "Adult_Disease_Group")], by = "cell_id") %>%
  pivot_longer(cols = all_of(present_genes), names_to = "gene", values_to = "expression")

module_df <- meta_df %>%
  select(
    cell_id,
    Injury_Pseudotime,
    Adult_Disease_Group,
    Internal_Maturity_Deviation,
    Total_Stress_Z,
    Mito_Damage_Z,
    Metabolic_Stress_Z,
    Structure_Integrity_Z
  ) %>%
  pivot_longer(
    cols = c(Internal_Maturity_Deviation, Total_Stress_Z, Mito_Damage_Z, Metabolic_Stress_Z, Structure_Integrity_Z),
    names_to = "feature",
    values_to = "value"
  )

p_traj <- plot_cells(
  cds,
  color_cells_by = "pseudotime",
  label_groups_by_cluster = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  graph_label_size = 1.5,
  show_trajectory_graph = TRUE
) +
  ggtitle("A. Sertoli injury trajectory inferred by Monocle3") +
  theme(plot.title = element_text(face = "bold", size = 12))

p_group <- plot_cells(
  cds,
  color_cells_by = "Adult_Disease_Group",
  label_groups_by_cluster = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  graph_label_size = 1.5,
  show_trajectory_graph = TRUE
) +
  scale_color_manual(values = c("Adult_Normal" = "#4C78A8", "Adult_iNOA" = "#D64F4F")) +
  ggtitle("B. Adult normal and iNOA cells projected onto the injury trajectory") +
  theme(plot.title = element_text(face = "bold", size = 12))

key_genes_for_plot <- intersect(c("SORT1", "TNFRSF1A", "AKT1", "PIK3R1", "CYCS", "CS", "ACO2", "CDC42", "ACTB"), present_genes)
p_gene <- ggplot(
  expr_df %>% filter(gene %in% key_genes_for_plot),
  aes(x = Injury_Pseudotime, y = expression, color = Adult_Disease_Group)
) +
  geom_point(alpha = 0.18, size = 0.45) +
  geom_smooth(se = FALSE, linewidth = 0.9, method = "loess", span = 0.55) +
  facet_wrap(~gene, scales = "free_y", ncol = 3) +
  scale_color_manual(values = c("Adult_Normal" = "#4C78A8", "Adult_iNOA" = "#D64F4F")) +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "top",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold", size = 12)
  ) +
  labs(
    title = "C. Receptor, bridge-hub, and executor genes along injury pseudotime",
    x = "Injury pseudotime",
    y = "Expression"
  )

p_module <- ggplot(
  module_df,
  aes(x = Injury_Pseudotime, y = value, color = Adult_Disease_Group)
) +
  geom_point(alpha = 0.2, size = 0.45) +
  geom_smooth(se = FALSE, linewidth = 0.9, method = "loess", span = 0.55) +
  facet_wrap(~feature, scales = "free_y", ncol = 3) +
  scale_color_manual(values = c("Adult_Normal" = "#4C78A8", "Adult_iNOA" = "#D64F4F")) +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "top",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold", size = 12)
  ) +
  labs(
    title = "D. Maturity deviation and objective stress features along injury pseudotime",
    x = "Injury pseudotime",
    y = "Scaled value"
  )

figure_s3 <- (p_traj | p_group) / (p_gene / p_module) +
  plot_layout(heights = c(1, 1.8)) +
  plot_annotation(
    title = "Figure S3. Injury trajectory of adult strict Sertoli cells",
    theme = theme(plot.title = element_text(face = "bold", size = 15, hjust = 0.5))
  )

ggsave(file.path(results_dir, "Figure_S3_InjuryTrajectory_Overview.pdf"), figure_s3, width = 14, height = 13)
ggsave(file.path(results_dir, "Figure_S3_InjuryTrajectory_Overview.png"), figure_s3, width = 14, height = 13, dpi = 320)
ggsave(file.path(results_dir, "Figure_S3_InjuryTrajectory_Genes.pdf"), p_gene, width = 11, height = 8)
ggsave(file.path(results_dir, "Figure_S3_InjuryTrajectory_Genes.png"), p_gene, width = 11, height = 8, dpi = 320)
ggsave(file.path(results_dir, "Figure_S3_InjuryTrajectory_Modules.pdf"), p_module, width = 11, height = 8)
ggsave(file.path(results_dir, "Figure_S3_InjuryTrajectory_Modules.png"), p_module, width = 11, height = 8, dpi = 320)

saveRDS(cds, file.path(results_dir, "Step13_Sertoli_InjuryTrajectory_monocle3.rds"), compress = FALSE)
saveRDS(obj, file.path(results_dir, "Step13_Sertoli_InjuryTrajectory_Seurat.rds"), compress = FALSE)

cat("\nSaved outputs:\n")
cat(" -", file.path(results_dir, "Figure_S3_InjuryTrajectory_Overview.pdf"), "\n")
cat(" -", file.path(results_dir, "Figure_S3_InjuryTrajectory_Genes.pdf"), "\n")
cat(" -", file.path(results_dir, "Figure_S3_InjuryTrajectory_Modules.pdf"), "\n")
cat(" -", file.path(results_dir, "Step13_Sertoli_InjuryTrajectory_CellMetadata.csv"), "\n")
cat(" -", file.path(results_dir, "Step13_Sertoli_InjuryTrajectory_StateSummary.csv"), "\n")
cat("\nStep13 complete.\n")
