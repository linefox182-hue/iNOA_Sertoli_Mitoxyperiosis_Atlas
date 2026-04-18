.libPaths(c("./R_libs", .libPaths()))

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ggrepel)
  library(limma)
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

processed_path <- "./03_ProcessedData/GSE149512_AdultStrict_Sertoli_InternalReference.rds"
results_dir <- "./04_Results/Restart_Analysis"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

core_genes <- c(
  "SORT1", "TNFRSF1A", "AKT1", "SRC", "EGFR", "PIK3CA", "PIK3R1",
  "CYCS", "CS", "ACO2", "ATP5F1A", "CDC42", "ACTB", "RHOA"
)

cat("=== Step12: Patient-level pseudobulk validation for adult strict Sertoli cells ===\n")
cat("Loading object:", processed_path, "\n")
sertoli_obj <- readRDS(processed_path)

if (!"Adult_Disease_Group" %in% colnames(sertoli_obj@meta.data)) {
  stop("Missing Adult_Disease_Group in metadata.")
}
if (!"orig.ident" %in% colnames(sertoli_obj@meta.data)) {
  stop("Missing orig.ident in metadata.")
}

sertoli_obj$Adult_Disease_Group <- factor(
  sertoli_obj$Adult_Disease_Group,
  levels = c("Adult_Normal", "Adult_iNOA")
)

cat("Cells:", ncol(sertoli_obj), "\n")
cat("Patients:\n")
print(table(sertoli_obj$orig.ident))
cat("Groups:\n")
print(table(sertoli_obj$Adult_Disease_Group))

cat("\n1. Aggregating raw counts by patient...\n")
pseudobulk_counts <- AggregateExpression(
  sertoli_obj,
  group.by = "orig.ident",
  assays = DefaultAssay(sertoli_obj),
  slot = "counts",
  return.seurat = FALSE
)[[DefaultAssay(sertoli_obj)]]

pseudobulk_counts <- round(as.matrix(pseudobulk_counts))

meta_unique <- sertoli_obj@meta.data %>%
  as.data.frame() %>%
  rownames_to_column("cell") %>%
  select(orig.ident, Adult_Disease_Group) %>%
  distinct() %>%
  arrange(Adult_Disease_Group, orig.ident) %>%
  column_to_rownames("orig.ident")

pseudobulk_counts <- pseudobulk_counts[, rownames(meta_unique), drop = FALSE]

cat("Pseudobulk matrix:", nrow(pseudobulk_counts), "genes x", ncol(pseudobulk_counts), "patients\n")

cat("\n2. Running limma-trend on patient-level pseudobulk matrix...\n")
keep <- rowSums(pseudobulk_counts) >= 10
count_mat <- pseudobulk_counts[keep, , drop = FALSE]
cat("Genes retained after low-count filter:", nrow(count_mat), "\n")

lib_sizes <- colSums(count_mat)
logcpm <- log2(t(t(count_mat + 2) / (lib_sizes + 2 * nrow(count_mat))) * 1e6)
design <- model.matrix(~ Adult_Disease_Group, data = meta_unique)
fit <- lmFit(logcpm, design)
fit <- eBayes(fit, trend = TRUE)

res_df <- topTable(
  fit,
  coef = "Adult_Disease_GroupAdult_iNOA",
  number = Inf,
  sort.by = "P"
) %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  rename(
    log2FoldChange = logFC,
    pvalue = P.Value,
    padj = adj.P.Val
  ) %>%
  mutate(
    neglog10_padj = -log10(padj + 1e-300),
    sig = case_when(
      !is.na(padj) & padj < 0.05 & log2FoldChange > 0.5 ~ "Up",
      !is.na(padj) & padj < 0.05 & log2FoldChange < -0.5 ~ "Down",
      TRUE ~ "NS"
    )
  ) %>%
  arrange(padj, pvalue)

core_res <- res_df %>%
  filter(gene %in% core_genes) %>%
  arrange(match(gene, core_genes))

cat("\n3. Core mechanistic genes in pseudobulk limma results:\n")
print(core_res[, c("gene", "log2FoldChange", "AveExpr", "t", "pvalue", "padj", "sig")], row.names = FALSE)

cat("\n4. Preparing visualization data...\n")
core_plot_data <- logcpm[intersect(core_genes, rownames(logcpm)), , drop = FALSE] %>%
  as.data.frame() %>%
  rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "orig.ident", values_to = "expression") %>%
  left_join(rownames_to_column(meta_unique, "orig.ident"), by = "orig.ident")

if (nrow(core_plot_data) == 0) {
  stop("No core genes found in variance-stabilized matrix.")
}

label_df <- core_res %>%
  filter(!is.na(log2FoldChange)) %>%
  mutate(label = ifelse(is.na(padj), gene, gene))

p_volcano <- ggplot(
  res_df %>% filter(!is.na(log2FoldChange), !is.na(neglog10_padj)),
  aes(x = log2FoldChange, y = neglog10_padj, color = sig)
) +
  geom_point(alpha = 0.45, size = 1) +
  scale_color_manual(values = c("Up" = "#D64F4F", "Down" = "#4C78A8", "NS" = "grey78")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey55") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey55") +
  geom_point(
    data = core_res %>% filter(!is.na(log2FoldChange), !is.na(neglog10_padj)),
    color = "#B2182B",
    fill = "#F4E285",
    shape = 21,
    size = 2.8,
    stroke = 0.4
  ) +
  geom_text_repel(
    data = core_res %>% filter(!is.na(log2FoldChange), !is.na(neglog10_padj)),
    aes(x = log2FoldChange, y = neglog10_padj, label = gene),
    size = 3.1,
    box.padding = 0.25,
    point.padding = 0.2,
    max.overlaps = Inf,
    segment.color = "grey60",
    inherit.aes = FALSE
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold")
  ) +
  labs(
    title = "Patient-level pseudobulk validation in adult strict Sertoli cells",
    subtitle = "limma-trend on 4 adult normal vs 3 adult iNOA patients",
    x = expression(log[2]~Fold~Change),
    y = expression(-log[10]~adjusted~P),
    color = NULL
  )

p_core <- ggplot(
  core_plot_data,
  aes(x = Adult_Disease_Group, y = expression, fill = Adult_Disease_Group)
) +
  geom_boxplot(alpha = 0.45, width = 0.55, outlier.shape = NA, color = "black") +
  geom_jitter(aes(color = Adult_Disease_Group), width = 0.12, size = 2.1, alpha = 0.95) +
  facet_wrap(~gene, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c("Adult_Normal" = "#4C78A8", "Adult_iNOA" = "#D64F4F")) +
  scale_color_manual(values = c("Adult_Normal" = "#4C78A8", "Adult_iNOA" = "#D64F4F")) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  ) +
  labs(
    title = "Core mechanistic genes across individual patients",
    x = NULL,
    y = "log2 CPM"
  )

direction_compare <- core_res %>%
  select(gene, log2FoldChange, pvalue, padj, sig)

write.csv(res_df, file.path(results_dir, "Step12_Sertoli_Pseudobulk_Full_Results.csv"), row.names = FALSE)
write.csv(core_res, file.path(results_dir, "Step12_Sertoli_Pseudobulk_CoreGenes.csv"), row.names = FALSE)
write.csv(
  pseudobulk_counts %>% as.data.frame() %>% rownames_to_column("gene"),
  file.path(results_dir, "Step12_Sertoli_Pseudobulk_CountMatrix.csv"),
  row.names = FALSE
)
write.csv(
  meta_unique %>% rownames_to_column("orig.ident"),
  file.path(results_dir, "Step12_Sertoli_Pseudobulk_SampleMetadata.csv"),
  row.names = FALSE
)

ggsave(file.path(results_dir, "Figure_S2_Pseudobulk_Volcano.pdf"), p_volcano, width = 7.4, height = 6.2)
ggsave(file.path(results_dir, "Figure_S2_Pseudobulk_Volcano.png"), p_volcano, width = 7.4, height = 6.2, dpi = 320)
ggsave(file.path(results_dir, "Figure_S2_Pseudobulk_CoreGenes.pdf"), p_core, width = 11.5, height = 8.4)
ggsave(file.path(results_dir, "Figure_S2_Pseudobulk_CoreGenes.png"), p_core, width = 11.5, height = 8.4, dpi = 320)

cat("\nSaved outputs:\n")
cat(" -", file.path(results_dir, "Step12_Sertoli_Pseudobulk_Full_Results.csv"), "\n")
cat(" -", file.path(results_dir, "Step12_Sertoli_Pseudobulk_CoreGenes.csv"), "\n")
cat(" -", file.path(results_dir, "Figure_S2_Pseudobulk_Volcano.pdf"), "\n")
cat(" -", file.path(results_dir, "Figure_S2_Pseudobulk_CoreGenes.pdf"), "\n")
cat("\nStep12 complete.\n")
