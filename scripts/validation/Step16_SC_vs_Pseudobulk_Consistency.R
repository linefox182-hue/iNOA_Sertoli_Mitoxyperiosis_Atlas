.libPaths(c("./R_libs", .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(ggrepel)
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

sc_deg_path <- "./04_Results/Restart_Analysis/Phase1_DEG_Results_Full.rds"
bulk_deg_path <- "./04_Results/Restart_Analysis/Step12_Sertoli_Pseudobulk_Full_Results.csv"
results_dir <- "./04_Results/Restart_Analysis"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

core_genes <- c(
  "SORT1", "TNFRSF1A", "TLR4",
  "PIK3R1", "PIK3CA", "EGFR", "SRC", "AKT1",
  "CS", "ACO2", "CYCS",
  "CDC42", "ACTB", "RHOA"
)

cat("=== Step16: Cross-scale concordance between single-cell and pseudobulk ===\n")
cat("Loading single-cell DEG results...\n")
sc_res <- readRDS(sc_deg_path) %>%
  as.data.frame() %>%
  rownames_to_column("Gene") %>%
  select(Gene = Gene, SC_log2FC = avg_log2FC, SC_padj = p_val_adj)

cat("Loading pseudobulk DEG results...\n")
bulk_res <- read.csv(bulk_deg_path, stringsAsFactors = FALSE) %>%
  select(Gene = gene, Bulk_log2FC = log2FoldChange, Bulk_padj = padj)

consistency_df <- inner_join(sc_res, bulk_res, by = "Gene") %>%
  filter(!is.na(SC_log2FC), !is.na(Bulk_log2FC), !is.na(SC_padj), !is.na(Bulk_padj)) %>%
  mutate(
    Is_Core = ifelse(Gene %in% core_genes, "Core", "Background"),
    Status = case_when(
      SC_log2FC > 0 & Bulk_log2FC > 0 & Bulk_padj < 0.05 ~ "稳健双重上调",
      SC_log2FC > 0 & Bulk_log2FC > 0 & Bulk_padj >= 0.05 ~ "趋势一致上调",
      SC_log2FC < 0 & Bulk_log2FC < 0 & Bulk_padj < 0.05 ~ "稳健双重下调",
      TRUE ~ "背景波动/不一致"
    )
  )

core_df <- consistency_df %>%
  filter(Is_Core == "Core") %>%
  arrange(match(Gene, core_genes))

rho <- suppressWarnings(cor(consistency_df$SC_log2FC, consistency_df$Bulk_log2FC, method = "spearman"))

cat("Overall Spearman rho:", round(rho, 3), "\n")
cat("\nCore mechanistic genes:\n")
print(core_df[, c("Gene", "SC_log2FC", "Bulk_log2FC", "Bulk_padj", "Status")], row.names = FALSE)

p_consistency <- ggplot(consistency_df, aes(x = SC_log2FC, y = Bulk_log2FC)) +
  geom_point(aes(color = Status), alpha = 0.28, size = 1.35) +
  geom_point(
    data = core_df,
    shape = 21,
    fill = "#F4E285",
    color = "black",
    size = 3.8,
    stroke = 0.45
  ) +
  geom_text_repel(
    data = core_df,
    aes(x = SC_log2FC, y = Bulk_log2FC, label = Gene),
    box.padding = 0.32,
    point.padding = 0.22,
    size = 3.2,
    fontface = "bold",
    segment.color = "grey55",
    max.overlaps = Inf,
    inherit.aes = FALSE
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45") +
  geom_smooth(method = "lm", color = "#2C7FB8", linetype = "dotted", se = FALSE, linewidth = 0.8) +
  annotate(
    "text",
    x = min(consistency_df$SC_log2FC, na.rm = TRUE),
    y = max(consistency_df$Bulk_log2FC, na.rm = TRUE),
    label = paste0("Spearman rho = ", round(rho, 3)),
    hjust = 0,
    vjust = 1,
    size = 4.1,
    fontface = "bold"
  ) +
  scale_color_manual(
    values = c(
      "稳健双重上调" = "#D64F4F",
      "趋势一致上调" = "#F4A259",
      "稳健双重下调" = "#4C78A8",
      "背景波动/不一致" = "grey80"
    )
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 10.5)
  ) +
  labs(
    title = "Cross-scale concordance between single-cell and patient-level pseudobulk",
    subtitle = "核心机制分子在单细胞与病例层面的一致性定位",
    x = "Single-cell effect size (avg_log2FC)",
    y = "Pseudobulk effect size (log2FC)"
  )

write.csv(consistency_df, file.path(results_dir, "Step16_SC_vs_Pseudobulk_Consistency_Data.csv"), row.names = FALSE)
write.csv(core_df, file.path(results_dir, "Step16_SC_vs_Pseudobulk_CoreGenes.csv"), row.names = FALSE)
ggsave(file.path(results_dir, "Figure_S5_SC_vs_Pseudobulk_Consistency.pdf"), p_consistency, width = 8.2, height = 7.0)
ggsave(file.path(results_dir, "Figure_S5_SC_vs_Pseudobulk_Consistency.png"), p_consistency, width = 8.2, height = 7.0, dpi = 320)

cat("\nSaved outputs:\n")
cat(" -", file.path(results_dir, "Figure_S5_SC_vs_Pseudobulk_Consistency.pdf"), "\n")
cat(" -", file.path(results_dir, "Step16_SC_vs_Pseudobulk_Consistency_Data.csv"), "\n")
cat("Step16 complete.\n")
